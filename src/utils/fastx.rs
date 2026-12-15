//! FASTX functions

use std::collections::HashMap;
use std::collections::HashSet;
use std::fs::File;
use std::io::Cursor;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::io::{BufWriter as StdBufWriter, Write};
use std::path::PathBuf;
use std::sync::Arc;

use ahash::AHashMap;
use anyhow::{anyhow, Context, Result};
use bytes::Bytes;
use fst::MapBuilder;
use futures::stream::StreamExt;
use futures::Stream;
use lazy_static::lazy_static;
use log::{self, debug, error, info, warn};
use memchr::memmem;
use needletail::{parse_fastx_file, parser::FastqReader, FastxReader};
use once_cell::sync::Lazy;
use tokio::fs::File as TokioFile;
use tokio::io::AsyncSeekExt;
use tokio::io::AsyncWriteExt;
use tokio::sync::mpsc;
use tokio::sync::mpsc::Receiver;
use tokio::task::JoinHandle;
use tokio::time::Duration;
use tokio_stream::wrappers::ReceiverStream;
use tokio_stream::{self as stream};
use tokio::io::AsyncBufReadExt;

use crate::cli::Technology;
use crate::config::defs::{
    Lineage, PairingMode, PipelineError, ReadStats, RunConfig, SimdLevel, StreamDataType, Taxid,
    TaxonSeqLocation, CONFORMING_PREAMBLE, FASTA_EXTS, FASTA_TAG, FASTQ_EXTS, FASTQ_TAG,
    SIMD_LEVEL, ReducedRead
};
use crate::utils::file::extension_remover;
use crate::utils::sequence::{normal_phred_qual_string, DNA};
use crate::utils::streams::{ParseOutput, ToBytes, batch_rayon_process, ChannelReader};
use crate::utils::system::{compute_batch_size, compute_phase_concurrency};
use crate::utils::taxonomy::get_taxid;
use crate::utils::taxonomy::{combine_taxon_loc_json, get_valid_lineage};


pub const UNMAPPED_HEADER_PREFIX: &str = "NR::NT::";


// Metadata describing one completed paired-end FASTQ chunk.
///
/// # Arguments
///
/// * `chunk_id` - Deterministic zero-based chunk identifier.
/// * `r1_path` - Path to the chunk R1 FASTQ.
/// * `r2_path` - Path to the chunk R2 FASTQ.
/// * `pair_count` - Number of logical read pairs in the chunk.
///
/// # Returns
/// Metadata for a complete FASTQ chunk.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PairedFastqChunk {
    pub chunk_id: u64,
    pub r1_path: PathBuf,
    pub r2_path: PathBuf,
    pub pair_count: u64,
}

/// Metadata describing the result of a complete paired-end FASTQ chunking run.
///
/// # Arguments
///
/// * `chunks` - Deterministically ordered completed chunks.
/// * `total_pairs` - Total number of read pairs consumed from the source.
///
/// # Returns
/// Complete chunking summary.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PairedFastqChunkingSummary {
    pub chunks: Vec<PairedFastqChunk>,
    pub total_pairs: u64,
    pub total_r1_records: u64,
    pub total_r2_records: u64,
}

#[derive(Debug, Clone, Default)]
pub struct StreamRecordStats {
    pub reads: u64,
    pub bases: u64,
    pub mean: f64,
    pub min: u64,
    pub max: u64,
    pub std_deviation: f64,
    pub mean_absolute_deviation: f64,
    pub mode: u64,
    pub median: f64,
    pub length_counts: HashMap<u64, u64>,
}

lazy_static! {
    static ref R1_R2_TAGS: HashMap<&'static str, &'static str> = {
        let mut m = HashMap::new();
        m.insert("R1", "R2");
        m.insert("r1", "r2");
        m.insert("1", "2");
        m.insert("F", "R");
        m.insert("f", "r");
        m.insert("FWD", "REV");
        m.insert("fwd", "rev");
        m.insert("PE1", "PE2");
        m.insert("pe1", "pe2");
        m.insert("READ1", "READ2");
        m.insert("read1", "read2");
        m
    };
}

lazy_static! {
    pub static ref CONTIG_THRESHOLDS: Vec<usize> = vec![0, 1000, 5000, 10000, 25000, 50000];
}

/// Defines FASTA and FASTQ as part of a unified FASTX structure.
#[derive(Clone, Debug)]
pub enum SequenceRecord {
    Fasta {
        id: String,
        desc: Option<String>,
        seq: Bytes,
    },
    Fastq {
        id: String,
        desc: Option<String>,
        seq: Bytes,
        qual: Bytes,
    },
}

impl SequenceRecord {
    pub fn id(&self) -> &str {
        match self {
            SequenceRecord::Fasta { id, .. } => id,
            SequenceRecord::Fastq { id, .. } => id,
        }
    }

    #[allow(dead_code)]
    pub fn desc(&self) -> Option<&str> {
        match self {
            SequenceRecord::Fasta { desc, .. } => desc.as_deref(),
            SequenceRecord::Fastq { desc, .. } => desc.as_deref(),
        }
    }

    /// Cheap clone of the sequence bytes (refcount bump only).
    pub fn seq(&self) -> Bytes {
        match self {
            SequenceRecord::Fasta { seq, .. } => seq.clone(),
            SequenceRecord::Fastq { seq, .. } => seq.clone(),
        }
    }

    #[allow(dead_code)]
    pub fn qual(&self) -> Bytes {
        match self {
            SequenceRecord::Fasta { .. } => Bytes::new(),
            SequenceRecord::Fastq { qual, .. } => qual.clone(),
        }
    }
}

/// Enum to hold either FASTA or FASTQ reader
pub enum SequenceReader {
    Fasta(Box<dyn needletail::FastxReader>),
    Fastq(Box<dyn needletail::FastxReader>),
}

impl From<needletail::parser::SequenceRecord<'_>> for SequenceRecord {
    fn from(record: needletail::parser::SequenceRecord<'_>) -> Self {
        let (id, desc) = parse_header(record.id(), if record.qual().is_some() { '@' } else { '>' });

        if let Some(qual) = record.qual() {
            SequenceRecord::Fastq {
                id,
                desc,
                seq: Bytes::from(record.seq().to_vec()),
                qual: Bytes::from(qual.to_vec()),
            }
        } else {
            SequenceRecord::Fasta {
                id,
                desc,
                seq: Bytes::from(record.seq().to_vec()),
            }
        }
    }
}

/// Validates that a sequence only contains allowed nucleotide bases.
/// Accepts `&[u8]`, `Bytes`, `Vec<u8>`, `&Bytes`, etc.
pub fn validate_sequence(seq: impl AsRef<[u8]>, valid_bases: &[u8]) -> Result<()> {
    let seq = seq.as_ref();
    let valid: HashSet<u8> = valid_bases.iter().copied().collect();

    if let Some(&invalid) = seq.iter().find(|b| !valid.contains(b)) {
        return Err(anyhow!(
            "Invalid nucleotide '{}' found in sequence",
            invalid as char
        ));
    }
    Ok(())
}

/// Parallel validation for very large sequences (e.g. long contigs).
/// Uses cheap `Bytes` clones to distribute chunks across threads.
pub async fn validate_sequence_parallel(
    seq: Bytes,
    valid_bases: &[u8],
    num_threads: usize,
) -> Result<()> {
    if seq.is_empty() || num_threads == 0 {
        return Ok(());
    }

    let valid: HashSet<u8> = valid_bases.iter().copied().collect();
    let len = seq.len();
    let chunk_size = (len + num_threads - 1) / num_threads;

    let mut handles = Vec::with_capacity(num_threads);

    for i in 0..num_threads {
        let start = i * chunk_size;
        if start >= len {
            break;
        }
        let end = (start + chunk_size).min(len);

        // Cheap clone (refcount bump) + zero-copy slice
        let chunk = seq.slice(start..end);
        let valid = valid.clone();

        let handle = tokio::spawn(async move {
            if let Some(&invalid) = chunk.iter().find(|b| !valid.contains(b)) {
                Err(format!(
                    "Invalid nucleotide '{}' found in sequence",
                    invalid as char
                ))
            } else {
                Ok(())
            }
        });
        handles.push(handle);
    }

    for handle in handles {
        handle.await?.map_err(|e| anyhow!(e))?;
    }

    Ok(())
}

/// Creates a SequenceReader for either FASTA or FASTQ files.
///
///
/// # Arguments
///
/// * `path`: &PATHBuf - Valid path to a fastx file.
///
/// # Returns
/// io::Result<SequenceReader>: Result bearing the correct SequenceReader.
///
pub fn sequence_reader(path: &PathBuf) -> io::Result<SequenceReader> {
    let reader = needletail::parse_fastx_file(path).map_err(|e| {
        io::Error::new(
            io::ErrorKind::Other,
            format!("Failed to open FASTX file {}: {}", path.display(), e),
        )
    })?;

    let is_fasta = fastx_filetype(path)?;
    match is_fasta.as_str() {
        FASTA_TAG => Ok(SequenceReader::Fasta(reader)),
        FASTQ_TAG => Ok(SequenceReader::Fastq(reader)),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Unsupported file type for path: {:?}", path),
        )),
    }
}

/// Determines if a file path is a FASTA, FASTQ, or neither.
/// Checks extensions, not the body.
///
/// # Arguments
///
/// * `path` - Header line of a FASTX record.
///
/// # Returns
/// Result<String>. Ok fastq or fasta, or err.
///
fn fastx_filetype(path: &PathBuf) -> io::Result<String> {
    let (_, extensions) = extension_remover(path);

    for ext in &extensions {
        if FASTA_EXTS.iter().any(|&e| e.eq_ignore_ascii_case(ext)) {
            return Ok(FASTA_TAG.to_string());
        }

        if FASTQ_EXTS.iter().any(|&e| e.eq_ignore_ascii_case(ext)) {
            return Ok(FASTQ_TAG.to_string());
        }
    }

    Err(io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "File '{}' has invalid extension(s) '{:?}'. Expected FASTA ({:?}) or FASTQ ({:?}).",
            path.display(),
            extensions,
            FASTA_EXTS,
            FASTQ_EXTS
        ),
    ))
}

#[derive(Debug, PartialEq)]
pub struct R1R2Result {
    pub delimiter: Option<char>,
    pub r1_tag: Option<String>,
    pub file_name: Option<String>,
    pub index: Option<usize>,
    pub prefix: Option<String>,
}

/// Tries to locate
/// Checks extensions, not the body.
///
/// # Arguments
///
/// * `path` - Header line of a FASTX record.
///
/// # Returns
/// Result<String>. Ok fastq or fasta, or err.
///
pub fn r1r2_base(path: &PathBuf) -> R1R2Result {
    let delimiters = ['_', '.', '-'];
    let (stem, extensions) = extension_remover(&path);

    match stem.file_name() {
        Some(name) => match name.to_str() {
            Some(filename) => {
                for &delimiter in delimiters.iter() {
                    let parts: Vec<&str> = filename.split(delimiter).collect();
                    for (index, part) in parts.iter().enumerate() {
                        if (*R1_R2_TAGS).contains_key(part) {
                            let r1_tag = part.to_string();
                            let prefix_parts = &parts[..index];
                            let prefix = if prefix_parts.is_empty() {
                                String::new()
                            } else {
                                prefix_parts.join(&delimiter.to_string())
                            };

                            let new_file = format!("{}.{}", prefix, extensions.join("."));

                            return R1R2Result {
                                delimiter: Some(delimiter),
                                r1_tag: Some(r1_tag),
                                file_name: Some(new_file),
                                index: Some(index),
                                prefix: Some(prefix),
                            };
                        }
                    }
                }
            }
            None => {
                return R1R2Result {
                    delimiter: None,
                    r1_tag: None,
                    file_name: None,
                    index: None,
                    prefix: None,
                };
            }
        },
        None => {
            return R1R2Result {
                delimiter: None,
                r1_tag: None,
                file_name: None,
                index: None,
                prefix: None,
            };
        }
    }

    return R1R2Result {
        delimiter: None,
        r1_tag: None,
        file_name: None,
        index: None,
        prefix: None,
    };
}

/// Parses a FASTX header.
///
/// # Arguments
/// * `head`   - Header bytes (needletail has already stripped the leading `>`/`@`).
/// * `prefix` - The leading character (`>` or `@`) to strip from the id field.
/// Note: needletail already stripped the leading > or @.
/// # Returns
/// `(id, desc)` — desc is `None` when the header has no whitespace.
pub fn parse_header(head: &[u8], prefix: char) -> (String, Option<String>) {
    PARSE_HEADER_FN(head, prefix)
}

/// Scalar path — reference implementation.
fn parse_header_scalar(head: &[u8], prefix: char) -> (String, Option<String>) {
    match memchr::memchr3(b' ', b'\t', b'\n', head) {
        Some(pos) => parse_from_pos(head, pos, prefix),
        None => {
            // id-only header
            let id = String::from_utf8_lossy(head)
                .trim_start_matches(prefix)
                .to_string();
            (id, None)
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512bw")]
unsafe fn parse_header_avx512_inner(head: &[u8], prefix: char) -> (String, Option<String>) {
    use std::arch::x86_64::*;

    let len = head.len();
    if len == 0 {
        return (String::new(), None);
    }

    let space_splat = _mm512_set1_epi8(b' ' as i8);
    let tab_splat = _mm512_set1_epi8(b'\t' as i8);
    let nl_splat = _mm512_set1_epi8(b'\n' as i8);

    let mut i = 0usize;
    while i + 64 <= len {
        let chunk = _mm512_loadu_si512(head.as_ptr().add(i).cast::<__m512i>());
        let mask: u64 = _mm512_cmpeq_epi8_mask(chunk, space_splat)
            | _mm512_cmpeq_epi8_mask(chunk, tab_splat)
            | _mm512_cmpeq_epi8_mask(chunk, nl_splat);

        if mask != 0 {
            let pos = i + mask.trailing_zeros() as usize;
            return parse_from_pos(head, pos, prefix);
        }
        i += 64;
    }

    // Fallback: use scalar on the full header for correctness
    // (handles long headers and headers with no whitespace)
    parse_header_scalar(head, prefix)
}

/// Core logic: given a known position of the first whitespace, extract id + desc.
/// This is shared between scalar and AVX-512 paths.
fn parse_from_pos(head: &[u8], pos: usize, prefix: char) -> (String, Option<String>) {
    let id_bytes = &head[..pos];
    let desc_bytes = &head[pos + 1..];

    let id = String::from_utf8_lossy(id_bytes)
        .trim_start_matches(prefix)
        .to_string();

    let desc = if desc_bytes.is_empty() {
        None
    } else {
        Some(String::from_utf8_lossy(desc_bytes).into_owned())
    };

    (id, desc)
}

#[cfg(target_arch = "x86_64")]
fn parse_header_avx512(head: &[u8], prefix: char) -> (String, Option<String>) {
    unsafe { parse_header_avx512_inner(head, prefix) }
}

static PARSE_HEADER_FN: Lazy<fn(&[u8], char) -> (String, Option<String>)> = Lazy::new(|| {
    #[cfg(target_arch = "x86_64")]
    if matches!(*SIMD_LEVEL, SimdLevel::Avx512) {
        debug!("parse_header: using AVX-512 path");
        return parse_header_avx512;
    }
    debug!("parse_header: using scalar path");
    parse_header_scalar
});

/// Reads a FASTQ file.
///
/// # Arguments
///
/// * `path1` - Valid path to a FASTQ file.
/// * `path2` - Optional, for R2 file of paired end reads..
/// * 'technology' - Illumina or Nanopore/
/// * 'max_reads' - Cutoff to allow truncated file reading.
/// * 'min_seq_length' - Reads under this value are discarded.
/// * 'max_seq_length' - Reads over this value are discarded.
/// * 'chunk_size' - Size of segments of input data to be processed.
/// # Returns
///  Result<(mpsc::Receiver<ParseOutput>, JoinHandle<Result<u64, anyhow::Error>>)> : Byte stream of FASTQ input and task handle with validated read count.
///
pub fn read_fastq(
    path1: PathBuf,
    path2: Option<PathBuf>,
    pairing_mode: PairingMode,
    technology: Option<Technology>,
    max_reads: u64,
    min_read_len: Option<usize>,
    max_read_len: Option<usize>,
    tag: &str,
    config: &RunConfig,
) -> Result<(
    Receiver<ParseOutput>,
    JoinHandle<Result<ReadStats, anyhow::Error>>,
)> {
    let effective_chunk = crate::utils::system::compute_buffer_size(
        config,
        "read_fastq",
        match technology {
            Some(Technology::ONT) => StreamDataType::OntFastq,
            _ => StreamDataType::IlluminaFastq,
        },
        1.1, // light boost for reader
    );

    let (tx, rx) = mpsc::channel(effective_chunk / 1024); // ~1KB per item

    let tag_owned = tag.to_string();

    let task = tokio::spawn(async move {
        let tag = &tag_owned;

        debug!(
            "read_fastq: Starting with path1={:?}, path2={:?}, max_reads={}, min_read_len={:?}, max_read_len={:?}, effective_chunk={}",
            path1,
            path2,
            max_reads,
            min_read_len,
            max_read_len,
            effective_chunk
        );

        let mut raw_reads: u64 = 0;
        let mut raw_bases: u64 = 0;

        let mut undersized_reads: u64 = 0;
        let mut oversized_reads: u64 = 0;
        let mut validated_reads: u64 = 0;
        let mut validated_bases: u64 = 0;

        let mut unpaired_r1: u64 = 0;
        let mut unpaired_r2: u64 = 0;

        let mut validation_too_short: u64 = 0;
        let mut validation_normal: u64 = 0;
        let mut validation_long: u64 = 0;
        let mut validation_too_long: u64 = 0;

        // max_reads is a fragment limit:
        // - single-end: one read = one fragment
        // - paired-end: one R1+R2 pair = one fragment
        let mut processed_fragments: u64 = 0;

        match path2 {
            None => {
                // ---------------------------------------------------------
                // Single-end
                // ---------------------------------------------------------
                debug!("read_fastq: Opening single-end FASTQ: {:?}", path1);

                let mut reader = parse_fastx_file(&path1)
                    .map_err(|e| {
                        anyhow!(
                            "Failed to open FASTQ {}: {}",
                            path1.display(),
                            e
                        )
                    })?;

                let mut buffer = Vec::with_capacity(effective_chunk);

                while let Some(result) = reader.next() {
                    // One single-end read is one fragment.
                    if processed_fragments >= max_reads {
                        debug!(
                            "read_fastq: Reached max_reads={} after {} fragments",
                            max_reads,
                            processed_fragments
                        );
                        break;
                    }

                    let record = result.map_err(|e| {
                        anyhow!(
                            "Parse error at read {}: {}",
                            raw_reads + 1,
                            e
                        )
                    })?;

                    if record.qual().is_none() {
                        return Err(anyhow!(
                            "Expected FASTQ, got FASTA at read {}",
                            raw_reads + 1
                        ));
                    }

                    let seq_len = record.seq().len();

                    match seq_len {
                        0..=49 => validation_too_short += 1,
                        50..=499 => validation_normal += 1,
                        500..=9999 => validation_long += 1,
                        _ => validation_too_long += 1,
                    }

                    // Raw counts are taken before length filtering.
                    raw_reads += 1;
                    raw_bases += seq_len as u64;
                    processed_fragments += 1;

                    if let Some(min) = min_read_len {
                        if seq_len < min {
                            undersized_reads += 1;
                            continue;
                        }
                    }

                    if let Some(max) = max_read_len {
                        if seq_len > max {
                            oversized_reads += 1;
                            continue;
                        }
                    }

                    let mut record_bytes = Vec::new();
                    record_bytes.push(b'@');
                    record_bytes.extend_from_slice(record.id());
                    record_bytes.push(b'\n');

                    record_bytes.extend_from_slice(&record.seq());
                    record_bytes.push(b'\n');

                    record_bytes.push(b'+');
                    record_bytes.push(b'\n');

                    record_bytes.extend_from_slice(record.qual().unwrap());
                    record_bytes.push(b'\n');

                    buffer.extend_from_slice(&record_bytes);

                    validated_reads += 1;
                    validated_bases += seq_len as u64;

                    if buffer.len() >= effective_chunk {
                        if tx
                            .send(ParseOutput::Bytes(Bytes::from(std::mem::take(
                                &mut buffer,
                            ))))
                            .await
                            .is_err()
                        {
                            return Err(anyhow!(
                                "Failed to send byte chunk at read {}",
                                validated_reads
                            ));
                        }
                    }
                }

                if !buffer.is_empty() {
                    if tx
                        .send(ParseOutput::Bytes(Bytes::from(buffer)))
                        .await
                        .is_err()
                    {
                        return Err(anyhow!("Failed to send final byte chunk"));
                    }
                }

                debug!(
                    "read_fastq: Processed {} raw reads, {} raw bases; \
                     validated {} reads, {} validated bases; \
                     undersized {}, oversized {}",
                    raw_reads,
                    raw_bases,
                    validated_reads,
                    validated_bases,
                    undersized_reads,
                    oversized_reads
                );

                if validated_reads == 0 {
                    warn!("{}: No reads processed from {:?}", tag, path1);
                }

                Ok(ReadStats {
                    raw_reads,
                    raw_bases,
                    undersized: undersized_reads,
                    validated: validated_reads,
                    validated_bases,
                    oversized: oversized_reads,
                    unpaired_r1: 0,
                    unpaired_r2: 0,
                    validation_too_short,
                    validation_normal,
                    validation_long,
                    validation_too_long,
                })
            }

            Some(path2) => {
                // ---------------------------------------------------------
                // Paired-end
                // ---------------------------------------------------------
                if let Some(Technology::ONT) = technology {
                    return Err(anyhow!("Paired-end not supported for ONT"));
                }

                debug!(
                    "read_fastq: Opening paired-end FASTQ: R1={:?}, R2={:?}",
                    path1,
                    path2
                );

                let mut reader1 = parse_fastx_file(&path1)
                    .map_err(|e| {
                        anyhow!(
                            "Failed to open R1 FASTQ {}: {}",
                            path1.display(),
                            e
                        )
                    })?;

                let mut reader2 = parse_fastx_file(&path2)
                    .map_err(|e| {
                        anyhow!(
                            "Failed to open R2 FASTQ {}: {}",
                            path2.display(),
                            e
                        )
                    })?;

                let mut buffer = Vec::with_capacity(effective_chunk);

                loop {
                    // max_reads is a fragment limit here.
                    // One complete R1+R2 pair is one fragment.
                    if processed_fragments >= max_reads {
                        debug!(
                            "read_fastq: Reached max_reads={} after {} fragments",
                            max_reads,
                            processed_fragments
                        );
                        break;
                    }

                    let r1_opt = reader1.next();

                    let r1_record = match r1_opt {
                        Some(Ok(rec)) => Some(rec),

                        Some(Err(e)) => {
                            warn!(
                                "R1 parse error at input read {}: {} — discarding unpaired R1",
                                raw_reads + 1,
                                e
                            );

                            processed_fragments += 1;
                            unpaired_r1 += 1;

                            continue;
                        }

                        None => None,
                    };

                    let r2_opt = reader2.next();

                    let r2_record = match r2_opt {
                        Some(Ok(rec)) => Some(rec),

                        Some(Err(e)) => {
                            warn!(
                                "R2 parse error at input read {}: {} — discarding unpaired R2",
                                raw_reads + 1,
                                e
                            );

                            processed_fragments += 1;
                            unpaired_r2 += 1;

                            continue;
                        }

                        None => None,
                    };

                    match (r1_record, r2_record) {
                        (Some(r1), Some(r2)) => {
                            if r1.qual().is_none() || r2.qual().is_none() {
                                return Err(anyhow!(
                                    "Expected FASTQ for pair at read {}",
                                    raw_reads + 1
                                ));
                            }

                            let r1_len = r1.seq().len();
                            let r2_len = r2.seq().len();

                            for seq_len in [r1_len, r2_len] {
                                match seq_len {
                                    0..=49 => validation_too_short += 1,
                                    50..=499 => validation_normal += 1,
                                    500..=9999 => validation_long += 1,
                                    _ => validation_too_long += 1,
                                }
                            }

                            // Raw counts are additive across R1 and R2.
                            raw_reads += 2;
                            raw_bases += (r1_len + r2_len) as u64;

                            // One paired R1+R2 pair is one fragment.
                            processed_fragments += 1;

                            if matches!(pairing_mode, PairingMode::Strict)
                                && !compare_read_ids_bytes(r1.id(), r2.id())
                            {
                                warn!(
                                    "{}: ID mismatch at fragment {} — discarding unpaired: {} vs {}",
                                    tag,
                                    processed_fragments,
                                    String::from_utf8_lossy(r1.id()),
                                    String::from_utf8_lossy(r2.id())
                                );

                                unpaired_r1 += 1;
                                unpaired_r2 += 1;
                                continue;
                            }

                            if let Some(min) = min_read_len {
                                if r1_len < min || r2_len < min {
                                    undersized_reads += 1;
                                    continue;
                                }
                            }

                            if let Some(max) = max_read_len {
                                if r1_len > max || r2_len > max {
                                    oversized_reads += 1;
                                    continue;
                                }
                            }

                            let mut r1_bytes = Vec::new();
                            r1_bytes.push(b'@');
                            r1_bytes.extend_from_slice(r1.id());
                            r1_bytes.push(b'\n');
                            r1_bytes.extend_from_slice(&r1.seq());
                            r1_bytes.push(b'\n');
                            r1_bytes.push(b'+');
                            r1_bytes.push(b'\n');
                            r1_bytes.extend_from_slice(r1.qual().unwrap());
                            r1_bytes.push(b'\n');

                            let mut r2_bytes = Vec::new();
                            r2_bytes.push(b'@');
                            r2_bytes.extend_from_slice(r2.id());
                            r2_bytes.push(b'\n');
                            r2_bytes.extend_from_slice(&r2.seq());
                            r2_bytes.push(b'\n');
                            r2_bytes.push(b'+');
                            r2_bytes.push(b'\n');
                            r2_bytes.extend_from_slice(r2.qual().unwrap());
                            r2_bytes.push(b'\n');

                            buffer.extend_from_slice(&r1_bytes);
                            buffer.extend_from_slice(&r2_bytes);

                            // Validated count is additive R1 + R2,
                            // matching the old WDL/Python behavior.
                            validated_reads += 2;
                            validated_bases += (r1_len + r2_len) as u64;

                            if buffer.len() >= effective_chunk {
                                if tx
                                    .send(ParseOutput::Bytes(Bytes::from(
                                        std::mem::take(&mut buffer),
                                    )))
                                    .await
                                    .is_err()
                                {
                                    return Err(anyhow!(
                                        "Failed to send byte chunk at validated pair {}",
                                        processed_fragments
                                    ));
                                }
                            }
                        }

                        (Some(_r1), None) => {
                            // One R1 record exists without an R2 record.
                            raw_reads += 1;
                            unpaired_r1 += 1;
                            processed_fragments += 1;
                        }

                        (None, Some(_r2)) => {
                            // One R2 record exists without an R1 record.
                            raw_reads += 1;
                            unpaired_r2 += 1;
                            processed_fragments += 1;
                        }

                        (None, None) => {
                            break;
                        }
                    }
                }

                if !buffer.is_empty() {
                    if tx
                        .send(ParseOutput::Bytes(Bytes::from(buffer)))
                        .await
                        .is_err()
                    {
                        return Err(anyhow!("Failed to send final byte chunk"));
                    }
                }

                if unpaired_r1 > 0 || unpaired_r2 > 0 {
                    warn!(
                        "{}: Discarded {} unpaired R1 and {} unpaired R2 reads",
                        tag,
                        unpaired_r1,
                        unpaired_r2
                    );
                }

                debug!(
                    "read_fastq: Processed {} raw reads, {} raw bases; \
                     validated {} reads, {} validated bases; \
                     undersized {}, oversized {}, \
                     unpaired R1 {}, unpaired R2 {}",
                    raw_reads,
                    raw_bases,
                    validated_reads,
                    validated_bases,
                    undersized_reads,
                    oversized_reads,
                    unpaired_r1,
                    unpaired_r2
                );

                Ok(ReadStats {
                    raw_reads,
                    raw_bases,
                    undersized: undersized_reads,
                    validated: validated_reads,
                    validated_bases,
                    oversized: oversized_reads,
                    unpaired_r1,
                    unpaired_r2,
                    validation_too_short,
                    validation_normal,
                    validation_long,
                    validation_too_long,
                })
            }
        }
    });

    Ok((rx, task))
}

/// Reads a FASTA file.
///
///
/// # Arguments
///
/// * `path` - Valid path to a FASTA file.
/// * 'max_records' - Cutoff to allow truncated file reading.
/// * 'min_seq_length' - Reads under this value are discarded.
/// * 'max_seq_length' - Reads over this value are discarded.
/// * 'chunk_size' - Size of segments of input data to be processed.
/// # Returns
///  Result<mpsc::Receiver<ParseOutput>>: Byte stream of FASTA input.
pub fn read_fasta(
    path: PathBuf,
    max_records: u64,
    min_seq_len: Option<usize>,
    max_seq_len: Option<usize>,
    config: &RunConfig,
) -> Result<mpsc::Receiver<ParseOutput>> {
    let effective_chunk = crate::utils::system::compute_buffer_size(
        config,
        "read_fasta",
        StreamDataType::JustBytes,
        1.2, // moderate boost for FASTA reader
    );

    let (tx, rx) = mpsc::channel(effective_chunk / 1024);

    tokio::spawn(async move {
        debug!("read_fasta: Starting with path={:?}, max_records={}, min_seq_len={:?}, max_seq_len={:?}, effective_chunk={}",
                  path, max_records, min_seq_len, max_seq_len, effective_chunk);

        let mut reader = parse_fastx_file(&path)
            .map_err(|e| anyhow!("Failed to open FASTA {}: {}", path.display(), e))?;

        let mut buffer = Vec::with_capacity(effective_chunk);
        let mut record_count: u64 = 0;

        while let Some(result) = reader.next() {
            if record_count >= max_records {
                debug!("read_fasta: Reached max_records={}", max_records);
                break;
            }
            let record =
                result.map_err(|e| anyhow!("Parse error at record {}: {}", record_count + 1, e))?;

            if record.qual().is_some() {
                return Err(anyhow!(
                    "Expected FASTA, got FASTQ at record {}",
                    record_count + 1
                ));
            }

            let seq_len = record.seq().len();

            if let Some(min) = min_seq_len {
                if seq_len < min {
                    debug!(
                        "read_fasta: Skipping record {}: seq_len={} < min={}",
                        record_count + 1,
                        seq_len,
                        min
                    );
                    continue;
                }
            }
            if let Some(max) = max_seq_len {
                if seq_len > max {
                    debug!(
                        "read_fasta: Skipping record {}: seq_len={} > max={}",
                        record_count + 1,
                        seq_len,
                        max
                    );
                    continue;
                }
            }

            let mut record_bytes = Vec::new();
            record_bytes.push(b'>');
            record_bytes.extend_from_slice(record.id());
            record_bytes.push(b'\n');
            record_bytes.extend_from_slice(&record.seq());
            record_bytes.push(b'\n');

            buffer.extend_from_slice(&record_bytes);
            record_count += 1;

            if buffer.len() >= effective_chunk {
                if tx
                    .send(ParseOutput::Bytes(Bytes::from(std::mem::take(&mut buffer))))
                    .await
                    .is_err()
                {
                    return Err(anyhow!(
                        "Failed to send byte chunk at record {}",
                        record_count
                    ));
                }
            }
        }

        if !buffer.is_empty() {
            if tx
                .send(ParseOutput::Bytes(Bytes::from(buffer)))
                .await
                .is_err()
            {
                return Err(anyhow!("Failed to send final byte chunk"));
            }
        }

        debug!("read_fasta: Processed {} FASTA records", record_count);
        if record_count == 0 {
            warn!("read_fasta: Warning: No records processed from {:?}", path);
        }
        Ok(())
    });

    Ok(rx)
}

/// Write any ParseOutput stream that contains FASTA records to a file.
/// The caller decides the destination path (RAM temp, scratch, final output, …).
///
/// # Arguments
///
/// * `stream` - ParseOutput stream, must eb fASTA foirmat
/// * 'dest_path' - location to write to
/// * 'mbuffer_capacity'
/// # Returns      Vec<JoinHandle<Result<()>>>,
/// Writes any FASTA stream to file with aggressive batching + large buffer.
/// Used in 9 places — keeps the exact same API so nothing else changes.
pub fn write_fasta_stream_to_file(
    stream: ReceiverStream<ParseOutput>,
    dest_path: PathBuf,
    config: Arc<RunConfig>,    // ← Arc for 'static spawn
    data_type: StreamDataType, // ← added
    label: &str,               // optional label for logging
) -> JoinHandle<Result<()>> {
    let dest_path_clone = dest_path.clone();
    let label_owned = label.to_string();

    tokio::spawn(async move {
        let file = TokioFile::create(&dest_path_clone).await.map_err(|e| {
            anyhow!(
                "Cannot create FASTA file {}: {}",
                dest_path_clone.display(),
                e
            )
        })?;

        // Dynamic hot buffer
        let effective_buffer = crate::utils::system::compute_buffer_size(
            &config,
            "write_fasta_stream_to_file",
            data_type,
            2.0, // very hot write path
        );

        let mut writer = tokio::io::BufWriter::with_capacity(effective_buffer, file);

        let mut stream = stream;
        let mut batch: Vec<u8> = Vec::with_capacity(effective_buffer / 4); // 4:1 batch ratio

        while let Some(item) = stream.next().await {
            let bytes = item
                .to_bytes()
                .map_err(|e| anyhow!("Failed to convert record to bytes: {}", e))?;

            batch.extend_from_slice(&bytes);

            if batch.len() >= effective_buffer / 4 {
                writer
                    .write_all(&batch)
                    .await
                    .map_err(|e| anyhow!("Write error to {}: {}", dest_path_clone.display(), e))?;
                batch.clear();
            }
        }

        if !batch.is_empty() {
            writer.write_all(&batch).await.map_err(|e| {
                anyhow!("Final write error to {}: {}", dest_path_clone.display(), e)
            })?;
        }

        writer
            .flush()
            .await
            .map_err(|e| anyhow!("Flush error to {}: {}", dest_path_clone.display(), e))?;

        let final_size = writer.stream_position().await.unwrap_or(0);
        info!(
            "{} written to {} ({} bytes, buffer {} MiB)",
            label_owned,
            dest_path_clone.display(),
            final_size,
            effective_buffer / (1024 * 1024)
        );

        Ok(())
    })
}

fn compare_read_ids_bytes(id1: &[u8], id2: &[u8]) -> bool {
    // Fast path: exact byte match (very common when IDs are identical)
    if id1 == id2 {
        return true;
    }

    let mut base1 = id1;
    let mut base2 = id2;

    // Strip common suffixes (byte-level)
    let suffixes: [&[u8]; 24] = [
        b"/1", b"/2", b".1", b".2", b" 1:", b" 2:", b" 1:N:0:", b" 2:N:0:", b"/1:N:0:", b"/2:N:0:",
        b"_1", b"_2", b" 1#0/1", b" 2#0/2", b"|1", b"|2", b" 1#", b" 2#", b"/R1", b"/R2", b"_R1",
        b"_R2", b" 1:0", b" 2:0",
    ];

    let mut stripped1 = false;
    for &suffix in &suffixes {
        if base1.ends_with(suffix) {
            base1 = &base1[..base1.len() - suffix.len()];
            stripped1 = true;
            break;
        }
    }

    let mut stripped2 = false;
    for &suffix in &suffixes {
        if base2.ends_with(suffix) {
            base2 = &base2[..base2.len() - suffix.len()];
            stripped2 = true;
            break;
        }
    }

    if (stripped1 || stripped2) && base1 == base2 {
        return true;
    }

    // Try a more aggressive approach: strip everything after the first space
    if let Some(space_idx) = base1.iter().position(|&b| b == b' ') {
        base1 = &base1[..space_idx];
    }
    if let Some(space_idx) = base2.iter().position(|&b| b == b' ') {
        base2 = &base2[..space_idx];
    }

    // Clean up any trailing characters
    while !base1.is_empty() {
        let last = base1[base1.len() - 1];
        if last == b' '
            || last == b'\t'
            || last == b':'
            || last == b'#'
            || last == b'.'
            || last == b'/'
            || last == b'_'
        {
            base1 = &base1[..base1.len() - 1];
        } else {
            break;
        }
    }
    while !base2.is_empty() {
        let last = base2[base2.len() - 1];
        if last == b' '
            || last == b'\t'
            || last == b':'
            || last == b'#'
            || last == b'.'
            || last == b'/'
            || last == b'_'
        {
            base2 = &base2[..base2.len() - 1];
        } else {
            break;
        }
    }

    base1 == base2
}

/// Counts the number of records in a FASTQ.
///
///
/// # Arguments
///
/// * `path1` - R1 or single ended
/// * `path2` - R2 optional
///
/// # Returns
/// Result<u64>: Number of records in the FASTQ.
///
pub fn raw_read_count(
    path1: PathBuf,
    path2: Option<PathBuf>,
) -> JoinHandle<Result<u64, anyhow::Error>> {
    tokio::spawn(async move {
        let count1 = count_fastx_sequences(&path1).await?;

        if let Some(p2) = path2 {
            let count2 = count_fastx_sequences(&p2).await?;
            if count1 != count2 {
                return Err(anyhow!(
                    "Mismatched read counts in paired files: {} (R1) vs {} (R2)",
                    count1,
                    count2
                ));
            }
            Ok(count1 * 2)
        } else {
            Ok(count1)
        }
    })
}

/// Helper function to count sequences in a single FASTX file using needletail
///
///
/// # Arguments
///
/// * `path1` - R1 or single ended
/// * `path2` - R2 optional
///
/// # Returns
/// Result<u64>: Number of records in the FASTQ.
///
async fn count_fastx_sequences(path: &PathBuf) -> Result<u64> {
    let path_clone = path.clone();
    let handle: JoinHandle<Result<u64>> = tokio::spawn(async move {
        let mut reader = parse_fastx_file(&path_clone)
            .map_err(|e| anyhow!("Failed to open FASTX file {}: {}", path_clone.display(), e))?;
        let mut count: u64 = 0;
        while let Some(record) = reader.next() {
            record.map_err(|e| anyhow!("Parse error at record {}: {}", count + 1, e))?;
            count += 1;
        }
        Ok(count)
    });
    handle.await?
}

/// Generates FASTQ (not yet FASTA) records.
///
/// # Arguments
///
/// * `num_records` - Number of `SequenceRecord`s to make.
/// * `seq_len` - Length of each sequence.
/// * `mean` - Mean quality of bases.
/// * `stdev` - Standard deviation of base quality.
///
/// # Returns
///
/// A stream whose items are `SequenceRecord` values.
pub fn fastx_generator(
    num_records: usize,
    seq_len: usize,
    mean: f32,
    stdev: f32,
) -> impl Stream<Item = SequenceRecord> {
    let records: Vec<SequenceRecord> = if seq_len == 0 {
        Vec::new() // Empty vector for zero read size
    } else {
        (0..num_records)
            .map(|i| {
                let seq = DNA::random_sequence(seq_len);
                let qual = normal_phred_qual_string(seq_len, mean, stdev);
                SequenceRecord::Fastq {
                    id: format!("read{}", i + 1),
                    desc: None,
                    seq: Bytes::from(seq.into_bytes()),
                    qual: Bytes::from(qual.into_bytes()),
                }
            })
            .collect()
    };
    stream::iter(records)
}

/// Compares the headers ot two FASTQ reads.
/// If two FASTQ, the stream is interleaved and a header check is performed
/// to ensure each pair of reads is really an R1/R2 pair.
/// # Arguments
///
/// * `id1_result`: &str - ID string for read 1
/// * `id2_result`: &str - ID string for read 2
///
/// # Returns
/// bool: true if reads are a matched pair.
///
pub fn compare_read_ids(id1: &str, id2: &str) -> bool {
    compare_read_ids_bytes(id1.as_bytes(), id2.as_bytes())
}

/// Writes out a FASTA file to a FIFO pipe.
///
/// # Arguments
///
/// * `fasta_path` - Valid path to a FASTA file.
/// * 'fifo_path` - APath used by named FIFO pipe.
///
/// # Returns
/// Result()
///
pub fn write_fasta_to_fifo(fasta_path: &PathBuf, fifo_path: &PathBuf) -> Result<()> {
    let mut reader = match sequence_reader(fasta_path)? {
        SequenceReader::Fasta(reader) => reader,
        _ => {
            return Err(anyhow!(
                "Input file {} is not a FASTA file",
                fasta_path.display()
            ))
        }
    };

    let mut fifo_file = File::create(fifo_path)?;
    while let Some(record_result) = reader.next() {
        let record = record_result.map_err(|e| anyhow!("Error reading FASTA: {}", e))?;
        let seq_record: SequenceRecord = record.to_owned().into();
        let fasta_line = format!(
            ">{}\n{}\n",
            seq_record.id(),
            String::from_utf8_lossy(&seq_record.seq())
        );
        fifo_file.write_all(fasta_line.as_bytes())?;
    }
    fifo_file.flush()?;
    Ok(())
}

pub async fn stream_record_counter(
    rx: Receiver<ParseOutput>,
    early_exit: bool,
) -> Result<StreamRecordStats, anyhow::Error> {
    let mut stream = ReceiverStream::new(rx);

    let mut stats = StreamRecordStats::default();

    // Bytes can split anywhere, so retain only the incomplete FASTX
    // record between chunks.
    let mut pending = Vec::<u8>::new();

    // FASTQ: four lines per record.
    // FASTA: a record continues until the next '>' header.
    let mut byte_format: Option<u8> = None;
    let mut fastq_line_count: usize = 0;
    let mut current_record = Vec::<u8>::new();

    // Update all statistics for one completed record.
    let mut add_record = |read_length: u64| {
        stats.reads += 1;
        stats.bases += read_length;

        *stats.length_counts.entry(read_length).or_insert(0) += 1;

        if stats.reads == 1 {
            stats.min = read_length;
            stats.max = read_length;
        } else {
            stats.min = stats.min.min(read_length);
            stats.max = stats.max.max(read_length);
        }
    };

    // Parse one complete FASTX record and return its sequence length.
    let parse_record_length = |record_bytes: &[u8]| -> Result<u64, anyhow::Error> {
        let mut reader = needletail::parse_fastx_reader(Cursor::new(record_bytes))
            .map_err(|e| anyhow!("Failed to parse FASTX record: {}", e))?;

        let record = reader
            .next()
            .ok_or_else(|| anyhow!("FASTX record contained no sequence"))?
            .map_err(|e| anyhow!("Failed to parse FASTX record: {}", e))?;

        Ok(record.seq().len() as u64)
    };

    while let Some(item) = stream.next().await {
        match item {
            ParseOutput::Fastq(record) => {
                let read_length = record.seq().len() as u64;

                add_record(read_length);

                if early_exit {
                    return Ok(StreamRecordStats {
                        reads: 1,
                        bases: read_length,
                        min: read_length,
                        max: read_length,
                        length_counts: HashMap::from([(read_length, 1)]),
                        ..Default::default()
                    });
                }
            }

            ParseOutput::Fasta(record) => {
                let read_length = record.seq().len() as u64;

                add_record(read_length);

                if early_exit {
                    return Ok(StreamRecordStats {
                        reads: 1,
                        bases: read_length,
                        min: read_length,
                        max: read_length,
                        length_counts: HashMap::from([(read_length, 1)]),
                        ..Default::default()
                    });
                }
            }

            ParseOutput::Bytes(chunk) => {
                pending.extend_from_slice(&chunk);

                // Walk complete lines by offset. Do NOT drain from the front for
                // every line: Vec::drain(..=pos) shifts the entire remaining buffer
                // on every iteration and becomes quadratic for large FASTX chunks.
                let mut line_start = 0usize;

                while let Some(relative_newline) =
                    pending[line_start..].iter().position(|&b| b == b'\n')
                {
                    let newline = line_start + relative_newline;

                    // Exclude '\n' and optional preceding '\r'.
                    let mut line_end = newline;
                    if line_end > line_start && pending[line_end - 1] == b'\r' {
                        line_end -= 1;
                    }

                    let line = &pending[line_start..line_end];

                    // Advance now. `line` remains valid until pending is compacted
                    // after the loop.
                    line_start = newline + 1;

                    if line.is_empty() {
                        continue;
                    }

                    // Determine FASTA vs FASTQ from the first non-empty line.
                    if byte_format.is_none() {
                        match line[0] {
                            b'@' => {
                                byte_format = Some(b'@');
                                fastq_line_count = 1;

                                current_record.extend_from_slice(line);
                                current_record.push(b'\n');

                                if early_exit {
                                    return Ok(StreamRecordStats {
                                        reads: 1,
                                        bases: 0,
                                        ..Default::default()
                                    });
                                }
                            }

                            b'>' => {
                                byte_format = Some(b'>');

                                current_record.extend_from_slice(line);
                                current_record.push(b'\n');
                            }

                            _ => {
                                return Err(anyhow!(
                        "Invalid FASTX byte stream: expected '@' or '>' header"
                    ));
                            }
                        }

                        continue;
                    }

                    match byte_format {
                        Some(b'@') => {
                            current_record.extend_from_slice(line);
                            current_record.push(b'\n');

                            fastq_line_count += 1;

                            // Standard four-line FASTQ record is complete.
                            if fastq_line_count == 4 {
                                let read_length =
                                    parse_record_length(&current_record)?;

                                add_record(read_length);

                                current_record.clear();
                                fastq_line_count = 0;

                                if early_exit {
                                    return Ok(StreamRecordStats {
                                        reads: 1,
                                        bases: read_length,
                                        min: read_length,
                                        max: read_length,
                                        length_counts: HashMap::from([
                                            (read_length, 1),
                                        ]),
                                        ..Default::default()
                                    });
                                }
                            }
                        }

                        Some(b'>') => {
                            // A new '>' starts the next FASTA record.
                            if line[0] == b'>' {
                                if !current_record.is_empty() {
                                    let read_length =
                                        parse_record_length(&current_record)?;

                                    add_record(read_length);

                                    current_record.clear();

                                    if early_exit {
                                        return Ok(StreamRecordStats {
                                            reads: 1,
                                            bases: read_length,
                                            min: read_length,
                                            max: read_length,
                                            length_counts: HashMap::from([
                                                (read_length, 1),
                                            ]),
                                            ..Default::default()
                                        });
                                    }
                                }

                                current_record.extend_from_slice(line);
                                current_record.push(b'\n');
                            } else {
                                current_record.extend_from_slice(line);
                                current_record.push(b'\n');
                            }
                        }

                        _ => unreachable!(),
                    }
                }

                // Everything before line_start consisted of complete lines and has
                // already been consumed. Compact ONCE per incoming chunk rather than
                // once per FASTX line.
                if line_start != 0 {
                    let remaining = pending.len() - line_start;

                    pending.copy_within(line_start.., 0);
                    pending.truncate(remaining);
                }
            }
        }
    }

    // Handle a final unterminated line.
    if !pending.is_empty() {
        if pending.last() == Some(&b'\r') {
            pending.pop();
        }

        if !pending.is_empty() {
            match byte_format {
                Some(b'@') => {
                    current_record.extend_from_slice(&pending);
                    current_record.push(b'\n');

                    fastq_line_count += 1;

                    if fastq_line_count == 4 {
                        let read_length =
                            parse_record_length(&current_record)?;

                        add_record(read_length);
                        current_record.clear();
                        fastq_line_count = 0;
                    }
                }

                Some(b'>') => {
                    current_record.extend_from_slice(&pending);
                    current_record.push(b'\n');
                }

                None => {
                    return Err(anyhow!(
                        "FASTX byte stream contained no complete record"
                    ));
                }

                _ => unreachable!(),
            }
        }
    }

    // Finalize the last FASTA record.
    if matches!(byte_format, Some(b'>')) && !current_record.is_empty() {
        let read_length = parse_record_length(&current_record)?;
        add_record(read_length);
    }

    // A FASTQ stream must end at a record boundary.
    if matches!(byte_format, Some(b'@')) && fastq_line_count != 0 {
        return Err(anyhow!(
            "Incomplete FASTQ record at end of byte stream"
        ));
    }

    if stats.reads == 0 {
        return Ok(stats);
    }

    // Mean.
    stats.mean = stats.bases as f64 / stats.reads as f64;

    // Derive standard deviation, mean absolute deviation, and mode
    // directly from the retained read-length histogram.
    let mut squared_deviation_sum = 0.0;
    let mut absolute_deviation_sum = 0.0;

    let mut sorted_lengths: Vec<(u64, u64)> = stats
        .length_counts
        .iter()
        .map(|(&length, &count)| (length, count))
        .collect();

    sorted_lengths.sort_unstable_by_key(|&(length, _)| length);

    let mut mode_length = sorted_lengths[0].0;
    let mut mode_count = sorted_lengths[0].1;

    for &(length, count) in &sorted_lengths {
        let length_f64 = length as f64;
        let count_f64 = count as f64;
        let deviation = length_f64 - stats.mean;

        squared_deviation_sum += deviation * deviation * count_f64;
        absolute_deviation_sum += deviation.abs() * count_f64;

        if count > mode_count {
            mode_count = count;
            mode_length = length;
        }
    }

    stats.std_deviation =
        (squared_deviation_sum / stats.reads as f64).sqrt();

    stats.mean_absolute_deviation =
        absolute_deviation_sum / stats.reads as f64;

    stats.mode = mode_length;

    // Exact median from the read-length histogram.
    let lower_rank = (stats.reads - 1) / 2;
    let upper_rank = stats.reads / 2;

    let mut cumulative = 0u64;
    let mut lower_value = stats.min;
    let mut upper_value = stats.max;

    for &(length, count) in &sorted_lengths {
        let next = cumulative + count;

        if lower_rank >= cumulative && lower_rank < next {
            lower_value = length;
        }

        if upper_rank >= cumulative && upper_rank < next {
            upper_value = length;
            break;
        }

        cumulative = next;
    }

    stats.median =
        (lower_value as f64 + upper_value as f64) / 2.0;

    Ok(stats)
}

/// Filters a stream of FASTQ records based on a predicate applied to the ID line.
///
/// # Arguments
/// * `input_rx` - Receiver of parsed FASTQ records (from `parse_fastq` or similar).
/// * `buffer_size` - Size of the output channel buffer.
/// * `pattern` - // e.g., "kraken:taxid|123"
///
/// # Returns
/// Tuple of (mpsc of sequence records, task join handle result)
pub fn parse_and_filter_fastq_id(
    input_rx: mpsc::Receiver<ParseOutput>,
    buffer_size: usize,
    pattern: String,
) -> (
    mpsc::Receiver<SequenceRecord>,
    JoinHandle<Result<(), anyhow::Error>>,
) {
    let pattern_bytes = pattern.into_bytes();
    let (filtered_tx, filtered_rx) = mpsc::channel(buffer_size);
    let task = tokio::spawn(async move {
        let mut stream = ReceiverStream::new(input_rx);
        let mut count = 0;
        while let Some(item) = stream.next().await {
            match item {
                ParseOutput::Fastq(record) => {
                    if memmem::find(record.id().as_bytes(), &pattern_bytes).is_some() {
                        if filtered_tx.send(record).await.is_err() {
                            return Err(anyhow!(
                                "Failed to send filtered FASTQ record at count {}",
                                count + 1
                            ));
                        }
                        count += 1;
                    }
                }
                _ => {
                    warn!("Unexpected ParseOutput at count {}", count + 1);
                    continue; // Skip non-FASTQ items
                }
            }
        }
        debug!(
            "Filtered {} FASTQ records from Kraken2 classified stream",
            count
        );
        Ok(())
    });
    (filtered_rx, task)
}

#[inline]
fn trim_line_ending(buf: &mut Vec<u8>) {
    if buf.last() == Some(&b'\n') {
        buf.pop();
    }

    if buf.last() == Some(&b'\r') {
        buf.pop();
    }
}

/// Parses a byte stream containing serialized FASTQ data into structured FASTQ records.
///
/// The input must contain FASTQ-formatted bytes, typically carried as
/// `ParseOutput::Bytes`. Input byte chunks do not need to correspond to FASTQ
/// record boundaries; records are reconstructed incrementally across chunks.
///
/// # Arguments
/// * `input_rx` - Receiver of `ParseOutput::Bytes` containing serialized FASTQ data.
/// * `buffer_size` - Size of the output channel buffer.
/// * `stall_threshold_secs` - Seconds without reported progress before logging a stall warning.
///
/// # Returns
/// Tuple of:
/// * `mpsc::Receiver<ParseOutput>` emitting `ParseOutput::Fastq(SequenceRecord::Fastq)` records.
/// * `JoinHandle<Result<(), anyhow::Error>>` for the asynchronous parsing task.
pub async fn parse_byte_stream_to_fastq(
    input_rx: mpsc::Receiver<ParseOutput>,
    buffer_size: usize,
    stall_threshold_secs: u64,
) -> Result<(
    mpsc::Receiver<ParseOutput>,
    JoinHandle<Result<(), anyhow::Error>>,
)> {
    let (tx, rx) = mpsc::channel(buffer_size);

    let task = tokio::spawn(async move {
        let reader = ChannelReader::new(input_rx);

        let mut reader =
            tokio::io::BufReader::with_capacity(
                1024 * 1024,
                reader,
            );

        let mut header = Vec::new();
        let mut seq = Vec::new();
        let mut plus = Vec::new();
        let mut qual = Vec::new();

        let mut record_count: u64 = 0;
        let mut last_progress = tokio::time::Instant::now();

        loop {
            // ---------------------------------------------------------
            // FASTQ header
            // ---------------------------------------------------------

            header.clear();

            let n = reader
                .read_until(b'\n', &mut header)
                .await?;

            if n == 0 {
                break;
            }

            trim_line_ending(&mut header);

            if header.is_empty() {
                return Err(anyhow!(
                    "parse_byte_stream_to_fastq: empty FASTQ header at record {}",
                    record_count + 1
                ));
            }

            if header[0] != b'@' {
                return Err(anyhow!(
                    "parse_byte_stream_to_fastq: expected '@' FASTQ header at record {}, got {:?}",
                    record_count + 1,
                    String::from_utf8_lossy(&header)
                ));
            }

            // ---------------------------------------------------------
            // Sequence
            // ---------------------------------------------------------

            seq.clear();

            if reader
                .read_until(b'\n', &mut seq)
                .await?
                == 0
            {
                return Err(anyhow!(
                    "parse_byte_stream_to_fastq: unexpected EOF after header at record {}",
                    record_count + 1
                ));
            }

            trim_line_ending(&mut seq);

            // ---------------------------------------------------------
            // Plus line
            // ---------------------------------------------------------

            plus.clear();

            if reader
                .read_until(b'\n', &mut plus)
                .await?
                == 0
            {
                return Err(anyhow!(
                    "parse_byte_stream_to_fastq: unexpected EOF before '+' at record {}",
                    record_count + 1
                ));
            }

            trim_line_ending(&mut plus);

            if plus.first() != Some(&b'+') {
                return Err(anyhow!(
                    "parse_byte_stream_to_fastq: expected '+' line at record {}, got {:?}",
                    record_count + 1,
                    String::from_utf8_lossy(&plus)
                ));
            }

            // ---------------------------------------------------------
            // Quality
            // ---------------------------------------------------------

            qual.clear();

            if reader
                .read_until(b'\n', &mut qual)
                .await?
                == 0
            {
                return Err(anyhow!(
                    "parse_byte_stream_to_fastq: unexpected EOF before quality at record {}",
                    record_count + 1
                ));
            }

            trim_line_ending(&mut qual);

            if seq.len() != qual.len() {
                return Err(anyhow!(
                    "parse_byte_stream_to_fastq: sequence/quality length mismatch \
                     at record {}: seq={}, qual={}",
                    record_count + 1,
                    seq.len(),
                    qual.len()
                ));
            }

            // ---------------------------------------------------------
            // Parse header and construct the same structured FASTQ
            // representation expected by dedup().
            // ---------------------------------------------------------

            let (id, desc) =
                parse_header(&header, '@');

            let record = SequenceRecord::Fastq {
                id,
                desc,
                seq: Bytes::copy_from_slice(&seq),
                qual: Bytes::copy_from_slice(&qual),
            };

            tx.send(ParseOutput::Fastq(record))
                .await
                .map_err(|_| {
                    anyhow!(
                        "parse_byte_stream_to_fastq: output receiver dropped \
                         at record {}",
                        record_count + 1
                    )
                })?;

            record_count += 1;

            // ---------------------------------------------------------
            // Stall reporting
            // ---------------------------------------------------------

            if last_progress.elapsed()
                > Duration::from_secs(stall_threshold_secs)
            {
                warn!(
                    "parse_byte_stream_to_fastq: Stall detected at {} records",
                    record_count
                );

                last_progress =
                    tokio::time::Instant::now();
            }
        }

        debug!(
            "parse_byte_stream_to_fastq: Parsed {} FASTQ records",
            record_count
        );

        Ok(())
    });

    Ok((rx, task))
}

/// Concatenates paired-end FASTQ records by joining R1 and R2 sequences with an 'N' and
/// corresponding quality scores with a '!' (low-quality score).
///
/// # Arguments
/// * `input_stream` - ReceiverStream of ParseOutput containing interleaved FASTQ records (R1, R2, ...).
/// * `buffer_size` - Size of the output channel buffer.
/// * `stall_threshold_secs` - Seconds before logging a stall warning.
///
/// # Returns
/// A tuple of:
/// - `ReceiverStream<ParseOutput>`: Stream of concatenated FASTQ records.
/// - `JoinHandle<Result<(), anyhow::Error>>`: Task handle for the concatenation process.
pub async fn concatenate_paired_reads(
    input_stream: ReceiverStream<ParseOutput>,
    buffer_size: usize,
    stall_threshold_secs: u64,
) -> Result<
    (
        ReceiverStream<ParseOutput>,
        JoinHandle<Result<(), anyhow::Error>>,
    ),
    anyhow::Error,
> {
    let (tx, rx) = mpsc::channel(buffer_size);
    let mut stream = input_stream;
    let mut last_progress = tokio::time::Instant::now();
    let mut pair_count = 0;

    let task = tokio::spawn(async move {
        let mut r1: Option<SequenceRecord> = None;

        while let Some(item) = stream.next().await {
            if last_progress.elapsed() > Duration::from_secs(stall_threshold_secs) {
                warn!(
                    "concatenate_paired_reads: Stall detected at {} read pairs",
                    pair_count
                );
                last_progress = tokio::time::Instant::now();
            }

            match item {
                ParseOutput::Fastq(record) => {
                    if let Some(prev_r1) = r1.take() {
                        // This is R2; process the pair
                        if !compare_read_ids(prev_r1.id(), record.id()) {
                            return Err(anyhow!(
                                "Read ID mismatch at pair {}: {} vs {}",
                                pair_count + 1,
                                prev_r1.id(),
                                record.id()
                            ));
                        }

                        if let (
                            SequenceRecord::Fastq {
                                id: r1_id,
                                desc: r1_desc,
                                seq: r1_seq,
                                qual: r1_qual,
                            },
                            SequenceRecord::Fastq {
                                seq: r2_seq,
                                qual: r2_qual,
                                ..
                            },
                        ) = (&prev_r1, &record)
                        {
                            // Concatenate sequences: R1 + N + R2
                            let mut new_seq = Vec::with_capacity(r1_seq.len() + r2_seq.len() + 1);
                            new_seq.extend_from_slice(&r1_seq);
                            new_seq.push(b'N');
                            new_seq.extend_from_slice(&r2_seq);

                            // Concatenate quality scores: R1 + ! + R2
                            let mut new_qual =
                                Vec::with_capacity(r1_qual.len() + r2_qual.len() + 1);
                            new_qual.extend_from_slice(&r1_qual);
                            new_qual.push(b'!'); // Low quality for 'N'
                            new_qual.extend_from_slice(&r2_qual);

                            let new_record = SequenceRecord::Fastq {
                                id: r1_id.clone(),
                                desc: r1_desc.clone(),
                                seq: Bytes::from(new_seq),
                                qual: Bytes::from(new_qual),
                            };

                            if tx.send(ParseOutput::Fastq(new_record)).await.is_err() {
                                return Err(anyhow!(
                                    "Failed to send concatenated FASTQ record at pair {}",
                                    pair_count + 1
                                ));
                            }
                            pair_count += 1;
                        } else {
                            return Err(anyhow!(
                                "Non-FASTQ record in pair at count {}",
                                pair_count + 1
                            ));
                        }
                    } else {
                        // This is R1; store and wait for R2
                        r1 = Some(record);
                    }
                }
                _ => {
                    warn!("Unexpected ParseOutput at pair count {}", pair_count + 1);
                    continue;
                }
            }
        }

        // Check for unpaired R1
        if r1.is_some() {
            return Err(anyhow!("Unpaired R1 record at end of stream"));
        }

        debug!(
            "concatenate_paired_reads: Processed {} read pairs",
            pair_count
        );
        Ok(())
    });

    Ok((ReceiverStream::new(rx), task))
}

/// Reads a FASTA and generates an index file for that FASTA for only the offsets of the
/// accessions in the file. This allows faster lookups of the accessions. Especially
/// useful for huge files like NT or NR.
///
/// # Arguments
/// * `fasta_path` - Path to a fasta file
/// * `index_ath` - Name of the resulting index file
///
/// # Returns
/// Result \ , Box error
pub fn build_fasta_index(fasta_path: &PathBuf, index_path: &PathBuf, verify: bool) -> Result<()> {
    let file = File::open(fasta_path)
        .with_context(|| format!("Failed to open FASTA file: {}", fasta_path.display()))?;

    let mut reader = BufReader::new(file);
    let mut line = String::with_capacity(1024);
    let mut entries = Vec::with_capacity(8_000_000); // trying to size for NR

    let mut pos: u64 = 0;

    while reader.read_line(&mut line)? > 0 {
        if line.starts_with('>') {
            let header = line[1..].trim_start();
            let acc = header
                .split_whitespace()
                .next()
                .ok_or_else(|| anyhow!("Empty FASTA header"))?
                .split('.')
                .next()
                .unwrap()
                .to_owned();

            entries.push((acc, pos));

            // Optional verification
            if verify {
                let mut byte = [0u8; 1];
                reader.seek(SeekFrom::Start(pos))?;
                reader.read_exact(&mut byte)?;
                if byte[0] != b'>' {
                    return Err(anyhow!(
                        "VERIFICATION FAILED at offset {pos}: expected '>', got 0x{:02x}",
                        byte[0]
                    ));
                }
                // Return to where we were (after the line we just read)
                reader.seek(SeekFrom::Start(pos + line.len() as u64))?;
            }
        }
        pos += line.len() as u64;
        line.clear();
    }

    // Dedup + sort (keeps first occurrence)
    entries.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    entries.dedup_by(|a, b| a.0 == b.0);

    info!(
        "Writing FST index with {} unique accessions → {}",
        entries.len(),
        index_path.display()
    );

    let mut builder = MapBuilder::new(StdBufWriter::new(
        File::create(index_path)
            .with_context(|| format!("Cannot create index file: {}", index_path.display()))?,
    ))?;

    for (acc, offset) in entries {
        builder.insert(acc, offset)?;
    }

    builder.finish()?;
    info!("FST index built successfully");

    Ok(())
}

pub fn load_taxid_hit_maps(
    nt_pairs: ReceiverStream<ReducedRead>,
    nr_pairs: ReceiverStream<ReducedRead>,
) -> (
    mpsc::Receiver<Arc<AHashMap<String, (Taxid, i32)>>>,
    mpsc::Receiver<Arc<AHashMap<String, (Taxid, i32)>>>,
    JoinHandle<Result<()>>,
    JoinHandle<Result<()>>,
) {
    // Each loader produces exactly one completed map.
    let (nt_hits_tx, nt_hits_rx) =
        mpsc::channel::<Arc<AHashMap<String, (Taxid, i32)>>>(1);

    let (nr_hits_tx, nr_hits_rx) =
        mpsc::channel::<Arc<AHashMap<String, (Taxid, i32)>>>(1);

    let load_nt_task = tokio::spawn({
        let mut stream = nt_pairs;

        async move {
            let mut hits = AHashMap::with_capacity(100_000);

            while let Some(pair) = stream.next().await {
                let line = String::from_utf8_lossy(&pair.summary);
                let line = line.trim_end();

                if line.is_empty() {
                    continue;
                }

                let fields: Vec<&str> = line.split('\t').collect();

                if fields.len() < 3 {
                    continue;
                }

                let read_id = fields[0].to_string();
                let level: i32 = fields[1].parse().unwrap_or(-1);
                let taxid: Taxid = fields[2].parse().unwrap_or(-1);

                // Preserve existing behavior: keep the row even when
                // taxid/level are -1.
                hits.insert(read_id, (taxid, level));
            }

            info!(
                "[load_taxid_hit_maps] NT hit map: {} entries",
                hits.len()
            );

            nt_hits_tx
                .send(Arc::new(hits))
                .await
                .map_err(|_| anyhow!("NT hits receiver dropped"))?;

            Ok::<(), anyhow::Error>(())
        }
    });

    let load_nr_task = tokio::spawn({
        let mut stream = nr_pairs;

        async move {
            let mut hits = AHashMap::with_capacity(100_000);

            while let Some(pair) = stream.next().await {
                let line = String::from_utf8_lossy(&pair.summary);
                let line = line.trim_end();

                if line.is_empty() {
                    continue;
                }

                let fields: Vec<&str> = line.split('\t').collect();

                if fields.len() < 3 {
                    continue;
                }

                let read_id = fields[0].to_string();
                let level: i32 = fields[1].parse().unwrap_or(-1);
                let taxid: Taxid = fields[2].parse().unwrap_or(-1);

                hits.insert(read_id, (taxid, level));
            }

            info!(
                "[load_taxid_hit_maps] NR hit map: {} entries",
                hits.len()
            );

            nr_hits_tx
                .send(Arc::new(hits))
                .await
                .map_err(|_| anyhow!("NR hits receiver dropped"))?;

            Ok::<(), anyhow::Error>(())
        }
    });

    (
        nt_hits_rx,
        nr_hits_rx,
        load_nt_task,
        load_nr_task,
    )
}

pub async fn generate_taxid_fasta(
    config: Arc<RunConfig>,
    mapped_contigs_stream: ReceiverStream<ParseOutput>,
    unidentified_contigs_stream: ReceiverStream<ParseOutput>,
    mut nt_hits_rx: mpsc::Receiver<Arc<AHashMap<String, (Taxid, i32)>>>,
    mut nr_hits_rx: mpsc::Receiver<Arc<AHashMap<String, (Taxid, i32)>>>,
    lineage_map: Arc<AHashMap<Taxid, Lineage>>,
) -> Result<(
    mpsc::Receiver<ParseOutput>, // mapped with taxid headers
    mpsc::Receiver<ParseOutput>, // combined (mapped + conformed unmapped)
    JoinHandle<Result<()>>,      // main_task
)> {
    let mapped_cap = (config.base_buffer_size / 4).max(65_536);
    let combined_cap = (config.base_buffer_size / 2).max(131_072);

    let (mapped_tx, mapped_rx) = mpsc::channel(mapped_cap);
    let (combined_tx, combined_rx) = mpsc::channel(combined_cap);

    let main_task = tokio::spawn(async move {
        // The hit-map loaders were started earlier by load_taxid_hit_maps().
        // We wait here for their completed maps before processing mapped FASTA.
        let nt_hits = nt_hits_rx
            .recv()
            .await
            .ok_or_else(|| anyhow!("NT hits map not received"))?;

        let nr_hits = nr_hits_rx
            .recv()
            .await
            .ok_or_else(|| anyhow!("NR hits map not received"))?;

        let concurrency =
            compute_phase_concurrency(
                &config,
                "generate_taxid_fasta",
                0.5,
                4.0,
                64,
                8,
            )
                .max(1);

        const BATCH_SIZE: usize = 1000;

        // ── mapped / annotated reads ──
        {
            let (batch_tx, batch_rx) =
                mpsc::channel::<Vec<SequenceRecord>>(concurrency * 2);

            let batch_rx =
                Arc::new(tokio::sync::Mutex::new(batch_rx));

            let mut worker_handles =
                Vec::with_capacity(concurrency);

            for _ in 0..concurrency {
                let rx = batch_rx.clone();
                let m_tx = mapped_tx.clone();
                let c_tx = combined_tx.clone();
                let nt_hits = nt_hits.clone();
                let nr_hits = nr_hits.clone();
                let lineage_map = lineage_map.clone();

                worker_handles.push(tokio::spawn(async move {
                    loop {
                        let batch = {
                            let mut lock = rx.lock().await;
                            lock.recv().await
                        };

                        let Some(batch) = batch else {
                            break;
                        };

                        for rec in batch {
                            let annotated_id = rec.id();

                            let read_id = annotated_id
                                .splitn(5, ':')
                                .nth(4)
                                .unwrap_or(annotated_id)
                                .to_string();

                            let nr_lineage =
                                get_valid_lineage(
                                    nr_hits.as_ref(),
                                    lineage_map.as_ref(),
                                    &read_id,
                                );

                            let nt_lineage =
                                get_valid_lineage(
                                    nt_hits.as_ref(),
                                    lineage_map.as_ref(),
                                    &read_id,
                                );

                            let new_header = format!(
                                "family_nr:{}:family_nt:{}:genus_nr:{}:genus_nt:{}:species_nr:{}:species_nt:{}:{}",
                                nr_lineage[2],
                                nt_lineage[2],
                                nr_lineage[1],
                                nt_lineage[1],
                                nr_lineage[0],
                                nt_lineage[0],
                                annotated_id
                            );

                            let (new_id, new_desc) =
                                parse_header(
                                    new_header.as_bytes(),
                                    '>',
                                );

                            let new_rec =
                                SequenceRecord::Fasta {
                                    id: new_id,
                                    desc: new_desc,
                                    seq: rec.seq(),
                                };

                            m_tx
                                .send(ParseOutput::Fasta(
                                    new_rec.clone(),
                                ))
                                .await
                                .map_err(|_| {
                                    anyhow!(
                                        "mapped_tx dropped"
                                    )
                                })?;

                            c_tx
                                .send(ParseOutput::Fasta(
                                    new_rec,
                                ))
                                .await
                                .map_err(|_| {
                                    anyhow!(
                                        "combined_tx dropped"
                                    )
                                })?;
                        }
                    }

                    Ok::<(), anyhow::Error>(())
                }));
            }

            let mut mapped_stream =
                mapped_contigs_stream;

            let mut current_batch =
                Vec::with_capacity(BATCH_SIZE);

            while let Some(item) =
                mapped_stream.next().await
            {
                match item {
                    ParseOutput::Fasta(rec) => {
                        current_batch.push(rec);

                        if current_batch.len()
                            >= BATCH_SIZE
                        {
                            batch_tx
                                .send(std::mem::take(
                                    &mut current_batch,
                                ))
                                .await
                                .map_err(|_| {
                                    anyhow!(
                                        "batch_tx dropped during mapped processing"
                                    )
                                })?;
                        }
                    }

                    other => {
                        return Err(anyhow!(
                            "Unexpected item in mapped stream: {:?}",
                            other
                        ));
                    }
                }
            }

            if !current_batch.is_empty() {
                batch_tx
                    .send(current_batch)
                    .await
                    .map_err(|_| {
                        anyhow!("batch_tx dropped")
                    })?;
            }

            drop(batch_tx);

            for handle in worker_handles {
                handle.await??;
            }

            info!(
                "[generate_taxid_fasta] mapped path complete"
            );
        }

        // ── unidentified → conform headers ──
        {
            let unid_concurrency =
                compute_phase_concurrency(
                    &config,
                    "unidentified_taxid_conform",
                    0.5,
                    4.0,
                    128,
                    16,
                )
                    .max(1);

            let unid_batch_size = 32_000;

            let (unid_batch_tx, unid_batch_rx) =
                mpsc::channel::<Vec<SequenceRecord>>(
                    unid_concurrency * 3,
                );

            let unid_batch_rx =
                Arc::new(tokio::sync::Mutex::new(
                    unid_batch_rx,
                ));

            let mut unid_workers =
                Vec::with_capacity(unid_concurrency);

            for _ in 0..unid_concurrency {
                let rx = unid_batch_rx.clone();
                let c_tx = combined_tx.clone();

                unid_workers.push(tokio::spawn(
                    async move {
                        loop {
                            let batch = {
                                let mut guard =
                                    rx.lock().await;

                                guard.recv().await
                            };

                            let Some(batch) = batch else {
                                break;
                            };

                            for rec in batch {
                                let conformed =
                                    format!(
                                        "{}{}",
                                        CONFORMING_PREAMBLE,
                                        rec.id()
                                    );

                                let (new_id, new_desc) =
                                    parse_header(
                                        conformed.as_bytes(),
                                        '>',
                                    );

                                let new_rec =
                                    SequenceRecord::Fasta {
                                        id: new_id,
                                        desc: new_desc,
                                        seq: rec.seq(),
                                    };

                                c_tx
                                    .send(
                                        ParseOutput::Fasta(
                                            new_rec,
                                        ),
                                    )
                                    .await
                                    .map_err(|_| {
                                        anyhow!(
                                            "combined_tx dropped during unidentified"
                                        )
                                    })?;
                            }
                        }

                        Ok::<(), anyhow::Error>(())
                    },
                ));
            }

            let mut unid_stream =
                unidentified_contigs_stream;

            let mut current_batch:
                Vec<SequenceRecord> =
                Vec::with_capacity(
                    unid_batch_size,
                );

            while let Some(item) =
                unid_stream.next().await
            {
                match item {
                    ParseOutput::Fasta(rec) => {
                        current_batch.push(rec);

                        if current_batch.len()
                            >= unid_batch_size
                        {
                            unid_batch_tx
                                .send(std::mem::take(
                                    &mut current_batch,
                                ))
                                .await
                                .map_err(|_| {
                                    anyhow!(
                                        "unid_batch_tx dropped"
                                    )
                                })?;
                        }
                    }

                    _ => {
                        warn!(
                            "Unexpected non-Fasta item in unidentified_contigs_stream"
                        );
                    }
                }
            }

            if !current_batch.is_empty() {
                unid_batch_tx
                    .send(current_batch)
                    .await
                    .map_err(|_| {
                        anyhow!(
                            "unid_batch_tx dropped"
                        )
                    })?;
            }

            drop(unid_batch_tx);

            for worker in unid_workers {
                worker.await??;
            }

            info!(
                "[generate_taxid_fasta] unidentified path complete"
            );
        }

        drop(mapped_tx);
        drop(combined_tx);

        info!(
            "[generate_taxid_fasta] main complete"
        );

        Ok(())
    });

    Ok((
        mapped_rx,
        combined_rx,
        main_task,
    ))
}


pub async fn generate_taxid_locator(
    config: Arc<RunConfig>,
    fasta_stream_rx: tokio::sync::mpsc::Receiver<ParseOutput>,
    output_dir: PathBuf,
    refined: bool,
) -> Result<
    (
        Vec<PathBuf>,
        Vec<JoinHandle<Result<()>>>,
        Vec<oneshot::Receiver<Result<()>>>,
    ),
    PipelineError,
> {
    info!(
        "generate_taxid_locator starting: refined={}, output_dir={}",
        refined,
        output_dir.display()
    );

    // ── 1. Drain full input once (Python reads one FA per field; we reuse one buffer) ──
    let mut records: Vec<(String, String)> = Vec::with_capacity(100_000);
    let mut stream = ReceiverStream::new(fasta_stream_rx);

    while let Some(item) = stream.next().await {
        match item {
            ParseOutput::Fasta(rec) => {
                let header = rec.id().to_string();
                let seq = String::from_utf8(rec.seq().to_vec()).map_err(|e| {
                    PipelineError::Other(anyhow!("Invalid UTF-8 in sequence: {}", e))
                })?;
                records.push((header, seq));
            }

            ParseOutput::Bytes(b) => {
                // Tolerate byte-oriented fanout: expect full FASTA text chunks is unsafe;
                // only accept if you know upstream converted one-record-per-item.
                // Prefer Fasta. Skip opaque bytes to avoid corrupt locators.
                warn!(
                    "generate_taxid_locator: skipping Bytes item ({} bytes); pass ParseOutput::Fasta",
                    b.len()
                );
            }

            other => {
                warn!(
                    "generate_taxid_locator: unexpected item {:?}",
                    other
                );
            }
        }
    }

    info!(
        "generate_taxid_locator collected {} records",
        records.len()
    );

    let levels = ["species", "genus", "family"];
    let hit_types = ["NT", "NR"];
    let records = Arc::new(records);

    let mut output_paths: Vec<PathBuf> = Vec::with_capacity(13);
    let mut handles: Vec<JoinHandle<Result<()>>> = Vec::with_capacity(6);

    // ── 2. One worker per (level, hit_type) — every record appears in every FA (Python) ──
    for level in levels {
        for hit_type in hit_types {
            let taxid_field =
                format!("{}_{}", level, hit_type.to_lowercase());

            // -------------------------------------------------------------
            // Output naming differs between the two GenerateTaxidLocator
            // stages in the WDL:
            //
            // Initial:
            //   taxid_annot_sorted_nt.fasta
            //   taxid_annot_sorted_nr.fasta
            //   taxid_annot_sorted_genus_nt.fasta
            //   taxid_annot_sorted_genus_nr.fasta
            //   taxid_annot_sorted_family_nt.fasta
            //   taxid_annot_sorted_family_nr.fasta
            //
            // Refined:
            //   refined_taxid_annot_sorted_nt.fasta
            //   refined_taxid_annot_sorted_nr.fasta
            //   refined_taxid_annot_sorted_genus_nt.fasta
            //   refined_taxid_annot_sorted_genus_nr.fasta
            //   refined_taxid_annot_sorted_family_nt.fasta
            //   refined_taxid_annot_sorted_family_nr.fasta
            // -------------------------------------------------------------

            let fa_name = match (refined, level) {
                (true, "species") => {
                    format!(
                        "refined_taxid_annot_sorted_{}.fasta",
                        hit_type.to_lowercase()
                    )
                }

                (true, _) => {
                    format!(
                        "refined_taxid_annot_sorted_{}_{}.fasta",
                        level,
                        hit_type.to_lowercase()
                    )
                }

                (false, "species") => {
                    format!(
                        "taxid_annot_sorted_{}.fasta",
                        hit_type.to_lowercase()
                    )
                }

                (false, _) => {
                    format!(
                        "taxid_annot_sorted_{}_{}.fasta",
                        level,
                        hit_type.to_lowercase()
                    )
                }
            };

            let fa_path = output_dir.join(&fa_name);

            // -------------------------------------------------------------
            // Locator JSON naming follows the same initial/refined split.
            // -------------------------------------------------------------

            let json_name = match (refined, level) {
                (true, "species") => {
                    format!(
                        "refined_taxid_locations_{}.json",
                        hit_type.to_lowercase()
                    )
                }

                (true, _) => {
                    format!(
                        "refined_taxid_locations_{}_{}.json",
                        level,
                        hit_type.to_lowercase()
                    )
                }

                (false, "species") => {
                    format!(
                        "taxid_locations_{}.json",
                        hit_type.to_lowercase()
                    )
                }

                (false, _) => {
                    format!(
                        "taxid_locations_{}_{}.json",
                        level,
                        hit_type.to_lowercase()
                    )
                }
            };

            let json_path = output_dir.join(json_name);

            output_paths.push(fa_path.clone());
            output_paths.push(json_path.clone());

            let records = records.clone();
            let taxid_field = taxid_field.clone();
            let hit_type = hit_type.to_string();

            handles.push(tokio::task::spawn_blocking(move || {
                // Group by taxid for this field
                // (Python: sort by that key, then scan).
                let mut by_taxid: AHashMap<i32, Vec<usize>> =
                    AHashMap::new();

                for (idx, (header, _)) in records.iter().enumerate() {
                    let taxid =
                        get_taxid(header, &taxid_field).unwrap_or(-1);

                    by_taxid
                        .entry(taxid)
                        .or_default()
                        .push(idx);
                }

                if by_taxid.is_empty() {
                    std::fs::write(&fa_path, b"")?;
                    std::fs::write(&json_path, b"[]")?;
                    return Ok(());
                }

                let mut sorted_taxids: Vec<i32> =
                    by_taxid.keys().copied().collect();

                sorted_taxids.sort_unstable();

                let file = std::fs::File::create(&fa_path)
                    .map_err(|e| {
                        anyhow!(
                            "create {}: {}",
                            fa_path.display(),
                            e
                        )
                    })?;

                let mut writer =
                    std::io::BufWriter::with_capacity(
                        32 * 1024 * 1024,
                        file,
                    );

                let mut pos: u64 = 0;

                let mut locations =
                    Vec::with_capacity(sorted_taxids.len());

                for taxid in sorted_taxids {
                    let idxs = by_taxid
                        .get(&taxid)
                        .unwrap();

                    let start = pos;

                    for &idx in idxs {
                        let (header, seq) = &records[idx];

                        // Two-line FASTA records; header id without
                        // leading '>'.
                        writer.write_all(b">")?;
                        writer.write_all(header.as_bytes())?;
                        writer.write_all(b"\n")?;

                        pos +=
                            1
                                + header.len() as u64
                                + 1;

                        writer.write_all(seq.as_bytes())?;
                        writer.write_all(b"\n")?;

                        pos +=
                            seq.len() as u64
                                + 1;
                    }

                    locations.push(TaxonSeqLocation {
                        taxid,
                        first_byte: start,
                        last_byte: pos.saturating_sub(1),
                        hit_type: hit_type.clone(),
                    });
                }

                writer
                    .flush()
                    .map_err(|e| {
                        anyhow!(
                            "flush {}: {}",
                            fa_path.display(),
                            e
                        )
                    })?;

                let json_bytes =
                    serde_json::to_vec(&locations)
                        .map_err(|e| {
                            anyhow!(
                                "json {}: {}",
                                json_path.display(),
                                e
                            )
                        })?;

                std::fs::write(
                    &json_path,
                    json_bytes,
                )
                    .map_err(|e| {
                        anyhow!(
                        "write {}: {}",
                        json_path.display(),
                        e
                    )
                    })?;

                info!(
                    "Wrote {} ({} taxids, {} records)",
                    fa_path.display(),
                    locations.len(),
                    records.len()
                );

                Ok(())
            }));
        }
    }

    for h in handles {
        h.await
            .map_err(|e| {
                PipelineError::Other(anyhow!(
                    "locator worker panicked: {e}"
                ))
            })?
            .map_err(PipelineError::Other)?;
    }

    // ── 3. Combined JSON (Python combine_json) ──
    let json_paths: Vec<PathBuf> = output_paths
        .iter()
        .filter(|p| {
            p.extension()
                .map_or(false, |e| e == "json")
        })
        .cloned()
        .collect();

    let combined_name = if refined {
        "refined_taxid_locations_combined.json"
    } else {
        "taxid_locations_combined.json"
    };

    let combined_path =
        output_dir.join(combined_name);

    combine_taxon_loc_json(
        json_paths,
        combined_path.clone(),
    )
        .map_err(PipelineError::Other)?;

    output_paths.push(combined_path);

    info!(
        "generate_taxid_locator complete: refined={}, outputs={}",
        refined,
        output_paths.len()
    );

    // Work finished inline — no leftover tasks/receivers.
    Ok((output_paths, vec![], vec![]))
}


pub async fn filter_fastq_to_bytes_stream(
    mut input_stream: ReceiverStream<ParseOutput>,
    headers: Arc<HashSet<String>>,
) -> ReceiverStream<ParseOutput> {
    let (tx, rx) = tokio::sync::mpsc::channel(2048);

    tokio::spawn(async move {
        while let Some(item) = input_stream.next().await {
            if let ParseOutput::Fastq(record) = item {
                if headers.contains(&record.id()[..]) {
                    match record.to_bytes() {
                        Ok(vec) => {
                            let _ =
                                tx.send(ParseOutput::Bytes(vec)).await;
                        }

                        Err(e) => {
                            error!(
                                "Failed to serialize FASTQ record: {}",
                                e
                            );
                        }
                    }
                }

                // else: explicitly skipped
            }
        }
    });

    ReceiverStream::new(rx)
}
pub async fn write_combined_fastq(
    r1_path: PathBuf,
    r2_path_opt: Option<PathBuf>,
    combined_path: &PathBuf,
) -> Result<(), PipelineError> {
    use tokio::io::AsyncWriteExt;

    let mut out = TokioFile::create(combined_path)
        .await
        .map_err(|e| PipelineError::IOError(e.to_string()))?;

    let mut r1 = TokioFile::open(&r1_path)
        .await
        .map_err(|e| PipelineError::IOError(e.to_string()))?;
    tokio::io::copy(&mut r1, &mut out)
        .await
        .map_err(|e| PipelineError::IOError(e.to_string()))?;

    if let Some(r2_path) = r2_path_opt {
        let mut r2 = TokioFile::open(&r2_path)
            .await
            .map_err(|e| PipelineError::IOError(e.to_string()))?;
        tokio::io::copy(&mut r2, &mut out)
            .await
            .map_err(|e| PipelineError::IOError(e.to_string()))?;
    }

    out.flush()
        .await
        .map_err(|e| PipelineError::IOError(e.to_string()))?;

    Ok(())
}


/// Splits paired-end FASTQ files into deterministic, complete chunks without
/// loading the input files into memory.
///
/// R1 and R2 are read synchronously one record at a time. Each pair is
/// validated by read ID before either record is written, so a mate pair can
/// never be split across chunks. A pair is the indivisible unit of chunking.
///
/// Chunk files are first written to temporary paths and atomically renamed
/// only after the complete chunk has been written successfully. Any malformed
/// record, read-ID mismatch, uneven input length, or other I/O error fails the
/// operation rather than silently discarding data.
///
/// # Arguments
///
/// * `r1_path` - Source R1 FASTQ file.
/// * `r2_path` - Source R2 FASTQ file.
/// * `output_dir` - Directory where deterministic chunk files are written.
/// * `pairs_per_chunk` - Maximum number of read pairs in each chunk.
///
/// # Returns
/// Complete chunking summary containing every successfully written chunk and
/// the reconciled total pair/record counts.
pub async fn chunk_paired_fastq(
    r1_path: PathBuf,
    r2_path: PathBuf,
    output_dir: PathBuf,
    pairs_per_chunk: u64,
) -> Result<PairedFastqChunkingSummary> {
    if pairs_per_chunk == 0 {
        return Err(anyhow!("pairs_per_chunk must be greater than zero"));
    }

    if !r1_path.is_file() {
        return Err(anyhow!(
            "R1 FASTQ does not exist or is not a file: {}",
            r1_path.display()
        ));
    }

    if !r2_path.is_file() {
        return Err(anyhow!(
            "R2 FASTQ does not exist or is not a file: {}",
            r2_path.display()
        ));
    }

    tokio::fs::create_dir_all(&output_dir)
        .await
        .with_context(|| {
            format!(
                "Failed to create FASTQ chunk output directory: {}",
                output_dir.display()
            )
        })?;

    tokio::task::spawn_blocking(move || -> Result<PairedFastqChunkingSummary> {
        let mut reader1 = parse_fastx_file(&r1_path).map_err(|e| {
            anyhow!(
                "Failed to open R1 FASTQ {}: {}",
                r1_path.display(),
                e
            )
        })?;

        let mut reader2 = parse_fastx_file(&r2_path).map_err(|e| {
            anyhow!(
                "Failed to open R2 FASTQ {}: {}",
                r2_path.display(),
                e
            )
        })?;

        let mut chunks = Vec::new();

        let mut chunk_id: u64 = 0;
        let mut chunk_pairs: u64 = 0;
        let mut total_pairs: u64 = 0;
        let mut total_r1_records: u64 = 0;
        let mut total_r2_records: u64 = 0;

        let mut r1_writer: Option<StdBufWriter<File>> = None;
        let mut r2_writer: Option<StdBufWriter<File>> = None;

        let mut r1_tmp_path: Option<PathBuf> = None;
        let mut r2_tmp_path: Option<PathBuf> = None;

        let mut r1_final_path: Option<PathBuf> = None;
        let mut r2_final_path: Option<PathBuf> = None;

        let open_chunk = |chunk_id: u64,
                          output_dir: &PathBuf|
                          -> Result<(
                              StdBufWriter<File>,
                              StdBufWriter<File>,
                              PathBuf,
                              PathBuf,
                              PathBuf,
                              PathBuf,
                          )> {
            let r1_final = output_dir.join(format!("chunk_{:08}_R1.fastq", chunk_id));
            let r2_final = output_dir.join(format!("chunk_{:08}_R2.fastq", chunk_id));

            let r1_tmp = output_dir.join(format!("chunk_{:08}_R1.fastq.tmp", chunk_id));
            let r2_tmp = output_dir.join(format!("chunk_{:08}_R2.fastq.tmp", chunk_id));

            let r1_file = File::create(&r1_tmp).with_context(|| {
                format!(
                    "Failed to create temporary R1 chunk: {}",
                    r1_tmp.display()
                )
            })?;

            let r2_file = File::create(&r2_tmp).with_context(|| {
                format!(
                    "Failed to create temporary R2 chunk: {}",
                    r2_tmp.display()
                )
            })?;

            Ok((
                StdBufWriter::new(r1_file),
                StdBufWriter::new(r2_file),
                r1_tmp,
                r2_tmp,
                r1_final,
                r2_final,
            ))
        };

        let finish_chunk = |chunk_id: u64,
                            pair_count: u64,
                            r1_writer: &mut Option<StdBufWriter<File>>,
                            r2_writer: &mut Option<StdBufWriter<File>>,
                            r1_tmp_path: &mut Option<PathBuf>,
                            r2_tmp_path: &mut Option<PathBuf>,
                            r1_final_path: &mut Option<PathBuf>,
                            r2_final_path: &mut Option<PathBuf>|
                            -> Result<PairedFastqChunk> {
            let r1_tmp = r1_tmp_path
                .take()
                .ok_or_else(|| anyhow!("R1 temporary chunk path missing"))?;

            let r2_tmp = r2_tmp_path
                .take()
                .ok_or_else(|| anyhow!("R2 temporary chunk path missing"))?;

            let r1_final = r1_final_path
                .take()
                .ok_or_else(|| anyhow!("R1 final chunk path missing"))?;

            let r2_final = r2_final_path
                .take()
                .ok_or_else(|| anyhow!("R2 final chunk path missing"))?;

            if let Some(writer) = r1_writer.as_mut() {
                writer.flush().with_context(|| {
                    format!(
                        "Failed to flush R1 chunk {}",
                        r1_tmp.display()
                    )
                })?;
            }

            if let Some(writer) = r2_writer.as_mut() {
                writer.flush().with_context(|| {
                    format!(
                        "Failed to flush R2 chunk {}",
                        r2_tmp.display()
                    )
                })?;
            }

            drop(r1_writer.take());
            drop(r2_writer.take());

            std::fs::rename(&r1_tmp, &r1_final).with_context(|| {
                format!(
                    "Failed to promote R1 chunk {} -> {}",
                    r1_tmp.display(),
                    r1_final.display()
                )
            })?;

            if let Err(e) = std::fs::rename(&r2_tmp, &r2_final) {
                let _ = std::fs::remove_file(&r1_final);

                return Err(anyhow!(
                    "Failed to promote R2 chunk {} -> {}: {}",
                    r2_tmp.display(),
                    r2_final.display(),
                    e
                ));
            }

            debug!(
                "Completed paired FASTQ chunk {}: {} pairs -> {} / {}",
                chunk_id,
                pair_count,
                r1_final.display(),
                r2_final.display()
            );

            Ok(PairedFastqChunk {
                chunk_id,
                r1_path: r1_final,
                r2_path: r2_final,
                pair_count,
            })
        };

        loop {
            let r1_result = reader1.next();
            let r2_result = reader2.next();

            match (r1_result, r2_result) {
                (None, None) => break,

                (None, Some(Ok(_))) => {
                    return Err(anyhow!(
                        "Paired FASTQ length mismatch: R1 ended before R2 after {} pairs",
                        total_pairs
                    ));
                }

                (Some(Ok(_)), None) => {
                    return Err(anyhow!(
                        "Paired FASTQ length mismatch: R2 ended before R1 after {} pairs",
                        total_pairs
                    ));
                }

                (Some(Err(e)), _) => {
                    return Err(anyhow!(
                        "R1 FASTQ parse error after {} pairs: {}",
                        total_pairs,
                        e
                    ));
                }

                (_, Some(Err(e))) => {
                    return Err(anyhow!(
                        "R2 FASTQ parse error after {} pairs: {}",
                        total_pairs,
                        e
                    ));
                }

                (Some(Ok(r1)), Some(Ok(r2))) => {
                    let r1_qual = r1.qual().ok_or_else(|| {
                        anyhow!(
                            "R1 input is not FASTQ at pair {}",
                            total_pairs + 1
                        )
                    })?;

                    let r2_qual = r2.qual().ok_or_else(|| {
                        anyhow!(
                            "R2 input is not FASTQ at pair {}",
                            total_pairs + 1
                        )
                    })?;

                    if r1.seq().len() != r1_qual.len() {
                        return Err(anyhow!(
                            "R1 sequence/quality length mismatch at pair {}: seq={}, qual={}",
                            total_pairs + 1,
                            r1.seq().len(),
                            r1_qual.len()
                        ));
                    }

                    if r2.seq().len() != r2_qual.len() {
                        return Err(anyhow!(
                            "R2 sequence/quality length mismatch at pair {}: seq={}, qual={}",
                            total_pairs + 1,
                            r2.seq().len(),
                            r2_qual.len()
                        ));
                    }

                    if !compare_read_ids_bytes(r1.id(), r2.id()) {
                        return Err(anyhow!(
                            "Paired FASTQ read-ID mismatch at pair {}: R1={} R2={}",
                            total_pairs + 1,
                            String::from_utf8_lossy(r1.id()),
                            String::from_utf8_lossy(r2.id())
                        ));
                    }

                    if r1_writer.is_none() {
                        let (
                            new_r1_writer,
                            new_r2_writer,
                            new_r1_tmp,
                            new_r2_tmp,
                            new_r1_final,
                            new_r2_final,
                        ) = open_chunk(chunk_id, &output_dir)?;

                        r1_writer = Some(new_r1_writer);
                        r2_writer = Some(new_r2_writer);

                        r1_tmp_path = Some(new_r1_tmp);
                        r2_tmp_path = Some(new_r2_tmp);

                        r1_final_path = Some(new_r1_final);
                        r2_final_path = Some(new_r2_final);
                    }

                    let r1_bytes = {
                        let seq = r1.seq();

                        let mut record = Vec::with_capacity(
                            r1.id().len() + seq.len() + r1_qual.len() + 8,
                        );

                        record.extend_from_slice(b"@");
                        record.extend_from_slice(r1.id());
                        record.extend_from_slice(b"\n");
                        record.extend_from_slice(&seq);
                        record.extend_from_slice(b"\n+\n");
                        record.extend_from_slice(r1_qual);
                        record.extend_from_slice(b"\n");

                        record
                    };

                    let r2_bytes = {
                        let seq = r2.seq();

                        let mut record = Vec::with_capacity(
                            r2.id().len() + seq.len() + r2_qual.len() + 8,
                        );

                        record.extend_from_slice(b"@");
                        record.extend_from_slice(r2.id());
                        record.extend_from_slice(b"\n");
                        record.extend_from_slice(&seq);
                        record.extend_from_slice(b"\n+\n");
                        record.extend_from_slice(r2_qual);
                        record.extend_from_slice(b"\n");

                        record
                    };

                    r1_writer
                        .as_mut()
                        .expect("R1 writer must exist")
                        .write_all(&r1_bytes)
                        .with_context(|| {
                            format!(
                                "Failed writing R1 chunk {}",
                                chunk_id
                            )
                        })?;

                    r2_writer
                        .as_mut()
                        .expect("R2 writer must exist")
                        .write_all(&r2_bytes)
                        .with_context(|| {
                            format!(
                                "Failed writing R2 chunk {}",
                                chunk_id
                            )
                        })?;

                    chunk_pairs += 1;
                    total_pairs += 1;
                    total_r1_records += 1;
                    total_r2_records += 1;

                    if chunk_pairs == pairs_per_chunk {
                        let completed = finish_chunk(
                            chunk_id,
                            chunk_pairs,
                            &mut r1_writer,
                            &mut r2_writer,
                            &mut r1_tmp_path,
                            &mut r2_tmp_path,
                            &mut r1_final_path,
                            &mut r2_final_path,
                        )?;

                        chunks.push(completed);

                        chunk_id += 1;
                        chunk_pairs = 0;
                    }
                }
            }
        }

        if chunk_pairs > 0 {
            let completed = finish_chunk(
                chunk_id,
                chunk_pairs,
                &mut r1_writer,
                &mut r2_writer,
                &mut r1_tmp_path,
                &mut r2_tmp_path,
                &mut r1_final_path,
                &mut r2_final_path,
            )?;

            chunks.push(completed);
        }

        if total_r1_records != total_pairs || total_r2_records != total_pairs {
            return Err(anyhow!(
                "Internal chunk accounting error: pairs={}, R1={}, R2={}",
                total_pairs,
                total_r1_records,
                total_r2_records
            ));
        }

        let chunk_pair_sum: u64 = chunks.iter().map(|chunk| chunk.pair_count).sum();

        if chunk_pair_sum != total_pairs {
            return Err(anyhow!(
                "Chunk accounting mismatch: source pairs={}, chunk pairs={}",
                total_pairs,
                chunk_pair_sum
            ));
        }

        info!(
            "Paired FASTQ chunking complete: {} pairs -> {} chunks",
            total_pairs,
            chunks.len()
        );

        Ok(PairedFastqChunkingSummary {
            chunks,
            total_pairs,
            total_r1_records,
            total_r2_records,
        })
    })
        .await
        .map_err(|e| anyhow!("Paired FASTQ chunking task failed: {}", e))?
}

/// Parse a FASTA batch, look up NT/NR accessions, annotate mapped records,
/// and tag records for routing.
///
/// Tag meanings:
///
/// ```text
/// 0 = mapped/identified (has an NT and/or NR accession)
/// 1 = unidentified (has neither an NT nor NR accession)
/// ```
///
/// Existing Rust behavior is preserved:
///
/// ```text
/// mapped:
///     NR:<nr_accession>:NT:<nt_accession>:<read_id>
///
/// unidentified:
///     <read_id>
/// ```
///
/// Duplicate-cluster handling is intentionally not performed here. That is
/// short-read-specific behavior and belongs in the short-read pipeline.
fn parse_fasta_batch_to_annotated_streaming(
    batch: Vec<u8>,
    nt_map: &AHashMap<String, String>,
    nr_map: &AHashMap<String, String>,
) -> Vec<Vec<u8>> {
    const MAPPED_TAG: u8 = 0;
    const UNIDENTIFIED_TAG: u8 = 1;

    let mut results = Vec::with_capacity(batch.len() / 512);

    let mut reader = match needletail::parse_fastx_reader(std::io::Cursor::new(batch)) {
        Ok(reader) => reader,
        Err(e) => {
            error!(
                "parse_fasta_batch_to_annotated_streaming: failed to create reader: {}",
                e
            );
            return results;
        }
    };

    while let Some(record) = reader.next() {
        let rec = match record {
            Ok(rec) => rec,
            Err(e) => {
                warn!(
                    "parse_fasta_batch_to_annotated_streaming: bad record: {}",
                    e
                );
                continue;
            }
        };

        let record: SequenceRecord = rec.into();
        let read_id = record.id().to_string();

        let nr_accession = nr_map
            .get(&read_id)
            .cloned()
            .unwrap_or_default();

        let nt_accession = nt_map
            .get(&read_id)
            .cloned()
            .unwrap_or_default();

        let is_unidentified =
            nr_accession.is_empty() && nt_accession.is_empty();

        // Preserve the existing Rust behavior exactly:
        //
        // mapped reads:
        //     NR:<nr>:NT:<nt>:<read_id>
        //
        // unidentified reads:
        //     <read_id>
        let output_id = if is_unidentified {
            read_id.clone()
        } else {
            format!(
                "NR:{}:NT:{}:{}",
                nr_accession,
                nt_accession,
                read_id
            )
        };

        let output_record = SequenceRecord::Fasta {
            id: output_id,
            desc: None,
            seq: record.seq(),
        };

        match output_record.to_bytes() {
            Ok(bytes) => {
                let tag = if is_unidentified {
                    UNIDENTIFIED_TAG
                } else {
                    MAPPED_TAG
                };

                let mut tagged = Vec::with_capacity(bytes.len() + 1);
                tagged.push(tag);
                tagged.extend_from_slice(&bytes);

                results.push(tagged);
            }

            Err(e) => {
                warn!(
                    "parse_fasta_batch_to_annotated_streaming: \
                     failed to serialize record {}: {}",
                    read_id,
                    e
                );
            }
        }
    }

    results
}


/// Generate mapped and unidentified FASTA streams.
///
/// This is the pipeline-independent portion of annotated FASTA generation.
///
/// Existing Rust behavior is preserved:
///
/// ```text
/// mapped records:
///     NR:<nr_accession>:NT:<nt_accession>:<read_id>
///
/// unidentified records:
///     <read_id>
/// ```
///
/// This function intentionally knows nothing about:
///
/// ```text
/// - duplicate clusters
/// - duplicate expansion
/// - cluster member IDs
/// - /1 or /2 cluster-key handling
/// - missing-cluster policy
/// ```
///
/// Those are short-read-specific concerns and belong in the short-read
/// pipeline wrapper.
pub async fn generate_annotated_fasta_stream(
    config: Arc<RunConfig>,
    input_stream: ReceiverStream<ParseOutput>,
    nt_map: AHashMap<String, String>,
    nr_map: AHashMap<String, String>,
) -> Result<(
    mpsc::Receiver<ParseOutput>,
    mpsc::Receiver<ParseOutput>,
    Vec<JoinHandle<Result<()>>>,
    Vec<tokio::sync::oneshot::Receiver<Result<(), anyhow::Error>>>,
)> {
    const MAPPED_TAG: u8 = 0;
    const UNIDENTIFIED_TAG: u8 = 1;

    let channel_cap = (config.base_buffer_size / 4).max(10_000);

    let (mapped_tx, mapped_rx) =
        mpsc::channel(channel_cap);

    let (unidentified_tx, unidentified_rx) =
        mpsc::channel(channel_cap);

    let (done_tx, done_rx) =
        tokio::sync::oneshot::channel::<Result<(), anyhow::Error>>();
    let cleanup_receivers = vec![done_rx];

    let nt_map = Arc::new(nt_map);
    let nr_map = Arc::new(nr_map);

    let batched_stream = batch_rayon_process(
        config.clone(),
        input_stream,
        move |batch: Vec<u8>| {
            parse_fasta_batch_to_annotated_streaming(
                batch,
                &nt_map,
                &nr_map,
            )
        },
        "generate_annotated_fasta_streaming",
        16 * 1024 * 1024,
    );

    let demux_handle = tokio::spawn(async move {
        let mut stream = batched_stream;

        while let Some(item) = stream.next().await {
            let ParseOutput::Bytes(tagged_bytes) = item else {
                continue;
            };

            if tagged_bytes.is_empty() {
                continue;
            }

            let tag = tagged_bytes[0];
            let fasta_bytes = &tagged_bytes[1..];

            let mut reader =
                needletail::parse_fastx_reader(
                    std::io::Cursor::new(fasta_bytes)
                )
                    .map_err(|e| {
                        anyhow!(
                        "generate_annotated_fasta_stream: \
                         failed to parse routed FASTA record: {}",
                        e
                    )
                    })?;

            let record = reader
                .next()
                .ok_or_else(|| {
                    anyhow!(
                        "generate_annotated_fasta_stream: \
                         routed FASTA payload contained no record"
                    )
                })?
                .map_err(|e| {
                    anyhow!(
                        "generate_annotated_fasta_stream: \
                         invalid routed FASTA record: {}",
                        e
                    )
                })?;

            let sequence_record: SequenceRecord = record.into();
            let output = ParseOutput::Fasta(sequence_record);

            match tag {
                MAPPED_TAG => {
                    mapped_tx
                        .send(output)
                        .await
                        .map_err(|_| {
                            anyhow!(
                                "generate_annotated_fasta_stream: \
                                 mapped receiver dropped"
                            )
                        })?;
                }

                UNIDENTIFIED_TAG => {
                    unidentified_tx
                        .send(output)
                        .await
                        .map_err(|_| {
                            anyhow!(
                                "generate_annotated_fasta_stream: \
                                 unidentified receiver dropped"
                            )
                        })?;
                }

                _ => {
                    return Err(anyhow!(
                        "generate_annotated_fasta_stream: \
                         unexpected internal routing tag {}",
                        tag
                    ));
                }
            }
        }

        let _ = done_tx.send(Ok(()));

        info!("generate_annotated_fasta_stream completed");

        Ok::<(), anyhow::Error>(())
    });

    Ok((
        mapped_rx,
        unidentified_rx,
        vec![demux_handle],
        cleanup_receivers,
    ))
}

/// Converts a stream of structured FASTQ records into structured FASTA records.
///
/// The input must already be parsed FASTQ records represented as
/// `ParseOutput::Fastq(SequenceRecord::Fastq)`. Each record's ID, description,
/// and sequence are preserved, while the FASTQ quality scores are discarded.
///
/// # Arguments
/// * `input_stream` - Stream of structured `ParseOutput::Fastq(SequenceRecord::Fastq)` records.
/// * `buffer_size` - Size of the output channel buffer.
///
/// # Returns
/// Tuple of:
/// * `ReceiverStream<ParseOutput>` emitting `ParseOutput::Fasta(SequenceRecord::Fasta)` records.
/// * `JoinHandle<anyhow::Result<()>>` for the asynchronous conversion task.
pub async fn fastq_to_fasta_stream(
    mut input_stream: ReceiverStream<ParseOutput>,
    buffer_size: usize,
) -> anyhow::Result<(
    ReceiverStream<ParseOutput>,
    JoinHandle<anyhow::Result<()>>,
)> {
    let (tx, rx) = mpsc::channel(buffer_size);

    let task = tokio::spawn(async move {
        while let Some(item) = input_stream.next().await {
            let fasta_record = match item {
                ParseOutput::Fastq(SequenceRecord::Fastq {
                                       id,
                                       desc,
                                       seq,
                                       ..
                                   }) => {
                    SequenceRecord::Fasta {
                        id,
                        desc,
                        seq,
                    }
                }

                ParseOutput::Fastq(other) => {
                    return Err(anyhow!(
                        "fastq_to_fasta_stream: ParseOutput::Fastq contained \
                         non-FASTQ SequenceRecord: {:?}",
                        other
                    ));
                }

                other => {
                    return Err(anyhow!(
                        "fastq_to_fasta_stream: expected FASTQ input, got {:?}",
                        other
                    ));
                }
            };

            tx.send(ParseOutput::Fasta(fasta_record))
                .await
                .map_err(|_| {
                    anyhow!(
                        "fastq_to_fasta_stream: output receiver dropped"
                    )
                })?;
        }

        Ok(())
    });

    Ok((
        ReceiverStream::new(rx),
        task,
    ))
}

/// Parses a byte stream containing serialized FASTQ data directly into structured FASTA records.
///
/// The input must contain FASTQ-formatted bytes carried as `ParseOutput::Bytes`.
/// Input byte chunks do not need to correspond to FASTQ record boundaries.
/// FASTQ records are reconstructed incrementally, with each record's ID,
/// description, and sequence preserved while its quality scores are discarded.
///
/// This performs the direct conversion:
/// `FASTQ bytes -> structured FASTA`, without first emitting structured FASTQ records.
///
/// # Arguments
/// * `input_rx` - Receiver of `ParseOutput::Bytes` containing serialized FASTQ data.
/// * `buffer_size` - Size of the output channel buffer.
///
/// # Returns
/// Tuple of:
/// * `ReceiverStream<ParseOutput>` emitting `ParseOutput::Fasta(SequenceRecord::Fasta)` records.
/// * `JoinHandle<anyhow::Result<()>>` for the asynchronous parsing/conversion task.
pub async fn fastq_bytes_to_fasta_stream(
    input_rx: mpsc::Receiver<ParseOutput>,
    buffer_size: usize,
) -> anyhow::Result<(
    ReceiverStream<ParseOutput>,
    JoinHandle<anyhow::Result<()>>,
)> {
    let (tx, rx) = mpsc::channel(buffer_size);

    let task = tokio::spawn(async move {
        // ChannelReader adapts Receiver<ParseOutput> into Tokio AsyncRead.
        let reader = ChannelReader::new(input_rx);

        // IMPORTANT: this must be tokio::io::BufReader, not std::io::BufReader.
        let mut reader =
            tokio::io::BufReader::with_capacity(
                1024 * 1024,
                reader,
            );

        let mut line = String::new();

        loop {
            // ---------------------------------------------------------
            // FASTQ header
            // ---------------------------------------------------------
            line.clear();

            let n = reader.read_line(&mut line).await?;

            if n == 0 {
                break;
            }

            let header =
                line.trim_end_matches(&['\r', '\n'][..]);

            if !header.starts_with('@') {
                return Err(anyhow!(
                    "fastq_bytes_to_fasta_stream: expected '@' FASTQ header, got {:?}",
                    header
                ));
            }

            let (id, desc) =
                parse_header(header.as_bytes(), '@');

            // ---------------------------------------------------------
            // Sequence
            // ---------------------------------------------------------
            line.clear();

            if reader.read_line(&mut line).await? == 0 {
                return Err(anyhow!(
                    "fastq_bytes_to_fasta_stream: unexpected EOF after header {}",
                    id
                ));
            }

            let seq = Bytes::copy_from_slice(
                line.trim_end_matches(&['\r', '\n'][..])
                    .as_bytes(),
            );

            // ---------------------------------------------------------
            // Plus line
            // ---------------------------------------------------------
            line.clear();

            if reader.read_line(&mut line).await? == 0 {
                return Err(anyhow!(
                    "fastq_bytes_to_fasta_stream: unexpected EOF before '+' for {}",
                    id
                ));
            }

            if !line.starts_with('+') {
                return Err(anyhow!(
                    "fastq_bytes_to_fasta_stream: expected '+' line for {}",
                    id
                ));
            }

            // ---------------------------------------------------------
            // Quality -- consume and discard
            // ---------------------------------------------------------
            line.clear();

            if reader.read_line(&mut line).await? == 0 {
                return Err(anyhow!(
                    "fastq_bytes_to_fasta_stream: unexpected EOF before quality for {}",
                    id
                ));
            }

            let qual_len =
                line.trim_end_matches(&['\r', '\n'][..])
                    .as_bytes()
                    .len();

            if qual_len != seq.len() {
                return Err(anyhow!(
                    "fastq_bytes_to_fasta_stream: sequence/quality length mismatch \
                     for {}: seq={}, qual={}",
                    id,
                    seq.len(),
                    qual_len
                ));
            }

            // ---------------------------------------------------------
            // FASTA output
            // ---------------------------------------------------------
            tx.send(ParseOutput::Fasta(
                SequenceRecord::Fasta {
                    id,
                    desc,
                    seq,
                },
            ))
                .await
                .map_err(|_| {
                    anyhow!(
                    "fastq_bytes_to_fasta_stream: output receiver dropped"
                )
                })?;
        }

        Ok(())
    });

    Ok((
        ReceiverStream::new(rx),
        task,
    ))
}

/// Collects ReducedRead hit-summary records into:
///
/// ```text
/// read_id -> accession
/// ```
///
/// The ReducedRead stream is expected to have already undergone any
/// pipeline-specific reassignment/propagation.
pub async fn collect_hit_summary_to_accession_map_concurrent(
    config: Arc<RunConfig>,
    mut pairs: ReceiverStream<ReducedRead>,
) -> Result<AHashMap<String, String>> {
    let concurrency =
        compute_phase_concurrency(&config, "accession_map_final_merge", 0.2, 4.0, 32, 4);
    let batch_size = compute_batch_size(None, 1024, 512, concurrency);

    // Batch of (read_id, accession) already extracted — workers only insert
    let (job_tx, job_rx) = mpsc::channel::<Vec<(String, String)>>(concurrency);
    let shared_rx = Arc::new(tokio::sync::Mutex::new(job_rx));

    let mut worker_handles = Vec::with_capacity(concurrency);
    for _ in 0..concurrency {
        let rx = shared_rx.clone();
        let handle = tokio::spawn(async move {
            let mut partial = AHashMap::with_capacity(batch_size);
            while let Some(batch) = {
                let mut g = rx.lock().await;
                g.recv().await
            } {
                for (k, v) in batch {
                    partial.insert(k, v);
                }
            }
            Ok::<AHashMap<String, String>, anyhow::Error>(partial)
        });
        worker_handles.push(handle);
    }

    let producer = tokio::spawn(async move {
        let mut batch = Vec::with_capacity(batch_size);
        while let Some(pair) = pairs.next().await {
            // HitSummary: [0]=read_id … [3]=accession — prefer struct field for accession
            let line = String::from_utf8_lossy(&pair.summary);
            let line = line.trim_end();
            if line.is_empty() {
                continue;
            }
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() < 4 {
                continue;
            }
            let read_id = fields[0];
            if read_id.is_empty() {
                continue;
            }
            let accession = if !pair.accession.is_empty()
                && pair.accession != "-"
                && pair.accession != "None"
            {
                pair.accession
            } else {
                let a = fields[3];
                if a.is_empty() || a == "-" || a == "None" {
                    continue;
                }
                a.to_string()
            };

            batch.push((read_id.to_string(), accession));
            if batch.len() >= batch_size {
                if job_tx.send(std::mem::take(&mut batch)).await.is_err() {
                    return Err(anyhow!(
                        "collect_hit_summary_to_accession_map: workers closed while producer still had data"
                    ));
                }
                batch = Vec::with_capacity(batch_size);
            }
        }
        if !batch.is_empty() {
            if job_tx.send(batch).await.is_err() {
                return Err(anyhow!(
                    "collect_hit_summary_to_accession_map: workers closed on final batch"
                ));
            }
        }
        drop(job_tx);
        Ok::<(), anyhow::Error>(())
    });

    let mut partial_maps = Vec::with_capacity(worker_handles.len());
    for handle in worker_handles {
        let partial = handle
            .await
            .map_err(|e| anyhow!("Worker task panicked: {}", e))??;
        partial_maps.push(partial);
    }

    let map = tokio::task::spawn_blocking(move || {
        let mut final_map = AHashMap::with_capacity(2_500_000);
        for partial in partial_maps {
            final_map.extend(partial);
        }
        final_map
    })
        .await
        .map_err(|e| anyhow!("spawn_blocking panicked: {}", e))?;

    producer.await??;

    info!(
        "collect_hit_summary_to_accession_map_concurrent → {} entries",
        map.len()
    );
    Ok(map)
}


/// Assign mate IDs only at the short-read caller boundary. Generic readers stay unchanged.
/// Existing correct suffixes are preserved; contradictory mate suffixes fail.
pub async fn short_read_mate_ids(
    input: ReceiverStream<ParseOutput>, mate: u8, buffer_size: usize,
) -> Result<(ReceiverStream<ParseOutput>, Vec<JoinHandle<Result<()>>>)> {
    if mate != 1 && mate != 2 { return Err(anyhow!("Invalid mate {}", mate)); }
    let (parsed, parser_task) = parse_byte_stream_to_fastq(input.into_inner(), buffer_size, 60).await?;
    let (tx, rx) = mpsc::channel(buffer_size.max(1));
    let task = tokio::spawn(async move {
        let mut stream = ReceiverStream::new(parsed);
        while let Some(item) = stream.next().await {
            let ParseOutput::Fastq(SequenceRecord::Fastq { id, desc, seq, qual }) = item else {
                return Err(anyhow!("Expected parsed FASTQ at short-read mate boundary"));
            };
            let suffix = format!("/{}", mate);
            let id = if id.ends_with(&suffix) { id } else {
                if id.ends_with("/1") || id.ends_with("/2") {
                    return Err(anyhow!("Contradictory mate suffix: {} in R{}", id, mate));
                }
                format!("{}{}", id, suffix)
            };
            tx.send(ParseOutput::Fastq(SequenceRecord::Fastq { id, desc, seq, qual }))
                .await.map_err(|_| anyhow!("Short-read mate-ID receiver dropped"))?;
        }
        Ok(())
    });
    Ok((ReceiverStream::new(rx), vec![parser_task, task]))
}



#[cfg(test)]
mod tests {
    use super::*;
    use futures::StreamExt;
    use std::fs;
    use std::io;
    use std::path::PathBuf;
    use std::sync::Arc;
    use tempfile::tempdir;

    fn compare_header(head: &[u8], prefix: char) {
        let scalar = parse_header_scalar(head, prefix);
        let dispatched = parse_header(head, prefix);
        assert_eq!(
            scalar.0,
            dispatched.0,
            "id mismatch for {:?}",
            std::str::from_utf8(head)
        );
        assert_eq!(
            scalar.1,
            dispatched.1,
            "desc mismatch for {:?}",
            std::str::from_utf8(head)
        );
    }

    #[test]
    fn test_header_id_only_fasta() {
        let head = b"NC_045512.2";
        let (id, desc) = parse_header_scalar(head, '>');
        assert_eq!(id, "NC_045512.2");
        assert!(desc.is_none());
        compare_header(head, '>');
    }

    #[test]
    fn test_header_with_space_desc() {
        let head = b"NC_045512.2 Severe acute respiratory syndrome coronavirus 2";
        let (id, desc) = parse_header_scalar(head, '>');
        assert_eq!(id, "NC_045512.2");
        assert_eq!(
            desc.as_deref(),
            Some("Severe acute respiratory syndrome coronavirus 2")
        );
        compare_header(head, '>');
    }

    #[test]
    fn test_header_with_tab_desc() {
        let head = b"read1\tsome description";
        let (id, desc) = parse_header_scalar(head, '@');
        assert_eq!(id, "read1");
        assert_eq!(desc.as_deref(), Some("some description"));
        compare_header(head, '@');
    }

    #[test]
    fn test_header_fastq_prefix_stripped() {
        let head = b"@SRR12345.1 length=150";
        let (id, desc) = parse_header_scalar(head, '@');
        assert_eq!(id, "SRR12345.1");
        assert_eq!(desc.as_deref(), Some("length=150"));
        compare_header(head, '@');
    }

    #[test]
    fn test_header_empty_desc_after_space() {
        let head = b"contig_00001 ";
        let (id, desc) = parse_header_scalar(head, '>');
        assert_eq!(id, "contig_00001");
        assert!(
            desc.is_none(),
            "trailing space with empty desc should give None"
        );
        compare_header(head, '>');
    }

    #[test]
    fn test_header_long_id_spans_two_simd_chunks() {
        let long_id = "a".repeat(70);
        let head = format!("{} some description", long_id);
        let (id, desc) = parse_header_scalar(head.as_bytes(), '>');
        assert_eq!(id, long_id);
        assert_eq!(desc.as_deref(), Some("some description"));
        compare_header(head.as_bytes(), '>');
    }

    #[test]
    fn test_header_long_id_only_no_whitespace() {
        let long_id = "a".repeat(100);
        let (id, desc) = parse_header_scalar(long_id.as_bytes(), '>');
        assert_eq!(id, long_id);
        assert!(desc.is_none());
        compare_header(long_id.as_bytes(), '>');
    }

    #[test]
    fn test_header_sra_style() {
        let head = b"SRR12345.1.1 SRR12345.1 length=150";
        let (id, desc) = parse_header_scalar(head, '@');
        assert_eq!(id, "SRR12345.1.1");
        assert_eq!(desc.as_deref(), Some("SRR12345.1 length=150"));
        compare_header(head, '@');
    }

    #[test]
    fn test_compare_read_ids_exact_and_suffix_variants() {
        assert!(compare_read_ids("read1", "read1"));
        assert!(compare_read_ids("read1/1", "read1/2"));
        assert!(compare_read_ids("read1_R1", "read1_R2"));
        assert!(compare_read_ids("read1.1", "read1.2"));
        assert!(compare_read_ids("read1 1:N:0:", "read1 2:N:0:"));
        assert!(!compare_read_ids("read1", "read2"));
        assert!(!compare_read_ids("read1/1", "read2/2"));
    }

    #[test]
    fn test_sequence_record_accessors() {
        let fasta = SequenceRecord::Fasta {
            id: "contig1".to_string(),
            desc: Some("some desc".to_string()),
            seq: Bytes::from_static(b"ACGT"),
        };

        assert_eq!(fasta.id(), "contig1");
        assert_eq!(fasta.seq().as_ref(), b"ACGT");
        assert_eq!(fasta.qual().as_ref(), b"");
        assert_eq!(fasta.desc(), Some("some desc"));

        let fasta_clone = fasta.clone();
        assert_eq!(fasta_clone.seq().as_ref(), b"ACGT");

        let fastq = SequenceRecord::Fastq {
            id: "read1".to_string(),
            desc: None,
            seq: Bytes::from_static(b"TGCA"),
            qual: Bytes::from_static(b"IIII"),
        };

        assert_eq!(fastq.id(), "read1");
        assert_eq!(fastq.seq().as_ref(), b"TGCA");
        assert_eq!(fastq.qual().as_ref(), b"IIII");
        assert_eq!(fastq.desc(), None);

        let fastq_clone = fastq.clone();
        assert_eq!(fastq_clone.seq().as_ref(), b"TGCA");
    }

    #[test]
    fn test_validate_sequence() {
        assert!(validate_sequence(b"ACGTACGT", b"ACGT").is_ok());

        let err = validate_sequence(b"ACNT", b"ACGT").unwrap_err();
        assert!(err.to_string().contains("Invalid nucleotide"));
    }

    #[tokio::test]
    async fn test_validate_sequence_parallel() -> Result<()> {
        validate_sequence_parallel(Bytes::from_static(b"ACGTACGTACGT"), b"ACGT", 3).await?;

        let err = validate_sequence_parallel(Bytes::from_static(b"ACGTXCGT"), b"ACGT", 3)
            .await
            .unwrap_err();
        assert!(err.to_string().contains("Invalid nucleotide"));
        Ok(())
    }

    #[tokio::test]
    async fn test_fastx_generator_yields_expected_records() -> Result<()> {
        let mut stream = fastx_generator(4, 12, 30.0, 5.0);
        let mut seen = 0usize;

        while let Some(record) = stream.next().await {
            seen += 1;
            assert_eq!(record.id(), format!("read{}", seen));
            assert_eq!(record.seq().len(), 12);
            assert_eq!(record.qual().len(), 12);
            assert!(matches!(record, SequenceRecord::Fastq { .. }));
        }

        assert_eq!(seen, 4);
        Ok(())
    }

    #[tokio::test]
    async fn test_fastx_generator_zero_length_is_empty() -> Result<()> {
        let mut stream = fastx_generator(10, 0, 30.0, 5.0);
        assert!(stream.next().await.is_none());
        Ok(())
    }

    #[test]
    fn test_r1r2_base_detects_r1_and_builds_filename() {
        let path = PathBuf::from("/tmp/sample_R1.fastq");
        let result = r1r2_base(&path);

        assert_eq!(result.delimiter, Some('_'));
        assert_eq!(result.r1_tag.as_deref(), Some("R1"));
        assert_eq!(result.prefix.as_deref(), Some("sample"));
        assert_eq!(result.index, Some(1));
        assert_eq!(result.file_name.as_deref(), Some("sample.fastq"));
    }

    #[test]
    fn test_r1r2_base_non_matching_path_returns_empty_result() {
        let path = PathBuf::from("/tmp/sample.fastq");
        let result = r1r2_base(&path);

        assert_eq!(
            result,
            R1R2Result {
                delimiter: None,
                r1_tag: None,
                file_name: None,
                index: None,
                prefix: None,
            }
        );
    }

    #[test]
    fn test_sequence_reader_fasta() -> io::Result<()> {
        let dir = tempdir()?;
        let path = dir.path().join("sample.fasta");
        fs::write(&path, b">seq1 testFASTA\nATCG\n")?;

        match sequence_reader(&path)? {
            SequenceReader::Fasta(_) => Ok(()),
            _ => Err(io::Error::new(
                io::ErrorKind::Other,
                "Expected Fasta reader",
            )),
        }
    }

    #[test]
    fn test_sequence_reader_fastq() -> io::Result<()> {
        let dir = tempdir()?;
        let path = dir.path().join("sample.fastq");
        fs::write(&path, b"@seq1\nATCG\n+\nIIII\n")?;

        match sequence_reader(&path)? {
            SequenceReader::Fastq(_) => Ok(()),
            _ => Err(io::Error::new(
                io::ErrorKind::Other,
                "Expected Fastq reader",
            )),
        }
    }

    #[test]
    fn test_sequence_reader_invalid_extension() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("sample.txt");
        fs::write(&path, b"@seq1\nATCG\n+\nIIII\n").unwrap();

        match sequence_reader(&path) {
            Ok(_) => panic!("expected invalid extension error"),
            Err(err) => assert_eq!(err.kind(), io::ErrorKind::InvalidData),
        }
    }

    #[tokio::test]
    async fn test_raw_read_count_single_end() -> Result<()> {
        let dir = tempdir()?;
        let path = dir.path().join("single.fastq");
        fs::write(&path, b"@read1\nACGT\n+\nIIII\n@read2\nTGCA\n+\nHHHH\n")?;

        let handle = raw_read_count(path, None);
        let count = handle.await??;
        assert_eq!(count, 2);
        Ok(())
    }

    #[tokio::test]
    async fn test_raw_read_count_paired_end() -> Result<()> {
        let dir = tempdir()?;
        let r1 = dir.path().join("r1.fastq");
        let r2 = dir.path().join("r2.fastq");

        fs::write(&r1, b"@read1/1\nACGT\n+\nIIII\n@read2/1\nTGCA\n+\nHHHH\n")?;
        fs::write(&r2, b"@read1/2\nACGT\n+\nIIII\n@read2/2\nTGCA\n+\nHHHH\n")?;

        let handle = raw_read_count(r1, Some(r2));
        let count = handle.await??;
        assert_eq!(count, 4);
        Ok(())
    }
    #[tokio::test]
    async fn test_stream_record_counter_fastq() -> Result<()> {
        let (tx, rx) = mpsc::channel(10);

        tx.send(ParseOutput::Bytes(
            b"@read1\nATCG\n+\nIIII\n".to_vec().into(),
        ))
            .await
            .unwrap();

        tx.send(ParseOutput::Fastq(SequenceRecord::Fastq {
            id: "read2".to_string(),
            desc: None,
            seq: Bytes::from_static(b"GCTA"),
            qual: Bytes::from_static(b"HHHH"),
        }))
            .await
            .unwrap();

        // Close the input stream deterministically.
        drop(tx);

        let stats = stream_record_counter(rx, false).await?;

        assert_eq!(stats.reads, 2);
        assert_eq!(stats.bases, 8);

        Ok(())
    }

    #[tokio::test]
    async fn test_stream_record_counter_fasta_early_exit() -> Result<()> {
        let (tx, rx) = mpsc::channel(10);

        // Preload the complete input before starting the consumer so this test
        // does not depend on Tokio task scheduling.
        tx.send(ParseOutput::Bytes(
            b">seq1\nATCG\n".to_vec().into(),
        ))
            .await
            .unwrap();

        tx.send(ParseOutput::Fasta(SequenceRecord::Fasta {
            id: "seq2".to_string(),
            desc: None,
            seq: Bytes::from_static(b"GCTA"),
        }))
            .await
            .unwrap();

        // Close the input stream deterministically.
        drop(tx);

        let stats = stream_record_counter(rx, true).await?;

        // The first FASTA record contains ATCG. With the complete input already
        // queued, the counter deterministically observes a four-base record
        // before returning from the early-exit path.
        assert_eq!(stats.reads, 1);
        assert_eq!(stats.bases, 4);

        Ok(())
    }

    #[tokio::test]
    async fn test_stream_record_counter_empty() -> Result<()> {
        let (tx, rx) = mpsc::channel(10);
        drop(tx);

        let stats = stream_record_counter(rx, false).await?;

        assert_eq!(stats.reads, 0);
        assert_eq!(stats.bases, 0);

        Ok(())
    }

    #[tokio::test]
    async fn test_parse_and_filter_fastq_id() -> Result<()> {
        let (tx, rx) = mpsc::channel(10);

        tx.send(ParseOutput::Fastq(SequenceRecord::Fastq {
            id: "keep_me_01".to_string(),
            desc: None,
            seq: Bytes::from_static(b"ATCG"),
            qual: Bytes::from_static(b"IIII"),
        }))
            .await
            .unwrap();

        tx.send(ParseOutput::Fastq(SequenceRecord::Fastq {
            id: "ignore_me_02".to_string(),
            desc: None,
            seq: Bytes::from_static(b"TGCA"),
            qual: Bytes::from_static(b"HHHH"),
        }))
            .await
            .unwrap();

        // Close the input stream deterministically.
        drop(tx);

        let (filtered_rx, task) =
            parse_and_filter_fastq_id(rx, 10, "keep_me".to_string());

        let mut filtered_rx = filtered_rx;
        let mut results = Vec::new();

        while let Some(record) = filtered_rx.recv().await {
            results.push(record);
        }

        task.await??;

        assert_eq!(results.len(), 1);
        assert_eq!(results[0].id(), "keep_me_01");
        assert_eq!(results[0].seq().as_ref(), b"ATCG");

        Ok(())
    }

    #[tokio::test]
    async fn test_parse_byte_stream_to_fastq_round_trip() -> Result<()> {
        let (tx, rx) = mpsc::channel(10);

        tx.send(ParseOutput::Bytes(
            b"@read1\nACGT\n+\nIIII\n".to_vec().into(),
        ))
            .await
            .unwrap();

        // Close the input stream deterministically.
        drop(tx);

        let (out_rx, task) =
            parse_byte_stream_to_fastq(rx, 10, 1).await?;

        let mut out_stream = ReceiverStream::new(out_rx);
        let mut records = Vec::new();

        while let Some(item) = out_stream.next().await {
            match item {
                ParseOutput::Fastq(record) => records.push(record),
                other => panic!("unexpected output item: {:?}", other),
            }
        }

        task.await??;

        assert_eq!(records.len(), 1);
        assert_eq!(records[0].id(), "read1");
        assert_eq!(records[0].seq().as_ref(), b"ACGT");
        assert_eq!(records[0].qual().as_ref(), b"IIII");

        Ok(())
    }

    #[tokio::test]
    async fn test_concatenate_paired_reads() -> Result<()> {
        let (tx, rx) = mpsc::channel(10);

        tx.send(ParseOutput::Fastq(SequenceRecord::Fastq {
            id: "read1/1".to_string(),
            desc: None,
            seq: Bytes::from_static(b"ATCG"),
            qual: Bytes::from_static(b"IIII"),
        }))
            .await
            .unwrap();

        tx.send(ParseOutput::Fastq(SequenceRecord::Fastq {
            id: "read1/2".to_string(),
            desc: None,
            seq: Bytes::from_static(b"GCTA"),
            qual: Bytes::from_static(b"HHHH"),
        }))
            .await
            .unwrap();

        // Close the input stream deterministically.
        drop(tx);

        let (concat_rx, task) =
            concatenate_paired_reads(
                ReceiverStream::new(rx),
                10,
                10,
            )
                .await?;

        let mut concat_records = Vec::new();
        let mut stream = concat_rx;

        while let Some(ParseOutput::Fastq(record)) = stream.next().await {
            concat_records.push(record);
        }

        task.await??;

        assert_eq!(concat_records.len(), 1);
        assert_eq!(concat_records[0].id(), "read1/1");
        assert_eq!(
            concat_records[0].seq().as_ref(),
            b"ATCGNGCTA"
        );
        assert_eq!(
            concat_records[0].qual().as_ref(),
            b"IIII!HHHH"
        );

        Ok(())
    }

    #[test]
    fn test_parse_header_avx_vs_scalar_equivalence() {
        use proptest::prelude::*;

        proptest!(|(s in "\\PC*", prefix in "[>@]")| {
            let bytes = s.as_bytes();
            let p = prefix.chars().next().unwrap();
            let scalar = parse_header_scalar(bytes, p);
            let dispatched = parse_header(bytes, p);

            assert_eq!(scalar, dispatched, "Mismatch on: {:?} with prefix {}", s, p);
        });
    }

    #[test]
    fn test_parse_header_equivalence() {
        let long_header = b"very_long_id_that_spans_multiple_chunks_".repeat(4);

        let cases: Vec<&[u8]> = vec![
            b"seq1 first record",
            b"seq1\tfirst record",
            b"seq1\nfirst record",
            b"seq1 first record with spaces",
            b"seq1 ",
            b"seq1",
            b"very_long_id_that_spans_multiple_chunks_",
            &long_header[..],
        ];

        for &header in &cases {
            let scalar = parse_header_scalar(header, '>');
            let actual = parse_header(header, '>');

            assert_eq!(
                scalar,
                actual,
                "Header mismatch on: {:?}\n  scalar: {:?}\n  actual: {:?}",
                std::str::from_utf8(header),
                scalar,
                actual
            );
        }
    }

    #[test]
    fn test_parse_header_long_and_edge_cases() {
        let long_id = "a".repeat(250);

        let test_cases: Vec<(&[u8], char)> = vec![
            (long_id.as_bytes(), '>'),
            (b"contig_00001 ", '>'),
            (b"SRR12345.1 length=150", '@'),
            (b"read1\tsome description with\ttabs", '@'),
            (b"header_with_trailing_space ", '>'),
        ];

        for (header, prefix) in test_cases {
            let scalar = parse_header_scalar(header, prefix);
            let actual = parse_header(header, prefix);

            assert_eq!(
                scalar,
                actual,
                "Failed on header: {:?} (prefix '{}')",
                std::str::from_utf8(header),
                prefix
            );
        }
    }


    #[tokio::test]
    async fn test_chunk_paired_fastq_lossless_and_deterministic() -> Result<()> {
        let input_dir = tempdir()?;
        let output_dir_1 = tempdir()?;
        let output_dir_2 = tempdir()?;

        let r1_path = input_dir.path().join("R1.fastq");
        let r2_path = input_dir.path().join("R2.fastq");

        // 10 paired-end reads. Chunk size of 3 pairs should produce
        // 4 chunks: 3, 3, 3, 1.
        let r1 = b"\
@read1/1
ACGT
+
IIII
@read2/1
TGCA
+
HHHH
@read3/1
AAAA
+
JJJJ
@read4/1
CCCC
+
KKKK
@read5/1
GGGG
+
LLLL
@read6/1
TTTT
+
MMMM
@read7/1
ACAC
+
NNNN
@read8/1
GTGT
+
OOOO
@read9/1
AGAG
+
PPPP
@read10/1
CTCT
+
QQQQ
";

        let r2 = b"\
@read1/2
TGCA
+
HHHH
@read2/2
ACGT
+
IIII
@read3/2
TTTT
+
MMMM
@read4/2
GGGG
+
LLLL
@read5/2
CCCC
+
KKKK
@read6/2
AAAA
+
JJJJ
@read7/2
GTGT
+
OOOO
@read8/2
ACAC
+
NNNN
@read9/2
CTCT
+
QQQQ
@read10/2
AGAG
+
PPPP
";

        fs::write(&r1_path, r1)?;
        fs::write(&r2_path, r2)?;

        // First run.
        let summary_1 = chunk_paired_fastq(
            r1_path.clone(),
            r2_path.clone(),
            output_dir_1.path().to_path_buf(),
            3,
        )
            .await?;

        // Basic summary checks.
        assert_eq!(summary_1.total_pairs, 10);
        assert_eq!(summary_1.total_r1_records, 10);
        assert_eq!(summary_1.total_r2_records, 10);
        assert_eq!(summary_1.chunks.len(), 4);

        let pair_counts: Vec<u64> = summary_1
            .chunks
            .iter()
            .map(|chunk| chunk.pair_count)
            .collect();

        assert_eq!(pair_counts, vec![3, 3, 3, 1]);

        // Verify deterministic chunk IDs and filenames.
        for (expected_id, chunk) in summary_1.chunks.iter().enumerate() {
            assert_eq!(chunk.chunk_id, expected_id as u64);

            assert_eq!(
                chunk.r1_path,
                output_dir_1
                    .path()
                    .join(format!("chunk_{:08}_R1.fastq", expected_id))
            );

            assert_eq!(
                chunk.r2_path,
                output_dir_1
                    .path()
                    .join(format!("chunk_{:08}_R2.fastq", expected_id))
            );
        }

        // Read every generated chunk and verify:
        //   - valid FASTQ
        //   - R1/R2 counts agree
        //   - every pair remains correctly paired
        //   - all original reads occur exactly once
        let mut observed_ids = Vec::new();

        for chunk in &summary_1.chunks {
            let mut r1_reader = parse_fastx_file(&chunk.r1_path)?;
            let mut r2_reader = parse_fastx_file(&chunk.r2_path)?;

            let mut chunk_pairs = 0u64;

            loop {
                let r1_record = r1_reader.next();
                let r2_record = r2_reader.next();

                match (r1_record, r2_record) {
                    (None, None) => break,

                    (Some(Ok(_)), None) | (None, Some(Ok(_))) => {
                        panic!("R1/R2 length mismatch inside chunk {}", chunk.chunk_id);
                    }

                    (Some(Err(e)), _) => {
                        panic!("R1 parse error in chunk {}: {}", chunk.chunk_id, e);
                    }

                    (_, Some(Err(e))) => {
                        panic!("R2 parse error in chunk {}: {}", chunk.chunk_id, e);
                    }

                    (Some(Ok(r1)), Some(Ok(r2))) => {
                        assert!(r1.qual().is_some());
                        assert!(r2.qual().is_some());

                        assert!(
                            compare_read_ids_bytes(r1.id(), r2.id()),
                            "Mate mismatch in chunk {}: R1={} R2={}",
                            chunk.chunk_id,
                            String::from_utf8_lossy(r1.id()),
                            String::from_utf8_lossy(r2.id()),
                        );

                        observed_ids.push(String::from_utf8_lossy(r1.id()).to_string());
                        chunk_pairs += 1;
                    }
                }
            }

            assert_eq!(chunk_pairs, chunk.pair_count);
        }

        // Every original R1 read appears exactly once.
        let expected_ids: Vec<String> = (1..=10)
            .map(|i| format!("read{}/1", i))
            .collect();

        assert_eq!(observed_ids, expected_ids);

        let mut unique_ids = observed_ids.clone();
        unique_ids.sort();
        unique_ids.dedup();

        assert_eq!(unique_ids.len(), 10);

        // Second run with identical input must produce identical files.
        let summary_2 = chunk_paired_fastq(
            r1_path,
            r2_path,
            output_dir_2.path().to_path_buf(),
            3,
        )
            .await?;

        assert_eq!(summary_2.total_pairs, summary_1.total_pairs);
        assert_eq!(summary_2.total_r1_records, summary_1.total_r1_records);
        assert_eq!(summary_2.total_r2_records, summary_1.total_r2_records);
        assert_eq!(summary_2.chunks.len(), summary_1.chunks.len());

        for (chunk_1, chunk_2) in summary_1.chunks.iter().zip(summary_2.chunks.iter()) {
            assert_eq!(chunk_1.chunk_id, chunk_2.chunk_id);
            assert_eq!(chunk_1.pair_count, chunk_2.pair_count);

            let r1_bytes_1 = fs::read(&chunk_1.r1_path)?;
            let r1_bytes_2 = fs::read(&chunk_2.r1_path)?;
            assert_eq!(r1_bytes_1, r1_bytes_2);

            let r2_bytes_1 = fs::read(&chunk_1.r2_path)?;
            let r2_bytes_2 = fs::read(&chunk_2.r2_path)?;
            assert_eq!(r2_bytes_1, r2_bytes_2);
        }

        Ok(())
    }
}

#[cfg(test)]
mod short_read_mate_boundary_tests {
    use super::*;
    #[tokio::test]
    async fn suffix_boundary_preserves_sequence_and_quality() {
        for (mate, input_id, expected) in [(1, "r", "r/1"), (2, "r", "r/2"), (1, "r/1", "r/1")] {
            let (tx, rx) = mpsc::channel(4);
            tx.send(ParseOutput::Bytes(Bytes::from(format!("@{}\nACGT\n+\nIJKL\n", input_id)))).await.unwrap();
            drop(tx);
            let (mut stream, tasks) = short_read_mate_ids(ReceiverStream::new(rx), mate, 4).await.unwrap();
            let ParseOutput::Fastq(record) = stream.next().await.unwrap() else { panic!("Expected FASTQ") };
            assert_eq!(record.id(), expected);
            assert_eq!(record.seq().as_ref(), b"ACGT");
            assert_eq!(record.qual().as_ref(), b"IJKL");
            assert!(stream.next().await.is_none());
            for task in tasks { task.await.unwrap().unwrap(); }
        }
    }
}
