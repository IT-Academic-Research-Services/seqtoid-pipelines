//! BLAST-related file functions and structures
//! including m8 file-based

use tokio::time::Duration;
use std::collections::HashSet;
use std::hash::{BuildHasher, Hash, Hasher};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use ahash::RandomState as AHashRandomState;
use ahash::{AHashMap, RandomState as AHashState};
use anyhow::{anyhow, Result};
use bytes::Bytes;
use dashmap::DashMap;
use fst::Map;
use lexical::parse as lexical_parse;
use log::{self, debug, info, warn};
use memchr::memchr;
use once_cell::sync::Lazy;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use tokio::io::AsyncWriteExt;
use tokio::sync::mpsc;
use tokio_stream::wrappers::ReceiverStream;
use tokio_stream::StreamExt;
use rand::prelude::IndexedRandom;
use rand::SeedableRng;

use futures::future::try_join_all;
use std::collections::HashMap;
use std::path::PathBuf;
use serde_json::json;
use tokio::fs::File as TokioFile;
use tokio::io::BufWriter;
use tokio::sync::oneshot;
use tokio::task::JoinHandle;
use tokio::time::Instant;
use tokio_stream::wrappers::UnboundedReceiverStream;
use tokio_stream::Stream;

use crate::config::defs::{
    ClusterInfo, Lineage, PipelineError, ReadCountingMode, RunConfig, SimdLevel, StreamDataType,
    Taxid, MIN_NORMAL_POSITIVE_DOUBLE, NR_TAG, NT_TAG, READ_COUNTING_MODE, SIMD_LEVEL, SORT_TAG,
    ReducedRead
};
use crate::utils::command::generate_cli;
use crate::utils::file::{choose_temp_dir, rename_file_path, write_byte_stream_to_file, write_vecu8_to_file};
use crate::utils::streams::{fanout_to_channels, parse_lines, spawn_cmd, ParseOutput, ToBytes};
use crate::utils::system::compute_phase_concurrency;
use crate::utils::taxonomy::validate_taxid_lineage;

/// Resolve duplicate metadata without collapsing mate-specific assignment keys.
pub(crate) fn short_read_cluster_weight(
    clusters: &DashMap<String, ClusterInfo>, read_id: &str,
) -> Result<u64> {
    if let Some(entry) = clusters.get(read_id) { return Ok(entry.value().size); }
    let base = read_id.strip_suffix("/1").or_else(|| read_id.strip_suffix("/2"));
    if let Some(base) = base {
        anyhow::ensure!(!base.ends_with("/1") && !base.ends_with("/2"),
            "Nested mate identity in duplicate lookup: {}", read_id);
        if let Some(entry) = clusters.get(base) { return Ok(entry.value().size); }
    }
    Err(anyhow!("Missing duplicate-cluster metadata for read {}", read_id))
}

/// Represents an entry in the contig summary, grouping metadata and hit stats.
/// Python / WDL contig summary shape (one object per taxid × level).
/// Emitted by generate_contig_summary_json; consumed by merge_contigs.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ContigSummaryEntry {
    pub taxid: i32,
    pub tax_level: u8,
    pub count_type: String,
    /// contig_name → nonunique (duplicate-weighted) read count
    pub contig_counts: HashMap<String, u64>,
}

/// Stores the best taxonomic alignment results for both a contig and its constituent read.
#[derive(Debug, Clone, Default)]
pub struct SpeciesAlignmentResults {
    pub contig: Option<Taxid>,
    pub read: Option<Taxid>,
}

/// Represents a single record in a BLAST m8 (tabular) output file.
#[derive(Debug, Clone, Default)]
pub struct M8Record {
    pub qname: String, // Read ID
    pub tname: String, // Base Accession ID (no version suffix)
    pub pident: f64,   // Percent identity
    pub alen: u64,     // Alignment length
    pub mismatch: u64, // Mismatches
    pub gapopen: u64,  // Gap openings
    pub qstart: u64,   // Query start
    pub qend: u64,     // Query end
    pub tstart: u64,   // Target start
    pub tend: u64,     // Target end
    pub evalue: f64,   // E-value
    pub bitscore: f64, // Bitscore
    pub qlen: u64, // Query length: From column in NT; 0 or contig len in NR (unused in NR logic)
    pub slen: u64, // Subject length: From column in NT; 0 in NR (unused entirely)
}


/// Holds hits for a read that are waiting to be processed as a group.
#[derive(Debug)]
pub struct PendingRead {
    pub read_id: String,
    pub hits: Vec<M8Record>,
}

/// Message type for passing data to background workers.
#[derive(Debug)]
pub enum WorkerMsg {
    /// A single line of data with an associated sequence number.
    Line { seq: u64, line: Vec<u8> },
    /// Signals the worker to flush its current buffers.
    Flush,
}

impl M8Record {
    /// Strip leading '>' (FASTA defline artifact) and version suffix.
    /// BLAST sseqid should never contain '>', but local blastdb construction
    /// can leave it; the accession map is keyed without it.
    #[inline]
    fn clean_accession(raw: &str) -> String {
        let s = raw.trim_start_matches('>').trim();
        s.split('.').next().unwrap_or(s).to_string()
    }

    // ── NT scalar ──────────────────────────────────────────────────────────

    /// Parses a 14-column NT (blastn) output line using a scalar implementation.
    pub fn parse_line_nt_scalar(line: &str) -> Result<Self> {
        let line = line.trim_end();
        if line.is_empty() {
            return Err(anyhow!("empty line"));
        }
        let mut fields = line.split('\t');

        macro_rules! next {
            ($name:literal) => {
                fields
                    .next()
                    .ok_or_else(|| anyhow!(concat!("missing ", $name, " in NT m8 line")))?
            };
        }
        macro_rules! parse_float {
            ($name:literal) => {{
                let s = next!($name);
                lexical_parse::<f64, _>(s.as_bytes())
                    .map_err(|e| anyhow!(concat!("invalid float ", $name, ": {}"), e))?
            }};
        }
        macro_rules! parse_u64 {
            ($name:literal) => {{
                let s = next!($name);
                lexical_parse::<u64, _>(s.as_bytes())
                    .map_err(|e| anyhow!(concat!("invalid u64 ", $name, ": {}"), e))?
            }};
        }

        let qname = next!("qname").to_string();
        let tname = Self::clean_accession(next!("tname"));
        let pident = parse_float!("pident");
        let alen = parse_u64!("alen");
        let mismatch = parse_u64!("mismatch");
        let gapopen = parse_u64!("gapopen");
        let qstart = parse_u64!("qstart");
        let qend = parse_u64!("qend");
        let tstart = parse_u64!("tstart");
        let tend = parse_u64!("tend");
        let evalue = parse_float!("evalue");
        let bitscore = parse_float!("bitscore");
        let qlen = parse_u64!("qlen");
        let slen = parse_u64!("slen");

        if fields.next().is_some() {
            warn!("Extra columns in NT m8 line (expected 14): {}", line);
        }
        Ok(Self {
            qname,
            tname,
            pident,
            alen,
            mismatch,
            gapopen,
            qstart,
            qend,
            tstart,
            tend,
            evalue,
            bitscore,
            qlen,
            slen,
        })
    }

    // ── NR scalar ──────────────────────────────────────────────────────────

    /// Parses a 12-column NR (blastx) output line using a scalar implementation.
    pub fn parse_line_nr_scalar(line: &str) -> Result<Self> {
        let line = line.trim_end();
        if line.is_empty() {
            return Err(anyhow!("empty line"));
        }
        let mut fields = line.split('\t');

        macro_rules! next {
        ($name:literal) => {
            fields
                .next()
                .ok_or_else(|| anyhow!(concat!("missing ", $name, " in NR m8 line")))?
        };
    }
        macro_rules! parse_float {
        ($name:literal) => {{
            let s = next!($name);
            lexical_parse::<f64, _>(s.as_bytes())
                .map_err(|e| anyhow!(concat!("invalid float ", $name, ": {}"), e))?
        }};
    }
        macro_rules! parse_u64 {
        ($name:literal) => {{
            let s = next!($name);
            lexical_parse::<u64, _>(s.as_bytes())
                .map_err(|e| anyhow!(concat!("invalid u64 ", $name, ": {}"), e))?
        }};
    }

        let qname = next!("qname").to_string();
        let tname = Self::clean_accession(next!("tname"));
        let pident = parse_float!("pident");
        let alen = parse_u64!("alen");
        let mismatch = parse_u64!("mismatch");
        let gapopen = parse_u64!("gapopen");
        let qstart = parse_u64!("qstart");
        let qend = parse_u64!("qend");
        let tstart = parse_u64!("tstart");
        let tend = parse_u64!("tend");
        let evalue = parse_float!("evalue");
        let bitscore = parse_float!("bitscore");

        // Optional trailing qlen/slen (NT outfmt or to_tab_string rewrite)
        let qlen = fields
            .next()
            .and_then(|s| lexical_parse::<u64, _>(s.as_bytes()).ok())
            .unwrap_or(0);
        let slen = fields
            .next()
            .and_then(|s| lexical_parse::<u64, _>(s.as_bytes()).ok())
            .unwrap_or(0);
        if fields.next().is_some() {
            warn!("Extra columns beyond 14 in NR/NT-like m8: {}", line);
        }

        Ok(Self {
            qname,
            tname,
            pident,
            alen,
            mismatch,
            gapopen,
            qstart,
            qend,
            tstart,
            tend,
            evalue,
            bitscore,
            qlen,
            slen,
        })
    }

    // ── shared AVX-512 tab scanner ─────────────────────────────────────────

    /// Collect every tab position in `bytes` using a 64-byte AVX-512 sweep.
    /// Falls back to scalar for the tail (< 64 remaining bytes).
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx512f,avx512bw")]
    unsafe fn collect_tab_positions(bytes: &[u8]) -> Vec<usize> {
        use std::arch::x86_64::__m512i;
        use std::arch::x86_64::*;
        let len = bytes.len();
        let mut tab_pos: Vec<usize> = Vec::with_capacity(16);
        let tab_splat = _mm512_set1_epi8(b'\t' as i8);
        let mut i = 0usize;
        while i + 64 <= len {
            let chunk = _mm512_loadu_si512(bytes.as_ptr().add(i).cast::<__m512i>());
            let mut mask: u64 = _mm512_cmpeq_epi8_mask(chunk, tab_splat);
            while mask != 0 {
                let bit = mask.trailing_zeros() as usize;
                tab_pos.push(i + bit);
                mask &= mask - 1;
            }
            i += 64;
        }
        while i < len {
            if bytes[i] == b'\t' {
                tab_pos.push(i);
            }
            i += 1;
        }
        tab_pos
    }

    // ── NT AVX-512 ─────────────────────────────────────────────────────────

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx512f,avx512bw")]
    unsafe fn parse_line_nt_avx512_inner(line: &str) -> Result<Self> {
        let trimmed = line.trim_end();
        let bytes = trimmed.as_bytes();
        if bytes.is_empty() {
            return Err(anyhow!("empty line"));
        }

        let tab_pos = Self::collect_tab_positions(bytes);
        let len = bytes.len();

        if tab_pos.len() < 13 {
            return Err(anyhow!(
                "NT m8 line has {} tabs, need ≥13 for 14 fields",
                tab_pos.len()
            ));
        }

        macro_rules! field {
            ($n:expr) => {{
                let start = if $n == 0 { 0 } else { tab_pos[$n - 1] + 1 };
                let end = if $n < tab_pos.len() { tab_pos[$n] } else { len };
                &bytes[start..end]
            }};
        }
        macro_rules! parse_u64 {
            ($n:expr, $name:literal) => {
                lexical_parse::<u64, _>(field!($n))
                    .map_err(|e| anyhow!(concat!($name, ": {}"), e))?
            };
        }
        macro_rules! parse_f64 {
            ($n:expr, $name:literal) => {
                lexical_parse::<f64, _>(field!($n))
                    .map_err(|e| anyhow!(concat!($name, ": {}"), e))?
            };
        }

        let qname = std::str::from_utf8(field!(0))
            .map_err(|_| anyhow!("qname not UTF-8"))?
            .to_string();
        let raw = std::str::from_utf8(field!(1)).map_err(|_| anyhow!("tname not UTF-8"))?;
        let tname = Self::clean_accession(raw);

        let pident = parse_f64!(2, "pident");
        let alen = parse_u64!(3, "alen");
        let mismatch = parse_u64!(4, "mismatch");
        let gapopen = parse_u64!(5, "gapopen");
        let qstart = parse_u64!(6, "qstart");
        let qend = parse_u64!(7, "qend");
        let tstart = parse_u64!(8, "tstart");
        let tend = parse_u64!(9, "tend");
        let evalue = parse_f64!(10, "evalue");
        let bitscore = parse_f64!(11, "bitscore");
        let qlen = parse_u64!(12, "qlen");
        let slen = parse_u64!(13, "slen");

        if tab_pos.len() > 13 {
            warn!("Extra columns in NT m8 line (expected 14): {}", trimmed);
        }
        Ok(Self {
            qname,
            tname,
            pident,
            alen,
            mismatch,
            gapopen,
            qstart,
            qend,
            tstart,
            tend,
            evalue,
            bitscore,
            qlen,
            slen,
        })
    }

    #[cfg(target_arch = "x86_64")]
    fn parse_line_nt_avx512(line: &str) -> Result<Self> {
        // Safety: only reachable when SIMD_LEVEL == Avx512, confirmed at startup.
        unsafe { Self::parse_line_nt_avx512_inner(line) }
    }

    // ── NR AVX-512 ─────────────────────────────────────────────────────────

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx512f,avx512bw")]
    unsafe fn parse_line_nr_avx512_inner(line: &str) -> Result<Self> {
        let trimmed = line.trim_end();
        let bytes = trimmed.as_bytes();
        if bytes.is_empty() {
            return Err(anyhow!("empty line"));
        }

        let tab_pos = Self::collect_tab_positions(bytes);
        let len = bytes.len();

        // 11 tabs = 12 fields (required); 13 tabs = 14 fields (optional qlen/slen)
        if tab_pos.len() < 11 {
            return Err(anyhow!(
            "NR m8 line has {} tabs, need ≥11 for 12 fields",
            tab_pos.len()
        ));
        }

        macro_rules! field {
        ($n:expr) => {{
            let start = if $n == 0 { 0 } else { tab_pos[$n - 1] + 1 };
            let end = if $n < tab_pos.len() { tab_pos[$n] } else { len };
            &bytes[start..end]
        }};
    }
        macro_rules! parse_u64 {
        ($n:expr, $name:literal) => {
            lexical_parse::<u64, _>(field!($n))
                .map_err(|e| anyhow!(concat!($name, ": {}"), e))?
        };
    }
        macro_rules! parse_f64 {
        ($n:expr, $name:literal) => {
            lexical_parse::<f64, _>(field!($n))
                .map_err(|e| anyhow!(concat!($name, ": {}"), e))?
        };
    }

        let qname = std::str::from_utf8(field!(0))
            .map_err(|_| anyhow!("qname not UTF-8"))?
            .to_string();
        let raw = std::str::from_utf8(field!(1)).map_err(|_| anyhow!("tname not UTF-8"))?;
        let tname = Self::clean_accession(raw);

        let pident = parse_f64!(2, "pident");
        let alen = parse_u64!(3, "alen");
        let mismatch = parse_u64!(4, "mismatch");
        let gapopen = parse_u64!(5, "gapopen");
        let qstart = parse_u64!(6, "qstart");
        let qend = parse_u64!(7, "qend");
        let tstart = parse_u64!(8, "tstart");
        let tend = parse_u64!(9, "tend");
        let evalue = parse_f64!(10, "evalue");
        let bitscore = parse_f64!(11, "bitscore");

        // Optional trailing qlen/slen (NT outfmt or to_tab_string rewrite)
        let (qlen, slen) = if tab_pos.len() >= 13 {
            (
                lexical_parse::<u64, _>(field!(12)).unwrap_or(0),
                lexical_parse::<u64, _>(field!(13)).unwrap_or(0),
            )
        } else {
            (0, 0)
        };

        if tab_pos.len() > 13 {
            warn!("Extra columns beyond 14 in NR/NT-like m8: {}", trimmed);
        }

        Ok(Self {
            qname,
            tname,
            pident,
            alen,
            mismatch,
            gapopen,
            qstart,
            qend,
            tstart,
            tend,
            evalue,
            bitscore,
            qlen,
            slen,
        })
    }

    #[cfg(target_arch = "x86_64")]
    fn parse_line_nr_avx512(line: &str) -> Result<Self> {
        // Safety: only reachable when SIMD_LEVEL == Avx512, confirmed at startup.
        unsafe { Self::parse_line_nr_avx512_inner(line) }
    }

    // ── public dispatch ────────────────────────────────────────────────────

    /// Parse 14-column NT (blastn) output — dispatches to best available path.
    pub fn parse_line_nt(line: &str) -> Result<Self> {
        PARSE_M8_NT(line)
    }

    /// Parse 12-column NR (blastx) output — dispatches to best available path.
    pub fn parse_line_nr(line: &str) -> Result<Self> {
        PARSE_M8_NR(line)
    }

    pub fn to_tab_string(&self) -> String {
        format!(
            "{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2e}\t{:.1}\t{}\t{}",
            self.qname,
            self.tname,
            self.pident,
            self.alen,
            self.mismatch,
            self.gapopen,
            self.qstart,
            self.qend,
            self.tstart,
            self.tend,
            self.evalue,
            self.bitscore,
            self.qlen,
            self.slen
        )
    }

    /// Dispatch by column count. Use only when the stream may mix 12- and 14-col
    /// (e.g. process_record_pair). Prefer parse_line_nt / parse_line_nr on known paths.
    #[inline]
    pub fn parse_line_auto(line: &str) -> Result<Self> {
        let tabs = line.as_bytes().iter().filter(|&&b| b == b'\t').count();
        if tabs >= 13 {
            Self::parse_line_nt(line)
        } else {
            Self::parse_line_nr(line)
        }
    }
}

static PARSE_M8_NT: Lazy<fn(&str) -> Result<M8Record>> = Lazy::new(|| {
    #[cfg(target_arch = "x86_64")]
    if matches!(*SIMD_LEVEL, SimdLevel::Avx512) {
        debug!("M8 NT parser: using AVX-512 path");
        return M8Record::parse_line_nt_avx512;
    }
    debug!("M8 NT parser: using scalar path");
    M8Record::parse_line_nt_scalar
});

static PARSE_M8_NR: Lazy<fn(&str) -> Result<M8Record>> = Lazy::new(|| {
    #[cfg(target_arch = "x86_64")]
    if matches!(*SIMD_LEVEL, SimdLevel::Avx512) {
        debug!("M8 NR parser: using AVX-512 path");
        return M8Record::parse_line_nr_avx512;
    }
    debug!("M8 NR parser: using scalar path");
    M8Record::parse_line_nr_scalar
});

#[derive(Default)]
pub struct AggBucket {
    pub nonunique_count: u64,
    pub unique_count: u64,
    pub base_count: u64,
    pub sum_percent_identity: f64,
    pub sum_alignment_length: f64,
    pub sum_e_value: f64,
    pub source_count_type: HashSet<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TaxonCount {
    pub tax_id: i32,
    pub tax_level: u8,
    pub genus_taxid: i32,
    pub family_taxid: i32,
    pub count: u64,
    pub nonunique_count: u64,
    pub unique_count: u64,
    pub dcr: f64,
    pub percent_identity: f64,
    pub alignment_length: f64,
    pub e_value: f64,
    pub count_type: String,
    pub base_count: u64,
    pub source_count_type: Option<Vec<String>>,
}

/// Processes a pair of m8 hit and hit summary records and updates the aggregation map.
///
/// # Arguments
///
/// * `m8_bytes`: raw bytes of the m8 alignment record
/// * `hit_bytes`: raw bytes of the corresponding hit summary record
/// * `agg`: shared map of lineage keys to aggregation buckets
/// * `lineage_cache`: cache for validated taxonomic lineages
/// * `duplicate_clusters`: map of cluster information for weighting
/// * `should_keep`: filter for taxonomic lineages to keep
/// * `count_type`: type of database being referenced (e.g., "NT")
/// * `source_count_type`: optional second source type (e.g., "NR")
///
/// # Returns
///
/// Result<()>: success or error
pub fn process_record_pair(
    m8_bytes: &[u8],
    hit_bytes: &[u8],
    agg: &mut AHashMap<Vec<i32>, AggBucket>,
    lineage_cache: &mut AHashMap<(i32, i32), Vec<i32>>,
    lineage_map: &AHashMap<Taxid, Lineage>,
    duplicate_clusters: &DashMap<String, ClusterInfo>,
    should_keep: &dyn Fn(&[i32]) -> bool,
    count_type: &str,
    source_count_type: Option<&str>,
) -> Result<(), anyhow::Error> {
    //   read_id, level, taxid, accession_id, species_taxid, genus_taxid, family_taxid [, source_count_type]
    let hit_str = std::str::from_utf8(hit_bytes)?;
    let hit_fields: Vec<&str> = hit_str.trim_end().split('\t').collect();
    if hit_fields.len() < 7 {
        return Ok(()); // malformed — skip (do not invent data)
    }

    let read_id = hit_fields[0];
    // level may be 1 or -1; do NOT require level > 0
    let level: i32 = hit_fields[1].parse().unwrap_or(-1);
    let hit_taxid: i32 = hit_fields[2].parse().unwrap_or(-1);


    // Prefer explicit arg; else column 8 from merge (source_count_type)
    let src: Option<&str> = source_count_type.or_else(|| {
        hit_fields
            .get(7)
            .map(|s| s.trim())
            .filter(|s| !s.is_empty())
    });

    let m8_str = std::str::from_utf8(m8_bytes)?;
    let m8 = M8Record::parse_line_auto(m8_str)?;

    let mut alen = m8.alen as f64;
    let pident = m8.pident;
    let mut ev = m8.evalue;
    if ev <= MIN_NORMAL_POSITIVE_DOUBLE {
        ev = MIN_NORMAL_POSITIVE_DOUBLE;
    }
    let ev_log10 = ev.log10();

    // only for merged_NT_NR + source NR
    if count_type == "merged_NT_NR" && src == Some("NR") {
        alen *= 3.0;
    }

    let cache_key = (hit_taxid, level);
    let cleaned = if let Some(cached) = lineage_cache.get(&cache_key) {
        cached.clone()
    } else {
        let raw = lineage_map.get(&hit_taxid).copied().unwrap_or([-100, -200, -300]);
        let cleaned = validate_taxid_lineage(&raw, hit_taxid, level);
        lineage_cache.insert(cache_key, cleaned.clone());
        cleaned
    };

    if !should_keep(&cleaned) {
        return Ok(());
    }

    // Resolve pair-level metadata without changing the mate-specific hit ID.
    // Exact keys take precedence; remove at most one terminal mate suffix.
    let cluster_size = if let Some(entry) = duplicate_clusters.get(read_id) {
        entry.value().size
    } else {
        let base_id = read_id
            .strip_suffix("/1")
            .or_else(|| read_id.strip_suffix("/2"));
        match base_id {
            Some(base_id) => duplicate_clusters
                .get(base_id)
                .map(|entry| entry.value().size)
                .ok_or_else(|| anyhow!(
                    "process_record_pair({}): duplicate cluster missing for hit '{}' (also tried base key '{}')",
                    count_type, read_id, base_id
                ))?,
            None => return Err(anyhow!(
                "process_record_pair({}): duplicate cluster missing for hit '{}'",
                count_type, read_id
            )),
        }
    };

    let mut agg_key = cleaned;
    while !agg_key.is_empty() {
        let bucket = agg.entry(agg_key.clone()).or_default();

        bucket.nonunique_count += cluster_size;
        bucket.unique_count += 1;
        bucket.base_count += (m8.alen as u64) * cluster_size;
        bucket.sum_percent_identity += pident;
        bucket.sum_alignment_length += alen;
        bucket.sum_e_value += ev_log10;

        if let Some(s) = src {
            bucket.source_count_type.insert(s.to_string());
        }

        agg_key = agg_key[1..].to_vec();
    }

    Ok(())
}

/// Merges multiple aggregation maps into a single one.
///
/// # Arguments
///
/// * `parts`: a vector of aggregation maps to merge
///
/// # Returns
///
/// AHashMap<Vec<i32>, AggBucket>: the merged aggregation map
pub fn merge_aggregations(
    parts: Vec<AHashMap<Vec<i32>, AggBucket>>,
) -> AHashMap<Vec<i32>, AggBucket> {
    let mut merged = AHashMap::new();
    for part in parts {
        for (k, b) in part {
            let e: &mut AggBucket = merged.entry(k).or_default();

            e.nonunique_count += b.nonunique_count;
            e.unique_count += b.unique_count;
            e.base_count += b.base_count;
            e.sum_percent_identity += b.sum_percent_identity;
            e.sum_alignment_length += b.sum_alignment_length;
            e.sum_e_value += b.sum_e_value;

            if !b.source_count_type.is_empty() {
                e.source_count_type.extend(b.source_count_type);
            }
        }
    }
    merged
}

/// Converts an aggregation map into a list of TaxonCount structures.
///
/// # Arguments
///
/// * `agg`: the aggregation map to convert
/// * `count_type`: the database type for the counts
///
/// # Returns
///
/// Vec<TaxonCount>: the list of generated taxon count records
pub fn build_taxon_counts_list(
    agg: AHashMap<Vec<i32>, AggBucket>,
    count_type: &str,
) -> Vec<TaxonCount> {
    let mut rows = Vec::with_capacity(agg.len());
    for (agg_key, bucket) in agg {
        if bucket.unique_count == 0 {
            continue;
        }

        let len_key = agg_key.len();
        let tax_level = (3 - len_key + 1) as u8; // exact Python: species=1, genus=2, family=3

        let genus_taxid = if tax_level <= 2 {
            agg_key[2 - tax_level as usize]
        } else {
            -200
        };
        let family_taxid = if tax_level <= 3 {
            agg_key[3 - tax_level as usize]
        } else {
            -300
        };

        let count = if READ_COUNTING_MODE == ReadCountingMode::CountAll {
            bucket.nonunique_count
        } else {
            bucket.unique_count
        };

        let source_vec = if bucket.source_count_type.is_empty() {
            None
        } else {
            let mut v: Vec<_> = bucket.source_count_type.into_iter().collect();
            v.sort_unstable();
            Some(v)
        };

        rows.push(TaxonCount {
            tax_id: agg_key[0],
            tax_level,
            genus_taxid,
            family_taxid,
            count,
            nonunique_count: bucket.nonunique_count,
            unique_count: bucket.unique_count,
            dcr: bucket.nonunique_count as f64 / bucket.unique_count as f64,
            percent_identity: bucket.sum_percent_identity / bucket.unique_count as f64,
            alignment_length: bucket.sum_alignment_length / bucket.unique_count as f64,
            e_value: bucket.sum_e_value / bucket.unique_count as f64,
            count_type: count_type.to_string(),
            base_count: bucket.base_count,
            source_count_type: source_vec,
        });
    }
    rows
}
// *******************
// Taxonomy helper functions based on m8 records
// *******************

/// Build a negative taxid for “no-specific-call” at a given level.
///  -100 * level (level 1=species -100, 2=genus -200, 3=family -300)
#[allow(dead_code)]
fn negative_taxid(level: u8) -> i64 {
    -100 * (level as i64)
}


/// Extract the read ID from a BLAST m8 line.
///
/// # Arguments
///
/// * `line`: the m8 line string
///
/// # Returns
///
/// Option<&str>: the extracted read ID if found
pub fn read_id_from_m8_line(line: &str) -> Option<&str> {
    let read_id = line.split('\t').next()?;
    if read_id.is_empty() {
        None
    } else {
        Some(read_id)
    }
}

/// Assigns a read ID to a specific shard for concurrent processing.
///
/// # Arguments
///
/// * `read_id`: the read ID string
/// * `workers`: total number of workers/shards
///
/// # Returns
///
/// usize: the assigned shard index
pub fn shard_for_read_id(read_id: &str, workers: usize) -> usize {
    let workers = workers.max(1);
    let state = AHashState::with_seeds(0, 1, 2, 3);
    let mut hasher = state.build_hasher();
    read_id.hash(&mut hasher);
    (hasher.finish() as usize) % workers
}

/// Sorts an BLAST m8 format byte stream by read ID (first column) using GNU sort.
/// RAM-first via choose_temp_dir, falls back to NVMe scratch.
/// Guarantees consecutive lines per read ID. Never drops data.
///
/// # Arguments
///
/// * `config`: the run configuration
/// * `input_stream`: stream of unsorted m8 records
/// * `db_type`: database type (e.g., "nt", "nr") for tagging
///
/// # Returns
///
/// Result containing the sorted m8 record stream
pub async fn sort_m8_by_read_id(
    config: Arc<RunConfig>,
    input_stream: ReceiverStream<ParseOutput>,
    db_type: &str,
) -> Result<ReceiverStream<ParseOutput>, PipelineError> {
    let tag = format!("sort_m8_{}", db_type);
    let estimated_bytes = (config.input_size * 4).max(1_000_000_000);

    let temp_dir = choose_temp_dir(
        estimated_bytes,
        &config.ram_temp_dir,
        &config.args.nvme_scratch,
        4,
        false,
    )
        .await?;

    let unsorted_path = temp_dir.path().join(format!("{}_unsorted.m8", db_type));
    let sorted_path = temp_dir
        .path()
        .join(format!("{}_sorted_by_read.m8", db_type));

    info!(
        "[{}] Starting m8 sort (est {} bytes) using RAM/NVMe scratch",
        tag, estimated_bytes
    );

    // 1) Write the stream to disk and wait for the file to be fully closed.
    let write_task = write_byte_stream_to_file(
        &unsorted_path,
        input_stream,
        config.clone(),
        StreamDataType::JustBytes,
        &tag,
        true,
    )
        .await
        .map_err(|e| PipelineError::IOError(e.to_string()))?;

    write_task
        .await
        .map_err(|e| PipelineError::Other(anyhow!("{} writer task panicked: {}", tag, e)))?
        .map_err(|e| PipelineError::IOError(format!("{} writer task failed: {}", tag, e)))?;

    let unsorted_meta = tokio::fs::metadata(&unsorted_path)
        .await
        .map_err(|e| PipelineError::IOError(e.to_string()))?;
    if unsorted_meta.len() == 0 {
        return Err(PipelineError::Other(anyhow!(
            "[{}] unsorted m8 is empty after write",
            tag
        )));
    }

    let sort_buffer = if config.available_ram > 256 * 1024 * 1024 * 1024 {
        "32G"
    } else {
        "8G"
    };

    // 2) GNU sort on the complete file.
    let sort_config = crate::utils::command::sort::SortConfig {
        key: "-k1,1".to_string(),
        parallel: None,
        buffer_size: Some(sort_buffer.to_string()),
        temp_dir: Some(temp_dir.path().to_string_lossy().into_owned()),
        output: Some(sorted_path.to_string_lossy().into_owned()),
        extra_fields: HashMap::new(),
        input: Some(unsorted_path.to_string_lossy().into_owned()),
    };

    let sort_args = generate_cli(crate::config::defs::SORT_TAG, &config, Some(&sort_config))
        .map_err(|e| PipelineError::ToolExecution {
            tool: crate::config::defs::SORT_TAG.to_string(),
            error: e.to_string(),
        })?;

    info!("[{}] GNU sort args: {:?}", tag, sort_args);

    let (mut sort_child, sort_err_task) = spawn_cmd(
        config.clone(),
        crate::config::defs::SORT_TAG,
        sort_args,
        config.args.verbose,
        None,
    )
        .await
        .map_err(|e| PipelineError::ToolExecution {
            tool: crate::config::defs::SORT_TAG.to_string(),
            error: e.to_string(),
        })?;

    let status = sort_child
        .wait()
        .await
        .map_err(|e| PipelineError::ToolExecution {
            tool: crate::config::defs::SORT_TAG.to_string(),
            error: e.to_string(),
        })?;

    if !status.success() {
        let _ = sort_err_task.await;
        return Err(PipelineError::ToolExecution {
            tool: crate::config::defs::SORT_TAG.to_string(),
            error: format!("GNU sort exited with {:?}", status.code()),
        });
    }

    sort_err_task
        .await
        .map_err(|e| PipelineError::Other(anyhow!("sort stderr task panicked: {}", e)))?
        .map_err(|e| PipelineError::Other(anyhow!("sort stderr task failed: {}", e)))?;

    let sorted_meta = tokio::fs::metadata(&sorted_path)
        .await
        .map_err(|e| PipelineError::IOError(e.to_string()))?;
    if sorted_meta.len() == 0 {
        return Err(PipelineError::Other(anyhow!(
            "[{}] GNU sort produced an empty file",
            tag
        )));
    }

    info!(
        "[{}] m8 sort completed → {} ({} bytes)",
        tag,
        sorted_path.display(),
        sorted_meta.len()
    );

    // 3) Stream the sorted file back.
    // Hold TempDir in the relay task so paths stay valid until the consumer drains.
    let sorted_file = TokioFile::open(&sorted_path)
        .await
        .map_err(|e| PipelineError::IOError(e.to_string()))?;

    let rx = parse_lines(sorted_file, &config, StreamDataType::JustBytes)
        .await
        .map_err(|e| PipelineError::Other(e.into()))?;

    let (out_tx, out_rx) = mpsc::channel(config.base_buffer_size * 8);
    tokio::spawn(async move {
        let _keep_alive = temp_dir;
        let mut stream = ReceiverStream::new(rx);
        while let Some(item) = stream.next().await {
            if out_tx.send(item).await.is_err() {
                break;
            }
        }
        // temp_dir dropped here after stream ends or consumer disconnects
        Ok::<(), anyhow::Error>(())
    });

    Ok(ReceiverStream::new(out_rx))
}

/// Calls taxonomic hits from a sorted m8 stream.
///
/// # Arguments
///
/// * `config`: the run configuration
/// * `m8_input`: stream of m8 records sorted by read ID
/// * `sample_base_buf`: base path for the sample
/// * `lineage_map`: map of taxids to lineages
/// * `acc2taxid_map`: map of accessions to taxids
/// * `should_keep_filter`: filter for taxids to keep
/// * `min_aln_len`: minimum alignment length to consider a hit
/// * `concurrency`: number of concurrent workers
/// * `tag`: tag for logging
///
/// # Returns
///
/// Result containing:
/// - stream of top m8 hits per read
/// - stream of hit summary records
/// - vector of cleanup tasks
/// - vector of cleanup receivers
pub async fn call_hits_m8(
    config: Arc<RunConfig>,
    mut m8_input: ReceiverStream<ParseOutput>, // MUST be sorted by read ID
    sample_base_buf: PathBuf,
    lineage_map: Arc<AHashMap<Taxid, Lineage>>,
    acc2taxid_map: Arc<Map<Vec<u8>>>,
    should_keep_filter: Arc<impl Fn(&[i32]) -> bool + Send + Sync + 'static>,
    min_aln_len: u64,
    concurrency: usize,
    tag: String,
) -> Result<
    (
        ReceiverStream<ReducedRead>, // paired dedup m8 + hitsummary
        Vec<tokio::task::JoinHandle<Result<()>>>,
        Vec<oneshot::Receiver<Result<()>>>,
    ),
    PipelineError,
> {
    let worker_count = concurrency.max(1);
    let mut cleanup_tasks: Vec<tokio::task::JoinHandle<Result<()>>> = Vec::new();
    let cleanup_receivers: Vec<oneshot::Receiver<Result<()>>> = Vec::new();

    info!(
        "[call_hits_m8:{}] STARTING STREAMING VERSION — workers={}, min_aln_len={} (ReducedRead pairs)",
        tag, worker_count, min_aln_len
    );

    // Single channel: association never leaves the struct.
    let (pair_tx, mut pair_rx) =
        mpsc::channel::<ReducedRead>(config.base_buffer_size * 256);

    #[derive(Debug)]
    enum WorkerMsgLocal {
        ProcessRead {
            read_id: String,
            hits: Vec<M8Record>,
        },
        Flush,
    }

    let mut worker_txs: Vec<mpsc::Sender<WorkerMsgLocal>> = Vec::with_capacity(worker_count);
    let seq_counter = Arc::new(std::sync::atomic::AtomicU64::new(0));

    for worker_idx in 0..worker_count {
        let (worker_tx, mut worker_rx) =
            mpsc::channel::<WorkerMsgLocal>(config.base_buffer_size * 16);
        worker_txs.push(worker_tx);

        let lineage_map = lineage_map.clone();
        let acc2taxid_map = acc2taxid_map.clone();
        let should_keep_filter = should_keep_filter.clone();
        let pair_tx = pair_tx.clone();
        let seq_counter = seq_counter.clone();
        let worker_tag = tag.clone();

        let worker_handle = tokio::spawn(async move {
            debug!(
                "[call_hits_m8:{}] worker {} started",
                worker_tag, worker_idx
            );

            while let Some(msg) = worker_rx.recv().await {
                match msg {
                    WorkerMsgLocal::ProcessRead { read_id, hits } => {
                        let log_misses = worker_tag == "nr";
                        let seq = seq_counter
                            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);

                        if let Some(mut reduced) = summarize_m8_hits(
                            seq,
                            read_id,
                            &hits,
                            &lineage_map,
                            &acc2taxid_map,
                            &*should_keep_filter,
                            min_aln_len,
                            log_misses,
                        ) {
                            reduced.seq = seq;
                            pair_tx
                                .send(reduced)
                                .await
                                .map_err(|e| {
                                    anyhow!("ReducedRead output channel closed: {}", e)
                                })?;
                        }
                    }
                    WorkerMsgLocal::Flush => break,
                }
            }

            Ok::<(), anyhow::Error>(())
        });

        cleanup_tasks.push(worker_handle);
    }

    // Coordinator must not hold pair_tx (channel closes when workers finish).
    drop(pair_tx);

    let coordinator_tag = tag.clone();
    let coordinator_handle = tokio::spawn(async move {
        let mut current_read_id: Option<String> = None;
        let mut current_hits: Vec<M8Record> = Vec::with_capacity(32);
        let mut total_lines = 0u64;
        let mut total_reads = 0u64;

        #[cfg(debug_assertions)]
        let mut last_seen_read_id: Option<String> = None;

        while let Some(item) = m8_input.next().await {
            let bytes = match item.to_bytes() {
                Ok(b) => b,
                Err(_) => continue,
            };

            let line_str = match std::str::from_utf8(&bytes) {
                Ok(s) => s.trim_end(),
                Err(_) => continue,
            };

            if line_str.is_empty() || line_str.starts_with('#') {
                continue;
            }

            total_lines += 1;

            let read_id = match read_id_from_m8_line(line_str) {
                Some(r) => r.to_string(),
                None => continue,
            };

            let rec = match M8Record::parse_line_nr(line_str) {
                Ok(r) => r,
                Err(_) => continue,
            };

            #[cfg(debug_assertions)]
            {
                if let Some(prev) = &last_seen_read_id {
                    if prev > &read_id {
                        warn!(
                            "[call_hits_m8:{}] read IDs appear to go backwards: prev={} current={}",
                            coordinator_tag, prev, read_id
                        );
                    }
                }
                last_seen_read_id = Some(read_id.clone());
            }

            if current_read_id.as_deref() != Some(&read_id) && !current_hits.is_empty() {
                let prev_read_id = current_read_id.take().unwrap();
                let shard = shard_for_read_id(&prev_read_id, worker_count);

                worker_txs[shard]
                    .send(WorkerMsgLocal::ProcessRead {
                        read_id: prev_read_id,
                        hits: std::mem::take(&mut current_hits),
                    })
                    .await
                    .map_err(|e| {
                        anyhow!("failed to dispatch completed read to worker: {}", e)
                    })?;

                total_reads += 1;
            }

            if current_read_id.is_none() {
                current_read_id = Some(read_id.clone());
            }

            current_hits.push(rec);
        }

        if let Some(read_id) = current_read_id {
            if !current_hits.is_empty() {
                let shard = shard_for_read_id(&read_id, worker_count);

                worker_txs[shard]
                    .send(WorkerMsgLocal::ProcessRead {
                        read_id,
                        hits: current_hits,
                    })
                    .await
                    .map_err(|e| {
                        anyhow!("failed to dispatch final read to worker: {}", e)
                    })?;

                total_reads += 1;
            }
        }

        for tx in worker_txs.iter() {
            tx.send(WorkerMsgLocal::Flush)
                .await
                .map_err(|e| anyhow!("failed to flush worker: {}", e))?;
        }

        info!(
            "[call_hits_m8:{}] coordinator done — lines={}, reads_dispatched={}",
            coordinator_tag, total_lines, total_reads
        );

        if total_lines == 0 {
            return Err(anyhow!(
                "[call_hits_m8:{}] coordinator saw zero input lines; upstream sort/stream wiring is wrong",
                coordinator_tag
            ));
        }

        Ok::<(), anyhow::Error>(())
    });

    cleanup_tasks.push(coordinator_handle);

    // Tee: main consumer + file writer share the same ReducedRead order.
    let (main_tx, main_rx) =
        mpsc::channel::<ReducedRead>(config.base_buffer_size * 256);
    let (file_tx, mut file_rx) =
        mpsc::channel::<ReducedRead>(config.base_buffer_size * 256);

    let tee_tag = tag.clone();
    let tee_handle = tokio::spawn(async move {
        let mut n = 0u64;
        while let Some(item) = pair_rx.recv().await {
            n += 1;
            if main_tx.send(item.clone()).await.is_err() {
                // Downstream closed — still drain into files so we don't lose audit trails.
                let _ = file_tx.send(item).await;
                while let Some(rest) = pair_rx.recv().await {
                    n += 1;
                    let _ = file_tx.send(rest).await;
                }
                break;
            }
            if file_tx.send(item).await.is_err() {
                warn!(
                    "[call_hits_m8:{}] file tee closed after {} pairs; continuing main only",
                    tee_tag, n
                );
                while let Some(rest) = pair_rx.recv().await {
                    n += 1;
                    if main_tx.send(rest).await.is_err() {
                        break;
                    }
                }
                break;
            }
        }
        info!("[call_hits_m8:{}] tee finished — {} ReducedRead pairs", tee_tag, n);
        Ok::<(), anyhow::Error>(())
    });
    cleanup_tasks.push(tee_handle);

    // Both files written from the same struct → identical line counts and order.
    let dedup_path = config.out_dir.join(rename_file_path(
        &sample_base_buf,
        None,
        Some(&format!("{}.dedup.m8", tag)),
        "_",
    ));
    let summary_path = config.out_dir.join(rename_file_path(
        &sample_base_buf,
        None,
        Some(&format!("{}.hitsummary.tab", tag)),
        "_",
    ));
    let write_tag = tag.clone();

    let file_write_handle = tokio::spawn(async move {
        use tokio::io::AsyncWriteExt;

        let dedup_file = tokio::fs::File::create(&dedup_path)
            .await
            .map_err(|e| anyhow!("create {}: {}", dedup_path.display(), e))?;
        let summary_file = tokio::fs::File::create(&summary_path)
            .await
            .map_err(|e| anyhow!("create {}: {}", summary_path.display(), e))?;

        let mut dedup_w = tokio::io::BufWriter::with_capacity(8 << 20, dedup_file);
        let mut summary_w = tokio::io::BufWriter::with_capacity(8 << 20, summary_file);

        let mut n = 0u64;
        while let Some(r) = file_rx.recv().await {
            // summarize_m8_hits already embeds trailing '\n' in both buffers
            dedup_w
                .write_all(&r.dedup)
                .await
                .map_err(|e| anyhow!("write dedup.m8: {}", e))?;
            summary_w
                .write_all(&r.summary)
                .await
                .map_err(|e| anyhow!("write summary.txt: {}", e))?;
            n += 1;
        }

        dedup_w
            .flush()
            .await
            .map_err(|e| anyhow!("flush dedup.m8: {}", e))?;
        summary_w
            .flush()
            .await
            .map_err(|e| anyhow!("flush summary.txt: {}", e))?;

        info!(
            "[call_hits_m8:{}] wrote {} paired lines → {} and {}",
            write_tag,
            n,
            dedup_path.display(),
            summary_path.display()
        );
        Ok::<(), anyhow::Error>(())
    });
    cleanup_tasks.push(file_write_handle);

    info!(
        "[call_hits_m8:{}] wiring complete — ReducedRead stream ready",
        tag
    );

    Ok((
        ReceiverStream::new(main_rx),
        cleanup_tasks,
        cleanup_receivers,
    ))
}

/// Summarizes BLAST m8 hits for a single read into a ReducedRead structure.
///
/// # Arguments
///
/// * `seq`: sequence number of the read
/// * `read_id`: the read ID string
/// * `hits`: a slice of m8 records for the read
/// * `lineage_map`: map of taxids to taxonomic lineages
/// * `acc2taxid_map`: map of accessions to taxids
/// * `should_keep_filter`: filter for taxonomic lineages to keep
/// * `min_aln_len`: minimum alignment length to consider a hit
///
/// # Returns
///
/// Option<ReducedRead>: the summarized read info, or None if no hits pass filters
/// Python `call_hit_level_v2`: species-level majority only.
/// Returns (level, taxid, best_accession).
/// level is always 1 on success, -1 on empty.
/// Python `call_hit_level_v2`: species-level majority only.
/// Returns `(level, taxid, best_accession)`.
/// `level` is always `1` on success, `-1` when there are no species hits.
fn call_hit_level_v2(
    species_hits: &AHashMap<i32, Vec<String>>,
    taxid_order: &[i32],
) -> (i32, i32, Option<String>) {
    let mut max_match = 0usize;
    let mut taxid_candidates: Vec<i32> = Vec::new();

    for &taxid in taxid_order {
        let n = species_hits.get(&taxid).map(|v| v.len()).unwrap_or(0);
        if n > max_match {
            taxid_candidates.clear();
            taxid_candidates.push(taxid);
            max_match = n;
        } else if n == max_match && max_match > 0 {
            taxid_candidates.push(taxid);
        }
    }

    if max_match == 0 {
        return (-1, -1, None);
    }

    let selected_taxid = if taxid_candidates.len() == 1 {
        taxid_candidates[0]
    } else {
        let mut rng = rand::rngs::StdRng::seed_from_u64(4);
        *taxid_candidates
            .choose(&mut rng)
            .unwrap_or(&taxid_candidates[0])
    };

    // most_frequent_accession unchanged (list order is already hit order)
    let accession_list = species_hits
        .get(&selected_taxid)
        .map(|v| v.as_slice())
        .unwrap_or(&[]);

    let mut best_accession: Option<String> = None;
    let mut best_count = 0usize;
    let mut seen: AHashMap<&str, usize> = AHashMap::new();
    for a in accession_list {
        let c = seen.entry(a.as_str()).and_modify(|x| *x += 1).or_insert(1);
        if *c > best_count {
            best_count = *c;
            best_accession = Some(a.clone());
        }
    }

    (1, selected_taxid, best_accession)
}

/// Port of Python `_call_hits_m8_work` hit-calling for one read's hits.
///
/// - Only best-bitscore (and exact ties) participate
/// - Level / taxid / accession from `call_hit_level_v2` (species majority)
/// - Summary lineage from the chosen accession
/// - Dedup m8 = best-bitscore row whose accession matches the choice
pub fn summarize_m8_hits<F>(
    seq: u64,
    read_id: String,
    hits: &[M8Record],
    lineage_map: &AHashMap<Taxid, Lineage>,
    acc2taxid_map: &Map<Vec<u8>>,
    should_keep_filter: &F,
    min_aln_len: u64,
    log_misses: bool,
) -> Option<ReducedRead>
where
    F: Fn(&[i32]) -> bool + Send + Sync,
{
    // ── 1. Resolve accession → taxid → lineage; drop short / unknown ──────
    let mut resolved: Vec<(&M8Record, i32, Lineage)> = Vec::with_capacity(hits.len().min(64));

    for hit in hits {
        if hit.alen < min_aln_len {
            continue;
        }

        let taxid_u64 = match acc2taxid_map.get(hit.tname.as_bytes()) {
            Some(t) => t,
            None => {
                if log_misses {
                    static LOGGED: AtomicU64 = AtomicU64::new(0);
                    if LOGGED.fetch_add(1, Ordering::Relaxed) < 20 {
                        warn!(
                            "[summarize_m8_hits] acc2taxid miss: q={} t={:?}",
                            hit.qname, hit.tname
                        );
                    }
                }
                continue;
            }
        };

        let taxid = taxid_u64 as i32;
        if taxid <= 0 {
            continue;
        }

        let lineage = lineage_map
            .get(&taxid)
            .cloned()
            .unwrap_or([-100i32, -200, -300]);

        resolved.push((hit, taxid, lineage));
    }

    if resolved.is_empty() {
        return None;
    }

    // ── 2. Best bitscore only (Python restarts accumulate on higher score) ─
    let max_bitscore = resolved
        .iter()
        .map(|(h, _, _)| h.bitscore)
        .fold(f64::NEG_INFINITY, f64::max);

    let best_hits: Vec<(&M8Record, i32, Lineage)> = resolved
        .into_iter()
        .filter(|(h, _, _)| (h.bitscore - max_bitscore).abs() < 1e-12)
        .collect();

    // ── 3. Species-level taxid → [accession, ...] (skip negative species) ─
    // In summarize_m8_hits, when building species_hits:
    let mut species_hits: AHashMap<i32, Vec<String>> = AHashMap::new();
    let mut taxid_order: Vec<i32> = Vec::new(); // first-seen order

    for (hit, _taxid, lineage) in &best_hits {
        let species_taxid = lineage[0];
        if species_taxid < 0 {
            continue;
        }
        use std::collections::hash_map::Entry;
        match species_hits.entry(species_taxid) {
            Entry::Vacant(v) => {
                taxid_order.push(species_taxid);
                v.insert(vec![hit.tname.clone()]);
            }
            Entry::Occupied(mut o) => {
                o.get_mut().push(hit.tname.clone());
            }
        }
    }



    // ── 4. call_hit_level_v2 ──────────────────────────────────────────────
    let (hit_level, hit_taxid, best_accession) =
        call_hit_level_v2(&species_hits, &taxid_order);

    if hit_level < 0 {
        return None;
    }
    let best_accession = match best_accession {
        Some(a) => a,
        None => return None,
    };

    if hit_taxid > 0 && !should_keep_filter(&[hit_taxid]) {
        return None;
    }

    // ── 5. Lineage columns from chosen accession (Python get_lineage) ─────
    let (species_taxid, genus_taxid, family_taxid) = {
        let t = acc2taxid_map
            .get(best_accession.as_bytes())
            .map(|x| x as i32)
            .unwrap_or(-1);
        if t > 0 {
            let lin = lineage_map.get(&t).cloned().unwrap_or([-100i32, -200, -300]);
            (lin[0], lin[1], lin[2])
        } else {
            (-1, -1, -1)
        }
    };

    // ── 6. Dedup m8: best-bitscore row with tname == best_accession ───────
    let m8_src = best_hits
        .iter()
        .find(|(h, _, _)| h.tname == best_accession)
        .map(|(h, _, _)| *h)
        .or_else(|| best_hits.first().map(|(h, _, _)| *h))?;

    let dedup_line = format!(
        "{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3e}\t{:.3}\n",
        m8_src.qname,
        m8_src.tname,
        m8_src.pident,
        m8_src.alen,
        m8_src.mismatch,
        m8_src.gapopen,
        m8_src.qstart,
        m8_src.qend,
        m8_src.tstart,
        m8_src.tend,
        m8_src.evalue,
        m8_src.bitscore
    )
        .into_bytes();

    // ── 7. HitSummary 7-col ───────────────────────────────────────────────
    let summary_line = format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        read_id,
        hit_level,
        hit_taxid,
        best_accession,
        species_taxid,
        genus_taxid,
        family_taxid
    )
        .into_bytes();

    Some(ReducedRead {
        seq,
        dedup: dedup_line,
        summary: summary_line,
        accession: best_accession,
    })
}

/// Parses a batch of summary records from raw bytes.
///
/// # Arguments
///
/// * `batch`: raw bytes containing summary lines
///
/// # Returns
///
/// Vec<Vec<u8>>: a vector of parsed summary line bytes
pub fn parse_summary_batch(batch: Vec<u8>) -> Vec<Vec<u8>> {
    batch
        .par_split(|&b| b == b'\n')
        .filter(|line: &&[u8]| !line.is_empty() && line[0] != b'#')
        .flat_map(|line: &[u8]| vec![line.to_vec()])
        .collect()
}

/// Parses a batch of m8 metrics from raw bytes.
///
/// # Arguments
///
/// * `batch`: raw bytes containing m8 metric lines
///
/// # Returns
///
/// Vec<Vec<u8>>: a vector of parsed metric line bytes
pub fn parse_m8_metrics_batch(batch: Vec<u8>) -> Vec<Vec<u8>> {
    batch
        .par_split(|&b| b == b'\n')
        .filter(|line: &&[u8]| !line.is_empty() && line[0] != b'#')
        .flat_map(|line: &[u8]| vec![line.to_vec()])
        .collect()
}

/// Parses a batch of m8 accession mappings from raw bytes.
///
/// # Arguments
///
/// * `batch`: raw bytes containing m8 records
///
/// # Returns
///
/// Vec<Vec<u8>>: a vector of (read_id, accession) line bytes
pub fn parse_m8_acc_batch(batch: Vec<u8>) -> Vec<Vec<u8>> {
    batch
        .par_split(|&b| b == b'\n')
        .filter(|line: &&[u8]| !line.is_empty() && line[0] != b'#')
        .flat_map(|line_bytes: &[u8]| {
            // Strip trailing whitespace in bytes — no UTF-8 conversion needed
            let line_bytes = match line_bytes.iter().rposition(|&b| b > b' ') {
                Some(last) => &line_bytes[..=last],
                None => return vec![],
            };

            // Find the first tab → field 0 is read_id, field 1 starts after it
            let tab1 = match memchr(b'\t', line_bytes) {
                Some(pos) => pos,
                None => return vec![],
            };
            let read_id = &line_bytes[..tab1];

            // Find the second tab (or use end of line) → field 1 is accession
            let rest = &line_bytes[tab1 + 1..];
            let accession = match memchr(b'\t', rest) {
                Some(pos) => &rest[..pos],
                None => rest,
            };

            if read_id.is_empty() || accession.is_empty() {
                return vec![];
            }

            let mut out = Vec::with_capacity(read_id.len() + accession.len() + 2);
            out.extend_from_slice(read_id);
            out.push(b'\t');
            out.extend_from_slice(accession);
            out.push(b'\n');
            vec![out]
        })
        .collect()
}

#[allow(dead_code)]
/// Extracts the read ID and taxid from a hit summary line.
///
/// # Arguments
///
/// * `line`: the hit summary line string
///
/// # Returns
///
/// Option<(String, i32)>: the extracted read ID and taxid if found
fn parse_read_taxid_from_hitsummary(line: &str) -> Option<(String, i32)> {
    let parts: Vec<&str> = line.split('\t').collect();
    if parts.len() >= 3 {
        Some((parts[0].to_string(), parts[2].parse().ok()?))
    } else {
        None
    }
}

/// Generates taxonomic count JSON records from an m8 and hit summary stream.
///
/// # Arguments
///
/// * `m8_stream_rx`: receiver for m8 record stream
/// * `hit_summary_stream_rx`: receiver for hit summary record stream
/// * `db_type`: database type (e.g., "NT")
/// * `lineage_map`: map of taxids to taxonomic lineages
/// * `should_keep_filter`: filter for lineages to keep
/// * `duplicate_clusters`: map of cluster information for duplicate weighting
/// * `output_tx`: sender for the generated JSON count records
/// * `concurrency`: number of concurrent workers
/// * `batch_size_lines`: number of lines per processing batch
///
/// # Returns
///
/// Result<()>: success or error
pub async fn generate_taxon_count_json_from_m8(
    m8_stream_rx: ReceiverStream<ParseOutput>,
    hit_summary_stream_rx: ReceiverStream<ParseOutput>,
    db_type: &str,
    lineage_map: Arc<AHashMap<Taxid, Lineage>>,
    should_keep_filter: Arc<impl Fn(&[i32]) -> bool + Send + Sync + 'static>,
    duplicate_clusters: Arc<DashMap<String, ClusterInfo>>,
    output_tx: mpsc::UnboundedSender<ParseOutput>,
    _concurrency: usize,      // call-site compat; global agg is sequential
    _batch_size_lines: usize, // call-site compat
) -> Result<()> {
    generate_taxon_count_json_from_m8_impl(m8_stream_rx, hit_summary_stream_rx, db_type, lineage_map, should_keep_filter, duplicate_clusters, output_tx, _concurrency, _batch_size_lines, false).await
}

pub async fn generate_short_read_refined_taxon_counts(
    m8_stream_rx: ReceiverStream<ParseOutput>,
    hit_summary_stream_rx: ReceiverStream<ParseOutput>,
    db_type: &str,
    lineage_map: Arc<AHashMap<Taxid, Lineage>>,
    should_keep_filter: Arc<impl Fn(&[i32]) -> bool + Send + Sync + 'static>,
    duplicate_clusters: Arc<DashMap<String, ClusterInfo>>,
    output_tx: mpsc::UnboundedSender<ParseOutput>,
    _concurrency: usize,      // call-site compat; global agg is sequential
    _batch_size_lines: usize, // call-site compat
) -> Result<()> {
    generate_taxon_count_json_from_m8_impl(m8_stream_rx, hit_summary_stream_rx, db_type, lineage_map, should_keep_filter, duplicate_clusters, output_tx, _concurrency, _batch_size_lines, true).await
}

async fn generate_taxon_count_json_from_m8_impl(
    mut m8_stream_rx: ReceiverStream<ParseOutput>,
    mut hit_summary_stream_rx: ReceiverStream<ParseOutput>,
    db_type: &str,
    lineage_map: Arc<AHashMap<Taxid, Lineage>>,
    should_keep_filter: Arc<impl Fn(&[i32]) -> bool + Send + Sync + 'static>,
    duplicate_clusters: Arc<DashMap<String, ClusterInfo>>,
    output_tx: mpsc::UnboundedSender<ParseOutput>,
    _concurrency: usize,      // call-site compat; global agg is sequential
    _batch_size_lines: usize, // call-site compat
    strict_mate_weights: bool,
) -> Result<()> {
    // Python: zip HitSummary × m8, assert same read_id, global aggregation tree.
    const MIN_HIT_FIELDS: usize = 7;
    const MIN_NORMAL_POSITIVE_DOUBLE: f64 = 2.2250738585072014e-308; // ~2^-1022
    const NUM_RANKS: usize = 3;

    let count_type = db_type.to_string();
    let count_type_upper = count_type.to_uppercase();

    // agg_key = cleaned lineage suffix (species,genus,family) → chomp lowest rank
    let mut aggregation: AHashMap<Vec<i32>, AggBucket> = AHashMap::new();
    let mut pairs = 0u64;
    let mut skipped = 0u64;

    loop {
        let m8_item = m8_stream_rx.next().await;
        let hit_item = hit_summary_stream_rx.next().await;

        match (m8_item, hit_item) {
            (None, None) => break,
            (None, Some(_)) | (Some(_), None) => {
                return Err(anyhow!(
                    "[generate_taxon_count_json_from_m8:{}] m8/hit streams ended at different lengths (pairs so far={})",
                    count_type,
                    pairs
                ));
            }
            (Some(m8_item), Some(hit_item)) => {
                let m8_bytes = match m8_item.to_bytes() {
                    Ok(b) => b,
                    Err(_) => {
                        skipped += 1;
                        continue;
                    }
                };
                let hit_bytes = match hit_item.to_bytes() {
                    Ok(b) => b,
                    Err(_) => {
                        skipped += 1;
                        continue;
                    }
                };

                let m8_line = String::from_utf8_lossy(&m8_bytes);
                let m8_line = m8_line.trim_end();
                let hit_line = String::from_utf8_lossy(&hit_bytes);
                let hit_line = hit_line.trim_end();
                if m8_line.is_empty() || hit_line.is_empty() {
                    skipped += 1;
                    continue;
                }

                let hit_fields: Vec<&str> = hit_line.split('\t').collect();
                if hit_fields.len() < MIN_HIT_FIELDS {
                    skipped += 1;
                    continue;
                }

                // 7-col: read_id, level, taxid, accession, species, genus, family
                // optional [7] = source_count_type (merged path only)
                let read_id = hit_fields[0];
                let hit_level: i32 = hit_fields[1].parse().unwrap_or(-1);
                let hit_taxid: i32 = hit_fields[2].parse().unwrap_or(-1);
                let hit_source_count_type = if strict_mate_weights {
                    // This entry point consumes per-database refined summaries:
                    // 7 initial fields, or those fields plus 5 contig fields.
                    // Column 8 in the latter is a contig ID, NOT source metadata.
                    anyhow::ensure!(count_type_upper == "NT" || count_type_upper == "NR",
                        "Short-read refined counts require NT or NR, got {}", count_type);
                    anyhow::ensure!(hit_fields.len() == 7 || hit_fields.len() == 12,
                        "Invalid per-database refined summary for {}: expected 7 or 12 fields, got {}",
                        read_id, hit_fields.len());
                    None
                } else {
                    // Preserve the existing generic/merged caller contract.
                    hit_fields.get(7).map(|s| s.trim())
                        .filter(|s| !s.is_empty()).map(|s| s.to_string())
                };

                let m8 = match M8Record::parse_line_nt(m8_line)
                    .or_else(|_| M8Record::parse_line_nr(m8_line))
                {
                    Ok(m) => m,
                    Err(_) => {
                        skipped += 1;
                        continue;
                    }
                };

                // Python: assert blastn_6_row["qseqid"] == read_id
                if m8.qname != read_id {
                    return Err(anyhow!(
                        "[generate_taxon_count_json_from_m8:{}] read_ids do not match: m8={} hit={}",
                        count_type,
                        m8.qname,
                        read_id
                    ));
                }


                let mut alignment_length = m8.alen as f64;
                // Python: merged_NT_NR + NR → ×3 (not used in per-db blast_contigs path)
                if count_type_upper == "MERGED_NT_NR"
                    && hit_source_count_type.as_deref() == Some("NR")
                {
                    alignment_length *= 3.0;
                }

                let percent_identity = m8.pident;
                let mut e_value = m8.evalue;
                if e_value <= MIN_NORMAL_POSITIVE_DOUBLE {
                    e_value = MIN_NORMAL_POSITIVE_DOUBLE;
                }
                let e_value_log10 = e_value.log10();

                let raw_lineage = lineage_map
                    .get(&hit_taxid)
                    .cloned()
                    .unwrap_or([-100i32, -200, -300]);
                let cleaned = validate_taxid_lineage(&raw_lineage, hit_taxid, hit_level);

                if !should_keep_filter(&cleaned) {
                    skipped += 1;
                    continue;
                }

                let cluster_size = if strict_mate_weights {
                    short_read_cluster_weight(
                        &duplicate_clusters, read_id,
                    )?
                } else {
                    duplicate_clusters.get(read_id).map(|e| e.value().size).unwrap_or(1)
                };

                // Aggregate up the tree (chomp lowest rank each step)
                let mut agg_key: Vec<i32> = cleaned.to_vec();
                while !agg_key.is_empty() {
                    let bucket = aggregation.entry(agg_key.clone()).or_default();
                    bucket.nonunique_count += cluster_size;
                    bucket.unique_count += 1;
                    // Python default read_to_base_count={} → base_count stays 0 here
                    bucket.base_count += 0;
                    bucket.sum_percent_identity += percent_identity;
                    bucket.sum_alignment_length += alignment_length;
                    bucket.sum_e_value += e_value_log10;
                    if let Some(ref src) = hit_source_count_type {
                        bucket.source_count_type.insert(src.clone());
                    }

                    agg_key = agg_key[1..].to_vec();
                }

                pairs += 1;
                if pairs % 100_000 == 0 {
                    info!(
                        "[generate_taxon_count_json_from_m8:{}] pairs={} taxa_keys={}",
                        count_type,
                        pairs,
                        aggregation.len()
                    );
                }
            }
        }
    }

    info!(
        "[generate_taxon_count_json_from_m8:{}] loop done: pairs={} skipped={} keys={}",
        count_type,
        pairs,
        skipped,
        aggregation.len()
    );

    // Python loop 2 — one row per agg_key
    let mut emitted = 0usize;
    for (agg_key, bucket) in aggregation {
        let unique_count = bucket.unique_count;
        let nonunique_count = bucket.nonunique_count;
        if unique_count == 0 {
            continue;
        }

        let tax_level = (NUM_RANKS - agg_key.len() + 1) as i32;
        let tax_id = agg_key[0];

        let genus_taxid = if tax_level <= 2 {
            agg_key[2 - tax_level as usize]
        } else {
            -200
        };
        let family_taxid = if tax_level <= 3 {
            agg_key
                .get(3 - tax_level as usize)
                .copied()
                .unwrap_or(-300)
        } else {
            -300
        };

        // omit / null when no source was present on any contributing hit
        let source_vec = {
            let mut v: Vec<String> = bucket.source_count_type.into_iter().collect();
            if v.is_empty() {
                None
            } else {
                v.sort_unstable();
                Some(v)
            }
        };

        let n = unique_count as f64;
        let count = TaxonCount {
            tax_id,
            tax_level: tax_level as u8,
            genus_taxid,
            family_taxid,
            count: nonunique_count as u64,
            nonunique_count: nonunique_count as u64,
            unique_count: unique_count as u64,
            dcr: nonunique_count as f64 / n,
            percent_identity: bucket.sum_percent_identity / n,
            alignment_length: bucket.sum_alignment_length / n,
            e_value: bucket.sum_e_value / n,
            count_type: count_type_upper.clone(),
            base_count: bucket.base_count as u64,
            source_count_type: source_vec,
        };

        let json = serde_json::to_string(&count)? + "\n";
        output_tx
            .send(ParseOutput::Bytes(Bytes::from(json)))
            .map_err(|_| anyhow!("refined_counts output closed"))?;
        emitted += 1;
    }

    info!(
        "Finished taxon count JSON generation for {} ({} taxa, {} pairs)",
        count_type_upper, emitted, pairs
    );
    Ok(())
}

/// Initial short-read counts follow Python's absent read_to_base_count contract.
/// Keep the shared aggregator (including merged callers) unchanged.
pub async fn generate_initial_taxon_counts(
    config: Arc<RunConfig>,
    pairs: impl Stream<Item = ReducedRead> + Unpin + Send,
    duplicate_clusters: Arc<DashMap<String, ClusterInfo>>,
    lineage_map: Arc<AHashMap<Taxid, Lineage>>,
    should_keep_filter: Arc<impl Fn(&[i32]) -> bool + Send + Sync + 'static>,
    count_type: String,
    source_count_type: Option<String>,
) -> Result<Vec<TaxonCount>, PipelineError> {
    let mut rows = generate_taxon_counts(
        config,
        pairs,
        duplicate_clusters,
        lineage_map,
        should_keep_filter,
        count_type,
        source_count_type,
    ).await?;
    apply_initial_base_count_contract(&mut rows);
    Ok(rows)
}

/// Applied only at the initial-count output boundary.
fn apply_initial_base_count_contract(rows: &mut [TaxonCount]) {
    for row in rows {
        row.base_count = 0;
    }
}

/// Generates taxonomic counts from a called m8 stream.
///
/// # Arguments
///
/// * `config`: the run configuration
/// * `m8_stream`: line-based m8 format input stream
/// * `summary_stream`: stream of summary information from m8
/// * `duplicate_clusters`: map of cluster information
/// * `should_keep_filter`: filter for taxids to keep
/// * `count_type`: type of database being referenced (e.g., "NT")
/// * `source_count_type`: optional second source type (e.g., "NR")
///
/// # Returns
///
/// Result containing a vector of taxon counts
pub async fn generate_taxon_counts(
    config: Arc<RunConfig>,
    mut pairs: impl Stream<Item = ReducedRead> + Unpin + Send,
    duplicate_clusters: Arc<DashMap<String, ClusterInfo>>,
    lineage_map: Arc<AHashMap<Taxid, Lineage>>,
    should_keep_filter: Arc<impl Fn(&[i32]) -> bool + Send + Sync + 'static>,
    count_type: String,
    source_count_type: Option<String>,
) -> Result<Vec<TaxonCount>, PipelineError> {
    use std::time::Duration;
    use tokio::time::Instant;

    let num_workers = compute_phase_concurrency(
        &config,
        "generate_taxon_counts",
        0.6,
        2.5,
        128,
        8,
    )
        .max(1);

    info!(
        "generate_taxon_counts({}) — {} workers (ReducedRead pairs, no cross-stream zip)",
        count_type, num_workers
    );

    let (worker_txs, worker_rxs): (Vec<_>, Vec<_>) = (0..num_workers)
        .map(|_| mpsc::channel::<(Vec<Bytes>, Vec<Bytes>)>(64))
        .unzip();

    let worker_handles: Vec<_> = worker_rxs
        .into_iter()
        .enumerate()
        .map(|(worker_idx, mut rx)| {
            let dup = duplicate_clusters.clone();
            let lineage_map = lineage_map.clone();
            let keep = should_keep_filter.clone();
            let src = source_count_type.clone();
            let ct = count_type.clone();

            tokio::spawn(async move {
                let mut agg: AHashMap<Vec<i32>, AggBucket> = AHashMap::new();
                let mut lineage_cache: AHashMap<(i32, i32), Vec<i32>> = AHashMap::new();
                let mut batches = 0usize;
                let mut total_pairs = 0usize;
                let start = Instant::now();

                while let Some((m8_batch, hit_batch)) = rx.recv().await {
                    debug_assert_eq!(m8_batch.len(), hit_batch.len());
                    batches += 1;

                    for (m8_bytes, hit_bytes) in m8_batch.into_iter().zip(hit_batch) {
                        total_pairs += 1;
                        process_record_pair(
                            m8_bytes.as_ref(),
                            hit_bytes.as_ref(),
                            &mut agg,
                            &mut lineage_cache,
                            &lineage_map,
                            &dup,
                            &*keep,
                            &ct,
                            src.as_deref(),
                        )?;
                    }
                }

                info!(
                    "[generate_taxon_counts:{}] worker {} done: batches={} pairs={} elapsed={:?}",
                    ct,
                    worker_idx,
                    batches,
                    total_pairs,
                    start.elapsed()
                );
                Ok::<AHashMap<Vec<i32>, AggBucket>, anyhow::Error>(agg)
            })
        })
        .collect();

    const BATCH_SIZE: usize = 8192;
    let mut m8_batch: Vec<Bytes> = Vec::with_capacity(BATCH_SIZE);
    let mut hit_batch: Vec<Bytes> = Vec::with_capacity(BATCH_SIZE);
    let mut batch_idx = 0usize;
    let mut total_pairs = 0u64;
    let mut skipped_empty = 0u64;
    let producer_start = Instant::now();
    let mut last_log = Instant::now();

    while let Some(pair) = pairs.next().await {
        let m8_bytes = Bytes::from(pair.dedup);
        let hit_bytes = Bytes::from(pair.summary);

        if m8_bytes.is_empty() && hit_bytes.is_empty() {
            skipped_empty += 1;
            continue;
        }
        if m8_bytes.is_empty() || hit_bytes.is_empty() {
            return Err(PipelineError::Other(anyhow!(
                "generate_taxon_counts({}): empty dedup or summary inside ReducedRead at pairs={}",
                count_type,
                total_pairs
            )));
        }

        // Integrity check inside the struct (should never fire if call_hits is correct)
        {
            let m8_id = m8_bytes
                .split(|&b| b == b'\t')
                .next()
                .unwrap_or_default();
            let hit_id = hit_bytes
                .split(|&b| b == b'\t')
                .next()
                .unwrap_or_default();
            if m8_id != hit_id {
                return Err(PipelineError::Other(anyhow!(
                    "generate_taxon_counts({}): ReducedRead internal mismatch m8={:?} hit={:?} at pairs={}",
                    count_type,
                    String::from_utf8_lossy(m8_id),
                    String::from_utf8_lossy(hit_id),
                    total_pairs
                )));
            }
        }

        m8_batch.push(m8_bytes);
        hit_batch.push(hit_bytes);
        total_pairs += 1;

        if m8_batch.len() >= BATCH_SIZE {
            let worker_idx = batch_idx % num_workers;
            worker_txs[worker_idx]
                .send((
                    std::mem::take(&mut m8_batch),
                    std::mem::take(&mut hit_batch),
                ))
                .await
                .map_err(|e| {
                    PipelineError::Other(anyhow!(
                        "generate_taxon_counts({}): worker {} send failed: {}",
                        count_type,
                        worker_idx,
                        e
                    ))
                })?;
            batch_idx += 1;
            m8_batch = Vec::with_capacity(BATCH_SIZE);
            hit_batch = Vec::with_capacity(BATCH_SIZE);
        }

        if last_log.elapsed() >= Duration::from_secs(10) {
            info!(
                "[generate_taxon_counts:{}] producer: pairs={} batches={} skipped_empty={} elapsed={:?}",
                count_type,
                total_pairs,
                batch_idx,
                skipped_empty,
                producer_start.elapsed()
            );
            last_log = Instant::now();
        }
    }

    if !m8_batch.is_empty() {
        let worker_idx = batch_idx % num_workers;
        worker_txs[worker_idx]
            .send((m8_batch, hit_batch))
            .await
            .map_err(|e| {
                PipelineError::Other(anyhow!(
                    "generate_taxon_counts({}): final send failed: {}",
                    count_type,
                    e
                ))
            })?;
        batch_idx += 1;
    }

    drop(worker_txs);

    let partials: Vec<AHashMap<Vec<i32>, AggBucket>> = try_join_all(worker_handles)
        .await
        .map_err(|e| PipelineError::Other(e.into()))?
        .into_iter()
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| PipelineError::Other(e))?;

    let global_agg = merge_aggregations(partials);
    let result = build_taxon_counts_list(global_agg, &count_type);

    info!(
        "generate_taxon_counts({}) complete — {} taxa from {} pairs ({} batches, {} empty pairs skipped)",
        count_type,
        result.len(),
        total_pairs,
        batch_idx,
        skipped_empty
    );

    Ok(result)
}


/// # Arguments
///
/// * `config`: the run configuration
/// * `nt_m8_stream`: receiver for NT m8 records
/// * `nt_hit_summary_stream`: receiver for NT hit summary records
/// * `nt_contig_summary`: summary entries for NT contigs
/// * `nr_m8_stream`: receiver for NR m8 records
/// * `nr_hit_summary_stream`: receiver for NR hit summary records
/// * `nr_contig_summary`: summary entries for NR contigs
/// * `_lineage_map`: map of taxids to lineages (unused)
/// * `should_keep_filter`: filter for taxids to keep
/// * `duplicate_clusters`: map of cluster information
/// * `merged_m8_path`: output path for merged m8 file
/// * `merged_hitsummary_path`: output path for merged hit summary file
/// * `merged_taxon_counts_path`: output path for merged taxon counts file
/// * `merged_contig_summary_path`: output path for merged contig summary file
/// * `_nr_alignment_per_read`: map of NR alignments per read (unused)
///
/// # Returns
///
/// Result containing a vector of cleanup tasks
pub async fn compute_merged_taxon_counts(
    config: Arc<RunConfig>,
    mut nt_pairs: impl Stream<Item = ReducedRead> + Unpin + Send,
    nt_contig_summary: Vec<ContigSummaryEntry>,
    mut nr_pairs: impl Stream<Item = ReducedRead> + Unpin + Send,
    nr_contig_summary: Vec<ContigSummaryEntry>,
    lineage_map: Arc<AHashMap<Taxid, Lineage>>,
    should_keep_filter: Arc<impl Fn(&[i32]) -> bool + Send + Sync + 'static>,
    duplicate_clusters: Arc<DashMap<String, ClusterInfo>>,
    merged_m8_path: PathBuf,
    merged_hitsummary_path: PathBuf,
    merged_taxon_counts_path: PathBuf,
    merged_contig_summary_path: PathBuf,
) -> Result<(Vec<TaxonCount>, Vec<ContigSummaryEntry>, Vec<JoinHandle<Result<(), anyhow::Error>>>), PipelineError> {
    let mut cleanup_tasks: Vec<JoinHandle<Result<(), anyhow::Error>>> = Vec::new();

    // Refined HitSummary (7+ cols) in pair.summary:
    //   [0] read_id  [1] level  [2] taxid  [3] accession
    //   [4] species  [5] genus  [6] family
    //   optional contig fields from update_read_dict
    fn parse_alignment(fields: &[&str]) -> Option<(String, SpeciesAlignmentResults)> {
        if fields.len() < 7 {
            return None;
        }
        let read_id = fields[0].to_string();
        let species = fields[4].parse::<Taxid>().ok().filter(|&t| t > 0);
        let contig = if fields.len() >= 10 {
            fields[9].parse::<Taxid>().ok().filter(|&t| t > 0)
        } else {
            None
        };
        Some((
            read_id,
            SpeciesAlignmentResults {
                contig,
                read: species,
            },
        ))
    }

    fn hit_line_for_counts(
        fields: &[&str],
        source: &str,
    ) -> Option<Bytes> {
        if fields.len() < 7 {
            return None;
        }

        Some(Bytes::from(format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            fields[0], fields[1], fields[2], fields[3], fields[4], fields[5], fields[6], source
        )))
    }

    fn summary_fields(
        pair: &ReducedRead,
    ) -> Option<Vec<String>> {
        let line = String::from_utf8_lossy(&pair.summary);
        let line = line.trim_end();

        if line.is_empty() {
            return None;
        }

        Some(
            line.split('\t')
                .map(|s| s.to_string())
                .collect(),
        )
    }

    // ── step 1: index NR pairs (Python opens NR hitsummary first) ─────────

    let mut nr_alignment_per_read:
        AHashMap<String, SpeciesAlignmentResults> =
        AHashMap::new();

    let mut nr_pair_by_read:
        AHashMap<String, ReducedRead> =
        AHashMap::new();

    let mut nr_hit_order: Vec<String> =
        Vec::new();

    while let Some(pair) = nr_pairs.next().await {
        let Some(fields) = summary_fields(&pair) else {
            continue;
        };

        let field_refs: Vec<&str> =
            fields.iter()
                .map(|s| s.as_str())
                .collect();

        let Some((read_id, align)) =
            parse_alignment(&field_refs)
        else {
            continue;
        };

        nr_hit_order.push(read_id.clone());

        nr_alignment_per_read.insert(
            read_id.clone(),
            align,
        );

        nr_pair_by_read.insert(
            read_id,
            pair,
        );
    }

    info!(
        "[merged] NR index: {} alignment entries",
        nr_alignment_per_read.len()
    );

    // ── durable merged M8 / hitsummary writers ────────────────────────────

    let mut merged_m8_file =
        BufWriter::new(
            TokioFile::create(&merged_m8_path).await?
        );

    let mut merged_hit_file =
        BufWriter::new(
            TokioFile::create(&merged_hitsummary_path).await?
        );

    let (m8_write_tx, mut m8_write_rx) =
        mpsc::unbounded_channel::<Bytes>();

    let (hit_write_tx, mut hit_write_rx) =
        mpsc::unbounded_channel::<Bytes>();

    cleanup_tasks.push(tokio::spawn(async move {
        while let Some(b) = m8_write_rx.recv().await {
            merged_m8_file
                .write_all(&b)
                .await?;

            if !b.ends_with(b"\n") {
                merged_m8_file
                    .write_all(b"\n")
                    .await?;
            }
        }

        merged_m8_file
            .flush()
            .await?;

        Ok::<(), anyhow::Error>(())
    }));

    cleanup_tasks.push(tokio::spawn(async move {
        while let Some(b) = hit_write_rx.recv().await {
            merged_hit_file
                .write_all(&b)
                .await?;

            if !b.ends_with(b"\n") {
                merged_hit_file
                    .write_all(b"\n")
                    .await?;
            }
        }

        merged_hit_file
            .flush()
            .await?;

        Ok::<(), anyhow::Error>(())
    }));

    let (merged_pair_tx, merged_pair_rx) =
        mpsc::unbounded_channel::<ReducedRead>();

    // ── step 2: NT pairs ──────────────────────────────────────────────────

    let mut nt_kept = 0u64;
    let mut nt_deferred_to_nr = 0u64;
    let mut seq = 0u64;

    while let Some(pair) = nt_pairs.next().await {
        let Some(fields) = summary_fields(&pair) else {
            continue;
        };

        let field_refs: Vec<&str> =
            fields.iter()
                .map(|s| s.as_str())
                .collect();

        let Some((read_id, nt_align)) =
            parse_alignment(&field_refs)
        else {
            continue;
        };

        let nr_align =
            nr_alignment_per_read.get(&read_id);

        let has_nt_contig =
            nt_align.contig.is_some();

        let has_nr_contig =
            nr_align
                .and_then(|a| a.contig)
                .is_some();

        let has_nt_read =
            nt_align.read.is_some();

        let has_nr_read =
            nr_align
                .and_then(|a| a.read)
                .is_some();

        // Exact Python predicate.
        if has_nt_contig
            || (!has_nr_contig && has_nt_read)
        {
            let Some(hit_out) =
                hit_line_for_counts(
                    &field_refs,
                    "NT",
                )
            else {
                continue;
            };

            let m8_bytes =
                Bytes::from(pair.dedup.clone());

            let _ =
                m8_write_tx.send(m8_bytes);

            let _ =
                hit_write_tx.send(hit_out.clone());

            seq += 1;

            let _ =
                merged_pair_tx.send(
                    ReducedRead {
                        seq,
                        dedup: pair.dedup,
                        summary: hit_out.to_vec(),
                        accession: pair.accession,
                    },
                );

            nr_alignment_per_read
                .remove(&read_id);

            nt_kept += 1;
        } else if has_nr_contig || has_nr_read {
            nt_deferred_to_nr += 1;
        } else {
            warn!(
                "[merged] NT read {} has no NT/NR alignment flags — skipping",
                read_id
            );
        }
    }

    info!(
        "[merged] NT pass kept={} deferred_to_nr={}",
        nt_kept,
        nt_deferred_to_nr
    );

    // ── step 3: NR remaining in NR hit order ──────────────────────────────

    let mut nr_kept = 0u64;

    for read_id in &nr_hit_order {
        if !nr_alignment_per_read
            .contains_key(read_id)
        {
            continue;
        }

        let Some(pair) =
            nr_pair_by_read.remove(read_id)
        else {
            warn!(
                "[merged] NR hit {} missing pair — skip",
                read_id
            );

            continue;
        };

        let Some(fields) =
            summary_fields(&pair)
        else {
            continue;
        };

        let field_refs: Vec<&str> =
            fields.iter()
                .map(|s| s.as_str())
                .collect();

        let Some(hit_out) =
            hit_line_for_counts(
                &field_refs,
                "NR",
            )
        else {
            continue;
        };

        let m8_bytes =
            Bytes::from(pair.dedup.clone());

        let _ =
            m8_write_tx.send(m8_bytes);

        let _ =
            hit_write_tx.send(hit_out.clone());

        seq += 1;

        let _ =
            merged_pair_tx.send(
                ReducedRead {
                    seq,
                    dedup: pair.dedup,
                    summary: hit_out.to_vec(),
                    accession: pair.accession,
                },
            );

        nr_alignment_per_read
            .remove(read_id);

        nr_kept += 1;
    }

    drop(m8_write_tx);
    drop(hit_write_tx);
    drop(merged_pair_tx);

    info!(
        "[merged] NR pass kept={}",
        nr_kept
    );

    // ── taxon counts on merged pairs ─────────────────────────────────────

    let merged_taxon_counts =
        generate_taxon_counts(
            config.clone(),
            UnboundedReceiverStream::new(
                merged_pair_rx
            ),
            duplicate_clusters,
            lineage_map,
            should_keep_filter,
            "merged_NT_NR".to_string(),
            None,
        )
            .await?;

    let json =
        serde_json::to_string_pretty(
            &merged_taxon_counts
        )?;

    tokio::fs::write(
        &merged_taxon_counts_path,
        json,
    )
        .await?;

    info!(
        "Merged taxon counts generated ({} taxa) → {}",
        merged_taxon_counts.len(),
        merged_taxon_counts_path.display()
    );

    // ── merge_contigs ────────────────────────────────────────────────────

    let final_contigs =
        tokio::task::spawn_blocking(move || {
            let mut nt_contig_names:
                HashSet<String> =
                HashSet::new();

            let mut out:
                Vec<ContigSummaryEntry> =
                Vec::with_capacity(
                    nt_contig_summary.len()
                        + nr_contig_summary.len()
                );

            for mut e in nt_contig_summary {
                for name in e.contig_counts.keys() {
                    nt_contig_names.insert(
                        name.clone()
                    );
                }

                e.count_type =
                    "merged_NT_NR".to_string();

                out.push(e);
            }

            for mut e in nr_contig_summary {
                e.contig_counts.retain(
                    |name, _| {
                        !nt_contig_names
                            .contains(name)
                    },
                );

                if e.contig_counts.is_empty() {
                    continue;
                }

                e.count_type =
                    "merged_NT_NR".to_string();

                out.push(e);
            }

            out
        })
            .await
            .map_err(|e| {
                PipelineError::Other(e.into())
            })?;

    let json =
        serde_json::to_string_pretty(
            &final_contigs
        )?;

    tokio::fs::write(
        &merged_contig_summary_path,
        json,
    )
        .await?;

    info!(
        "Merged contig summary written ({} entries)",
        final_contigs.len()
    );

    info!("compute_merged_taxon_counts complete");

    Ok((
        merged_taxon_counts,
        final_contigs,
        cleanup_tasks,
    ))
}


/// Combines NT and NR taxon counts into a single JSON file.
///
/// # Arguments
///
/// * `nt_counts`: list of NT taxon counts
/// * `nr_counts`: list of NR taxon counts
/// * `output_path`: path for the output JSON file
///
/// # Returns
///
/// Result containing:
/// - path to the output JSON file
/// - handle for the write task
pub async fn combine_taxon_counts(
    nt_counts: &[TaxonCount],
    nr_counts: &[TaxonCount],
    merged_counts: &[TaxonCount],
    output_path: PathBuf,
) -> Result<(PathBuf, JoinHandle<Result<()>>)> {
    let nt_len = nt_counts.len();
    let nr_len = nr_counts.len();
    let merged_len = merged_counts.len();
    let total = nt_len + nr_len + merged_len;

    let mut all_counts = Vec::with_capacity(total);
    all_counts.extend_from_slice(nt_counts);
    all_counts.extend_from_slice(nr_counts);
    all_counts.extend_from_slice(merged_counts);

    let output_json = json!({
        "pipeline_output": {
            "taxon_counts_attributes": all_counts
        }
    });

    let payload = serde_json::to_vec_pretty(&output_json)
        .map_err(|e| anyhow!("JSON serialization failed: {}", e))?;

    if payload.is_empty() {
        return Err(anyhow!("Empty JSON payload for {}", output_path.display()));
    }

    let data_arc = Arc::new(payload);
    let write_task = write_vecu8_to_file(data_arc, &output_path, 1 << 20)
        .await
        .map_err(|e| anyhow!("Failed to spawn JSON write: {}", e))?;

    info!(
        "Combined {} taxon count entries ({} NT + {} NR + {} merged); write → {}",
        total,
        nt_len,
        nr_len,
        merged_len,
        output_path.display()
    );

    Ok((output_path, write_task))
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    // ── Strategy for generating tag fields (valid + malformed) ─────────────
    fn tag_field_strategy() -> impl Strategy<Value = String> {
        prop_oneof![
            // Valid tag: key:type:value
            ("[A-Za-z0-9_]{1,10}", "[A-Za-z]:", "[^\\t\\n]{0,40}")
                .prop_map(|(k, t, v)| format!("{}:{}{}", k, t, v)),
            // Malformed: missing type (only one colon)
            ("[A-Za-z0-9_]{1,10}", "[^:\\t\\n]{0,30}").prop_map(|(k, v)| format!("{}:{}", k, v)),
            // Malformed: empty key
            (":[A-Za-z]:[^\\t\\n]{0,30}").prop_map(|s| s.to_string()),
            // Malformed: empty value
            ("[A-Za-z0-9_]{1,10}:[A-Za-z]:").prop_map(|s| s.to_string()),
            // Malformed: garbage / no colons
            "[A-Za-z0-9_:\\-]{1,40}".prop_map(|s| s),
            // Malformed: trailing colon only
            "[A-Za-z0-9_]{1,10}:".prop_map(|s| s.to_string()),
            // Empty tag field (consecutive tabs)
            Just("".to_string()),
        ]
    }

    // ── Proptests with random extra tags (valid + malformed) ───────────────
    proptest! {
        #[test]
        fn test_parse_line_nt_equivalence_with_malformed_tags(
            qname in "[a-zA-Z0-9._-]{1,100}",
            tname in "[a-zA-Z0-9._-]{1,50}",
            pident in 0.0..100.0,
            alen in 0u64..10000,
            mismatch in 0u64..1000,
            gapopen in 0u64..100,
            qstart in 1u64..10000,
            qend in 1u64..10000,
            tstart in 1u64..1000000,
            tend in 1u64..1000000,
            evalue in 0.0..1.0,
            bitscore in 0.0..1000.0,
            qlen in 1u64..10000,
            slen in 1u64..1000000,
            extra_tags in prop::collection::vec(tag_field_strategy(), 0..35)
        ) {
            let mut line = format!(
                "{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:e}\t{:.3}\t{}\t{}",
                qname, tname, pident, alen, mismatch, gapopen, qstart, qend,
                tstart, tend, evalue, bitscore, qlen, slen
            );

            for tag in extra_tags {
                line.push_str(&format!("\t{}", tag));
            }

            let scalar_res = M8Record::parse_line_nt_scalar(&line);
            let dispatched_res = M8Record::parse_line_nt(&line);

            match (scalar_res, dispatched_res) {
                (Ok(s), Ok(d)) => assert_m8_eq(&s, &d, &line),
                (Err(_), Err(_)) => {}
                _ => panic!("Scalar and AVX-512 disagreed on success/failure for line: {}", line),
            }
        }

        #[test]
        fn test_parse_line_nr_equivalence_with_malformed_tags(
            qname in "[a-zA-Z0-9._-]{1,100}",
            tname in "[a-zA-Z0-9._-]{1,50}",
            pident in 0.0..100.0,
            alen in 0u64..10000,
            mismatch in 0u64..1000,
            gapopen in 0u64..100,
            qstart in 1u64..10000,
            qend in 1u64..10000,
            tstart in 1u64..1000000,
            tend in 1u64..1000000,
            evalue in 0.0..1.0,
            bitscore in 0.0..1000.0,
            extra_tags in prop::collection::vec(tag_field_strategy(), 0..35)
        ) {
            let mut line = format!(
                "{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:e}\t{:.3}",
                qname, tname, pident, alen, mismatch, gapopen, qstart, qend,
                tstart, tend, evalue, bitscore
            );

            for tag in extra_tags {
                line.push_str(&format!("\t{}", tag));
            }

            let scalar_res = M8Record::parse_line_nr_scalar(&line);
            let dispatched_res = M8Record::parse_line_nr(&line);

            match (scalar_res, dispatched_res) {
                (Ok(s), Ok(d)) => assert_m8_eq(&s, &d, &line),
                (Err(_), Err(_)) => {}
                _ => panic!("Scalar and AVX-512 disagreed on success/failure for line: {}", line),
            }
        }
    }

    // ── helpers ────────────────────────────────────────────────────────────

    #[allow(dead_code)]
    fn assert_m8_eq(a: &M8Record, b: &M8Record, ctx: &str) {
        assert_eq!(a.qname, b.qname, "{ctx}: qname");
        assert_eq!(a.tname, b.tname, "{ctx}: tname");
        assert!((a.pident - b.pident).abs() < 1e-9, "{ctx}: pident");
        assert_eq!(a.alen, b.alen, "{ctx}: alen");
        assert_eq!(a.mismatch, b.mismatch, "{ctx}: mismatch");
        assert_eq!(a.gapopen, b.gapopen, "{ctx}: gapopen");
        assert_eq!(a.qstart, b.qstart, "{ctx}: qstart");
        assert_eq!(a.qend, b.qend, "{ctx}: qend");
        assert_eq!(a.tstart, b.tstart, "{ctx}: tstart");
        assert_eq!(a.tend, b.tend, "{ctx}: tend");
        assert!((a.evalue - b.evalue).abs() < 1e-30, "{ctx}: evalue");
        assert!((a.bitscore - b.bitscore).abs() < 1e-9, "{ctx}: bitscore");
        assert_eq!(a.qlen, b.qlen, "{ctx}: qlen");
        assert_eq!(a.slen, b.slen, "{ctx}: slen");
    }

    fn compare_nt(line: &str) {
        let scalar = M8Record::parse_line_nt_scalar(line).expect("NT scalar failed");
        let dispatched = M8Record::parse_line_nt(line).expect("NT dispatch failed");
        assert_m8_eq(&scalar, &dispatched, line);
    }

    fn compare_nr(line: &str) {
        let scalar = M8Record::parse_line_nr_scalar(line).expect("NR scalar failed");
        let dispatched = M8Record::parse_line_nr(line).expect("NR dispatch failed");
        assert_m8_eq(&scalar, &dispatched, line);
    }

    // ── NT test constants ──────────────────────────────────────────────────
    const NT_BASIC: &str =
        "read1\tNC_045512.2\t99.333\t150\t1\t0\t1\t150\t100\t249\t1.23e-75\t285.000\t150\t29903";

    const NT_ZERO_EVALUE: &str =
        "read2\tNC_000001.1\t100.000\t250\t0\t0\t1\t250\t1\t250\t0.0\t462.000\t250\t248956422";

    const NT_MISMATCHES: &str =
        "read3\tKJ660346.2\t95.238\t210\t10\t2\t5\t214\t500\t709\t4.56e-88\t330.000\t220\t18958";

    const NT_LONG_QNAME: &str =
        "a_very_long_read_identifier_that_exceeds_sixty_four_bytes_total\tNC_045512.2\t98.667\t150\t2\t0\t1\t150\t1\t150\t2.34e-70\t275.000\t150\t29903";

    const NT_TRAILING_WHITESPACE: &str =
        "read4\tNC_045512.2\t99.333\t150\t1\t0\t1\t150\t100\t249\t1.23e-75\t285.000\t150\t29903   ";

    const NT_EXTRA_COLUMNS: &str =
        "read5\tNC_045512.2\t99.333\t150\t1\t0\t1\t150\t100\t249\t1.23e-75\t285.000\t150\t29903\textra1\textra2";

    // ── NR test constants ──────────────────────────────────────────────────
    const NR_BASIC: &str = "read1\tQIK02963.1\t87.500\t96\t12\t0\t1\t96\t1\t96\t1.45e-38\t152.000";

    const NR_ZERO_EVALUE: &str =
        "read2\tAAA12345.1\t100.000\t300\t0\t0\t1\t300\t1\t300\t0.0\t600.000";

    const NR_GAPS: &str = "read3\tXYZ99999.2\t78.431\t153\t33\t3\t10\t162\t5\t155\t8.9e-20\t89.700";

    const NR_TRAILING_WHITESPACE: &str =
        "read4\tQIK02963.1\t87.500\t96\t12\t0\t1\t96\t1\t96\t1.45e-38\t152.000   ";

    const NR_EXTRA_COLUMNS: &str =
        "read5\tQIK02963.1\t87.500\t96\t12\t0\t1\t96\t1\t96\t1.45e-38\t152.000\textra1\textra2";

    // ── NT tests ──────────────────────────────────────────────────────────
    #[test]
    fn test_nt_basic() {
        compare_nt(NT_BASIC);
    }

    #[test]
    fn test_nt_zero_evalue() {
        compare_nt(NT_ZERO_EVALUE);
    }

    #[test]
    fn test_nt_mismatches_gaps() {
        compare_nt(NT_MISMATCHES);
    }

    #[test]
    fn test_nt_long_qname_spans_two_chunks() {
        compare_nt(NT_LONG_QNAME);
    }

    #[test]
    fn test_nt_trailing_whitespace() {
        compare_nt(NT_TRAILING_WHITESPACE);
        let r = M8Record::parse_line_nt_scalar(NT_TRAILING_WHITESPACE).unwrap();
        assert_eq!(r.qname, "read4");
        assert_eq!(r.slen, 29903);
    }

    #[test]
    fn test_nt_extra_columns() {
        compare_nt(NT_EXTRA_COLUMNS);
        let r = M8Record::parse_line_nt(NT_EXTRA_COLUMNS).unwrap();
        assert_eq!(r.tname, "NC_045512");
    }

    #[test]
    fn test_nt_accession_version_stripped() {
        let r = M8Record::parse_line_nt_scalar(NT_BASIC).unwrap();
        assert_eq!(r.tname, "NC_045512", "version suffix must be stripped");
    }

    #[test]
    fn test_nt_error_on_empty() {
        assert!(M8Record::parse_line_nt_scalar("").is_err());
        assert!(M8Record::parse_line_nt("").is_err());
    }

    #[test]
    fn test_nt_error_on_too_few_fields() {
        let short = "read1\tNC_045512.2\t99.333\t150";
        assert!(M8Record::parse_line_nt_scalar(short).is_err());
        assert!(M8Record::parse_line_nt(short).is_err());
    }

    // ── NR tests ──────────────────────────────────────────────────────────
    #[test]
    fn test_nr_basic() {
        compare_nr(NR_BASIC);
    }

    #[test]
    fn test_nr_zero_evalue() {
        compare_nr(NR_ZERO_EVALUE);
    }

    #[test]
    fn test_nr_gaps() {
        compare_nr(NR_GAPS);
    }

    #[test]
    fn test_nr_trailing_whitespace() {
        compare_nr(NR_TRAILING_WHITESPACE);
        let r = M8Record::parse_line_nr_scalar(NR_TRAILING_WHITESPACE).unwrap();
        assert_eq!(r.qname, "read4");
    }

    #[test]
    fn test_nr_extra_columns() {
        compare_nr(NR_EXTRA_COLUMNS);
        let r = M8Record::parse_line_nr(NR_EXTRA_COLUMNS).unwrap();
        assert_eq!(r.tname, "QIK02963");
    }

    #[test]
    fn test_nr_qlen_slen_zero() {
        let r = M8Record::parse_line_nr_scalar(NR_BASIC).unwrap();
        assert_eq!(r.qlen, 0);
        assert_eq!(r.slen, 0);
    }

    #[test]
    fn test_nr_accession_version_stripped() {
        let r = M8Record::parse_line_nr_scalar(NR_BASIC).unwrap();
        assert_eq!(r.tname, "QIK02963");
    }

    #[test]
    fn test_nr_error_on_empty() {
        assert!(M8Record::parse_line_nr_scalar("").is_err());
        assert!(M8Record::parse_line_nr("").is_err());
    }

    #[test]
    fn test_nr_error_on_too_few_fields() {
        let short = "read1\tQIK02963.1\t87.500";
        assert!(M8Record::parse_line_nr_scalar(short).is_err());
        assert!(M8Record::parse_line_nr(short).is_err());
    }

    // ── Additional strong edge-case tests ──────────────────────────────────

    #[test]
    fn test_nt_malformed_and_extra_columns() {
        let cases = vec![
            "read1\tNC_045512.2\t99.333\t150\t1\t0\t1\t150\t100\t249\t1.23e-75\t285.000",
            "read1\tNC_045512.2\t99.333\t150\t1\t0\t1\t150\t100\t249\t1.23e-75\t285.000\t150\t29903\textra1\textra2\textra3",
            "read1\tNC_045512.2\t99.333\t150\t1\t0\t1\t150\t100\t249\t1.23e-75\t285.000\t150\t29903\t",
            "read1\tNC_045512.2\t99.333\t150\t1\t0\t1\t150\t100\t249\t1.23e-75\t\t150\t29903",
        ];

        for line in cases {
            let scalar_res = M8Record::parse_line_nt_scalar(line);
            let dispatched_res = M8Record::parse_line_nt(line);

            match (scalar_res, dispatched_res) {
                (Ok(s), Ok(d)) => assert_m8_eq(&s, &d, line),
                (Err(_), Err(_)) => {}
                _ => panic!("Scalar vs dispatched disagreement on: {}", line),
            }
        }
    }

    #[test]
    fn test_nr_malformed_and_extra_columns() {
        let cases = vec![
            "read1\tQIK02963.1\t87.500\t96\t12\t0\t1\t96\t1\t96\t1.45e-38",
            "read1\tQIK02963.1\t87.500\t96\t12\t0\t1\t96\t1\t96\t1.45e-38\t152.000\textra1\textra2",
            "read1\tQIK02963.1\t87.500\t96\t12\t0\t1\t96\t1\t96\t1.45e-38\t152.000\t",
            "read1\tQIK02963.1\t87.500\t96\t12\t0\t1\t96\t\t96\t1.45e-38\t152.000",
        ];

        for line in cases {
            let scalar_res = M8Record::parse_line_nr_scalar(line);
            let dispatched_res = M8Record::parse_line_nr(line);

            match (scalar_res, dispatched_res) {
                (Ok(s), Ok(d)) => assert_m8_eq(&s, &d, line),
                (Err(_), Err(_)) => {}
                _ => panic!("Scalar vs dispatched disagreement on: {}", line),
            }
        }
    }

    #[test]
    fn test_nt_long_line_many_tags() {
        let mut line = NT_BASIC.to_string();
        for i in 0..60 {
            line.push_str(&format!("\ttag{}:Z:value{}", i, i));
        }
        compare_nt(&line);
    }

    #[test]
    fn test_nr_long_line_many_tags() {
        let mut line = NR_BASIC.to_string();
        for i in 0..60 {
            line.push_str(&format!("\ttag{}:Z:value{}", i, i));
        }
        compare_nr(&line);
    }

    // ── Existing consensus / aggregation / summarize tests ────────────────

    use fst::MapBuilder;

    fn lineage(species: i32, genus: i32, family: i32) -> Lineage {
        [species, genus, family]
    }

    fn build_lineage_map() -> AHashMap<Taxid, Lineage> {
        let mut map = AHashMap::default();
        map.insert(1 as Taxid, lineage(1, 10, 100));
        map.insert(2 as Taxid, lineage(2, 20, 200));
        map.insert(3 as Taxid, lineage(3, 30, 300));
        map.insert(4 as Taxid, lineage(1, 10, 999));
        map
    }

    fn build_acc_map(entries: &[(&str, u64)]) -> Map<Vec<u8>> {
        let mut builder = MapBuilder::memory();
        for (k, v) in entries {
            builder.insert(k, *v).unwrap();
        }
        builder.into_map()
    }

    fn nr_record(qname: &str, tname: &str, alen: u64, bitscore: f64) -> M8Record {
        M8Record {
            qname: qname.to_string(),
            tname: tname.to_string(),
            pident: 99.0,
            alen,
            mismatch: 0,
            gapopen: 0,
            qstart: 1,
            qend: alen,
            tstart: 1,
            tend: alen,
            evalue: 1e-40,
            bitscore,
            qlen: 0,
            slen: 0,
        }
    }


    #[test]
    fn test_merge_aggregations_is_additive() {
        let mut part1: AHashMap<Vec<i32>, AggBucket> = AHashMap::default();
        let mut part2: AHashMap<Vec<i32>, AggBucket> = AHashMap::default();

        let mut b1 = AggBucket::default();
        b1.nonunique_count = 2;
        b1.unique_count = 1;
        b1.base_count = 100;
        b1.sum_percent_identity = 99.0;
        b1.sum_alignment_length = 100.0;
        b1.sum_e_value = -40.0;
        b1.source_count_type.insert("NT".to_string());

        let mut b2 = AggBucket::default();
        b2.nonunique_count = 3;
        b2.unique_count = 4;
        b2.base_count = 250;
        b2.sum_percent_identity = 198.0;
        b2.sum_alignment_length = 250.0;
        b2.sum_e_value = -80.0;
        b2.source_count_type.insert("NR".to_string());

        part1.insert(vec![1, 10, 100], b1);
        part2.insert(vec![1, 10, 100], b2);

        let merged = merge_aggregations(vec![part1, part2]);
        let bucket = merged.get(&vec![1, 10, 100]).unwrap();

        assert_eq!(bucket.nonunique_count, 5);
        assert_eq!(bucket.unique_count, 5);
        assert_eq!(bucket.base_count, 350);
        assert_eq!(bucket.sum_percent_identity, 297.0);
        assert_eq!(bucket.sum_alignment_length, 350.0);
        assert_eq!(bucket.sum_e_value, -120.0);
        assert!(bucket.source_count_type.contains("NT"));
        assert!(bucket.source_count_type.contains("NR"));
    }

    #[test]
    fn call_hit_level_v2_majority_species() {
        let mut species = AHashMap::new();
        species.insert(1, vec!["A".into(), "A".into(), "B".into()]); // taxid 1 wins
        species.insert(2, vec!["C".into()]);
        // first-seen order: 1 then 2
        let taxid_order = vec![1, 2];
        let (level, taxid, acc) = call_hit_level_v2(&species, &taxid_order);
        assert_eq!(level, 1);
        assert_eq!(taxid, 1);
        assert_eq!(acc.as_deref(), Some("A"));
    }

    #[test]
    fn call_hit_level_v2_empty_is_minus_one() {
        let species = AHashMap::new();
        let taxid_order: Vec<i32> = vec![];
        let (level, taxid, acc) = call_hit_level_v2(&species, &taxid_order);
        assert_eq!(level, -1);
        assert_eq!(taxid, -1);
        assert!(acc.is_none());
    }

    #[test]
    fn summarize_emits_seven_cols_level_one() {
        let lineage_map = build_lineage_map(); // taxid 1 → [1, 10, 100]
        let acc2taxid_map = build_acc_map(&[("ACC1", 1)]);
        let should_keep = |_: &[i32]| true;

        let hits = vec![nr_record("read1", "ACC1", 100, 200.0)];

        let reduced = summarize_m8_hits(
            0,
            "read1".to_string(),
            &hits,
            &lineage_map,
            &acc2taxid_map,
            &should_keep,
            50,
            false,
        )
            .expect("one valid hit must produce a ReducedRead");

        assert_eq!(reduced.accession, "ACC1");

        let summary = std::str::from_utf8(&reduced.summary).unwrap();
        let fields: Vec<&str> = summary.trim_end().split('\t').collect();

        assert_eq!(fields.len(), 7, "summary must be 7 columns, got: {summary}");
        assert_eq!(fields[0], "read1");
        assert_eq!(fields[1], "1");    // call_hit_level_v2 → always species level
        assert_eq!(fields[2], "1");    // species taxid
        assert_eq!(fields[3], "ACC1"); // accession
        assert_eq!(fields[4], "1");    // species_taxid from lineage
        assert_eq!(fields[5], "10");   // genus
        assert_eq!(fields[6], "100");  // family

        let dedup = std::str::from_utf8(&reduced.dedup).unwrap();
        assert!(dedup.starts_with("read1\tACC1\t"), "dedup m8: {dedup}");
    }

    #[test]
    fn test_build_taxon_counts_list_preserves_taxon_fields_and_sources() {
        let mut agg: AHashMap<Vec<i32>, AggBucket> = AHashMap::default();

        let mut bucket = AggBucket::default();
        bucket.nonunique_count = 5;
        bucket.unique_count = 2;
        bucket.base_count = 250;
        bucket.sum_percent_identity = 198.0;
        bucket.sum_alignment_length = 210.0;
        bucket.sum_e_value = -80.0;
        bucket.source_count_type.insert("NR".to_string());
        bucket.source_count_type.insert("NT".to_string());

        agg.insert(vec![11, 22, 33], bucket);

        let rows = build_taxon_counts_list(agg, "merged_NT_NR");
        assert_eq!(rows.len(), 1);

        let row = &rows[0];
        assert_eq!(row.tax_id, 11);
        assert_eq!(row.tax_level, 1);
        assert_eq!(row.genus_taxid, 22);
        assert_eq!(row.family_taxid, 33);
        assert_eq!(row.nonunique_count, 5);
        assert_eq!(row.unique_count, 2);
        assert_eq!(row.base_count, 250);
        assert_eq!(row.count_type, "merged_NT_NR");
        assert_eq!(
            row.source_count_type.as_ref().unwrap(),
            &vec!["NR".to_string(), "NT".to_string()]
        );
        assert_eq!(row.dcr, 2.5);
    }

    #[test]
    fn test_process_record_pair_skips_malformed_or_invalid_hits() {
        let mut agg: AHashMap<Vec<i32>, AggBucket> = AHashMap::default();
        let mut lineage_cache: AHashMap<(i32, i32), Vec<i32>> = AHashMap::default();
        let duplicate_clusters: DashMap<String, ClusterInfo> = DashMap::new();
        let should_keep = |_: &[i32]| true;

        let bad_hit = b"read1\t1\t0";
        let m8 = b"read1\tACC1\t99.0\t100\t0\t0\t1\t100\t1\t100\t1e-20\t200";

        process_record_pair(
            m8,
            bad_hit,
            &mut agg,
            &mut lineage_cache,
            &AHashMap::from_iter([(1, [1, 10, 100])]),
            &duplicate_clusters,
            &should_keep,
            "NT",
            None,
        )
            .expect("process_record_pair should not fail");

        assert!(agg.is_empty());
    }

    #[test]
    fn test_process_record_pair_populates_aggregations() {
        let mut agg: AHashMap<Vec<i32>, AggBucket> = AHashMap::default();
        let mut lineage_cache: AHashMap<(i32, i32), Vec<i32>> = AHashMap::default();
        let duplicate_clusters: DashMap<String, ClusterInfo> = DashMap::new();
        duplicate_clusters.insert(
            "read1".to_string(),
            ClusterInfo { size: 1, members: vec!["read1".to_string()] },
        );
        let should_keep = |_: &[i32]| true;

        let hit = b"read1\t1\t1\t0\t1\t10\t100";
        let m8 = b"read1\tACC1\t99.0\t100\t0\t0\t1\t100\t1\t100\t1e-20\t200";

        process_record_pair(
            m8,
            hit,
            &mut agg,
            &mut lineage_cache,
            &AHashMap::from_iter([(1, [1, 10, 100])]),
            &duplicate_clusters,
            &should_keep,
            "NT",
            None,
        )
            .expect("process_record_pair should succeed");

        assert!(!agg.is_empty());
        let bucket = agg.values().next().unwrap();
        assert_eq!(bucket.unique_count, 1);
        assert_eq!(bucket.nonunique_count, 1);
        assert_eq!(bucket.base_count, 100);
        assert!((bucket.sum_alignment_length - 100.0).abs() < 1e-9);
    }

    #[test]
    fn test_process_record_pair_multiplies_nr_alignment_length_for_merged_nt_nr() {
        let mut agg: AHashMap<Vec<i32>, AggBucket> = AHashMap::default();
        let mut lineage_cache: AHashMap<(i32, i32), Vec<i32>> = AHashMap::default();
        let duplicate_clusters: DashMap<String, ClusterInfo> = DashMap::new();
        duplicate_clusters.insert(
            "read1".to_string(),
            ClusterInfo { size: 1, members: vec!["read1".to_string()] },
        );
        let should_keep = |_: &[i32]| true;

        let hit = b"read1\t1\t1\t0\t1\t10\t100";
        let m8 = b"read1\tACC1\t99.0\t100\t0\t0\t1\t100\t1\t100\t1e-20\t200";

        process_record_pair(
            m8,
            hit,
            &mut agg,
            &mut lineage_cache,
            &AHashMap::from_iter([(1, [1, 10, 100])]),
            &duplicate_clusters,
            &should_keep,
            "merged_NT_NR",
            Some("NR"),
        )
            .expect("process_record_pair should succeed");

        let bucket = agg.values().next().unwrap();
        assert_eq!(bucket.base_count, 100);
        assert!((bucket.sum_alignment_length - 300.0).abs() < 1e-9);
    }

    #[test]
    fn test_summarize_m8_hits_filters_short_alignments_and_picks_best_bitscore() {
        let lineage_map = build_lineage_map();
        let acc2taxid_map = build_acc_map(&[("ACC1", 1), ("ACC2", 1), ("SHORT", 1)]);
        let should_keep = |_: &[i32]| true;

        let hits = vec![
            nr_record("read1", "SHORT", 20, 500.0), // alen < 50 → drop
            nr_record("read1", "ACC2", 100, 150.0),
            nr_record("read1", "ACC1", 100, 150.0),
        ];

        let reduced = summarize_m8_hits(
            7,
            "read1".to_string(),
            &hits,
            &lineage_map,
            &acc2taxid_map,
            &should_keep,
            50,
            false,
        )
            .expect("expected a reduced read");

        assert_eq!(reduced.seq, 7);
        // SHORT gone; ACC2 first among best-bitscore → first-wins on accession tie
        assert_eq!(reduced.accession, "ACC2");

        assert!(std::str::from_utf8(&reduced.dedup)
            .unwrap()
            .starts_with("read1\tACC2\t"));

        // call_hit_level_v2: always level 1, species taxid 1
        let summary = std::str::from_utf8(&reduced.summary).unwrap();
        let fields: Vec<&str> = summary.trim_end().split('\t').collect();
        assert_eq!(fields.len(), 7, "summary must be 7 columns: {summary}");
        assert_eq!(fields[0], "read1");
        assert_eq!(fields[1], "1");    // level (species)
        assert_eq!(fields[2], "1");    // taxid
        assert_eq!(fields[3], "ACC2"); // accession
        assert_eq!(fields[4], "1");    // species_taxid
        assert_eq!(fields[5], "10");   // genus
        assert_eq!(fields[6], "100");  // family
    }

    #[test]
    fn test_summarize_m8_hits_returns_none_when_all_hits_filtered_out() {
        let lineage_map = build_lineage_map();
        let acc2taxid_map = build_acc_map(&[("SHORT", 1)]);
        let should_keep = |_: &[i32]| true;

        let hits = vec![nr_record("read1", "SHORT", 20, 500.0)];

        let reduced = summarize_m8_hits(
            7,
            "read1".to_string(),
            &hits,
            &lineage_map,
            &acc2taxid_map,
            &should_keep,
            50,
            false,
        );

        assert!(reduced.is_none());
    }

    #[test]
    fn test_read_id_from_m8_line_basic() {
        assert_eq!(read_id_from_m8_line("read1\tACC1\tx"), Some("read1"));
    }

    #[test]
    fn test_read_id_from_m8_line_empty_first_field() {
        assert_eq!(read_id_from_m8_line("\tACC1\tx"), None);
    }

    #[test]
    fn test_shard_for_read_id_is_deterministic() {
        let a = shard_for_read_id("read1", 8);
        let b = shard_for_read_id("read1", 8);
        assert_eq!(a, b);
    }

    #[test]
    fn test_shard_for_read_id_handles_zero_workers() {
        let shard = shard_for_read_id("read1", 0);
        assert_eq!(shard, 0);
    }

    #[test]
    fn test_parse_summary_batch_skips_comments_and_blanks() {
        let batch = b"read1\tfoo\n#comment\n\nread2\tbar\n".to_vec();
        let lines = parse_summary_batch(batch);
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0], b"read1\tfoo".to_vec());
        assert_eq!(lines[1], b"read2\tbar".to_vec());
    }

    #[test]
    fn test_parse_m8_metrics_batch_skips_comments_and_blanks() {
        let batch = b"read1\t100\n#comment\n\nread2\t200\n".to_vec();
        let lines = parse_m8_metrics_batch(batch);
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0], b"read1\t100".to_vec());
        assert_eq!(lines[1], b"read2\t200".to_vec());
    }

    #[test]
    fn test_parse_m8_acc_batch_parses_read_and_accession() {
        let batch = b"read1\tACC1\textra\n#comment\nread2\tACC2   \n\tACC3\nbadline\n".to_vec();
        let lines = parse_m8_acc_batch(batch);
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0], b"read1\tACC1\n".to_vec());
        assert_eq!(lines[1], b"read2\tACC2\n".to_vec());
    }

    // Exercises the production aggregation helper, not a lookup reimplementation.
    fn nt_cluster_test_map(entries: &[(&str, u64)]) -> DashMap<String, ClusterInfo> {
        let map = DashMap::new();
        for &(id, size) in entries {
            map.insert(id.to_string(), ClusterInfo {
                size,
                members: vec![id.to_string()],
            });
        }
        map
    }

    fn nt_cluster_test_record(
        id: &str,
        taxid: i32,
        count_type: &str,
        clusters: &DashMap<String, ClusterInfo>,
        agg: &mut AHashMap<Vec<i32>, AggBucket>,
    ) -> Result<()> {
        let m8 = format!(
            "{}\tACC1\t99.0\t100\t0\t0\t1\t100\t1\t100\t1e-20\t200", id
        );
        let hit = format!("{}\t1\t{}\tACC1\t{}\t10\t100", id, taxid, taxid);
        process_record_pair(
            m8.as_bytes(), hit.as_bytes(), agg, &mut AHashMap::new(),
            &AHashMap::from_iter([(taxid, [taxid, 10, 100])]),
            clusters, &|_| true, count_type, None,
        )
    }

    #[test]
    fn test_nt_cluster_lookup_exact_precedence_and_singletons() {
        let clusters = nt_cluster_test_map(&[("read", 7), ("read/1", 1)]);
        let mut agg = AHashMap::new();
        nt_cluster_test_record("read/1", 1, "NT", &clusters, &mut agg).unwrap();
        let bucket = agg.get(&vec![1, 10, 100]).unwrap();
        assert_eq!(bucket.unique_count, 1);
        assert_eq!(bucket.nonunique_count, 1);
        assert_eq!(bucket.base_count, 100);
    }

    #[test]
    fn test_nt_cluster_lookup_preserves_separate_mate_assignments() {
        let clusters = nt_cluster_test_map(&[("read", 4)]);
        let mut agg = AHashMap::new();
        nt_cluster_test_record("read/1", 1, "NT", &clusters, &mut agg).unwrap();
        nt_cluster_test_record("read/2", 2, "NT", &clusters, &mut agg).unwrap();
        for taxid in [1, 2] {
            let bucket = agg.get(&vec![taxid, 10, 100]).unwrap();
            assert_eq!(bucket.unique_count, 1);
            assert_eq!(bucket.nonunique_count, 4);
            assert_eq!(bucket.base_count, 400);
            assert_eq!(bucket.sum_alignment_length, 100.0);
        }
        let genus = agg.get(&vec![10, 100]).unwrap();
        assert_eq!(genus.unique_count, 2);
        assert_eq!(genus.nonunique_count, 8);
    }

    #[test]
    fn test_nt_cluster_lookup_rescues_singleton() {
        let clusters = nt_cluster_test_map(&[("read", 1)]);
        let mut agg = AHashMap::new();
        nt_cluster_test_record("read/2", 1, "NT", &clusters, &mut agg).unwrap();
        assert_eq!(agg.get(&vec![1, 10, 100]).unwrap().nonunique_count, 1);
    }

    #[test]
    fn test_nt_cluster_lookup_missing_keys_error_without_aggregation() {
        let clusters = nt_cluster_test_map(&[("read", 4)]);
        for id in ["missing", "missing/1", "missing/2", "read/1/1", "read/3", "read.1"] {
            let mut agg = AHashMap::new();
            let error = nt_cluster_test_record(id, 1, "NT", &clusters, &mut agg)
                .unwrap_err().to_string();
            assert!(error.contains(id), "{}", error);
            assert!(error.contains("NT"), "{}", error);
            assert!(agg.is_empty());
        }
    }

    #[test]
    fn test_nt_cluster_lookup_nr_exact_weight_unchanged() {
        let clusters = nt_cluster_test_map(&[("read", 3)]);
        let mut agg = AHashMap::new();
        nt_cluster_test_record("read", 1, "NR", &clusters, &mut agg).unwrap();
        let bucket = agg.get(&vec![1, 10, 100]).unwrap();
        assert_eq!(bucket.unique_count, 1);
        assert_eq!(bucket.nonunique_count, 3);
        assert_eq!(bucket.base_count, 300);
    }

}

#[cfg(test)]
mod python_lineage_count_parity {
    use super::*;
    #[test]
    fn count_lineage_uses_database_and_cache_includes_signed_level() {
        let map = AHashMap::from_iter([(42, [11, 22, 33]), (0, [0, 22, 33])]);
        let clusters = DashMap::new();
        clusters.insert("read".to_string(), ClusterInfo { size: 1, members: vec![] });
        let m8 = b"read\tACC\t99\t100\t0\t0\t1\t100\t1\t100\t1e-20\t200";
        let mut cache = AHashMap::new();
        for (taxid, level, expected) in [
            (42, 1, vec![11, 22, 33]),
            (42, 2, vec![-100000042, 22, 33]),
            (42, 3, vec![-100000042, -200000042, 33]),
            (42, -1, vec![11, 22, 33]),
            (42, 0, vec![11, 22, 33]),
            (0, 1, vec![0, 22, 33]),
            (-1, -1, vec![-100, -200, -300]),
            (999, 1, vec![-100, -200, -300]),
            (42, 1, vec![11, 22, 33]),
        ] {
            let hit = format!("read\t{}\t{}\tACC\t9991\t9992\t9993", level, taxid);
            let mut agg = AHashMap::new();
            process_record_pair(m8, hit.as_bytes(), &mut agg, &mut cache,
                &map, &clusters, &|_| true, "NT", None).unwrap();
            assert!(agg.contains_key(&expected), "taxid={} level={} keys={:?}",
                taxid, level, agg.keys().collect::<Vec<_>>());
            assert!(!agg.contains_key(&vec![9991, 9992, 9993]));
        }
    }
}

#[cfg(test)]
mod duplicate_weighted_count_policy {
    use super::*;

    #[test]
    fn reports_weighted_count_without_reweighting_metrics() {
        assert!(READ_COUNTING_MODE == ReadCountingMode::CountAll);
        for db in ["NT", "NR", "merged_NT_NR"] {
            for key in [vec![11, 22, 33], vec![22, 33], vec![33]] {
                for (unique, weighted) in [(3u64, 12u64), (3, 3)] {
                    let mut bucket = AggBucket::default();
                    bucket.unique_count = unique;
                    bucket.nonunique_count = weighted;
                    bucket.base_count = 987;
                    bucket.sum_percent_identity = 270.0;
                    bucket.sum_alignment_length = 300.0;
                    bucket.sum_e_value = -60.0;
                    let mut agg = AHashMap::default();
                    agg.insert(key.clone(), bucket);
                    let rows = build_taxon_counts_list(agg, db);
                    assert_eq!(rows.len(), 1);
                    let row = &rows[0];
                    assert_eq!(row.count, weighted);
                    assert_eq!(row.unique_count, unique);
                    assert_eq!(row.nonunique_count, weighted);
                    assert_eq!(row.dcr, weighted as f64 / unique as f64);
                    assert_eq!(row.percent_identity, 90.0);
                    assert_eq!(row.alignment_length, 100.0);
                    assert_eq!(row.e_value, -20.0);
                    assert_eq!(row.base_count, 987);
                    assert_eq!(row.tax_id, key[0]);
                    assert_eq!(row.tax_level, (4 - key.len()) as u8);
                    assert_eq!(row.count_type, db);
                }
            }
        }
    }
}

#[cfg(test)]
mod initial_base_count_contract {
    use super::*;

    #[test]
    fn initial_base_count_zero_preserves_every_other_serialized_field() {
        for db in ["NT", "NR"] {
            let mut agg = AHashMap::new();
            for key in [vec![11, 22, 33], vec![22, 33], vec![33]] {
                let mut bucket = AggBucket::default();
                bucket.unique_count = 2;
                bucket.nonunique_count = 7;
                bucket.base_count = 850;
                bucket.sum_percent_identity = 180.0;
                bucket.sum_alignment_length = 250.0;
                bucket.sum_e_value = -60.0;
                bucket.source_count_type.insert("NT".to_string());
                bucket.source_count_type.insert("NR".to_string());
                agg.insert(key, bucket);
            }
            let generic = build_taxon_counts_list(agg, db);
            let mut initial = generic.clone();
            apply_initial_base_count_contract(&mut initial);
            assert_eq!(initial.len(), 3);
            for (before, after) in generic.iter().zip(&initial) {
                assert_eq!(before.base_count, 850);
                assert_eq!(after.base_count, 0);
                let mut expected = serde_json::to_value(before).unwrap();
                expected["base_count"] = serde_json::json!(0);
                assert_eq!(serde_json::to_value(after).unwrap(), expected);
            }
        }
    }

    #[test]
    fn generic_merged_base_count_and_nr_metric_scaling_are_unchanged() {
        let clusters = DashMap::new();
        clusters.insert("read".to_string(),
            ClusterInfo { size: 4, members: vec!["read".to_string()] });
        let mut agg = AHashMap::new();
        process_record_pair(
            b"read\tACC\t90\t100\t0\t0\t1\t100\t1\t100\t1e-20\t200",
            b"read\t1\t11\tACC\t11\t22\t33",
            &mut agg, &mut AHashMap::new(),
            &AHashMap::from_iter([(11, [11, 22, 33])]),
            &clusters, &|_| true, "merged_NT_NR", Some("NR"),
        ).unwrap();
        let rows = build_taxon_counts_list(agg, "merged_NT_NR");
        assert_eq!(rows.len(), 3);
        for row in rows {
            assert_eq!(row.base_count, 400);
            assert_eq!(row.unique_count, 1);
            assert_eq!(row.nonunique_count, 4);
            assert_eq!(row.count, 4);
            assert_eq!(row.alignment_length, 300.0);
        }
    }

    #[test]
    fn initial_base_count_empty_output_is_valid() {
        apply_initial_base_count_contract(&mut []);
    }
}

#[cfg(test)]
mod short_read_cluster_weight_tests {
    use super::*;

    #[test]
    fn exact_key_precedes_fragment_fallback() -> Result<()> {
        let clusters = DashMap::new();
        clusters.insert("read".into(), ClusterInfo { size: 7, members: vec![] });
        clusters.insert("read/1".into(), ClusterInfo { size: 2, members: vec![] });
        assert_eq!(short_read_cluster_weight(&clusters, "read")?, 7);
        assert_eq!(short_read_cluster_weight(&clusters, "read/1")?, 2);
        assert_eq!(short_read_cluster_weight(&clusters, "read/2")?, 7);
        Ok(())
    }

    #[test]
    fn missing_and_nested_fallback_keys_fail() {
        let clusters = DashMap::new();
        clusters.insert("read".into(), ClusterInfo { size: 7, members: vec![] });
        for id in ["missing", "missing/1", "read/1/1", "read/3"] {
            assert!(short_read_cluster_weight(&clusters, id).is_err(), "{}", id);
        }
    }
}

#[cfg(test)]
mod refined_summary_schema_tests {
    use super::*;

    async fn run_summary(summary: &str, db: &str, refined: bool) -> Result<Vec<serde_json::Value>> {
        let (mt,mr)=mpsc::channel(1);let (ht,hr)=mpsc::channel(1);
        mt.send(ParseOutput::Bytes(Bytes::from_static(
            b"x/1\tACC\t99\t30\t0\t0\t1\t30\t1\t30\t1e-9\t50\n"))).await?;
        ht.send(ParseOutput::Bytes(Bytes::from(format!("{}\n",summary)))).await?;
        drop(mt);drop(ht);
        let clusters=Arc::new(DashMap::new());
        clusters.insert("x".into(),ClusterInfo{size:7,members:Vec::new()});
        clusters.insert("x/1".into(),ClusterInfo{size:7,members:Vec::new()});
        let lineage=Arc::new(AHashMap::from_iter([(11,[11,111,1111])]));
        let (tx,mut rx)=mpsc::unbounded_channel();
        let keep=Arc::new(|_:&[i32]|true);
        if refined {
            generate_short_read_refined_taxon_counts(ReceiverStream::new(mr),ReceiverStream::new(hr),
                db,lineage,keep,clusters,tx,1,16).await?;
        } else {
            generate_taxon_count_json_from_m8(ReceiverStream::new(mr),ReceiverStream::new(hr),
                db,lineage,keep,clusters,tx,1,16).await?;
        }
        let mut rows=Vec::new();
        while let Some(item)=rx.recv().await {
            let ParseOutput::Bytes(bytes)=item else {return Err(anyhow!("Expected count bytes"));};
            rows.push(serde_json::from_slice(&bytes)?);
        }
        Ok(rows)
    }

    #[tokio::test]
    async fn refined_contig_columns_never_become_source_metadata() -> Result<()> {
        for db in ["NT","NR"] {
            let initial=run_summary("x/1\t1\t11\tACC\t11\t111\t1111",db,true).await?;
            let refined=run_summary("x/1\t1\t11\tACC\t11\t111\t1111\tNODE_1\tCONTIG_ACC\t11\t111\t1111",db,true).await?;
            assert_eq!(initial.len(),3);assert_eq!(refined.len(),3);
            for row in &refined {
                assert!(row.get("source_count_type").map_or(true,|v|v.is_null()));
                assert_eq!(row["unique_count"],1);assert_eq!(row["nonunique_count"],7);
                assert_eq!(row["alignment_length"],30.0);
                let previous=initial.iter().find(|x|x["tax_id"]==row["tax_id"]).unwrap();
                assert_eq!(previous,row);
            }
        }
        Ok(())
    }

    #[tokio::test]
    async fn merged_nr_source_and_length_conversion_are_preserved() -> Result<()> {
        let rows=run_summary("x/1\t1\t11\tACC\t11\t111\t1111\tNR","MERGED_NT_NR",false).await?;
        assert_eq!(rows.len(),3);
        for row in rows {
            assert_eq!(row["source_count_type"],serde_json::json!(["NR"]));
            assert_eq!(row["alignment_length"],90.0);
            assert_eq!(row["unique_count"],1);assert_eq!(row["nonunique_count"],7);
        }
        Ok(())
    }

    #[tokio::test]
    async fn refined_entry_rejects_merged_or_truncated_schema() {
        assert!(run_summary("x/1\t1\t11\tACC\t11\t111\t1111\tNR","NR",true).await.is_err());
        assert!(run_summary("x/1\t1\t11\tACC\t11\t111\t1111\tNODE_1\tACC","NT",true).await.is_err());
    }
}
