//! src/config/defs.rs

use std::cmp::min;
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::Arc;

use anyhow::anyhow;
use lazy_static::lazy_static;
use log::LevelFilter;
use once_cell::sync::Lazy;
use rand::rngs::StdRng;
use rayon::ThreadPool;
use serde::{Deserialize, Serialize};
use serde_json::Error as SerdeJsonError;
use tokio::sync::Semaphore;
use tokio::task::JoinError;

use crate::cli::Arguments;

// External software
pub const GZIP_EXT: &str = "gz";
pub const FASTP_TAG: &str = "fastp";
pub const PIGZ_TAG: &str = "pigz";
pub const H5DUMP_TAG: &str = "h5dump";
pub const MINIMAP2_TAG: &str = "minimap2";
pub const MM2_PLUS_TAG: &str = "mm2plus";
pub const SAMTOOLS_TAG: &str = "samtools";
pub const BCFTOOLS_TAG: &str = "bcftools";
pub const KRAKEN2_TAG: &str = "kraken2";
pub const IVAR_TAG: &str = "ivar";
pub const MUSCLE_TAG: &str = "muscle";
pub const MAFFT_TAG: &str = "mafft";
pub const QUAST_TAG: &str = "quast.py";
pub const NUCMER_TAG: &str = "nucmer";
pub const SHOW_COORDS_TAG: &str = "show-coords";
pub const SEQKIT_TAG: &str = "seqkit";
pub const BOWTIE2_TAG: &str = "bowtie2";
pub const HISAT2_TAG: &str = "hisat2";
pub const KALLISTO_TAG: &str = "kallisto";
pub const STAR_TAG: &str = "STAR";
pub const CZID_DEDUP_TAG: &str = "czid-dedup";
pub const DIAMOND_TAG: &str = "diamond";
pub const SPADES_TAG: &str = "spades.py";
pub const BLASTN_TAG: &str = "blastn";
pub const BLASTX_TAG: &str = "blastx";
pub const MAKEBLASTDB_TAG: &str = "makeblastdb";
pub const SORT_TAG: &str = "sort";
pub const MMSEQS_TAG: &str = "mmseqs";
pub const FLYE_TAG: &str = "flye";
pub const RGI_TAG: &str = "rgi";

pub const NT_TAG: &str = "nt";
pub const NR_TAG: &str = "nr";

// Taxonomy defs
pub type Taxid = i32;
pub type Lineage = [i32; 3];
pub const INVALID_CALL_BASE_ID: i32 = -100;

pub const LOG_NORMAL_POSITIVE_DOUBLE: f64 = 1e-200;
pub const MIN_NORMAL_POSITIVE_DOUBLE: f64 = f64::MIN_POSITIVE;

pub const CONFORMING_PREAMBLE: &str = ">family_nr:-300:family_nt:-300:genus_nr:-200:genus_nt:-200:species_nr:-100:species_nt:-100:";

pub const SMT_MODEST_MULTIPLIER: f32 = 1.3_f32;

pub static SIMD_LEVEL: Lazy<SimdLevel> = Lazy::new(|| {
    crate::utils::system::detect_simd_level()
});


/// Numeric tool version; suffixes and fourth/build components are ignored.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct ToolVersion {
    pub major: u32,
    pub minor: u32,
    pub patch: u32,
}

impl ToolVersion {
    pub const fn new(major: u32, minor: u32, patch: u32) -> Self {
        Self { major, minor, patch }
    }
}

impl std::fmt::Display for ToolVersion {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}.{}.{}", self.major, self.minor, self.patch)
    }
}

impl std::str::FromStr for ToolVersion {
    type Err = String;

    fn from_str(token: &str) -> Result<Self, Self::Err> {
        let start = token.find(|c: char| c.is_ascii_digit())
            .ok_or_else(|| format!("No numeric version found in {:?}", token))?;
        let mut values = [0_u32; 3];
        for (value, part) in values.iter_mut().zip(token[start..].split('.')) {
            let digits: String = part.chars()
                .take_while(|c| c.is_ascii_digit()).collect();
            if digits.is_empty() {
                return Err(format!("Invalid version component in {:?}", token));
            }
            *value = digits.parse::<u32>()
                .map_err(|e| format!("Invalid version {:?}: {}", token, e))?;
            // Stop at suffixes: 24-r1122 is 24, not 241122.
            if digits.len() != part.len() {
                break;
            }
        }
        Ok(Self::new(values[0], values[1], values[2]))
    }
}

#[cfg(test)]
mod tool_version_tests {
    use super::ToolVersion;

    #[test]
    fn parses_tool_tokens() {
        for (token, expected) in [
            ("v2.2.8.188", (2, 2, 8)),
            ("v2.2.9.190", (2, 2, 9)),
            ("2.24-r1122", (2, 24, 0)),
            ("2.2.1", (2, 2, 1)),
            ("2.12.0+", (2, 12, 0)),
            ("7.525", (7, 525, 0)),
            ("1.19", (1, 19, 0)),
            ("2", (2, 0, 0)),
            ("2.2.9-rc1", (2, 2, 9)),
        ] {
            assert_eq!(token.parse::<ToolVersion>().unwrap(),
                       ToolVersion::new(expected.0, expected.1, expected.2));
        }
    }

    #[test]
    fn rejects_invalid_tokens() {
        for token in ["", "version", "v", "2..9", "2.", "4294967296.0.0"] {
            assert!(token.parse::<ToolVersion>().is_err(), "{}", token);
        }
    }

    #[test]
    fn compares_numeric_components() {
        assert!(ToolVersion::new(2, 2, 8) < ToolVersion::new(2, 2, 9));
        assert!(ToolVersion::new(2, 3, 0) > ToolVersion::new(2, 2, 9));
        assert!(ToolVersion::new(2, 10, 0) > ToolVersion::new(2, 9, 99));
        assert_eq!(ToolVersion::new(2, 2, 9).to_string(), "2.2.9");
    }
}

lazy_static! {
    pub static ref TOOL_VERSIONS: HashMap<&'static str, ToolVersion> = {
        let mut m = HashMap::new();
        m.insert(SAMTOOLS_TAG, ToolVersion::new(1, 19, 0));
        m.insert(BCFTOOLS_TAG, ToolVersion::new(1, 19, 0));
        m.insert(MINIMAP2_TAG, ToolVersion::new(2, 24, 0));
        m.insert(MM2_PLUS_TAG, ToolVersion::new(1, 3, 0));
        m.insert(KRAKEN2_TAG, ToolVersion::new(2, 1, 0));
        m.insert(PIGZ_TAG, ToolVersion::new(2, 5, 0));
        m.insert(FASTP_TAG, ToolVersion::new(0, 23, 2));
        m.insert(MAFFT_TAG, ToolVersion::new(7, 5, 0));
        m.insert(QUAST_TAG, ToolVersion::new(5, 2, 0));
        m.insert(SEQKIT_TAG, ToolVersion::new(2, 10, 0));
        m.insert(BOWTIE2_TAG, ToolVersion::new(2, 5, 0));
        m.insert(KALLISTO_TAG, ToolVersion::new(0, 5, 0));
        m.insert(HISAT2_TAG, ToolVersion::new(2, 2, 0));
        m.insert(STAR_TAG, ToolVersion::new(2, 7, 0));
        m.insert(CZID_DEDUP_TAG, ToolVersion::new(0, 1, 0));
        m.insert(DIAMOND_TAG, ToolVersion::new(2, 2, 9));
        m.insert(SPADES_TAG, ToolVersion::new(4, 2, 0));
        m.insert(BLASTN_TAG, ToolVersion::new(2, 12, 0));
        m.insert(BLASTX_TAG, ToolVersion::new(2, 12, 0));
        m.insert(MAKEBLASTDB_TAG, ToolVersion::new(2, 12, 0));
        m.insert(MMSEQS_TAG, ToolVersion::new(0, 0, 0));
        m.insert(FLYE_TAG, ToolVersion::new(2, 9, 0));
        m.insert(RGI_TAG, ToolVersion::new(6, 0, 0));
        m
    };
}

lazy_static! {
    static ref TOOL_THREAD_CAPS: HashMap<&'static str, usize> = {
        let mut m = HashMap::new();
        m.insert("bowtie2", 64);
        m.insert("hisat2", 64);
        m.insert("minimap2", 64);
        m.insert("samtools", 32);     // Sort is I/O-bound
        m.insert("spades", 128);      // Compute-heavy
        // DIAMOND is bounded by the caller's CPU budget, not a fixed cap.
        m.insert("fastp", 32);        // I/O-bound
        m.insert("pigz", 16);         // Compression scales poorly >16
        m.insert("kraken2", 64);      // Memory/I/O heavy
        m
    };
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SamtoolsSubcommand {
    View,
    Fastq,
    Stats,
    Sort,
    Index,
    Mpileup,
    Consensus,
    Depth,
    Ampliconclip,
    Fixmate
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BcftoolsSubcommand {
    Call,
    Consensus,
    Mpileup,
    View
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum IvarSubcommand {
    Consensus
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SeqkitSubcommand {
    Stats,
    Rmdup,
    Rename
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum KallistoSubcommand {
    Index,
    Quant
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DiamondSubcommand {
    Blastx
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RgiSubcommand {
    Load,
    Bwt,
    Main,
    KmerQuery,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CoreAllocation {
    Maximal,
    High,
    Low,
    Minimal
}

// Enum to specify the data type for tuning batch sizes
#[derive(Clone, Copy, Debug)]
pub enum StreamDataType {
    JustBytes,        // Streamed Vec<u8> from samtools, minimap2, BWA, etc.
    IlluminaFastq, // SequenceRecord for Illumina FASTQ or FASTA
    OntFastq,      // SequenceRecord for ONT FASTQ or FASTA
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ReadCountingMode {
    CountAll,
    CountUnique,
}
// Match Python COUNT_ALL: report duplicate-weighted counts.
pub const READ_COUNTING_MODE: ReadCountingMode = ReadCountingMode::CountAll;


// For specifying which read (or read pairs are validated fore size.
#[derive(Debug)]
pub struct ReadStats {
    pub raw_reads: u64,
    pub raw_bases: u64,

    pub undersized: u64,
    pub validated: u64,
    pub validated_bases: u64,
    pub oversized: u64,

    pub unpaired_r1: u64,
    pub unpaired_r2: u64,

    pub validation_too_short: u64,
    pub validation_normal: u64,
    pub validation_long: u64,
    pub validation_too_long: u64,
}

/// Samtools stats output
#[derive(Debug)]
pub struct SamtoolsStats {
    pub summary: HashMap<String, String>,
    pub insert_sizes: Vec<(u32, u64)>,
    pub total_pairs: u64
}

// Static Filenames
pub const NUCMER_DELTA: &str = "alignment.delta";

// Static Parameters
pub const IVAR_QUAL_THRESHOLD: usize = 20;
pub const IVAR_FREQ_THRESHOLD: f64 = 0.75;

pub const FASTA_TAG: &str = "fasta";
pub const FASTQ_TAG: &str = "fastq";
pub const FASTA_EXTS: &[&'static str] = &["fasta", "fa", "fna", "faa", "ffn", "frn"];
pub const FASTQ_EXTS: &[&'static str] = &["fastq", "fq"];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SimdLevel {
    Scalar,
    Avx2,
    Avx512,
}

#[derive(Debug, Clone)]
pub struct GpuInfo {
    pub index: usize,              // 0-based
    pub name: String,              // e.g. "NVIDIA H100 80GB HBM3" or "Apple M2"
    pub memory_mib: Option<u64>,   // total VRAM in MiB (None if unknown)
    pub is_discrete: bool,         // true for dedicated card, false for integrated
    pub driver: Option<String>,    // e.g. "550.90.07" or None
}

#[derive(Debug, Clone)]
pub struct GpuDetection {
    pub count: usize,
    pub gpus: Vec<GpuInfo>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NRAlignmentBackend {
    Diamond,          // always CPU
    MmseqsCpu,
    MmseqsGpu,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ExecutionMode {
    Single,
    Distributed,
}

impl Default for ExecutionMode {
    fn default() -> Self {
        ExecutionMode::Single
    }
}


#[derive(Clone, Debug)]
pub struct RunConfig {
    pub cwd: PathBuf,
    pub ram_temp_dir: PathBuf,
    pub out_dir: PathBuf,
    pub args: Arguments,
    pub thread_pool: Arc<ThreadPool>,
    pub maximal_semaphore: Arc<Semaphore>,
    pub base_buffer_size: usize,
    pub input_size: u64,
    pub physical_cores: usize,
    pub max_cores: usize,
    pub available_ram: u64,
    pub rng: StdRng,
    pub log_level: LevelFilter,
    pub base_backpressure_pause: u64,
    pub simd: SimdLevel,
    pub gpu_info: GpuDetection,
    pub has_gpu: bool,
    pub alignment_backend: NRAlignmentBackend,
    pub execution_mode: ExecutionMode,
    pub efs_base_dir: PathBuf,
    pub efs_runs_dir: PathBuf,
    pub run_id: String,
    pub distributed_workers: usize,
}

pub fn resolve_distributed_workers(
    distributed: bool,
    requested_workers: Option<usize>,
) -> Result<usize, PipelineError> {
    match (distributed, requested_workers) {
        (false, Some(_)) => Err(PipelineError::InvalidConfig(
            "--distributed-workers requires --distributed".to_string(),
        )),

        (true, Some(n)) if n > 0 => Ok(n),

        (true, Some(_)) => Err(PipelineError::InvalidConfig(
            "--distributed-workers must be greater than zero".to_string(),
        )),

        (true, None) => Err(PipelineError::InvalidConfig(
            "--distributed requires --distributed-workers N".to_string(),
        )),

        (false, None) => Ok(0),
    }
}

/// Internal structure for grouped batch processing of read hits.
#[derive(Debug, Clone)]
pub struct ReducedRead {
    pub seq: u64,
    pub dedup: Vec<u8>,
    pub summary: Vec<u8>,
    pub accession: String,
}

#[derive(Serialize, Deserialize, Debug, Clone)]
pub struct TaxonSeqLocation {
    pub taxid: i32,
    pub first_byte: u64,
    pub last_byte: u64,
    pub hit_type: String,
}

#[derive(Clone)]
pub struct ClusterInfo {
    pub size: u64,                  // Cluster size (used by generate_taxon_counts, process_assembly)
    pub members: Vec<String>,       // All member IDs (rep at [0]) — used by non-host in CountAll
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PairingMode {
    Strict,
    Relaxed,
}

pub type DuplicateClusters = HashMap<String, ClusterInfo>;

pub fn allocate_tool_threads(
    core_allocation: CoreAllocation,
    requested_threads: usize,
    max_cores: usize,
    physical_cores: usize,
    use_smt: bool,
    tag: &str,
    subcommand: Option<&str>,
) -> usize {
    let max_cores =
        min(max_cores, requested_threads.max(1));

    let mut allocation = match core_allocation {
        CoreAllocation::Maximal => max_cores,
        CoreAllocation::High => {
            ((max_cores as f32 * 0.75) as usize).max(1)
        }
        CoreAllocation::Low => {
            (max_cores / 3).max(1)
        }
        CoreAllocation::Minimal => 1,
    };

    let prefer_physical = match tag {
        DIAMOND_TAG
        | MINIMAP2_TAG
        | KRAKEN2_TAG
        | KALLISTO_TAG
        | MAFFT_TAG
        | MMSEQS_TAG => false,

        BOWTIE2_TAG
        | HISAT2_TAG
        | SPADES_TAG
        | FASTP_TAG
        | PIGZ_TAG => true,

        _ => false,
    };

    if prefer_physical && use_smt {
        allocation =
            allocation.min(physical_cores);
    } else if !prefer_physical && use_smt && tag != DIAMOND_TAG {
        // DIAMOND keeps the caller's allocation; other tools retain
        // the existing modest-SMT policy.
        let modest_max =
            (physical_cores as f32
                * SMT_MODEST_MULTIPLIER)
                .ceil() as usize;

        allocation =
            allocation.min(modest_max);
    }

    if let Some(cap) =
        TOOL_THREAD_CAPS.get(tag)
    {
        allocation =
            allocation.min(*cap);
    }

    match (tag, subcommand) {
        (PIGZ_TAG, _) => allocation.min(16),
        (FASTP_TAG, _) => allocation.min(32),
        (BCFTOOLS_TAG, Some("mpileup")) => allocation.min(16),
        (HISAT2_TAG, _) => allocation.min(64),
        _ => allocation,
    }
}

pub fn allocate_mmseqs_threads(
    requested_threads: usize,
    max_cores: usize,
    physical_cores: usize,
    use_smt: bool,
) -> usize {
    let base = allocate_tool_threads(
        CoreAllocation::Maximal,
        requested_threads,
        max_cores,
        physical_cores,
        use_smt,
        MMSEQS_TAG,
        Some("search"),
    );

    // Scale based on physical scale of the machine.
    let threads = match max_cores {
        0..=64 => base.min(56),      // small machines / MacBook
        65..=128 => base.min(112),   // r6id.32xlarge
        129..=192 => base.min(160),  // r8id.48xlarge class
        _ => base.min(224),          // 256+ core EPYC permanent nodes
    };

    // Final safety cap (never use 100% of cores).
    threads.min(max_cores * 9 / 10)
}

impl RunConfig {
    /// Executable used for the minimap2-compatible CLI.
    ///
    /// `MINIMAP2_TAG` remains the logical tool-family tag for argument
    /// generation and resource allocation; this method selects only the
    /// executable that is spawned.
    pub fn minimap2_executable(&self) -> &'static str {
        if self.args.mm2_plus {
            MM2_PLUS_TAG
        } else {
            MINIMAP2_TAG
        }
    }

    pub fn get_core_allocation(&self, tag: &str, subcommand: Option<&str>) -> CoreAllocation {
        match (tag, subcommand) {
            (MINIMAP2_TAG, _) | (KRAKEN2_TAG, _) | (MAFFT_TAG, _) | (NUCMER_TAG, _) | (FASTP_TAG, _)
            | (PIGZ_TAG, _) | (BOWTIE2_TAG, _) | (KALLISTO_TAG, _) | (DIAMOND_TAG, _) |
            (SPADES_TAG, _) | (BLASTN_TAG, _) | (BLASTX_TAG, _) | (HISAT2_TAG, _)
            | (MAKEBLASTDB_TAG, _) | (MMSEQS_TAG, _) | (FLYE_TAG, _) => CoreAllocation::Maximal,
            (SAMTOOLS_TAG, Some("sort")) | (BCFTOOLS_TAG, Some("mpileup")) |
            (BCFTOOLS_TAG, Some("call")) | (QUAST_TAG, _) | (MUSCLE_TAG, _) => CoreAllocation::High,
            (SAMTOOLS_TAG, Some("view")) | (SAMTOOLS_TAG, Some("stats")) |
            (SAMTOOLS_TAG, Some("depth")) | (BCFTOOLS_TAG, Some("view")) | (SEQKIT_TAG, _) => CoreAllocation::Low,
            (IVAR_TAG, _) | (SHOW_COORDS_TAG, _) | (H5DUMP_TAG, _) => CoreAllocation::Minimal,
            _ => CoreAllocation::Minimal,
        }
    }

    pub fn mmseqs_threads(&self) -> usize {
        allocate_mmseqs_threads(
            self.args.threads,
            self.max_cores,
            self.physical_cores,
            self.args.use_smt,
        )
    }

    pub fn thread_allocation(
        &self,
        tag: &str,
        subcommand: Option<&str>,
    ) -> usize {
        allocate_tool_threads(
            self.get_core_allocation(tag, subcommand),
            self.args.threads,
            self.max_cores,
            self.physical_cores,
            self.args.use_smt,
            tag,
            subcommand,
        )
    }
}

#[derive(thiserror::Error, Debug)]
pub enum PipelineError {

    // File-related errors
    #[error("File not found: {0}")]
    FileNotFound(PathBuf),

    #[error("Should be a directory: {0}")]
    NotDirectory(PathBuf),

    #[error("I/O error: {0}")]
    IOError(String),

    #[error("Wrong extension: {0}")]
    WrongExtension(String),

    // Format-related errors
    #[error("Invalid FASTQ format in {0}")]
    InvalidFastqFormat(String),

    #[error("Invalid FASTA format in {0}")]
    InvalidFastaFormat(String),

    #[error("Invalid configuration: {0}")]
    InvalidConfig(String),

    // Stream-related errors
    #[error("Stream data dropped unexpectedly")]
    StreamDataDropped,

    #[error("Empty stream encountered")]
    EmptyStream,

    // Tool and execution errors
    #[error("Tool execution failed: {tool} with error: {error}")]
    ToolExecution { tool: String, error: String },

    #[error("Argument missing: {0}")]
    MissingArgument(String),

    // Bioinformatics-specific errors
    #[error("Reference sequence retrieval failed: {0}")]
    ReferenceRetrievalFailed(String),

    #[error("No sequences matched target taxonomy ID: {0}")]
    NoTargetSequences(String),

    #[error("No alignments.")]
    NoAlignments,

    // ¯\_(ツ)_/¯
    #[error("{0}")]
    Other(#[from] anyhow::Error),
}

impl From<std::io::Error> for PipelineError {
    fn from(err: std::io::Error) -> Self {
        PipelineError::IOError(err.to_string())
    }
}

impl From<JoinError> for PipelineError {
    fn from(err: JoinError) -> Self {
        PipelineError::Other(anyhow::Error::new(err))
    }
}

impl From<SerdeJsonError> for PipelineError {
    fn from(err: SerdeJsonError) -> Self {
        PipelineError::Other(anyhow::Error::new(err))
    }
}

impl From<tokio::sync::oneshot::error::RecvError> for PipelineError {
    fn from(err: tokio::sync::oneshot::error::RecvError) -> Self {
        PipelineError::Other(anyhow!("Oneshot receive failed: {}", err))
    }
}