use clap::{Parser, ValueEnum};

#[derive(Debug, Clone, ValueEnum, Default, PartialEq)]
pub enum Technology {
    #[default]
    Illumina,
    ONT,
}

#[derive(Debug, Clone, ValueEnum, Default, PartialEq)]
pub enum TargetType {
    #[default]
    Viral,
    Bacterial,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum,  Default)]
pub enum LibraryType {
    #[default]
    DNA,
    RNA,
}

#[derive(Parser, Debug, Clone, Default)]
#[command(name = "myapp", version = "1.0")]
pub struct Arguments {

    #[arg(short, long)]
    pub module: String,

    #[arg(short = 'v', long = "verbose", action)]
    pub verbose: bool,

    #[arg(short = 'i', long = "file1")]
    pub file1: Option<String>,

    #[arg(short = 'I', long = "file2")]
    pub file2: Option<String>,

    #[arg(short = 'o', long = "out", help = "Output directory for all generated files. If not specified, a directory named '<sample_base>_YYYYMMDD' will be created in the current working directory.")]
    pub out_dir: Option<String>,

    #[arg(long)]
    pub nvme_scratch: Option<String>,

    #[arg(long, default_value_t = 50000000)]
    pub max_reads: usize,

    #[clap(long, help = "Optional fixed seed for reproducibility; defaults to OS entropy")]
    pub seed: Option<u64>,

    #[arg(long = "technology", default_value = "illumina", value_enum)]
    pub technology: Technology,

    #[arg(long)]
    pub min_read_len: Option<usize>,

    #[arg(long)]
    pub med_read_len: Option<usize>,

    #[arg(long)]
    pub max_read_len: Option<usize>,

    #[arg(long, default_value_t = 64)]
    pub threads: usize,

    #[arg(
        long = "use-smt",
        help = "Use Simultaneous Multi-Threading (logical cores). Improves throughput on I/O-heavy \
        steps (e.g., BLAST/Diamond) by up to 50% on AMD EPYC. Safe and recommended for large \
        databases.",
        default_value_t = false
    )]
    pub use_smt: bool,

    #[arg(short = 'q', long = "quality", default_value_t = 30)]
    pub quality: u8,

    #[arg(long, default_value_t = 10_000_000)]
    pub stall_threshold: u64,

    #[arg(long, default_value_t = 0)]
    pub stream_sleep_ms: u64,

    #[arg(short = 'a', long)]  // For host removal
    pub host_sequence : Option<String>,

    #[arg(long)]  // For human removal
    pub human_sequence : Option<String>,

    #[arg(long, help = "Optional path to pre-built minimap2 index for host reference (e.g., hg38.mmi)")]
    pub host_mm2_index: Option<String>,

    #[arg(long, help = "Optional path to pre-built minimap2 index for human reference (e.g., hg38.mmi)")]
    pub human_mm2_index: Option<String>,

    #[arg(short = 't', long)] // For target aligning
    pub target_sequence : Option<String>,

    #[arg(long, help = "Optional path to pre-built minimap2 index for target reference (e.g., covid.mmi)")]
    pub target_index: Option<String>,

    #[arg(long)]
    pub target_taxid : Option<String>,

    #[arg(long = "index")]
    pub ref_index : Option<String>,

    #[arg(long, default_value_t = false)]
    pub limit_align_threads: bool,

    #[arg(long, default_value_t = false)]
    pub dont_filter_reads: bool,

    #[arg(short = 'k', long = "kdb")]
    pub kraken_db : Option<String>,

    #[arg(long)]
    pub adapter_fasta : Option<String>,

    #[arg(long, default_value = "ercc_sequences.fasta")]
    pub ercc_sequence : Option<String>,

    #[arg(long, help = "Optional path to pre-built minimap2 index for ERCC reference (e.g., ercc.mmi)")]
    pub ercc_index: Option<String>,

    #[arg( long = "target_type", default_value = "viral", value_enum)]
    pub target_type: TargetType,

    #[arg(long, default_value_t = 10)]
    pub min_depth: usize,

    #[arg(long, default_value_t = 0.0006)] // assumes about 20 mutations between 2 random samples
    pub bcftools_call_theta: f64,  // (this is an overestimate to increase sensitivity)

    #[arg(long)]
    pub primer_bed_path : Option<String>,

    #[arg(long, default_value = "ercc.bowtie2.tar")]
    pub ercc_bowtie2_index : String,

    #[arg(long)]
    pub kallisto_index : Option<String>,

    #[arg(long)]
    pub host_bowtie2_index : Option<String>,

    #[arg(long, default_value = "human.bowtie2.tar")]
    pub human_bowtie2_index : String,

    #[arg(long)]
    pub host_hisat2_index : Option<String>,

    #[arg(long, default_value = "human.hisat2.tar")]
    pub human_hisat2_index : String,

    #[arg(long)]
    pub host_star_index : Option<String>,

    #[arg(long, default_value = "human.star.tar.gz")]
    pub human_star_index : String,

    #[arg(long, default_value_t = true)]
    pub human_host: bool,

    #[arg(long, default_value_t = 1000000)]
    pub max_subsample: usize,

    #[arg(long, default_value_t = 1_528_186_360_278)]
    pub nt_db_size: usize,

    #[arg(long, default_value = "taxid-lineages.db")]
    pub taxid_lineages_db: String,

    #[arg(long, default_value = "accession2_taxid_sled.db")]
    pub acc2taxid_db: String,

    #[arg(long)]
    pub taxon_whitelist: Option<String>,

    #[arg(long)]
    pub taxon_blacklist: Option<String>,

    #[arg(long)]
    pub deuterostome_list: Option<String>,

    #[clap(long)]
    pub duplicate_cluster_sizes: Option<String>,

    #[arg(long, default_value_t = 36)]
    pub min_alignment_length: u64,

    #[clap(
        long,
        value_delimiter = ',',
        value_parser = clap::value_parser!(i32),
        default_value = "1,287,562,9606,10239",
        help = "Comma-separated list of test taxids (e.g., 562,287)"
    )]
    pub test_taxids: Vec<i32>,

    #[clap(
        long,
        value_delimiter = ',',
        value_parser = clap::value_parser!(String),
        default_value = "A00020,A01121",
        help = "Comma-separated list of test accessions (e.g., A01121)"
    )]
    pub test_accessions: Vec<String>,

    #[arg(long, default_value = "nt.fa")]
    pub nt: Option<String>,

    #[arg(long, default_value = "nr.fa")]
    pub nr: Option<String>,

    #[arg(long, default_value = "nr.dmnd")]
    pub diamond_db: Option<String>,

    #[arg(long, default_value_t = 100)]
    pub min_contig_length: usize,

    #[arg(long, default_value = "nt_index.fst")]
    pub nt_offset_db : Option<String>,

    #[arg(long, default_value = "nr_index.fst")]
    pub nr_offset_db : Option<String>,

    #[arg(long, default_value = "nt_info.tab")]
    pub nt_info_tab: Option<String>,

    #[arg(long, default_value = "nt_split")]
    pub nt_split_dir: String,

    #[arg(long, default_value_t = false)]
    pub use_diamond: bool,

    #[arg(long, default_value = "nrDB")]
    pub mmseqs_db: Option<String>,

    #[arg(long = "distributed", action)]
    pub distributed: bool,

    #[arg(
        long = "distributed-workers",
        value_name = "N",
        help = "Number of READY distributed MMseqs/diamond CPU workers to use"
    )]
    pub distributed_workers: Option<usize>,

    #[arg(long, default_value = "/efs")]
    pub efs_base_dir: String,

    #[arg(long, default_value = "/efs/runs")]
    pub efs_runs_dir: String,

    #[arg(long, default_value_t = false)]
    pub no_version_check: bool,

    #[arg(
        long = "mm2-plus",
        action,
        help = "Use mm2-plus instead of vanilla minimap2 for minimap2-compatible alignment steps"
    )]
    pub mm2_plus: bool,

    #[arg(long = "library_type", default_value = "dna", value_enum)]
    pub library_type: LibraryType,

    #[arg(
        long = "guppy-basecaller-setting",
        default_value = "hac",
        help = "Guppy basecaller setting. 'super' uses Flye --nano-hq; all other values use --nano-raw."
    )]
    pub guppy_basecaller_setting: String,

    #[arg(
        long = "polishing-iterations",
        default_value_t = 1,
        help = "Number of Flye polishing iterations."
    )]
    pub polishing_iterations: usize,

    /// Absolute path to mamba; defaults to $HOME/miniforge3/bin/mamba.
    #[arg(long = "amr-rgi-mamba", value_name = "PATH")]
    pub amr_rgi_mamba: Option<std::path::PathBuf>,

    /// RGI environment prefix; defaults to $HOME/miniforge3/envs/rgi.
    #[arg(long = "amr-rgi-prefix", value_name = "PATH")]
    pub amr_rgi_prefix: Option<std::path::PathBuf>,

    /// AMR input mode.
    ///
    /// raw:
    ///   Input FASTQs require host filtering.
    ///
    /// filtered:
    ///   Input is assumed to have already passed the host-filtering stage.
    #[arg(
    long = "amr-input-mode",
    default_value = "raw",
    value_parser = ["raw", "filtered"]
    )]
    pub amr_input_mode: String,

    #[arg(long = "amr-pre-dedup-file1", help = "Filtered AMR mode: host-filtered/pre-dedup R1 FASTQ used for duplicate re-expansion")]
    pub amr_pre_dedup_file1: Option<String>,

    #[arg(long = "amr-pre-dedup-file2", help = "Filtered AMR mode: optional host-filtered/pre-dedup R2 FASTQ used for duplicate re-expansion")]
    pub amr_pre_dedup_file2: Option<String>,

    #[arg(long = "amr-duplicate-clusters", help = "Filtered AMR mode: CZ ID clusters.csv mapping representative read id to read id")]
    pub amr_duplicate_clusters: Option<String>,

    #[arg(
        long = "amr-filtered-contigs",
        help = "Filtered AMR mode: contigs FASTA corresponding to the supplied filtered sample"
    )]
    pub amr_filtered_contigs: Option<String>,

    /// Root of a prepared local RGI database; must contain localDB/.
    #[arg(
        long = "amr-rgi-db",
        help = "AMR: prepared RGI database root containing localDB/"
    )]
    pub amr_rgi_db: Option<String>,


    #[arg(
        long = "amr-kma-db",
        help = "AMR: KMA CARD reference database prefix"
    )]
    pub amr_kma_db: Option<String>,

    #[arg(
        long = "amr-card-json",
        help = "AMR: path to the CARD card.json model metadata database"
    )]
    pub amr_card_json: Option<String>,

    #[arg(long = "amr-card-ontology", help = "AMR reporting: CARD ontology.json containing highLevelDrugClasses (not card.json)")]
    pub amr_card_ontology: Option<String>,


}
