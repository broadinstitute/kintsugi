use std::path::PathBuf;

use clap::{Parser, Subcommand};

/// A ceiling that is ON by default and is disabled by NAME, not by omission: the value
/// `off` turns it off, anything else parses as the numeric ceiling. This keeps `0` as the
/// STRICTEST setting (reject everything the ceiling measures) rather than overloading it
/// to mean "disabled" — a floor of 0 means no floor; a ceiling of 0 means no tolerance.
#[derive(Clone, Copy, Debug)]
pub struct Ceiling(pub Option<f64>);

impl std::str::FromStr for Ceiling {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        if s.eq_ignore_ascii_case("off") {
            return Ok(Ceiling(None));
        }
        let v = s
            .parse::<f64>()
            .map_err(|e| format!("expected a number or 'off': {e}"))?;
        // `NaN` parses as an f64, and every comparison with it is false, so a NaN ceiling would
        // never fire: the gate silently off, with provenance recording `NaN`, not `off`. An
        // infinite ceiling is the same silence spelled differently, and a negative one rejects
        // everything for a reason no value can have. Off is the literal `off`.
        if !v.is_finite() || v < 0.0 {
            return Err(format!(
                "expected a finite number >= 0, or 'off' to disable the ceiling; got {s}"
            ));
        }
        Ok(Ceiling(Some(v)))
    }
}

/// `--help` heading for the inputs and switches that change which calls a run makes: every flag
/// whose help says CHANGES CALLS sits here (never under the emit-only heading), and
/// `src/wdl_drift.rs` holds each to a WDL input.
pub const CALL_CHANGING: &str = "Call classes and call-changing inputs (CHANGES CALLS)";

/// `--version`: the release, then the git commit the binary was built from and whether tracked
/// files had uncommitted changes (`build.rs`; `unknown` without a `.git` unless the builder sets
/// `KINTSUGI_GIT_COMMIT`/`KINTSUGI_GIT_DIRTY`). The release stays the second word of the line
/// (`kintsugi 0.1.36 (commit …, dirty: no)`), which is what the WDLs record.
pub const VERSION_LINE: &str = concat!(
    env!("CARGO_PKG_VERSION"),
    " (commit ",
    env!("KINTSUGI_GIT_COMMIT"),
    ", dirty: ",
    env!("KINTSUGI_GIT_DIRTY"),
    ")"
);

#[derive(Parser, Debug)]
#[command(
    name = "kintsugi",
    about = "Kintsugi — detect gene fusions from BAM/CRAM using gene-unique k-mers",
    version = VERSION_LINE
)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Command,
}

#[derive(Subcommand, Debug)]
pub enum Command {
    /// Detect gene fusions from a BAM/CRAM using a pre-built k-mer index
    ///
    /// Every term of art in this help (read, fragment, molecule, recruit, footprint, wall,
    /// junction interval, C track, CHANGES CALLS) is defined once in docs/GLOSSARY.md; its
    /// "Counting units" section says which unit each count and floor reads: a count named for
    /// reads counts records, for fragments read names, for molecules copies collapsed.
    Fusions(FusionsArgs),

    /// Search a sample's reads for a previously-observed fusion junction by its
    /// genome-novel k-mers.
    ///
    /// `fusions` answers "is there a fusion here?"; this answers "is THIS junction here?"
    /// — the follow-up question for a patient whose fusion was already called. The
    /// signature derives from files the diagnostic run already wrote: the novel-runs TSV and
    /// the junction calls TSV for a two-gene junction (`--novel`, `--junctions`), and the
    /// breakends TSV for an insertion-bridged fusion (`--breakends`); no alignment, index, or
    /// assembly is involved, and
    /// the de-novo caller should still run on every longitudinal sample — genotyping is
    /// for the regime BELOW its support floor.
    Genotype(GenotypeArgs),

    /// Build a gene-unique k-mer index from a reference FASTA + GTF
    ///
    /// The artifact is stamped with a build fingerprint (docs/CONFIGURATION.md, Artifact identity):
    /// the build parameters and every contig of the FASTA by name, length and SAM `M5` (MD5 of
    /// its uppercased sequence), so `fusions` can check its bases against `--reference`.
    BuildFusionIndex(BuildFusionIndexArgs),

    /// Build the reference k-mer membership filter used by `fusions --reference-kmers`.
    ///
    /// Scans the whole reference FASTA once and writes a Bloom filter over its canonical
    /// k-mers, answering "is this k-mer anywhere in the genome". Depends only on the FASTA and
    /// `k` — NOT on any gene set or fusion index — so one file serves every index built
    /// against the same genome and k.
    ///
    /// The artifact is stamped with a build fingerprint (docs/CONFIGURATION.md, Artifact identity):
    /// the build parameters and every contig of the FASTA by name, length and SAM `M5` (MD5 of
    /// its uppercased sequence), so `fusions` can check its bases against `--reference`.
    BuildReferenceKmers(BuildReferenceKmersArgs),
    BuildReferencePositions(BuildReferencePositionsArgs),

    /// Extract read pairs containing k-mers unique to target genes
    ExtractGene(ExtractGeneArgs),

    /// Look up a k-mer sequence in a fusion index and report its gene + position
    LookupKmer(LookupKmerArgs),

    /// Scan a read sequence against a fusion index and report every k-mer hit
    ScanRead(ScanReadArgs),

    /// List the k-mers shared between two genes' bodies (cross-gene k-mers that index building would discard)
    SharedKmers(SharedKmersArgs),

    /// Diagnose a suspected false-positive fusion call from a `fusions --reads-output` evidence BAM
    ///
    /// A developer tool. Its one-line verdict is a heuristic, with fixed cut-offs: it
    /// counts READS, not molecules (a molecule read six times counts six); under 10%
    /// of spanning reads coherent reads as a homology/paralog artifact, over 50% as consistent
    /// with a real junction, between as mixed; "weakly anchored" means a gene's median anchor
    /// k-mers below 3, a fixed value that `--min-anchor` does not change; and the "minority
    /// side" whose k-mers are listed is gene B on a tie, by argument order. Read the per-read
    /// table, not the verdict line, before deciding anything.
    DiagnoseFusion(DiagnoseFusionArgs),
    /// EXPERIMENTAL subcommands. Research use only. Not validated.
    /// Their outputs are separate from `fusions`, and they cannot change a fusion call.
    #[command(subcommand)]
    Experimental(ExperimentalCommand),

    /// Restrict a reference FASTA and/or a gene annotation to primary contigs (1-22, X, Y, M/MT,
    /// with or without `chr`) before `build-fusion-index`. chrM is kept; the positions sidecar
    /// and the named-tail certificate use the nuclear primary contigs only (no chrM).
    ///
    /// ALT, FIX, patch and unplaced scaffolds turn one gene into two gene rows whose k-mers cancel,
    /// and make the genome-uniqueness scan count a scaffold copy as a second locus. Filter BOTH
    /// inputs: a FASTA without scaffolds still leaves the annotation's scaffold rows. The FASTA is
    /// rewritten uncompressed at 60 bases per line with an exact `.fai`; the annotation keeps gzip
    /// when its output name ends in `.gz`, and its chromosome column is chosen exactly as
    /// `build-fusion-index` chooses it.
    FilterPrimaryContigs(FilterPrimaryContigsArgs),
}

#[derive(Parser, Debug)]
pub struct FilterPrimaryContigsArgs {
    /// Reference FASTA to filter (plain or gzip).
    #[arg(long, requires = "out_fasta")]
    pub fasta: Option<PathBuf>,

    /// Filtered FASTA (uncompressed; must not end in `.gz`). Its `.fai` is written beside it.
    #[arg(long, requires = "fasta")]
    pub out_fasta: Option<PathBuf>,

    /// Gene annotation to filter: GTF (`.gtf`, `.gtf.gz`) or a genePred/refFlat table.
    #[arg(long, requires = "out_annotation")]
    pub annotation: Option<PathBuf>,

    /// Filtered annotation. Keep the input's extension: `build-fusion-index` picks the format by
    /// name, and a name that changes it is refused.
    #[arg(long, requires = "annotation")]
    pub out_annotation: Option<PathBuf>,
}

/// Subcommands under `kintsugi experimental`.
#[derive(Subcommand, Debug)]
pub enum ExperimentalCommand {
    /// Research use only. Not validated. Structural variants inside
    /// panel genes (DUP, DEL, INS, COMPLEX), from sequence alone.
    ///
    /// Research use only. Not validated. Not part of the fusion
    /// caller: its `PASS`, `coding` and other labels are this command's own. The output's first
    /// line and the run's log say so in that sentence.
    ///
    /// One evidence route, the in-read route: a read whose own genome-unique k-mers of one panel
    /// gene lie on two diagonals (position minus read offset) of that gene is read as one
    /// adjacency, a backward jump a duplication and a forward jump a deletion, and the join,
    /// any inserted bases and microhomology are found by extending each diagonal base by base
    /// against the gene's reference. Only SEQ is read (no CIGAR, position, MAPQ or SA tag).
    /// What it does not call: an event no single read crosses, a read whose k-mers name more
    /// than one gene, and an inversion (a read whose k-mers lie on both strands of the gene is
    /// counted in the scan counters and read on its majority strand only). Columns:
    /// docs/OUTPUTS.md, "Experimental SV events TSV".
    Sv(SvArgs),
    /// Research use only. Not validated. A type-labelled k-mer index of viral genomes (HPV
    /// first): every canonical k-mer of the --viral-fasta records that the reference k-mer filter
    /// reports absent from the human reference, with every type that carries it.
    ///
    /// Not part of the fusion caller. A k-mer shared between types is kept and lists them all; a
    /// k-mer one type alone carries types the virus. Records of one type (a reference genome and
    /// its sub-lineages) pool under the type. Genomes are circular unless --linear.
    ViralIndex(ViralIndexArgs),
    /// Research use only. Not validated. Viral molecules per type in one sample, from a
    /// `viral-index`: a molecule (one read name) is viral when a read carries an unbroken run of
    /// --min-kmer-block index k-mers, and typed T when a read carries such a run of k-mers T
    /// alone carries. Only SEQ is read.
    ViralCount(ViralCountArgs),
    /// Research use only. Not validated. Candidate joins between viral sequence and other DNA in
    /// a sample's reads, clustered by viral wall position, with molecules and the number of
    /// distinct partner sequences per wall. The partner is not yet placed in the human genome.
    ViralJunctions(ViralJunctionsArgs),
    /// Research use only. Not validated. Typing and candidate joins from one pass over the BAM:
    /// writes the `viral-count` table (--typing-output) and the `viral-junctions` table
    /// (--junctions-output), each byte-identical to what that command writes with the same
    /// settings.
    Viral(ViralArgs),
}

/// `kintsugi experimental viral`.
#[derive(Parser, Debug)]
pub struct ViralArgs {
    /// Input BAM/CRAM (consensus: one read name per molecule). Only SEQ is read.
    #[arg(long)]
    pub bam: PathBuf,

    /// Viral index TSV from `viral-index`.
    #[arg(long)]
    pub index: PathBuf,

    /// The viral FASTA the index was built from (viral coordinates for the joins).
    #[arg(long)]
    pub viral_fasta: PathBuf,

    /// The --type-map the index was built with, if any.
    #[arg(long)]
    pub type_map: Option<PathBuf>,

    /// Sample identifier written to every output row.
    #[arg(long)]
    pub sample_id: String,

    /// Typing TSV (the `viral-count` table).
    #[arg(long)]
    pub typing_output: PathBuf,

    /// Junctions TSV (the `viral-junctions` table).
    #[arg(long)]
    pub junctions_output: PathBuf,

    /// Optional self-contained HTML report: the run, the typing table, and read depth along each
    /// detected type's genome.
    #[arg(long)]
    pub html_report: Option<PathBuf>,

    /// Optional sites TSV: placed joins grouped into candidate integration sites (one viral type,
    /// one chromosome, junction bases within --site-window of one another, chained).
    #[arg(long)]
    pub sites_output: Option<PathBuf>,

    /// Optional graph TSV: each viral genome cut into segments at its joins with at least
    /// --event-min-molecules molecules, the reference adjacencies across the cuts, and the joins as
    /// links between segment ends (or to human or other DNA). Segments and links only: no path is
    /// chosen.
    #[arg(long)]
    pub graph_output: Option<PathBuf>,

    /// The graph (and the report's reconstruction) keeps a type's joins with at least this share
    /// of its strongest join's molecules, as well as --event-min-molecules: a sample with many viral
    /// copies has many weak joins.
    #[arg(long, default_value_t = 0.01)]
    pub graph_min_fraction: f64,

    /// Bases between neighbouring placed joins that still group them into one site.
    #[arg(long, default_value_t = 500_000)]
    pub site_window: u32,

    /// Sites with at least this many molecules get a genome-path diagram in the report (the page
    /// shows those with 10 or more first and the rest behind a button).
    #[arg(long, default_value_t = 2)]
    pub site_view_min_molecules: usize,

    /// Events (placed sites and joins that could not be placed) with at least this many molecules
    /// are listed as passing in the report; the rest are listed as filtered.
    #[arg(long, default_value_t = 10)]
    pub event_min_molecules: usize,

    /// At most this many site diagrams, strongest first; and the reads across the join (its
    /// contig) for at most this many joins with no human position, strongest first. Every such
    /// join is still listed.
    #[arg(long, default_value_t = 50)]
    pub site_views: usize,

    /// Optional viral gene table for the report's site diagrams: TSV `record gene start end`
    /// (1-based, inclusive, in --viral-fasta coordinates).
    #[arg(long)]
    pub viral_genes: Option<PathBuf>,

    /// Optional gene annotation (UCSC refGene/ncbiRefSeq table) for human genes near each site in
    /// the report's site diagrams.
    #[arg(long)]
    pub gene_annotation: Option<PathBuf>,

    /// Optional UCSC cytoBand table for the chromosome drawing in the report's site diagrams.
    #[arg(long)]
    pub cytobands: Option<PathBuf>,

    /// Consecutive viral k-mers a read needs (typing and joins alike).
    #[arg(long, default_value_t = 5)]
    pub min_kmer_block: usize,

    /// As `viral-count --min-type-ratio`. Placeholder default, not calibrated.
    #[arg(long, default_value_t = 2.0)]
    pub min_type_ratio: f64,

    /// As `viral-count --min-type-molecules`. Placeholder default, not calibrated.
    #[arg(long, default_value_t = 2)]
    pub min_type_molecules: u64,

    /// As `viral-count --min-lineage-molecules`. Placeholder default, not calibrated.
    #[arg(long, default_value_t = 10)]
    pub min_lineage_molecules: u64,

    /// The share of a type's genome positions that need at least one read for `call =
    /// detected`; a type at the molecule floor that covers less is `low_coverage` (`viral-count`
    /// has no positions and does not apply this). 0 turns the rule off. The default follows one
    /// published HPV liquid-biopsy assay's detection rule; it is not calibrated here.
    #[arg(long, default_value_t = 0.10)]
    pub min_type_covered: f64,

    /// As `viral-junctions --min-foreign`.
    #[arg(long, default_value_t = 30)]
    pub min_foreign: usize,

    /// As `viral-junctions --partner-prefix`.
    #[arg(long, default_value_t = 20)]
    pub partner_prefix: usize,

    /// As `viral-junctions --reference-positions`.
    #[arg(long)]
    pub reference_positions: Option<PathBuf>,

    /// As `viral-junctions --reference-kmers`.
    #[arg(long)]
    pub reference_kmers: Option<PathBuf>,

    /// Human reference FASTA (indexed with samtools faidx): required for CRAM input; when given,
    /// also used to measure the bases a placed join shares with the human genome
    /// (`shared_bases`).
    #[arg(long)]
    pub reference: Option<PathBuf>,
}

/// `kintsugi experimental viral-junctions`.
#[derive(Parser, Debug)]
pub struct ViralJunctionsArgs {
    /// Input BAM/CRAM (consensus: one read name per molecule). Only SEQ is read.
    #[arg(long)]
    pub bam: PathBuf,

    /// Viral index TSV from `viral-index`.
    #[arg(long)]
    pub index: PathBuf,

    /// The viral FASTA the index was built from: each type's first record gives the viral
    /// coordinates.
    #[arg(long)]
    pub viral_fasta: PathBuf,

    /// The --type-map the index was built with, if any.
    #[arg(long)]
    pub type_map: Option<PathBuf>,

    /// Sample identifier written to every output row.
    #[arg(long)]
    pub sample_id: String,

    /// Output TSV: one row per (type, viral wall, partner side) cluster.
    #[arg(long)]
    pub output: PathBuf,

    /// Consecutive viral k-mers a read's viral segment needs.
    #[arg(long, default_value_t = 5)]
    pub min_kmer_block: usize,

    /// Bases of other DNA, with no viral k-mer, a side needs to count as a join.
    #[arg(long, default_value_t = 30)]
    pub min_foreign: usize,

    /// Partner bases next to the wall compared when counting distinct partners.
    #[arg(long, default_value_t = 20)]
    pub partner_prefix: usize,

    /// Reference positions sidecar (`build-reference-positions`): places each cluster's partner
    /// in the human genome by its genome-unique k-mers. Without it the placement columns read NA.
    #[arg(long)]
    pub reference_positions: Option<PathBuf>,

    /// Reference k-mer filter of the human reference: says why an unplaced partner is unplaced
    /// (`not_human`, `human_unplaced`).
    #[arg(long)]
    pub reference_kmers: Option<PathBuf>,

    /// Human reference FASTA (indexed with samtools faidx): required for CRAM input; when given,
    /// also used to measure the bases a placed join shares with the human genome
    /// (`shared_bases`).
    #[arg(long)]
    pub reference: Option<PathBuf>,
}

/// `kintsugi experimental viral-count`.
#[derive(Parser, Debug)]
pub struct ViralCountArgs {
    /// Input BAM/CRAM, expected to be a consensus BAM (one read name per molecule). Secondary,
    /// supplementary, duplicate-flagged and QC-fail records are skipped.
    #[arg(long)]
    pub bam: PathBuf,

    /// Viral index TSV from `kintsugi experimental viral-index`.
    #[arg(long)]
    pub index: PathBuf,

    /// Sample identifier written to every output row.
    #[arg(long)]
    pub sample_id: String,

    /// Output TSV: one row per type (molecules, per million fragments, breadth), after two `#`
    /// lines with the run's totals.
    #[arg(long)]
    pub output: PathBuf,

    /// Consecutive index k-mers a read needs for its molecule to count (viral, and per type
    /// with that type's own k-mers).
    #[arg(long, default_value_t = 5)]
    pub min_kmer_block: usize,

    /// A molecule typed by several types is assigned to the best-supported one when its support
    /// (k-mers of that type alone) is at least this many times the next one's; otherwise it is
    /// ambiguous. Placeholder default, not calibrated.
    #[arg(long, default_value_t = 2.0)]
    pub min_type_ratio: f64,

    /// Assigned molecules a type needs for `call = detected` (fewer, but at least one, is
    /// `below_floor`). Placeholder default, not calibrated.
    #[arg(long, default_value_t = 2)]
    pub min_type_molecules: u64,

    /// Assigned molecules a type needs before its best-matching record is reported as the
    /// lineage. Placeholder default, not calibrated.
    #[arg(long, default_value_t = 10)]
    pub min_lineage_molecules: u64,

    /// Reference FASTA; required for CRAM input only.
    #[arg(long)]
    pub reference: Option<PathBuf>,
}

/// `kintsugi experimental viral-index`.
#[derive(Parser, Debug)]
pub struct ViralIndexArgs {
    /// Viral genomes, one FASTA record per genome or sub-lineage (plain or gzip).
    #[arg(long)]
    pub viral_fasta: PathBuf,

    /// Reference k-mer filter of the HUMAN reference (`build-reference-kmers`), built at
    /// --kmer-size. A filter built from a reference that contains the virus would drop it all.
    #[arg(long)]
    pub reference_kmers: PathBuf,

    /// Output index TSV: one row per kept k-mer (`kmer`, `types`, `n_types`, `records`), after
    /// two `#` lines naming the build and its inputs' SHA-256.
    #[arg(long)]
    pub output: PathBuf,

    /// Optional per-type summary TSV: records, distinct k-mers, how many are in the human
    /// reference, how many are kept, and how many of those the type alone carries.
    #[arg(long)]
    pub summary_output: Option<PathBuf>,

    /// Optional TSV `record<TAB>type`. Without it a record's type is its name up to the first
    /// `_` (`HPV16_Ref` and `HPV16_A1` are both `HPV16`).
    #[arg(long)]
    pub type_map: Option<PathBuf>,

    /// Treat genomes as linear: do not index the k-mers across the start/end join.
    #[arg(long)]
    pub linear: bool,

    /// K-mer length (odd, 1 to 31); must match the reference k-mer filter.
    #[arg(long, default_value_t = 23)]
    pub kmer_size: usize,
}

/// `kintsugi experimental sv`.
#[derive(Parser, Debug)]
pub struct SvArgs {
    /// Input BAM/CRAM. Only sequence and read identity are used; no alignment field is evidence.
    /// A BAM without its BGZF end-of-file block, or a CRAM without its EOF container, is refused
    /// at startup as truncated. A CRAM is decoded with --reference (both passes), and is refused
    /// at startup when its header names a contig --reference lacks.
    #[arg(long)]
    pub bam: PathBuf,

    /// Fusion k-mer index (the same one `fusions` uses).
    #[arg(long)]
    pub index: PathBuf,

    /// Sample identifier written to every output row.
    #[arg(long)]
    pub sample_id: String,

    /// Output TSV of events.
    #[arg(long)]
    pub output: PathBuf,

    /// Reference FASTA (indexed with samtools faidx): gene bodies for extension and the repeat
    /// rule.
    #[arg(long)]
    pub reference: PathBuf,

    /// Gene annotation (UCSC `ncbiRefSeq` table, optionally gzipped) for exons, frame and effect.
    #[arg(long)]
    pub gene_annotation: PathBuf,

    /// Independent molecules (distinct molecule starts) an event needs to be called.
    #[arg(long, default_value_t = 4)]
    pub min_footprints: usize,

    /// Optional list of curated genes (one per line), reported in the `curated` column only.
    /// None ships with Kintsugi; without it the column reads NA.
    #[arg(long)]
    pub curated_genes: Option<PathBuf>,

    /// Reference k-mer filter (`build-reference-kmers`). With it, each called event gets an
    /// allele fraction from one more pass over the BAM. Without it the AF columns read NA and
    /// every DEL, DUP and COMPLEX candidate is called `af_na` (the background floor needs a
    /// measured AF), so only INS events can PASS; `--w5-compat` skips the floor
    /// (docs/OUTPUTS.md, SV events TSV).
    #[arg(long)]
    pub reference_kmers: Option<PathBuf>,

    /// Shortest event called, in bases (duplicated, deleted or inserted; the larger of the two
    /// for a deletion-insertion). Shorter events are reported as `below_min_len`.
    #[arg(long, default_value_t = 3)]
    pub min_len: i64,

    /// TEST ONLY, hidden, and to be removed once the SV port is verified: reproduce the W5
    /// prototype exactly (tandem duplications only, no minimum length, W5's frame and wording,
    /// called value `ITD`), so the port can be checked against the prototype's saved outputs.
    #[arg(long, hide = true)]
    pub w5_compat: bool,

    /// K-mer stride of the first-look lookup (every read's last k-mer is always looked up).
    #[arg(long, default_value_t = 4)]
    pub stride: usize,

    /// Optional TSV of every junction seen in a read (diagnostic).
    #[arg(long)]
    pub jumps_output: Option<PathBuf>,

    /// Optional TSV of the scan counters (diagnostic).
    #[arg(long)]
    pub stats_output: Option<PathBuf>,
}

#[derive(Parser, Debug)]
pub struct BuildReferenceKmersArgs {
    /// Reference FASTA (must be indexed with samtools faidx — .fai required).
    #[arg(long)]
    pub fasta: PathBuf,

    /// Output filter file.
    #[arg(long)]
    pub output: PathBuf,

    /// K-mer length. MUST match the value the fusion index and `fusions` use — a filter queried
    /// at a different k answers confidently and wrongly, so loading one refuses on mismatch.
    #[arg(long, default_value_t = 23)]
    pub kmer_size: u8,

    /// Bits of filter per k-mer. The size/accuracy knob: the default, 9, is ~3.6 GB for a human
    /// genome at a planned ~1.3% false-positive rate.
    ///
    /// A false positive says a k-mer IS in the reference when it is not, so novelty is
    /// UNDER-reported: the filter can hide novel sequence, never invent it. The second pass, the
    /// breakend straddle and breakend naming read novelty as a run of at least 8 consecutive
    /// absent k-mers (the defaults of `fusions --second-pass-min-block` and
    /// `--breakend-min-straddle-block`; naming's 8 is fixed), and one false positive breaks a
    /// run. A clean junction's straddle is 22 novel k-mers (k = 23); it holds no intact run of 8
    /// with probability 0.08% at the default, and about 24% at 4 bits (planned rate ~15%). The
    /// default is the smallest size that keeps that chance under 0.1%; a run warns when its
    /// filter's estimated rate does not, and `fusions --require-artifact-fingerprints` refuses
    /// such a filter.
    ///
    /// The other consumers read single absent k-mers: the markers (`--marker-metrics`,
    /// `--marker-support`), the `--seed-novel-first` seed order and the `n_novel` column
    /// (`novel_run`, a run length, is cut roughly in half by one false positive inside it). There
    /// one false positive hides one k-mer, about 1.3% of truly novel k-mers at the
    /// default, and the 0.1% run budget does not cover that loss.
    #[arg(long, default_value_t = crate::reference_kmers::DEFAULT_BITS_PER_KMER)]
    pub bits_per_kmer: u32,

    /// Threads for the genome scan. 0 uses all logical CPUs.
    #[arg(long, default_value_t = 0)]
    pub threads: usize,
}

/// Build the reference k-mer POSITIONS sidecar: where every genome-unique k-mer sits.
///
/// The k-mer filter (`build-reference-kmers`) answers "is this k-mer in the genome"; this file
/// answers "where" — for k-mers that occur exactly once on the nuclear primary contigs (1-22, X,
/// Y; chrM is not scanned), which is what
/// lets a breakend cluster's foreign sequence be placed without an aligner's SA tags or MAPQ.
/// Built once per (reference FASTA, k), shared across panels and index versions.
/// Design: docs/ALIGNMENT_FREE_BREAKENDS.md.
///
/// The sidecar is stamped with a build fingerprint (docs/CONFIGURATION.md, Artifact identity): the
/// build parameters and every contig of the FASTA by name, length and SAM `M5` (MD5 of its
/// uppercased sequence), so `fusions` can check its bases against `--reference`.
#[derive(Parser, Debug)]
pub struct BuildReferencePositionsArgs {
    /// Reference FASTA (must be indexed with samtools faidx — .fai required). Only primary
    /// contigs (chr1-22, X, Y) are scanned: a foreign arm on an alt or decoy is never a fusion
    /// arm, and uniqueness is judged among the contigs a placement may land on.
    #[arg(long)]
    pub fasta: PathBuf,

    /// Output positions file (DuckDB).
    #[arg(long)]
    pub output: PathBuf,

    /// K-mer length. MUST match the fusion index and the run; loading refuses on mismatch.
    #[arg(long, default_value_t = 23)]
    pub kmer_size: u8,

    /// Deterministic sampling: a k-mer is stored iff mix(hash) % sample_mod == 0. The query side
    /// applies the same test, so a lookup never asks for a k-mer that could not be there. The
    /// default, 4, is the default stride: `fusions --require-artifact-fingerprints` refuses a
    /// sidecar built at any other, because the stride decides which short foreign arms place.
    /// 1 keeps every unique k-mer (~25 GB for hg38). 0 is refused.
    #[arg(long, default_value_t = crate::reference_positions::DEFAULT_SAMPLE_MOD)]
    pub sample_mod: u32,

    /// Threads for the genome scan. 0 uses all logical CPUs.
    #[arg(long, default_value_t = 0)]
    pub threads: usize,
}

#[derive(Parser, Debug)]
pub struct GenotypeArgs {
    /// Novel-runs TSV from the diagnostic `fusions` run (`--fusion-novel-kmers-output`).
    /// Repeatable: several files (replicates / timepoints of the SAME event) union into
    /// one signature per gene pair. Each needs its `--junctions` partner, in order.
    /// Optional when `--breakends` supplies the signature instead.
    #[arg(long, required_unless_present = "breakends", num_args = 1..)]
    pub novel: Vec<std::path::PathBuf>,

    /// Junction calls TSV from the SAME run(s) (`--fusion-junction-calls`), one per
    /// `--novel`, in the same order. Supplies each contig's junction interval
    /// (`junction_interval`, read off the contig's walls; needs `--reference` in that run)
    /// — the junction-window rule keeps only k-mer windows that SPAN it, which is what
    /// makes the signature junction-specific rather than merely genome-novel: novelty
    /// elsewhere on a contig is a reference gap (a germline insertion allele), and the
    /// windows of a germline SNV or indel near the breakpoint that do not cross it are in
    /// every wild-type molecule carrying the variant.
    #[arg(long, required_unless_present = "breakends", num_args = 1..)]
    pub junctions: Vec<std::path::PathBuf>,

    /// Breakends TSV from the diagnostic run (`--fusion-breakends-output`) — the
    /// signature source for INSERTION-BRIDGED fusions, which have no two-gene junction
    /// contig for `--novel`/`--junctions` to describe. Each `bridged` row derives one
    /// signature per junction arm from that arm's molecule consensus (`arm_seq` over
    /// `arm_junction`, windows over an `N` skipped), or, where the arm has none usable, from its
    /// representative read's straddle (`straddle_seq` over `straddle_junction`) when a molecule
    /// majority confirmed it (`straddle_source`); an unconfirmed straddle is not used (before
    /// v0.1.29 one read's straddle was always the signature, and could carry that read's error).
    /// The two arms are scanned INDEPENDENTLY and the reported verdict is the weaker arm's —
    /// the same no-evidence-pooling rule the bridge caller applies. Repeatable; may be
    /// combined with `--novel`/`--junctions` to monitor pair and bridged events in one
    /// pass. The junction-window rule applies per arm, against the junction of the sequence the
    /// signature is cut from; an arm without one (or with no usable sequence, or emptied by
    /// `--control`) leaves the bridge `unassessable`, with the reason as a warning. `--control`
    /// subtraction applies unchanged.
    #[arg(long, num_args = 1..)]
    pub breakends: Vec<std::path::PathBuf>,

    /// The sample to genotype, as a BAM. Expected to be a CONSENSUS BAM (one read name
    /// per molecule): fragments group by QNAME, and the fragment floor was calibrated on
    /// that assumption. No index is needed — the scan is one streaming pass. Secondary,
    /// supplementary, duplicate (0x400) and QC-fail (0x200) records are skipped: none is
    /// another molecule. Exactly one of --bam / --fastq. A BAM without its BGZF end-of-file
    /// block, or a CRAM without its EOF container, is refused at startup as truncated. A CRAM
    /// is decoded with --reference only, and is refused at startup without it (which also turns
    /// on the corroboration tiers --reference unlocks) or when its header names a contig
    /// --reference lacks.
    #[arg(long, required_unless_present = "fastq", conflicts_with = "fastq")]
    pub bam: Option<std::path::PathBuf>,

    /// The sample to genotype, as FASTQ: one file (single-end) or two (R1 R2, read in
    /// lockstep — names must agree after /1 //2 normalisation). Plain or gzipped, no
    /// flag needed. Genotyping consults no alignment anywhere, so FASTQ input loses
    /// nothing; the same consensus expectation applies (one name per molecule). A bgzipped
    /// FASTQ without its BGZF end-of-file block is refused as truncated when it is opened.
    #[arg(long, num_args = 1..=2)]
    pub fastq: Vec<std::path::PathBuf>,

    /// Optional contigs FASTA from the same run(s) (`--fusion-contigs-output`), one per
    /// `--novel`, in the same order. The junction calls TSV names only the
    /// REPRESENTATIVE contig of a merged junction; the FASTA's headers carry a junction
    /// position for every junction contig, so this recovers the novel runs of
    /// merged-away sibling contigs — extra signature k-mers for the same junction.
    #[arg(long, num_args = 1..)]
    pub contigs: Vec<std::path::PathBuf>,

    /// Restrict the signature to one gene pair, e.g. `EWSR1::FLI1` (order-insensitive).
    /// Default: every gene pair with a PASSing junction contig contributes a signature.
    #[arg(long)]
    pub pair: Option<String>,

    /// With `--pair`: build the signature from this one contig REGARDLESS of its
    /// verdict — the escape hatch for a junction the caller rejected on support (e.g.
    /// `lowfrag` at low input) that a reviewer still wants to monitor. The
    /// source verdict rides into the provenance and the report says it loudly.
    #[arg(long, requires = "pair")]
    pub contig: Option<usize>,

    /// Novel-runs TSV of an UNRELATED library; every k-mer it contains is subtracted
    /// from every signature. Repeatable. Belt-and-braces on top of the junction-window
    /// rule; running without any is allowed but warned about and recorded.
    #[arg(long)]
    pub control: Vec<std::path::PathBuf>,

    /// Qualifying fragments needed for a `detected` verdict; fewer (but at least one)
    /// is `trace`. Foreign junction material from carryover or index hopping presents
    /// as one or two fragments, so the floor is what separates detection from
    /// contamination — calibrate it per assay. `0` is accepted and makes every signature that
    /// is not `unassessable` read `detected`, with or without a qualifying fragment.
    #[arg(long, default_value_t = 3)]
    pub min_fragments: u32,

    /// A fragment QUALIFIES only if it carries at least this many CONSECUTIVE signature
    /// k-mers from one novel run. Real junction sequence — including carryover —
    /// presents as a contiguous block; a stray isolated k-mer is a coincidental match
    /// and drives nothing (it is still shown in the report). A signature with no run of
    /// this many consecutive k-mers can never qualify a fragment: its verdict is
    /// `unassessable` (with a warning), not `not_detected`.
    #[arg(long, default_value_t = 5)]
    pub min_kmer_block: u32,

    /// K-mer length, 1 to 31. MUST match the k the diagnostic `fusions` run used — the novel
    /// runs are re-k-merised here, and a different k derives a different signature. Checked
    /// against the novel-runs TSV at startup: each row's `seq` length minus its `n_kmers` plus
    /// one is the k it was written with, and a different `--kmer-size` is refused.
    #[arg(long, default_value_t = 23, value_parser = clap::value_parser!(u8).range(1..=31))]
    pub kmer_size: u8,

    /// Indexed reference FASTA (.fai required). Unlocks the corroboration tiers: the
    /// junction's ARM sequences are reconstructed from the reference at scan time
    /// (breakpoint coordinates from the junction calls TSV; orientation pinned by the
    /// junction run's own flanks), and the scan then also reads fragment TOPOLOGY —
    /// mates of junction reads landing in the expected partner arm, and gap-straddling
    /// fragments whose two reads sit wholly in opposite arms with no read crossing.
    /// Both are reported as corroboration and NEVER drive the verdict: arm evidence is
    /// breakpoint-unspecific by nature. A corroborating mate shows a fragment is a whole
    /// junction molecule rather than a stray k-mer hit or a one-read chimera; it does not rule
    /// out carryover or index hopping, whose molecules are whole and carry their mates too.
    ///
    /// Its contigs are digested (SAM `M5`, as `fusions` does) and recorded in the TSV header;
    /// with `--bam`, a header `@SQ` line naming one of its contigs at another length or with
    /// another `M5` is refused (the header only; the scan uses no alignment).
    #[arg(long)]
    pub reference: Option<std::path::PathBuf>,

    /// With `--reference`: how many bases of arm to reconstruct on each side of the
    /// junction. Gap-straddling mates sit within an insert size of the junction, so
    /// this should comfortably exceed the library's insert size.
    #[arg(long, default_value_t = 500)]
    pub arm_window: usize,

    /// With `--reference`: arm k-mers a read must carry to count as sitting in an arm.
    /// Arm sequence is REFERENCE sequence — every wild-type library over these loci is
    /// full of it — so bare arm hits mean nothing and only fragment topology is read;
    /// this floor is what makes a read's arm membership solid rather than incidental.
    #[arg(long, default_value_t = 8)]
    pub min_arm_kmers: u32,

    /// With `--reference`: an error-recovered junction read must CROSS the boundary by
    /// at least this many bases on its weaker side, counted past the junction's
    /// microhomology. Within the microhomology a wild-type read reads the fused template
    /// exactly (the two loci share that sequence, measured on the reference), so only the
    /// bases past it can tell a junction read from a wild-type one; a wild-type read
    /// mismatches about three bases in four there.
    #[arg(long, default_value_t = 10)]
    pub min_recovery_cross: u32,

    /// With `--reference`: mismatches allowed over an error-recovered read's whole
    /// overlap with the fused template. The point of recovery is reads whose one or two
    /// errors destroyed every signature k-mer; a read needing more than that is not
    /// evidence being rescued, it is a different sequence.
    #[arg(long, default_value_t = 2)]
    pub max_recovery_mm: u32,

    /// Sample name for the outputs: one field (no tab, newline or other control character).
    /// Default: the BAM header's one `@RG SM`, as `fusions` names it (a header naming several
    /// samples is refused without this flag). Required with --fastq.
    #[arg(long, value_parser = crate::sample_identity::parse_sample_id)]
    pub sample_id: Option<String>,

    /// Results TSV: one row per signature, provenance as `#` header comments.
    #[arg(long)]
    pub output: std::path::PathBuf,

    /// Self-contained HTML report: per-signature verdict card, provenance, and every
    /// hit fragment's reads laid against the signature's novel runs.
    #[arg(long)]
    pub html_report: Option<std::path::PathBuf>,
}

#[derive(Parser, Debug)]
pub struct BuildFusionIndexArgs {
    /// Gene annotation file. Accepted formats:
    ///   GTF (.gtf, .gtf.gz)        — GENCODE, NCBI RefSeq, or UCSC GTF with 'gene' rows.
    ///   GenePred (.txt, .txt.gz)   — UCSC table-browser genePredExt+bin (e.g. ncbiRefSeq.txt.gz)
    ///                                or genePredExt without bin, or refFlat. Format is
    ///                                auto-detected from file extension and column layout.
    #[arg(long)]
    pub gene_annotation: PathBuf,

    /// Reference FASTA (must be indexed with samtools faidx — .fai required)
    #[arg(long)]
    pub fasta: PathBuf,

    /// K-mer length. Must match the value used later with `kintsugi fusions`
    #[arg(long, default_value_t = 23)]
    pub kmer_size: u8,

    /// Drop genes with fewer than this many genome-unique k-mers; these genes
    /// have too little unique sequence to reliably detect fusions. Default 1
    /// keeps any gene with at least one usable k-mer; raise it to suppress
    /// repetitive genes with little unique sequence.
    #[arg(long, default_value_t = 1)]
    pub min_gene_kmers: u32,

    /// Output DuckDB index file (e.g. hg38_fusion_index.duckdb)
    #[arg(short, long)]
    pub output: PathBuf,

    /// Optional text file listing gene names to include (one per line).
    /// Lines starting with '#' and blank lines are ignored.
    /// When provided, only the listed genes are indexed; all others are skipped.
    /// Useful for building a small targeted index (e.g. a fusion gene panel).
    ///
    /// Every listed gene must reach the index with at least one k-mer. A listed gene that
    /// matches no annotation record, sits only on a contig the FASTA lacks, or loses every
    /// k-mer to the uniqueness, edit-distance or --min-gene-kmers filters fails the build,
    /// naming the genes, unless --allow-empty-genes lists it.
    #[arg(long)]
    pub genes: Option<PathBuf>,

    /// Comma-separated --genes entries allowed to end with zero k-mers. Without it, such a
    /// gene fails the build: it would be silently uncallable. The genes that did end empty
    /// are recorded in the index's build parameters (`out_empty_panel_genes`) and warned
    /// about.
    #[arg(long = "allow-empty-genes", value_name = "GENE", value_delimiter = ',')]
    pub allow_empty_genes: Vec<String>,

    /// Scan the full genome FASTA and remove k-mers that appear more than once
    /// genome-wide. Disabled by default because the candidate k-mer set (often more than a
    /// billion entries) requires tens of GB of RAM to hold in a HashMap.
    /// Without it the only uniqueness rule is cross-gene deduplication, which drops a k-mer
    /// found in two of the indexed gene bodies and nothing else: a k-mer that also occurs
    /// outside the indexed genes (intergenic sequence, an unindexed gene, every gene outside a
    /// --genes panel) is kept, and so is one repeated within a single gene. The recommended index
    /// recipe turns this scan on (docs/CONFIGURATION.md, "The fusion index recipe").
    #[arg(long, default_value_t = false)]
    pub check_genome_uniqueness: bool,

    /// Retain k-mers occurring up to this many times genome-wide (instead of
    /// requiring exactly 1). A value > 1 keeps "near-unique" k-mers — useful for
    /// repetitive genes that would otherwise have little usable sequence. Only
    /// meaningful together with --check-genome-uniqueness; setting it > 1 without
    /// that flag is an error because no genome-wide counts are available. 0 is refused.
    #[arg(long, default_value_t = 1)]
    pub max_genome_copies: u32,

    /// Optional TSV histogram of genome-wide k-mer copy number across the whole
    /// candidate set: two columns, `copies` and `n_kmers`. Requires
    /// --check-genome-uniqueness (the copy counts come from that pass).
    #[arg(long)]
    pub copy_histogram_output: Option<PathBuf>,

    /// Optional BED file of merged intervals covering all unique k-mer start positions.
    /// Adjacent k-mers are merged into a single interval, so the output is compact
    /// and suitable for use as a target BED with IGV, bedtools, or other tools.
    /// Chromosomes are emitted in FASTA index order.
    #[arg(long)]
    pub bed_output: Option<PathBuf>,

    /// Optional prefix for per-copy-tier BED files. Writes one BED per genome-wide
    /// copy number — `<prefix>.copies1.bed` (strictly unique), `<prefix>.copies2.bed`
    /// (occurs twice), … up to --max-genome-copies — so unique and near-unique regions
    /// can be loaded/colored separately in IGV or used as distinct target BEDs.
    /// Requires --check-genome-uniqueness (copy counts come from that pass).
    #[arg(long)]
    pub bed_output_by_copies: Option<PathBuf>,

    /// Optional per-gene uniqueness TSV. For each indexed gene reports the body
    /// length, count of unique k-mers, and two "% of gene that is k-mer unique"
    /// metrics: pct_unique_windows (unique k-mers / k-mer windows) and
    /// pct_unique_bases (gene-body bases covered by a unique k-mer). Computed
    /// before the --min-gene-kmers drop so even excluded genes report real values.
    #[arg(long)]
    pub gene_stats_output: Option<PathBuf>,

    /// Discard candidate k-mers that have any reference genome k-mer within
    /// Hamming distance N: substitutions only, despite the flag's name. Use
    /// --edit-distance-filter 1 to retain only k-mers that no single-base SUBSTITUTION error
    /// in a reference read can produce. A reference k-mer one insertion or deletion away is
    /// not a neighbour, so a read from a locus that differs from the candidate by one indel,
    /// carrying the opposite indel error, still spells the candidate.
    /// Triggers a full genome scan (similar overhead to --check-genome-uniqueness). Default 0
    /// disables the filter.
    #[arg(long, default_value_t = 0)]
    pub edit_distance_filter: u32,

    /// Gene symbols (comma-separated or repeated) that are exempt from the
    /// genome-uniqueness filters. For each gene named here, k-mers are retained on
    /// PANEL-uniqueness alone: the --max-genome-copies cap and --edit-distance-filter
    /// do NOT apply to it, but the unconditional cross-gene dedup still does (so its
    /// k-mers remain unique within the panel). Use this to keep a repeat-embedded
    /// driver — e.g. DUX4 in the D4Z4 macrosatellite, which a strict genome-unique
    /// index drops almost entirely — callable while running the rest of the panel at
    /// full genome-uniqueness (--check-genome-uniqueness --max-genome-copies 1
    /// --edit-distance-filter 1). A name not in the index gene set is an error (names match
    /// exactly, spaces included; it used to be ignored with a warning). Has no effect
    /// unless a genome-scan filter is active. Such a gene's
    /// calls name the gene with certainty but not its locus (the wall is the annotated
    /// copy's coordinate): `fusions` marks them (`panel_unique_arm`, VCF `KS_PANEL_UNIQUE`,
    /// "locus ambiguous" on the report's call card).
    #[arg(
        long = "panel-unique-genes",
        value_name = "GENE",
        value_delimiter = ','
    )]
    pub panel_unique_genes: Vec<String>,

    /// Number of threads for the parallel genome scan used by
    /// --check-genome-uniqueness and --edit-distance-filter. 0 uses all logical
    /// CPUs on the machine. Has no effect when neither genome-scan flag is set.
    #[arg(long, default_value_t = 0)]
    pub threads: u32,

    /// Extend each gene body by up to N bp on each side before k-mer extraction
    /// (clamped to contig bounds). A breakpoint just past a gene's annotated ends
    /// leaves the gene's side of a junction read in sequence an unpadded index does not
    /// cover; padding by one read length (150 for 2x150 reads) is what lets a read lying
    /// wholly in that flank still count for the gene. Each side's pad stops at any other
    /// annotated gene's body (the full annotation, panel or not): a pad covers the gene's
    /// own flank and never another gene, whose breakpoint would otherwise be reported as
    /// this gene's, and two nearby panel genes no longer prune each other's facing ends
    /// (a change after v0.1.27). --gene-stats-output reports each gene's pad per side and what
    /// stopped it. The genes table keeps the true transcript bounds; only the extraction
    /// window is widened. Default 0 (no padding).
    #[arg(long, default_value_t = 0)]
    pub gene_padding: u64,
}

#[derive(Parser, Debug, Clone)]
pub struct FusionsArgs {
    /// Input BAM or CRAM file. Exactly one of --bam / --fastq. A BAM without its BGZF
    /// end-of-file block, or a CRAM without its EOF container, is refused at startup as
    /// truncated (docs/CONFIGURATION.md). A CRAM is decoded with --reference, at every pass that
    /// reads it, and is refused at startup without one or when its header names a contig
    /// --reference lacks; no reference is ever looked up any other way (REF_PATH, REF_CACHE,
    /// the header's UR:, a network service).
    #[arg(long, required_unless_present = "fastq", conflicts_with = "fastq")]
    pub bam: Option<PathBuf>,

    /// Input as FASTQ instead: one file (single-end) or two (R1 R2, read in lockstep —
    /// names must agree after /1 //2 normalisation). Plain or gzipped. Internally the
    /// reads are imported once to a temporary unaligned BAM beside the output and the
    /// caller runs unchanged: detection, assembly, verdicts and the novel/junction
    /// outputs are alignment-free. What alignments would have added is lost, loudly:
    /// `--fusion-vaf-output` is refused (junction VAF needs indexed-BAM depth),
    /// the breakpoints TSV's coordinate columns are NA and its count columns (bp_*_n,
    /// bp_*_modal_n, n_spanning_reads) are 0, because they are read through each record's
    /// alignment (the junction TSV's walls are read from sequence and are unaffected; its
    /// bp_*_modal_n columns are 0 too), and the scan
    /// runs serially (`--threads` beyond 1 is a warning, not a speedup — the parallel
    /// scan shards by coordinate index). A bgzipped FASTQ without its BGZF end-of-file block
    /// is refused as truncated when it is opened.
    ///
    /// Requires --sample-id: an imported FASTQ has no read groups to name the sample.
    #[arg(long, num_args = 1..=2, requires = "sample_id")]
    pub fastq: Vec<PathBuf>,

    /// Fusion k-mer index produced by `kintsugi build-fusion-index`
    #[arg(long)]
    pub index: PathBuf,

    /// Reference FASTA, indexed (.fai). Required for CRAM decoding (it must hold every contig the
    /// CRAM header names); optional for BAM.
    /// CHANGES CALLS, in several ways. (1) The `named_breakend` call class reads it: that class is
    /// on whenever --reference-kmers is given, and without --reference (or --reference-positions)
    /// the run refuses unless --breakend-names false. (2) With --min-arm-kmer-run set, a junction
    /// contig whose weaker indexed arm run is under the floor is re-measured against its two
    /// genes' reference windows (transcript bounds ± --anatomy-pad), which can clear `shortarm`:
    /// the same run without --reference rejects that contig. The window placement clears only
    /// `shortarm`: it is a locality prior, not genome-unique evidence, and is never read as a
    /// wall or a 5'->3' order, so such a contig whose depleted arm has no placed run is
    /// `wall_na` (flagged `rescue_would_pass` in the junction TSV). (3) It is what each junction
    /// contig is read against for `nobreakpoint` (--require-breakpoint) and for `wall_na` (a
    /// junction contig whose own sequence does not place both walls cannot pass): without it
    /// every contig's `one_locus` is NA, no wall is read, and neither gate fires. (4) Spanning is counted across the walls' junction interval rather than across the first
    /// gene-B-labelled k-mer, for every spanning count the verdicts read. (5) Contigs of one
    /// junction are merged by their walls (without walls, by shared spanning molecules alone).
    /// (3)-(5) also need a strand-annotated fusion index; with an index that records no gene
    /// strands nothing is read, as without --reference. It is also required for --vcf-output.
    ///
    /// REQUIRED whenever breakend chaining runs (--breakends): each breakend read's gene-side
    /// wall is found by comparing its bases with this reference along the gene's own k-mer
    /// diagonal (docs/ALIGNMENT_FREE_BREAKENDS.md).
    ///
    /// It also enables CONTIG ANATOMY: every junction that passes the junction gate, and the
    /// representative junction of a PASS call none of whose junctions does (when it does not
    /// decompose, the next junction eligible to represent the call that does), is decomposed
    /// against those windows, and the junction calls TSV + HTML report say whether the event is the
    /// simple two-gene junction the pair label implies or something more — an untemplated
    /// insertion, an inverted segment, a breakend far outside the transcript, a third piece.
    /// Without it the anatomy columns read `NA`. The anatomy changes no verdict, but it is not
    /// output-only: it sets which way a contig orients its pair (`partner_order`, so which gene
    /// is gene_a) and with that which junction represents the pair, and a gate-passing junction
    /// is a VCF PASS record only when its contig decomposed (otherwise `undecomposed`, or not
    /// written when it has neither an anatomy nor both walls).
    #[arg(short = 'r', long, help_heading = CALL_CHANGING)]
    pub reference: Option<PathBuf>,

    /// Treat duplicate-flagged (0x400) records as calling reads. OFF by default.
    ///
    /// Calling is alignment-free: k-mers and assembly only. By default the input filter
    /// honours upstream duplicate marking (SAM flag 0x400): every calling step skips a
    /// duplicate-flagged record, as it skips secondary, supplementary and QC-fail ones. That
    /// marking is derived from aligned positions (the aligner's placements of each read and its
    /// mate), so it is the one alignment-derived signal Kintsugi uses. Each run reports how many
    /// records it skipped for the flag (qc.json `n_duplicate_flagged_skipped`, 0 included). On
    /// UMI-consensus input each record is already one molecule, so such input must not be
    /// duplicate-marked; when it was not, the count is 0 and the calls do not depend on
    /// alignment. A run whose input carries UMIs and has duplicate-flagged records warns.
    ///
    /// This flag removes the dependence: duplicate-flagged records are calling reads everywhere
    /// (secondary, supplementary and QC-fail records are still skipped), and copies of one
    /// molecule are grouped by Kintsugi's own molecule identity (UMI tag and contig-space
    /// footprint) instead of by the upstream marking. That identity does not yet merge copies
    /// whose UMIs differ by one base. The one exception is the VAF pass, which skips
    /// duplicate-flagged records with or without this flag: it counts fragments by read name and
    /// has no molecule identity, so admitting the copies would count one molecule several times
    /// in both support and depth. Recorded in provenance and in qc.json
    /// (`keep_duplicate_flagged`). A run with this flag on is NOT the default
    /// configuration. CHANGES CALLS.
    #[arg(long, default_value_t = false, num_args = 0..=1,
          default_missing_value = "true", action = clap::ArgAction::Set,
          help_heading = CALL_CHANGING)]
    pub keep_duplicate_flagged: bool,

    /// Merge several PRIMARY records under one read name and mate instead of refusing the run.
    /// OFF by default.
    ///
    /// The SAM specification requires exactly one primary record per read; secondary (0x100)
    /// and supplementary (0x800) records are the aligner's other placements of it and stay
    /// legal. Two primary read-1 records under one name are two reads that upstream processing
    /// gave one name (lanes or files merged without unique read names, an input concatenated
    /// with itself), and Kintsugi groups a fragment's reads by name, so it would merge them into
    /// one fragment and undercount support. By default such a collision among the records the
    /// run collects (pass 1's gene-assigned reads, every calling record of a candidate
    /// fragment; there is no whole-BAM name check) stops the run with an error naming the read
    /// and the mate. With this flag the reads are merged, as before v0.1.27, with a warning, and
    /// qc.json counts the records merged (`n_duplicate_primary_records`, always written, 0
    /// included). Recorded in provenance and qc.json (`allow_duplicate_primary_records`). A run
    /// with this flag on is NOT the default configuration. CHANGES CALLS (it lets a
    /// run with undercounted support finish).
    #[arg(long, default_value_t = false, num_args = 0..=1,
          default_missing_value = "true", action = clap::ArgAction::Set,
          help_heading = CALL_CHANGING)]
    pub allow_duplicate_primary_records: bool,

    /// Sample identifier written to every output (the first column of each TSV, the VCF sample
    /// column, the parquet rows, provenance and the QC JSON). If omitted, the SM tag of the
    /// BAM/CRAM read groups is used; a header whose read groups name more than one sample is
    /// refused unless this flag names the sample, and a header without one needs it. Must be
    /// non-empty, with no tab, newline, carriage return or other control character.
    #[arg(long, value_parser = crate::sample_identity::parse_sample_id)]
    pub sample_id: Option<String>,

    /// The calls parquet (e.g. S1.fusions.parquet). Must end in `.parquet`: the files written
    /// beside it without flags of their own are named by replacing that ending, so
    /// S1.fusions.parquet gives S1.fusions.provenance.json. Any other name is refused before
    /// anything is read (docs/OUTPUTS.md, "How output files are named").
    #[arg(short, long)]
    pub output: PathBuf,

    /// K-mer length — must match the value used in `kintsugi build-fusion-index`.
    /// Why this value, and its status: docs/CONSTANTS.md.
    #[arg(long, default_value_t = 23)]
    pub kmer_size: u8,

    /// Minimum number of the read's k-mer windows that hit a gene's index k-mers for the read
    /// to be assigned to that gene. Every window counts, a k-mer seen twice in the read
    /// included; it is not a count of distinct or genome-unique k-mers. Lower values increase
    /// sensitivity; higher values reduce noise. The same floor decides which reads can be
    /// breakend candidates (--breakends). CHANGES CALLS: gene assignment decides which pairs
    /// are candidates and which fragments are their evidence.
    /// Why this value, and its status: docs/CONSTANTS.md.
    #[arg(long, default_value_t = 1, help_heading = CALL_CHANGING)]
    pub min_kmer_hits: u32,

    /// Candidate floor, applied before assembly: a gene pair with fewer supporting fragments
    /// than this is not assembled and appears in no output. The unit is pass 1's fragments, read
    /// names, whose reads' gene assignments make this pair the fragment's top two genes (the
    /// calls' `supporting_fragments`); copies of one molecule each count, except duplicate-flagged
    /// copies, which are not calling reads by default. A dropped pair's fragments are not
    /// candidate fragments, so the second pass does not exclude them as pass-1 evidence.
    /// Default 1, which drops nothing (a candidate has at least one by construction);
    /// `0` admits every pair too, exactly as 1 does (a pair is kept when its count is at least
    /// this value). At the default, then, which pairs are candidates is decided by pass-1 pair
    /// formation alone, and every candidate reaches the verdicts, which tag a rejected contig
    /// rather than drop it. A value of 2 or more removes pairs before any verdict sees them:
    /// they leave no row, no contig and no verdict to inspect. Why 1: the default admits every
    /// candidate pair; no mechanism-level reason for a higher floor is recorded. Not one of the
    /// verdict's filters: FUSION_FILTER.md's rule that nothing drops rows applies after this
    /// floor. CHANGES CALLS when set above 1: a dropped pair cannot be called.
    #[arg(long, default_value_t = 1, help_heading = CALL_CHANGING)]
    pub min_supporting_fragments: u32,

    /// Threads for the BAM scan. 1 (the default) keeps the single-threaded path, the default
    /// configuration's setting. 0 uses all logical CPUs. Any value other than 1
    /// takes the region-parallel path, which requires a BAM/CRAM coordinate index
    /// (.bai/.csi/.crai) next to the input. The region-parallel path serves pass 1 and the
    /// breakpoint pass (that one stays serial when --kmer-hits-output is given). The same value
    /// also sets the workers of two genome scans: breakend naming's uniqueness certificate and
    /// the HTML report's genome-path uniqueness check; there `0` means one worker, not every
    /// CPU. With --fastq any value other than 1 is ignored with a warning and the whole run
    /// uses 1. Identical inputs and parameters give the same
    /// outputs at any value, apart from the thread count the provenance record states (the
    /// calls parquet's metadata, the `.provenance.json` sidecar, the VCF's `##kintsugi_threads=`
    /// line) and `run_resources` (qc.json and the HTML report's copy of it) (docs/CONFIGURATION.md,
    /// Determinism; change after v0.1.28: the second pass's recruit count could depend on
    /// hash-map order).
    #[arg(long, default_value_t = 1)]
    pub threads: u32,

    /// Optional output BAM containing all reads from fusion-supporting fragments.
    /// Both reads of a pair are written even if only one read was gene-assigned.
    /// Coordinate-sorted and indexed (`.bai`) whatever the input's order.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub reads_output: Option<PathBuf>,

    /// Optional TSV file for human-readable fusion results. 38 columns: the 27 of the --output
    /// Parquet, PLUS 11 the Parquet does not carry: vaf, vaf_ci_lo, vaf_ci_hi, contig_len,
    /// contig_mm_rate, contig_mm_conc, contig_mm_hot, contig_mm_reads, contig_mm_ambig,
    /// n_pass_junctions and panel_unique_arm. Column order and meanings: docs/OUTPUTS.md (Calls
    /// TSV). *Change after v0.1.28:* expected_background and enrichment moved to
    /// --fusion-background-output. The vaf columns
    /// are NA unless --fusion-vaf-output is given (VAF is research-only; needs an indexed
    /// --bam); contig_len and the five contig_mm_* columns are NA unless --fusion-contigs-output
    /// or --fusion-novel-kmers-output is given.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub tsv_output: Option<PathBuf>,

    /// Optional VCF 4.2 of the candidates with a genomic position, verdict in `FILTER`: every
    /// junction the contig filter judged, PASS or rejected, as a MATEID-linked `BND` pair at the
    /// junction TSV's breakpoints (its walls; further joins of a complex contig at its anatomy
    /// segments' ends), `J<n>` its row in --fusion-junction-calls; every bridged fusion as four
    /// `BND` records sharing one `EVENT` (two observed breakends; the segment between their
    /// placements is inferred from the reference, not read-spanned, and the `##kintsugi_bridged`
    /// header line says what a bridged record asserts); every named breakend, and every placed
    /// named-breakend tail that was not named, as a pair. Only `FILTER=PASS` records are calls
    /// and reportable; every other record is a judged candidate whose `FILTER` is the reason the
    /// junction (or named-breakend) TSV reports, placed from its walls. Select PASS
    /// (`bcftools view -f PASS`), as for other callers' VCFs; --vcf-pass-only writes the calls'
    /// records alone. A projection of the parquet for
    /// VCF-speaking consumers, not a replacement for it — pairs with no placeable breakpoint
    /// stay in the TSV only, and a PASS call none of whose junctions decomposed has no PASS
    /// record (qc.json `n_pass_calls_without_vcf_record`, with a warning). Requires `--reference` (REF bases, `##contig` lines and breakend
    /// orientation all come from it).
    /// VAF is research-only: the VCF carries VAF fields (`KS_VAF`, `KS_VAF_CI`, `VF`, `AF`) and
    /// their header definitions only when --fusion-vaf-output is also given; without it they are
    /// absent and the VAF pass does not run.
    /// A path ending in `.gz` is written bgzipped with a tabix index beside it (`<path>.tbi`);
    /// decompressed, it is the plain VCF byte for byte. Any other path is written as plain text.
    /// Change after v0.1.30: every path was written as plain text.
    /// Design and column meanings: docs/VCF_OUTPUT.md. Emit-only: changes no call.
    #[arg(
        long,
        requires = "reference",
        help_heading = "Diagnostic / emit-only outputs"
    )]
    pub vcf_output: Option<PathBuf>,

    /// `--vcf-output` holds only the calls' records: the PASS records, plus a PASS call none of
    /// whose junctions passes the spanning gate, written through its representative junction
    /// (`FILTER=junction_span`), as v0.1.25's VCF did. It declares only the `FILTER` values it
    /// can hold. Each record is the same bytes as in the full VCF, and junction events keep
    /// their `J<n>` (the junction TSV row), so IDs may have gaps. Without it the VCF also holds
    /// every judged candidate with its reason in `FILTER`. Either way only `FILTER=PASS` records
    /// are calls. Off by default. No effect without --vcf-output.
    #[arg(
        long,
        default_value_t = false,
        help_heading = "Diagnostic / emit-only outputs"
    )]
    pub vcf_pass_only: bool,

    /// With `--vcf-output` and `--breakends`: also write each PASS, placed, UNCHAINED lone
    /// breakend as a `BND` pair (a panel gene joined to sequence outside the panel), as a judged
    /// candidate, `FILTER=lone_breakend`, never a call: a lone breakend's PASS is a structural
    /// verdict, not a biological one, and normal samples carry such breakends too (so a
    /// `--vcf-pass-only` file holds none). Change after v0.1.29: they were written PASS. See
    /// docs/VCF_OUTPUT.md "Scope".
    #[arg(
        long,
        requires = "vcf_output",
        help_heading = "Diagnostic / emit-only outputs"
    )]
    pub vcf_breakends: bool,

    /// Optional JSON file with per-sample chimeric-noise QC metrics and the fitted
    /// coverage-product background model. Emit-only: computed from the call set already
    /// in memory, and never affects which calls are filtered. Every key: docs/OUTPUTS.md,
    /// "QC JSON".
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_qc_output: Option<PathBuf>,

    /// Optional TSV with per-call junction allele-fraction (VAF) estimates for calls whose
    /// breakpoints converge. Requires an indexed --bam: for each side it counts fragments by
    /// read name, `alt` (split at the breakpoint with the clip confirmed into the partner, or a
    /// mate placed in the partner) and `ref` (a read aligned across the breakpoint with at least
    /// 20 bases either side), takes depth = alt + ref, then reports the RAW Clopper–Pearson VAF
    /// alt / depth per side and a combined estimate. The gap-inclusive fragment coverage beside
    /// the breakpoint is written next to it (`sanity_depth`) as a cross-check only, not the
    /// denominator. Rules and columns: docs/OUTPUTS.md, "VAF TSV". Raw = not noise-corrected: it
    /// still includes chimeric
    /// contamination, so read it as an upper view of the true allele fraction. VAF is
    /// research-only; computed and written only with this flag: the same pass then fills the
    /// vaf/vaf_ci columns in --tsv-output and the VCF's VAF fields, which are NA / absent
    /// without it. Emit-only: never changes which calls are filtered.
    ///
    /// Requires an index carrying per-gene transcript coordinates (`gene_strand`/tx bounds).
    /// Against an older index without them every call is skipped and the TSV is header-only —
    /// rebuild the index with a current `build-fusion-index` if that happens.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_vaf_output: Option<PathBuf>,

    /// Optional TSV with one row per primary record (neither secondary nor supplementary) of each
    /// candidate fragment, duplicate-flagged and QC-fail records included. Columns:
    /// sample_id, gene_a, gene_b, read_gene, chrom, pos, mapq, xv (PCR family size),
    /// is_first, is_split (docs/OUTPUTS.md, "Fragments TSV"). Emit-only substrate for
    /// chimeric-noise / family-size analysis: family size, singleton fraction, size-product
    /// enrichment, positional coherence. Reuses the fusion-supporting-fragment scan and is
    /// independent of --reads-output. Gene body coords/sizes for the size-product plot are
    /// emitted alongside in --fusion-qc-output (panel_genes).
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_fragments_output: Option<PathBuf>,

    /// Optional TSV with one row per k-mer hit from fusion-supporting reads.
    /// Columns: fusion, sample_id, read_name, read_end, chrom, pos, gene_matched,
    /// kmer_pos_in_read, kmer_hash, kmer_seq
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub kmer_hits_output: Option<PathBuf>,

    /// Reference k-mer filter from `build-reference-kmers`: which k-mers the reference genome
    /// contains anywhere. CHANGES CALLS. Giving it turns on, by default, the second pass
    /// (--second-pass), breakend chaining (--breakends) and breakend naming (--breakend-names),
    /// each a source of calls; and the default-on --seed-novel-first, --marker-metrics and
    /// --marker-support read it (each refuses to run without it unless turned off), so under
    /// the defaults it is a required input. It also fills the per-contig `n_novel` /
    /// `novel_run` columns: how much of a contig is sequence the reference genome does not
    /// contain anywhere.
    ///
    /// Distinct from the `Neither` label in the contig's gene track, which only means "not a
    /// k-mer of either partner gene" — that is satisfied by any non-panel or intergenic
    /// sequence, and by every k-mer the index dropped for being shared or repetitive, so it is
    /// biased toward REPEATS rather than novelty. This asks the genome directly.
    ///
    /// A long `novel_run` is either a genuine insertion at the junction or sequence the
    /// assembler invented; the reads either agree with it or they do not, which is what tells
    /// the two apart. Nothing is filtered on `n_novel` / `novel_run` themselves; without the
    /// filter those columns read `NA`.
    #[arg(long, help_heading = CALL_CHANGING)]
    pub reference_kmers: Option<PathBuf>,

    /// Reference k-mer POSITIONS sidecar from `build-reference-positions`: where every
    /// genome-unique k-mer sits. The input alignment-free breakend placement reads
    /// (docs/ALIGNMENT_FREE_BREAKENDS.md), and breakend naming's genome-wide uniqueness check.
    /// REQUIRED whenever breakend chaining or naming runs (both do by default with
    /// --reference-kmers); a run with both off does not read it. CHANGES CALLS: it decides
    /// where a breakend's foreign arm places, so which bridged and named calls are made.
    #[arg(long, requires = "reference_kmers", help_heading = CALL_CHANGING)]
    pub reference_positions: Option<PathBuf>,

    /// Padding, in bases, added on each side of each gene's transcript bounds for the reference
    /// windows (needs --reference): a window runs from the transcript start minus the pad
    /// (clamped at 0) to the transcript end plus the pad. CHANGES CALLS: the windows are where
    /// the `shortarm` rescue re-measures a
    /// short indexed arm (see --reference), so a different pad can clear or keep a `shortarm`
    /// verdict. They are also the contig-anatomy windows. DNA breakends routinely land in
    /// introns' flanks or upstream regulatory territory, well outside the annotated
    /// transcript, so the windows must reach beyond it.
    /// Why this value, and its status: docs/CONSTANTS.md.
    #[arg(long, default_value_t = 250_000, help_heading = CALL_CHANGING)]
    pub anatomy_pad: usize,

    /// Gene annotation (GTF or genePred, plain or gzipped — the same formats
    /// `build-fusion-index` accepts) for NAMING anatomy segments that land outside the
    /// pair's transcripts. The fusion index only knows the panel's genes; a chained
    /// rearrangement can route through territory the panel never tiled, and without an
    /// annotation that segment reads as coordinates plus "near gene X". Optional, and
    /// only consulted by the `--reference` anatomy pass.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub gene_annotation: Option<PathBuf>,

    /// UCSC cytoband table (`cytoBand.txt`, plain or gzipped) for the HTML report's genome-path
    /// plot: draws each chromosome's bands and centromere. Chromosome names match the
    /// reference's with or without the `chr` prefix. Without it the chromosomes are plain bars.
    /// Emit-only: read by the report alone.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub cytobands: Option<PathBuf>,

    /// NCBI MANE summary (`MANE.GRCh38.v<release>.summary.txt`, plain or gzipped) for the HTML
    /// report's genome-path plot: each gene's model, exon and intron numbers use its MANE Select
    /// transcript (MANE Plus Clinical when it has no Select), matched on the RefSeq accession
    /// without its version, so a b37 genePred annotation works too. Without it the report falls
    /// back to the annotation's own MANE tag, then the longest coding transcript. Emit-only: read
    /// by the report alone; `--gene-annotation` and every other output are unchanged.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub mane_summary: Option<PathBuf>,

    /// SECOND PASS: after assembly, re-scan the BAM for fragments carrying a
    /// qualifying block of a junction contig's own genome-novel k-mers (the C track; this help's
    /// terms, recruit, wall interval and footprint among them, are in docs/GLOSSARY.md)
    /// that pass 1 never admitted — junction-crossing fragments reaching under k bases
    /// into the partner gene, which read as single-gene and are otherwise lost.
    /// A fragment is a candidate when one of its reads carries at least
    /// --second-pass-min-block consecutive k-mers of the contig's C table (the k-mers of
    /// every novel run of the contig that holds a base of the junction's wall interval,
    /// pooled), and is not one of the contig's own pass-1 molecules under another name.
    /// It is CREDITED (counts toward --min-contig-molecules, counted as molecules by place and
    /// tag, not by the pass-1 minimum: see --second-pass-min-recruit-molecules; and its sequence may
    /// extend a contig end it exact-overlaps by at least 30 bases, long enough that a chance
    /// overlap, about 4^-30, is effectively impossible and short enough that a read crossing
    /// well past the end still qualifies) only when its matched
    /// footprint SPANS the junction, covering both ends of the wall interval, one of its
    /// reads holds --second-pass-min-crossing-windows consecutive junction-crossing windows
    /// (the credit guard), and the contig is under the flood cap and at or over the floor.
    /// The spanning rule is the
    /// one every spanning count uses, applied to the recruit's own inputs: the footprint of
    /// its C-carrying reads, unclipped, placed with no read-to-contig competition, on the
    /// contig as assembled (before extension). Only credited recruits act: a recount of a pass-1 molecule, a
    /// fragment that does not span or lacks the crossing block, or a recruit of a contig over
    /// the flood cap or under the floor, extends nothing, is not drawn and is not merged.
    /// Disclosed as n_recruited (credited molecules) / n_recruit_raw (the flood cap's count: the
    /// candidate records holding the crossing block, spanning or not, by exact tag) on the
    /// contigs FASTA; with --reads-output the credited recruits are
    /// merged into the evidence BAM tagged XC:Z:A+C|B+C|A+B+C|C-only. CHANGES CALLS.
    ///
    /// DEFAULT (since v0.1.8; the default configuration): ON whenever
    /// --reference-kmers is supplied, silently off otherwise — the C track is defined
    /// on the reference filter, so a run without one has nothing to recruit with.
    /// `--second-pass true` makes a missing --reference-kmers an ERROR instead, raised at
    /// startup, before any input is read.
    /// `--second-pass false` turns the pass off. See --second-pass-max-recruit-molecules
    /// (flood cap), --second-pass-min-recruit-molecules (reproducibility floor),
    /// --second-pass-min-block (match floor) and --second-pass-min-crossing-windows (credit
    /// guard and cap count).
    #[arg(long, num_args = 0..=1,
          default_missing_value = "true", action = clap::ArgAction::Set,
          help_heading = CALL_CHANGING)]
    pub second_pass: Option<bool>,

    /// Minimum contiguous C-k-mer block on a single read for --second-pass recruitment.
    /// The genotype tool's floor is 5, set for junctions a diagnostic run already called; recruiting
    /// onto contigs no earlier run called demands a stronger match. A genuine junction-crossing
    /// recruit spans the junction, so it carries most of the contig's k-1 straddling C
    /// k-mers in one block, while a recurrent-chimera cousin shares only partial novelty
    /// with the specific family member that got assembled and carries short blocks. Default 8
    /// sits between the two; calibrated internally. Benchmark-guided, not derived: the
    /// planned rule is the bases past the junction that make a chance match by a
    /// wild-type read unlikely at the gene's depth there, plus the junction's microhomology
    /// (docs/FUSION_FILTER.md, "Benchmark-guided thresholds"). CHANGES CALLS: recruits count
    /// toward the support floor.
    #[arg(long, default_value_t = 8, help_heading = CALL_CHANGING)]
    pub second_pass_min_block: usize,

    /// The --second-pass CREDIT GUARD and FLOOD-CAP COUNT, one threshold for both: a
    /// candidate CARRIES the junction when one of its reads holds at least this many consecutive
    /// k-mer windows that CROSS it: a window crosses a wall when it covers the wall's
    /// UNCERTAINTY REGION (every position the walls' own change-point likelihoods support within
    /// a factor of 100 of the best) with a confidently placed base either side, a base of the
    /// gene and the first base past the region the gene confidently does not spell; it crosses
    /// the junction when it crosses either wall, so no read of one side alone spells one. A
    /// recruit is credited only when it spans the junction
    /// AND carries it, and the flood cap (--second-pass-max-recruit-molecules) counts exactly the
    /// candidates that carry it, spanning or not, so every credited recruit is counted. Why:
    /// the spanning test reads the hull of a fragment's matched k-mers, so one base decides it,
    /// and a wild-type read of one gene carrying a germline variant beside the junction, with one
    /// sequencing error at the base before its gene's wall, spans; one error gives such a read
    /// one crossing window, while a molecule carrying the junction reads one more per base past
    /// the wall's region. A germline variant cluster beside the junction, which leaves a wall's
    /// position uncertain over the stretch it spans, widens that wall's region, not the credit
    /// of one gene's reads; a confidently placed wall has a narrow region however many bases are
    /// inserted between the walls. Where the walls are not both read against both references
    /// there is no region and the test is the point test at the junction offset. Known
    /// limitation: a read of one side whose sequence matches the other side's for this many
    /// bases past a wall's region, by chance (about 1 in 4^5 at the default), still carries it
    /// (docs/FUSION_FILTER.md). Default 5; at most k - 1 windows cross a clean junction, so a
    /// value above that credits nothing; 0 is refused. Change after
    /// v0.1.26: credit read the spanning test alone, and the cap counted every candidate.
    /// CHANGES CALLS.
    #[arg(long, default_value_t = 5, value_parser = clap::value_parser!(u32).range(1..),
          help_heading = CALL_CHANGING)]
    pub second_pass_min_crossing_windows: u32,

    /// Per-contig recruitment ceiling for --second-pass, applied AFTER UMI dedup (and after
    /// removing recruits that are the contig's own pass-1 molecules: tags equal or one base
    /// apart with footprints overlapping or within 2 bases, or, untagged, both footprint ends
    /// within 2 bases), so how many records a pass-1 molecule has cannot change it; 0 disables.
    /// It counts molecules by exact tag alone (distinct exact tags, plus each untagged
    /// candidate fragment as itself), a coarser copy rule than n_recruited's: one molecule
    /// present as two records (two untagged copies, tags one base apart) counts twice here and
    /// once in n_recruited. It counts only candidates that CARRY the junction, spanning it or not: a read holding --second-pass-min-crossing-windows
    /// consecutive windows that cross the junction (each crossing a wall's uncertainty region),
    /// the test credit requires too, so
    /// every credited recruit is counted. A candidate whose block lies only in novelty beside
    /// the junction (a wild-type read carrying a germline substitution or substitution cluster
    /// near it) does not count, nor one carrying a germline insertion of up to 8 bases with 4 or
    /// more gene bases between it and the junction (the wall's region holds that indel reading);
    /// one carrying an insertion with 3 or fewer bases between, or longer than 8, still can (a
    /// known limitation: FUSION_FILTER.md, "wild-type reads that carry crossing windows"). A
    /// contig whose count is above this is treated as a flood — its junction sequence
    /// is common in the sample (repeat or low-complexity sequence), not one event's — and its
    /// recruits are discarded entirely (no support credit, no distinct-start credit, no contig
    /// extension, nothing merged into the evidence BAM). Disclosed on the contigs FASTA as
    /// n_recruit_raw (this count) alongside n_recruited=0; n_recruit_raw can exceed the credited
    /// n_recruited of a contig under the cap. The ceiling is a fixed count, not a share of the
    /// junction's molecules: a deep true junction with many molecules outside pass 1 can exceed it
    /// and lose its recruits (no call is lost that its pass-1 molecules carry); compare
    /// n_recruit_raw with n_spanning in the junction TSV (docs/FUSION_FILTER.md, "Known
    /// limitation: the flood cap is a fixed count"). A statistical rule (an upper tail of the
    /// recruits expected from the junction's own molecules) might be better; it is not measured,
    /// and neither is a change to this default. Change after v0.1.26: it counted every candidate,
    /// including the wild-type reads of a variant beside the junction.
    /// CHANGES CALLS.
    /// Why this value, and its status: docs/CONSTANTS.md.
    #[arg(long, default_value_t = 50, help_heading = CALL_CHANGING)]
    pub second_pass_max_recruit_molecules: usize,

    /// Minimum spanning recruit MOLECULES, per contig, for --second-pass recruits to be
    /// CREDITED (support floor and starts). Recruits are counted as molecules by PLACE AND TAG:
    /// tagged recruits are one molecule per connected group of "the same exact tag, anywhere"
    /// (as the flood cap counts them) and "the same place (both contig footprint
    /// ends within 2 bases) and a normalised UMI equal or one base apart in all (a duplex tag
    /// compared half to half, in whichever pairing of the halves is closer)", chains included;
    /// an untagged recruit at a tagged one's place is its copy and adds nothing; the other
    /// untagged recruits count by place. Never more than the flood cap's count (n_recruit_raw).
    /// The count does not depend on the order the recruits are read in (change after v0.1.28:
    /// it did, so one BAM could PASS on one run and fail on the next). This is NOT
    /// the pass-1 rule, min(footprint diversity, distinct tags + untagged): a recruit's footprint
    /// is the one read that carries the junction, held in place by its overhang into the partner
    /// (under k bases, or pass 1 would have seen it), so distinct recruits often share a
    /// footprint and the position term would count them as one whatever their tags say. A
    /// recruit that is a pass-1 molecule's second record (a UMI equal or one base off on a
    /// footprint that overlaps the molecule's or lies within 2 bases of it, or, either one
    /// untagged, both footprint ends within 2 bases) is not a recruit. Change after v0.1.26:
    /// recruits were deduplicated by exact UMI only, an
    /// untagged recruit counting as itself, so one molecule present as two records cleared this
    /// floor. Below this the recruits are found and
    /// disclosed (within n_recruit_raw) and do nothing else, as for a flood: no credit, no
    /// contig extension, no report rows, nothing merged into the evidence BAM, so an
    /// uncredited read cannot change what is judged. 0 or 1 disables. Rationale: a recruit
    /// is one-sided evidence (one gene + the junction), and a single one-sided
    /// molecule should not be a call's deciding fragment. The false rescue this guards is
    /// the smallest one, a contig lifted over the support floor by a single recruit; a
    /// genuine rescue is reproduced by more than one. The default of 2 ("recruit evidence
    /// must itself be reproduced") is calibrated internally, not proven universal.
    /// Benchmark-guided, not derived: the planned rule credits recruits when
    /// their count is improbable under the chance-recruit rate of contigs that are not junctions,
    /// a rate not yet measured (docs/FUSION_FILTER.md, "Benchmark-guided thresholds").
    /// CHANGES CALLS.
    #[arg(long, default_value_t = 2, help_heading = CALL_CHANGING)]
    pub second_pass_min_recruit_molecules: usize,

    /// BREAKEND CHAINING (design: docs/BREAKEND_CHAINING.md): detect single-gene
    /// breakend junctions — a gene's k-mer block with a genome-novel straddle run
    /// adjacent on exactly one side — cluster them by shared straddle k-mers, find each
    /// one's gene-side wall and place its foreign arm by sequence (no CIGAR, SA tag,
    /// mapping quality or mate field decides anything; docs/ALIGNMENT_FREE_BREAKENDS.md), and
    /// chain two placed breakends from different genes whose foreign boundaries bracket
    /// one segment into a bridged-fusion claim. This recovers insertion-bridged fusions
    /// (a foreign segment inserted between the partners), which the pair machinery
    /// is structurally blind to. Requires --reference-kmers, --reference-positions and
    /// --reference.
    ///
    /// A bridged fusion is a main call: a calls parquet/TSV row with call class `bridged`,
    /// a VCF event (`BR<n>`) and a report entry. CHANGES CALLS. DEFAULT: on whenever
    /// --reference-kmers is supplied, whatever outputs are requested (it then also requires
    /// --reference-positions and --reference, checked at startup); `--breakends true` makes
    /// a missing --reference-kmers an error; `--breakends false` turns it off.
    #[arg(long, num_args = 0..=1,
          default_missing_value = "true", action = clap::ArgAction::Set,
          help_heading = CALL_CHANGING)]
    pub breakends: Option<bool>,

    /// Which route decides a breakend's foreign placement for --breakends. `kmer` is the
    /// only one: the cluster's foreign consensus (a pileup of its members) placed by its genome-unique
    /// k-mers, which needs --reference-positions. A consensus that does not place leaves
    /// the breakend unplaced; nothing falls back to the aligner.
    ///
    /// The former `sa` route (the aligner's SA tags) was REMOVED together with every other use
    /// of the aligner's records in the breakend path, and is not listed as a value: giving it
    /// stops the run at startup with an error that says so, rather than a silent substitution.
    /// The flag stays so existing command lines that name `kmer` keep working.
    /// docs/ALIGNMENT_FREE_BREAKENDS.md.
    #[arg(long, default_value = "kmer",
          value_parser = clap::builder::PossibleValuesParser::new([
              clap::builder::PossibleValue::new("kmer"),
              // Hidden, not removed: still parsed, so `fusions::detect_fusions` refuses it with
              // its own message (tests/integration.rs pins that message).
              clap::builder::PossibleValue::new("sa").hide(true),
          ]),
          help_heading = "Diagnostic / emit-only outputs")]
    pub breakend_placement: String,

    /// Independent-molecule floor per breakend cluster (tags and footprints), for
    /// --breakends. Unset: the value of --min-contig-molecules — a single junction
    /// deserves at least the scrutiny a two-gene contig gets. CHANGES CALLS: a breakend under
    /// it does not PASS, and only PASS breakends are eligible to chain into bridged calls.
    #[arg(long, help_heading = CALL_CHANGING)]
    pub breakend_min_molecules: Option<u32>,

    /// Minimum novel k-mers in a read's junction-straddle run for --breakends and
    /// --breakend-names candidacy, and the fewest foreign bases past a qualifying wall. The straddle of a clean junction into reference sequence is k-1
    /// k-mers minus junction microhomology; the default admits a clean junction with up to 14
    /// bases of microhomology at k=23 (22 - 14 = 8) while staying above stray-novelty noise
    /// (same reasoning as --second-pass-min-block, and the same value). CHANGES CALLS.
    #[arg(long, default_value_t = 8, help_heading = CALL_CHANGING)]
    pub breakend_min_straddle_block: usize,

    /// Per-gene chaining cap for --breakends: each gene enters chaining with at
    /// most this many breakend clusters, ranked by independent molecules (ties in
    /// output order). The rest stay in the TSV as gene-capped.
    /// Bounds the chance-pairing surface a deep gene's chimera residue offers
    /// without vetoing the gene. 0 disables. CHANGES CALLS.
    /// Why this value, and its status: docs/CONSTANTS.md.
    #[arg(long, default_value_t = 6, help_heading = CALL_CHANGING)]
    pub breakend_max_per_gene: usize,

    /// Maximum bracketed interval, in bases, between two breakends' foreign
    /// boundaries for --breakends chaining — the largest bridging segment one
    /// bridged-fusion claim may assert. The chance of two unrelated breakends
    /// bracketing an interval scales linearly with this cap, and a deep library places
    /// many unrelated clusters, so the cap is kept as small as the event class allows:
    /// kb-scale inserted segments fit comfortably, and every extra kb is room for a
    /// coincidental pair. CHANGES CALLS.
    /// Why this value, and its status: docs/CONSTANTS.md.
    #[arg(long, default_value_t = 25_000, help_heading = CALL_CHANGING)]
    pub bridge_max_span: i64,

    /// Per-arm independent-molecule floor for CHAINING a bridged fusion — distinct
    /// from --breakend-min-molecules, which is the DETECTION floor. A bridge is a far
    /// stronger claim than a lone breakend, so both arms must clear this. Measured
    /// internally, a false bridge is two arms sitting at exactly the detection floor —
    /// chimeric breakends of different genes coincidentally bracketing a shared artifact
    /// locus — while a real bridged event carries orders of magnitude more molecules per
    /// arm. So a chaining floor separates the two with room to spare and still holds a
    /// real event at low input. Foreign arms on non-primary contigs (chrM, decoys) are
    /// excluded from placement entirely, upstream of this.
    ///
    /// Default 4. This was 3, set when the detection floor was also 3 — which put the
    /// chaining floor and the detection floor at the same place and so asked nothing
    /// extra of the much stronger claim. A false bridge is two unrelated breakends, each
    /// at the thinnest evidence detection accepts, so it sits at the detection floor, while
    /// a real bridged event sits there only at the thinnest inputs. One molecule of
    /// separation is a small thing to ask and it is what separates the two. It costs real
    /// calls at the lowest inputs, which is the intended trade: a bridged fusion reported
    /// in error is worse than one not reported. The value is calibrated internally.
    /// Benchmark-guided, not derived: the planned rule is the arm size at
    /// which the expected number of chance bridges among a gene's breakends falls below a
    /// stated probability (docs/FUSION_FILTER.md, "Benchmark-guided thresholds").
    /// CHANGES CALLS.
    #[arg(long, default_value_t = 4, help_heading = CALL_CHANGING)]
    pub bridge_min_arm_molecules: usize,

    /// NO EFFECT; accepted so existing workflows still parse. It was the floor for an arm
    /// placed by partner corroboration from low-MAPQ SA entries, which was removed
    /// with every other use of the aligner's records in the breakend path. Giving it logs a
    /// warning. It will be removed.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub bridge_min_partner_molecules: Option<usize>,

    /// EXPERIMENTAL, off by default (`0`). Per-arm independent-molecule floor for an arm
    /// placed BY SEQUENCE in chaining: an arm that could not place itself (its foreign
    /// consensus has no trusted k-mer placement), but whose straddle sequence's foreign end
    /// occurs exactly once, on either strand, in the reference window a trusted partner arm
    /// brackets (the `partner-seq` placement in the breakends TSV). The arm must have a
    /// consensus wall, so that once placed it is a PASS arm like any chained one.
    ///
    /// Measured as a general search it is NOT safe: it also places background arms —
    /// hundreds-of-molecules clusters whose straddles are
    /// poly-A, tetranucleotide-repeat or Alu fragments, matching once by chance in a window of
    /// about 50 kb (the partner boundary plus or minus `--bridge-max-span` + 50 bases: 50,101
    /// bases with `--bridge-max-span` at its usual 25 kb). It would need a sequence-complexity gate before any default. Left available
    /// for a straddle whose foreign end is unique sequence. CHANGES CALLS when set above 0.
    #[arg(long, default_value_t = 0, help_heading = CALL_CHANGING)]
    pub bridge_min_verified_arm_molecules: usize,

    /// Name the partner of a ONE-gene breakend from its assembled foreign tail
    /// (docs/BREAKEND_CHAINING.md, "Named breakends"). A cluster's tail past its
    /// sequence-defined gene wall is placed by the modal diagonal of its k-mers: first its
    /// sampled genome-unique k-mers (--reference-positions); if those do not place it, the
    /// occurrences of all its k-mers (repeats included) in the panel's gene bodies. Its longest
    /// stretch that is the reference at the placed partner locus exactly is
    /// the named stretch, and the partner is named when that stretch is unique genome-wide at edit margin
    /// --breakend-name-margin and at least --breakend-name-min-molecules independent molecules
    /// carry the junction. A named breakend is a main call (calls parquet, calls TSV and VCF,
    /// call class `named_breakend`). Needs --reference, --reference-kmers and
    /// --reference-positions.
    /// DEFAULT: on whenever --reference-kmers is supplied (like breakend chaining), whatever
    /// outputs are requested, and then a missing --reference or --reference-positions stops
    /// the run at startup; `--breakend-names false` turns it off. CHANGES CALLS.
    #[arg(long, num_args = 0..=1,
          default_missing_value = "true", action = clap::ArgAction::Set,
          help_heading = CALL_CHANGING)]
    pub breakend_names: Option<bool>,

    /// Genome-wide edit margin a named tail must hold: every other nuclear primary-contig
    /// sequence (1-22, X, Y; not chrM) is
    /// at least this many edits from it (2 or 3). Every named call reports the margin it
    /// achieves and is flagged when it holds only at 2. CHANGES CALLS.
    /// Why this value, and its status: docs/CONSTANTS.md.
    #[arg(long, default_value_t = 2, value_parser = clap::value_parser!(u8).range(2..=3),
          help_heading = CALL_CHANGING)]
    pub breakend_name_margin: u8,

    /// Independent molecules (distinct sequenced UMIs and distinct junction-relative
    /// whole-fragment extents, the smaller: a fragment's mates widen its extent where they place
    /// on the junction's arm) that must carry a named junction. CHANGES CALLS.
    /// Why this value, and its status: docs/CONSTANTS.md.
    #[arg(long, default_value_t = 4, help_heading = CALL_CHANGING)]
    pub breakend_name_min_molecules: usize,

    /// The breakend tails the naming path took to a verdict (named or not, with the reason) as
    /// a TSV: wall, partner locus, tail length, support and certificate verdicts. After the
    /// evaluated tails come a `no_seed` row for each kept cluster that yielded no tail (no
    /// pileup seed) and a `short_tail` row for each kept cluster whose tail is below the
    /// placement floor (k + 2 bases, 25 at k = 23); *change after v0.1.27:* those clusters had
    /// no row. Not every cluster has a row: a cluster with fewer distinct tags plus untagged
    /// read names than --breakend-name-min-molecules is not kept, and a placed tail whose
    /// partner starts within 2 kb of its own wall, inside its own gene's body padded by 1 kb, or
    /// in no panel gene has none. The log counts the clusters kept, the `no_seed` clusters,
    /// and the short, local and not-panel tails (the short, local and not-panel ones also in
    /// the QC JSON). Columns: docs/OUTPUTS.md, "Named breakends TSV".
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_named_breakends_output: Option<PathBuf>,

    /// Breakend + bridged-fusion TSV for --breakends: one row per breakend cluster
    /// (gene wall, straddle, foreign placement, verdict) and one per chained
    /// bridged fusion. The disclosure surface for everything the chainer declined
    /// to fuse, as well as for what it fused.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_breakends_output: Option<PathBuf>,

    /// Optional TSV listing every contig k-mer that occurs in NO reference locus — the `C`
    /// positions of the report's gene track, as sequences. Rows need `--reference-kmers`, which
    /// says what is genome-novel. The run does not refuse without it: with --seed-novel-first,
    /// --marker-metrics and --marker-support all off, a run without the filter writes this file
    /// with its header alone.
    ///
    /// One row per contiguous novel RUN, not per k-mer: consecutive novel k-mers overlap by
    /// `k-1`, so a 22-k-mer junction is 44 bases of information and listing it k-mer by k-mer
    /// spent an order of magnitude more file saying the same thing. Slide a k-wide window over
    /// `seq` to recover the k-mers.
    ///
    /// Columns: sample_id, gene_a, gene_b, contig, role, contig_filter, offset, n_kmers, seq.
    ///
    /// These k-mers cannot arise from normal DNA, so a set of them is a marker for one
    /// rearrangement and nothing else. Built from a high-input sample whose call is trusted,
    /// they become a patient-specific screen: a follow-up sample is positive if any read
    /// carries one, with no assembly and no support floor in the way. Gate the set on
    /// `contig_filter=PASS` and prefer the longest `n_kmers` run — the junction — over isolated
    /// k-mers, which are what a single assembly error produces.
    ///
    /// Needs --reference-kmers (novel means the reference does not contain it); refused at
    /// startup without it.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_novel_kmers_output: Option<PathBuf>,

    /// Seed contig assembly from k-mers the REFERENCE GENOME does not contain, before the
    /// highest-coverage ones. Requires `--reference-kmers`; errors without it.
    ///
    /// Seeds are otherwise ordered by coverage, and sequence downstream of a breakpoint belongs
    /// to both the rearranged allele and the wild-type one. The wild-type is better covered, so
    /// its walk claims that sequence first and the rearranged walk then stops against the `used`
    /// set — two arms `k-1` apart and no junction contig, on a path that is walkable end to end.
    /// Such a path can be well covered end to end — every k-mer at or above the walk's floor,
    /// coverage rising across the join — and still yield no junction contig.
    ///
    /// Seeding at a novel k-mer starts the walk inside the junction, so it extends outward
    /// through both genes in one pass and the junction is never a boundary. The wild-type allele
    /// fragments instead, which costs nothing: no verdict is computed from a wild-type contig.
    ///
    /// **Changes contigs, so it changes verdicts.** It does not touch the k-mer partition itself
    /// — only which allele wins it — so it does nothing where a junction's k-mers are not novel,
    /// or where two rearranged alleles share sequence.
    ///
    /// ON BY DEFAULT — and it requires `--reference-kmers`, so a bare run needs the filter.
    /// Pass `--seed-novel-first false` to run without either. CHANGES CALLS.
    #[arg(long, default_value_t = true, num_args = 0..=1,
          default_missing_value = "true", action = clap::ArgAction::Set,
          help_heading = CALL_CHANGING)]
    pub seed_novel_first: bool,

    /// Optional TSV of assembly SEAMS: places where two emitted contigs are `k-1` apart in the
    /// de Bruijn graph, with the graph degrees at the join.
    ///
    /// Columns: sample_id, gene_a, gene_b, left_contig, right_contig, right_rc, overlap,
    /// in_degree, out_degree, left_cov, right_cov, unitig_seam, left_role, right_role,
    /// left_len, right_len, left_novel, right_novel, seam_status, left_rc.
    ///
    /// The contig ordinals are the contigs FASTA's, resolved through each contig's permanent
    /// assembly ID. `seam_status`: `as_assembled`; `end_extended` (the second pass
    /// grew a contig past the join); `contig_rebuilt` (repooling split a contig of the seam; its
    /// side is `.`). The contigs are those of the FASTA as WRITTEN (5'->3' where their junction
    /// reads a 5' partner): `left_rc`/`right_rc` say which of them is reverse-
    /// complemented for the left's tail to meet the right's head (`.` for a rebuilt side).
    ///
    /// Two contigs come back instead of one when the walk that reached the shared node first
    /// consumed it: the assembler's walk then stops rather than falling through to a sibling no
    /// read joins to the anchor. That guard is right. What it cannot say is whether stopping LOST
    /// anything, and the graph answers that — a join whose node has one predecessor and one
    /// successor lies on a non-branching path, which a de Bruijn assembler is supposed to emit
    /// whole, while a join with more is a real branch (a fusion allele beside the normal one
    /// reads exactly like that) where stopping is the honest answer.
    ///
    /// `unitig_seam` is that verdict per row. The point of the file is the RATIO: how much of
    /// the fragmentation is a traversal artefact that a merge could recover without any
    /// threshold, versus genuine ambiguity where a merge would fabricate. **Emit-only** — it
    /// computes no verdict, changes no contig, and no filter reads it.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_seams_output: Option<PathBuf>,

    /// Optional TSV of the chimera-background statistics, one row per pair candidate (the calls
    /// parquet's population): sample_id, gene_a, gene_b, filter, supporting_fragments,
    /// typical_background_fragments, fragment_ratio, contig, n_footprints, typical_background_molecules,
    /// support_score. **Emit-only** — no verdict, filter or other output reads them.
    ///
    /// The background is a least-squares fit of log10(count) on log10(len_a * len_b) over the
    /// sample's non-PASS pairs (`--fusion-qc-output`'s `model`, with its R²): a TYPICAL
    /// (geometric-mean) count for two genes of these sizes, not an expected count, and the
    /// support score is a Poisson tail against it although chimera counts are overdispersed.
    /// Where the fit explains little (a low R²), the score is close to a fixed transform of
    /// `n_footprints`. *Change after v0.1.28:* the reads statistics were the
    /// calls TSV's expected_background and enrichment columns and the score was the contigs
    /// FASTA's `score=`; they left the default outputs because no verdict reads them and their
    /// names claimed more than the fit supports.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_background_output: Option<PathBuf>,

    /// Optional TSV explaining every per-contig molecule count: one row per READ that the
    /// read-to-contig competition awards a junction contig, spanning or not, placed or not, with
    /// its own placement, its fragment's rolled-up footprint, and the group IDs the caller
    /// assigned. A read whose fragment is not one of the contig's counted spanning fragments (it
    /// does not span, or --marker-support excluded it) has `-` in `frag_plo`, `frag_phi`,
    /// `fp_group` and `start_group` and an empty `frag_umi`. A contig with no junction has no
    /// rows, nor does one under `--molecules-min-span` (docs/OUTPUTS.md, "Molecules TSV").
    ///
    /// Columns: sample_id, gene_a, gene_b, contig, qname, umi, mate, placed, votes, off,
    /// ext_lo, ext_hi, frag_plo, frag_phi, frag_umi, fp_group, start_group. Join to the contigs
    /// FASTA on (sample_id, gene pair, contig) for the verdict — it is computed FROM these
    /// numbers, so it does not exist while they are being made.
    ///
    /// `n_span`, `n_footprints`, `n_starts` and `dup_ratio` are all computed from these rows
    /// and nothing else says how. The specific question it was built for: when several
    /// fragments share a UMI and apparent coordinates but count as several starts, is that
    /// three real positions, or one molecule whose mates dropped in and out of the footprint
    /// roll-up? `placed`/`votes` answer it — a read below the anchor floor is excluded, which
    /// narrows its molecule's extent and keys it apart from its own duplicates.
    ///
    /// A DIAGNOSTIC: one row per read per contig is large across a cohort. Point it at the one
    /// sample worth explaining, or bound it with `--molecules-min-span`.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_molecules_output: Option<PathBuf>,

    /// Only explain contigs with at least this many spanning molecules (the contig's own
    /// spanning fragments, read names, after any --marker-support exclusion and before
    /// duplicate grouping). `1` (default) explains every junction contig that has one.
    ///
    /// The row count is dominated by contigs with one spanning molecule, and a single molecule
    /// cannot exhibit the thing this output exists to diagnose — molecules that ought to be one
    /// counting as several needs at least two to compare. `2` therefore drops the long tail
    /// without losing a case worth looking at, which is what makes a cohort-wide run tractable.
    #[arg(
        long,
        default_value_t = 1,
        help_heading = "Diagnostic / emit-only outputs"
    )]
    pub molecules_min_span: usize,

    /// Drop novel runs shorter than this from `--fusion-novel-kmers-output`. `1` (default)
    /// emits everything.
    ///
    /// The row count is dominated by single-k-mer runs, which are what ONE substitution in the
    /// assembly produces — not a rearrangement. `2` removes most of the file and little of the
    /// signal; a junction run is around `k-1`. Default 1 so nothing is dropped without being
    /// asked: a set narrowed here cannot be widened again without re-running the caller.
    #[arg(
        long,
        default_value_t = 1,
        help_heading = "Diagnostic / emit-only outputs"
    )]
    pub min_novel_run: usize,

    /// Pileup floor for the HTML report. The report embeds read pileups only for PASS calls
    /// and for candidates near the support floor (best junction contig within one independent
    /// molecule of --min-contig-molecules); raise this to also require that many supporting
    /// fragments of a near-floor candidate (the calls' `supporting_fragments`: pass 1's read names
    /// for the pair; below it the candidate keeps its table rows but renders no pileup).
    /// Pileups are where the report's size lives. Emit-only: never changes which calls are
    /// filtered. PASSing calls always render regardless.
    #[arg(
        long,
        default_value_t = 1,
        help_heading = "Diagnostic / emit-only outputs"
    )]
    pub report_pileup_min_fragments: u32,

    /// Optional TSV with one breakpoint row per passing junction of each detected fusion
    /// (one row for a pair with none passing). 14 columns:
    ///   fusion, gene_a, chrom_a, breakpoint_a, bp_a_n, bp_a_modal_n,
    ///   gene_b, chrom_b, breakpoint_b, bp_b_n, bp_b_modal_n,
    ///   n_spanning_reads, isoform, contig_idx
    /// breakpoint_a/breakpoint_b are 0-BASED (the --fusion-junction-calls TSV reports its own,
    /// independently derived columns of the same name as 1-based). bp_*_n counts pooled
    /// estimates per BAM record, not fragments. Each row is read from the junction its
    /// isoform/contig_idx name; a pair's representative junction comes first: the first by rank
    /// (junction gate, then carrying the pair's 5'->3' order, then independent molecules, then
    /// spanning fragments) of its own-PASS junctions not oriented against the pair's order, or
    /// of all its junctions when none is own-PASS. Full schema: docs/OUTPUTS.md.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub breakpoints_output: Option<PathBuf>,

    /// Optional FASTA of the de-novo junction contigs: every run assembles each candidate pair's
    /// supporting reads (the verdicts are computed on these contigs), and this flag writes them.
    /// Unlike a reference-spliced sequence this recovers microhomology and inserted bases AT the
    /// junction (e.g. a 3-way / insertion event whose true junction is unknown). Contigs are
    /// assembled at the index k-mer size, so each contig k-mer is looked up to its gene and the
    /// junction is the A->B label flip. Greedy de Bruijn walk: it stops at repeats rather than
    /// resolving them, so a repeat-embedded partner (e.g. DUX4 in D4Z4) yields a truncated arm --
    /// by design, not a bug. Each contig's header carries THE verdict (contig_filter) plus
    /// the full evidence disclosure: len/len_core, junction offset, spanning counts and the
    /// inputs of the independent-molecule count (n_footprints, n_umis, n_no_umi), recruit
    /// disclosure (n_recruited / n_recruit_raw),
    /// arm runs, novelty/marker counts, and agreement metrics — the
    /// token-by-token schema is docs/OUTPUTS.md. Emits nothing extra unless requested. The
    /// supporting-reads BAM pass (the pass that collects each candidate pair's reads; not the
    /// second pass, --second-pass, which recruits) and the assembly run on every run, whatever
    /// outputs are requested; this flag only writes the FASTA. With it (or with
    /// --fusion-novel-kmers-output) the calls TSV's `contig_len` and `contig_mm_*` columns are
    /// filled; without both they read NA.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_contigs_output: Option<PathBuf>,

    /// Optional FASTQ: every read that entered ONE gene pair's assembly pool, for taking the
    /// same evidence to a different assembler. Requires `--fusion-pool-pair`.
    ///
    /// This is the pool the caller itself assembled from, not a re-derivation of it -- the records are
    /// captured at the point they are pushed into the pool, so the duplicate gate that applies
    /// there applies here, and a read in this file is a read the contigs were built from.
    /// The pool takes calling reads only (no secondary, supplementary, QC-fail or duplicate
    /// record), so each read appears once, full length.
    ///
    /// Written in the ORIGINAL read orientation with qualities, i.e. reverse-strand records are
    /// reverse-complemented back out of the reference-forward form the BAM stores. An assembler
    /// handed reference-forward sequence would be assembling a coordinate system rather than a
    /// molecule.
    ///
    /// Names are `QNAME/1`, `QNAME/2` (`/0` unpaired), with `_2`, `_3` appended if one mate
    /// ever contributes several records (an input holding two primary records of one mate, which
    /// the run refuses unless --allow-duplicate-primary-records).
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_pool_fastq: Option<PathBuf>,

    /// Rebuild a junction contig from a pool that excludes the fragments contradicting it,
    /// and assemble those fragments into a contig of their own. The value is how many
    /// gene-label flips make a fragment a contradiction; `0` disables this seed.
    ///
    /// ON BY DEFAULT. A contig assembled from two alleles is a consensus of both, and its
    /// mismatch rate counts sequence that was never on either molecule -- which is how a real
    /// fusion comes to fail `--max-contig-mm-rate`, and how a pile of mutually-inconsistent
    /// chimeric molecules comes to look like one well-supported junction. Splitting by
    /// consistency fixes both directions, and was measured doing so on multiple datasets
    /// before becoming the default.
    ///
    /// A split discards the original contig rather than keeping it beside its replacements, and
    /// the excluded fragments are assembled rather than dropped. Only junction contigs are
    /// examined, each over the reads that place on it. After the seed, every fragment of that
    /// pool is offered both rebuilt contigs and goes to the one its reads together fit better,
    /// or to both when it fits both nearly as well (a molecule's mates move together; a fragment
    /// that fits neither stays on the side that replaces the original); this is repeated at
    /// most 3 times (`REPOOL_REFINE_ROUNDS`), stopping earlier when no fragment moves, when one
    /// side would take every fragment, or when a side assembles no contig. Each replacement is
    /// examined again and may split again; splits
    /// nest at most 3 deep (`REPOOL_MAX_DEPTH`), and a contig of the third nested split that would
    /// split again is kept as it is (counted in the log, `hit_depth_cap`). A split is cancelled,
    /// and the original kept, when the two sides rebuild the same sequence: of the two sides'
    /// longest contigs, the one with fewer distinct k-mers shares at least 90% of them with the
    /// other (counted in the log, `splits_cancelled`). Such "orphans" were the contig's own noisy
    /// reads: each read's errors are private k-mers below the assembly's two-observation coverage
    /// floor, so they assemble back into the same consensus, and keeping both would present one
    /// junction as two, each with half its evidence. A split whose sides rebuild no junction
    /// contig is refused (the original kept; qc.json `splits_lost_junction`).
    /// A split whose sides rebuild only a different junction is allowed and counted (qc.json
    /// `splits_other_junction_only`). Set both repool flags to 0 for a caller that never
    /// rebuilds a contig. CHANGES CALLS.
    /// Why this value, and its status: docs/CONSTANTS.md.
    #[arg(long, default_value_t = 5, help_heading = CALL_CHANGING)]
    pub fusion_repool_flips: usize,

    /// Repooling's second seed: also break out any fragment carrying at least this many
    /// mismatches against the contig its pool built, whether or not any of them flips a gene
    /// label. `0` disables this seed.
    ///
    /// The general form of the flip seed, and the one that reaches most foreign reads: a flip
    /// requires the disagreeing bases to form k-mers the index assigns to the PARTNER gene,
    /// and on a real mixed pool most foreign fragments formed novel or unassigned k-mers
    /// instead -- mismatch-dense, flip-free, and invisible to the flip seed alone. The
    /// mismatch distribution of such a pool is bimodal, a mode at zero and a mode well above
    /// this default with little between, so a seed in the valley separates cleanly. Final membership is still decided by best-fit competition
    /// between the rebuilt contigs, fragment by fragment (a molecule's mates move together), not by this seed, so an over-eager value costs assembly
    /// work rather than reads. CHANGES CALLS.
    #[arg(long, default_value_t = 8, help_heading = CALL_CHANGING)]
    pub fusion_repool_mismatches: usize,

    /// Which pair `--fusion-pool-fastq` writes, as `GENE_A::GENE_B`. Order-insensitive.
    ///
    /// Required rather than defaulting to everything: a sample assembles hundreds of pairs, and
    /// writing them all is a directory of files nobody asked for. Name the one you want to take
    /// apart.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_pool_pair: Option<String>,

    /// Optional self-contained HTML report for this sample: KPIs, an interactive metric explorer
    /// over the per-call metrics (coloured by verdict, so chimeric vs passing calls segregate
    /// visually), a base-level read-vs-contig pileup (each call's supporting reads aligned to its
    /// de-novo junction contig, with a copyable per-fragment detail panel and off-contig
    /// accounting), and an all-calls table. All data is embedded in the one file — no external
    /// assets — like the fastp / GeneFuse reports. Reuses the fusion-supporting-fragment scan
    /// (the supporting-reads BAM pass every run makes; not the recruiting second pass) and the
    /// de-novo assembly. The report
    /// shows no VAF (the TSVs and the VCF carry it).
    /// Emit-only: never changes which calls are filtered.
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_html_report: Option<PathBuf>,

    /// Optional TSV of JUNCTION-level fusion calls. Reframes the call unit from the
    /// gene pair to the assembled junction contig: one row per distinct junction a pair produces
    /// (real splice isoforms stay separate; contigs of one junction are merged: the same walls on
    /// the same sides, or, where a wall is missing, shared spanning molecules with every wall both
    /// place agreeing). Each call reports `n_spanning` — the FRAGMENTS (distinct read names;
    /// duplicate-flagged records are excluded at input, but unflagged copies of one molecule,
    /// such as UMI family members, are not collapsed) that cover that junction, unioned over the
    /// contigs merged into it: a fragment with a read whose matched k-mers cover it, or a
    /// straddling mate pair (R1 on one side, R2 on the other) consistent with one molecule —
    /// mates on opposite strands, facing each other, within `--junction-straddle-max-insert`;
    /// `n_straddling` says how many of `n_spanning` are such pairs. This de-confounds co-capture
    /// depth from real junction support. Each junction is judged on its own: `junction_filter` is
    /// its representative contig's verdict, with the pair's verdict beside it as `pair_filter`. A
    /// junction is marked `junction_pass` when its OWN verdict is PASS and its representative
    /// contig's `n_independent` (independent molecules, second-pass recruits included: the count
    /// the support floor reads) meets `--min-junction-spanning-molecules`; `n_spanning` is disclosure only
    /// (*change after v0.1.27:* the gate read `n_spanning`, raw fragment names,
    /// waived when the pair's supporting reads were below the floor). A junction does not inherit
    /// the pair's PASS.
    /// Each row names its genes in THAT junction's own 5'->3' order, not the call's (a reciprocal
    /// call's two junctions read opposite ways); contig offsets index the contig as written (5'->3' where its junction reads a 5' partner, else as stored),
    /// and `contig_strand` says how that contig reads against the row's gene order.
    /// Reuses the supporting-reads BAM pass + de-novo assembly (no extra scan). Emit-only: writing it does
    /// NOT change the Parquet/TSV pair-level calls. The junction gate it reports is computed on
    /// every run whether or not this file is written (see --min-junction-spanning-molecules).
    #[arg(long, help_heading = "Diagnostic / emit-only outputs")]
    pub fusion_junction_calls: Option<PathBuf>,

    /// Molecule floor for a junction call to pass (see `--fusion-junction-calls`). A junction
    /// whose own verdict is PASS is kept when its representative contig has at least `N`
    /// independent molecules, second-pass recruits included (the junction TSV's `n_independent`,
    /// the count the verdict's own support floor reads). Higher `N` trades low-input
    /// sensitivity for precision (it is a depth and input-fraction floor). Default 3. *Change
    /// after v0.1.27:* the floor read `n_spanning` (pass-1 fragment names),
    /// waived when the pair had fewer than `N` supporting fragments, so one more fragment that
    /// did not span the junction could fail a passing junction. At the defaults (this
    /// floor and `--min-contig-molecules` both 3, read on the same count) every junction whose
    /// own verdict is PASS clears the gate; `junction_spanning` and `junction_span` can occur only
    /// when this floor is set above `--min-contig-molecules`.
    ///
    /// It never changes the calls parquet/TSV `filter` (the pair's verdict rolls up the
    /// junctions' own verdicts), but it acts on every run, whether or not the junction TSV is
    /// written: on `n_pass_junctions`, on which junction represents the pair (and with it the
    /// VAF anchor, the breakpoints TSV rows and the report's call card), on which junctions
    /// get an anatomy (and, because the anatomy can re-orient the pair, on partner_order and
    /// which gene is gene_a in the calls parquet/TSV), and on the VCF's FILTER
    /// (`junction_spanning`, `junction_span`). CHANGES CALLS: the junction verdicts and the VCF's
    /// PASS records, not the pair's `filter`.
    /// Why this value, and its status: docs/CONSTANTS.md.
    #[arg(long, default_value_t = 3, help_heading = CALL_CHANGING)]
    pub min_junction_spanning_molecules: u32,

    /// Longest molecule, in bases, a straddling mate pair may imply and still span a junction.
    /// A fragment spans when its reads' matched k-mers, unioned, cover the junction: through a
    /// read across the junction, or as a pair whose R1 lies wholly on one side and R2 on the
    /// other. Such a pair has no junction sequence; it is evidence of the junction only as the two
    /// ends of ONE molecule, so it counts only when its mates place on opposite strands of the
    /// contig, facing each other, and the insert they imply on the contig is at most this. Two
    /// reads on one strand, facing away, or implying a longer molecule are not one fragment of
    /// this junction (a chimera of two captured fragments, or reads placed by chance) and used
    /// to count all the same. A fragment with a read covering the junction itself is not checked.
    /// The rule is THE spanning rule, so it applies to `n_spanning`, the contig verdict's support
    /// and the second pass's pass-1 molecules alike; the junction TSV's `n_straddling` says how
    /// many of `n_spanning` are such pairs. The default is far above a cfDNA fragment and the
    /// insert of a sheared hybrid-capture library, so it removes only pairs no such library makes
    /// as one molecule; lower it toward the library's insert to demand tighter pairs.
    /// CHANGES CALLS: it decides which straddling mate pairs count toward the support floors.
    #[arg(long, default_value_t = crate::fusion_junctions::DEFAULT_STRADDLE_MAX_INSERT,
          help_heading = CALL_CHANGING)]
    pub junction_straddle_max_insert: u32,

    /// Contig-level support floor: a contig is `contig_filter=PASS` only when at least N
    /// INDEPENDENT molecules span its junction: the independent-molecule count
    /// (`n_independent`), not `n_span`. Despite the flag's name the unit is molecules, not
    /// fragments (docs/GLOSSARY.md, "Counting units"). That is the
    /// smaller of the position count and the tag count, plus second-pass recruits:
    /// `min(n_footprints, n_umis + n_no_umi) + n_recruited` (just `n_footprints + n_recruited`
    /// when no molecule carries a UMI), all four disclosed in the contigs FASTA, and the result
    /// shown as `n_independent` in the HTML report. docs/FUSION_FILTER.md has the derivation.
    ///
    /// `n_span` counts spanning fragments (read names) before duplicate grouping, so copies of one
    /// original each count. This floor used to read it, and a contig with four fragments that
    /// grouped to two molecules cleared `--min-contig-molecules 4` on two molecules of evidence.
    /// `--max-contig-dup-ratio` existed to catch that afterwards — a ceiling on a ratio, which
    /// discards the numerator (10-of-4 and 100-of-40 score the same) and rises with sequencing
    /// depth, so deeper data made a call look worse. One floor on the right number does both
    /// jobs and has neither problem.
    ///
    /// `n_footprints`, the position count, distinguishes molecules by POSITION only, ignoring
    /// UMIs (the tag count is what the minimum above takes it against): the number of
    /// fragments no two of which lie within 2 bases (the duplicate-grouping window) of each
    /// other at both ends, so no two
    /// could be copies of one molecule (copies differ pairwise by at most the window). It needs
    /// no UMI to exist, which matters where UMIs are short enough to collide. It can EXCEED
    /// `n_span_dedup`: that groups by single linkage, so copies chained 0/2/4 bp apart are one
    /// group there but two counted footprints here (0 and 4 are farther apart than one copy
    /// can be from another). Single linkage is not used for the floor because at depth real
    /// molecules starting a base or two apart chain into one group.
    ///
    /// This filters CONTIGS, which is a different unit from every other filter here — those
    /// judge a gene PAIR and are rolled up from its junctions. A contig is the thing that
    /// actually asserts a fusion, so its support is the count that belongs to it: a pair's
    /// dominant isoform cannot lend evidence to a weaker contig beside it, and a pair that
    /// assembles junk repeatedly is judged once per assembly rather than once overall.
    ///
    /// A contig with no junction can never pass — there is nothing to span, so it makes no
    /// fusion claim. Default 3 independent molecules; `0` turns this floor off. It is one of
    /// several contig-level filters, not the only one: `--min-arm-kmer-run` (shortarm),
    /// `--require-breakpoint` (nobreakpoint), `--max-contig-mm-rate` (mismatch) and
    /// `--min-distinct-starts` (samestart) are also on by default, and the missing-wall guard
    /// (wall_na) has no switch, so `0` here does not make every contig `PASS`. The four
    /// pair-level stages (chimera, chimera_hub, samelocus, no_unique_anchor) were removed in an
    /// earlier revision.
    ///
    /// A rejected contig reports ONE reason in `contig_filter`: the first check it fails, in a
    /// fixed order: nojunction, shortarm, nobreakpoint, lowfrag, mismatch, highdup, samestart,
    /// lowcoherence, wall_na. The two checks that say the junction is not real (shortarm,
    /// nobreakpoint) come before the support floor, and wall_na comes last, so a wall_na
    /// contig would otherwise pass (docs/FUSION_FILTER.md, "The decision"). CHANGES CALLS.
    /// Why this value, and its status: docs/CONSTANTS.md.
    #[arg(long, default_value_t = 3, help_heading = CALL_CHANGING)]
    pub min_contig_molecules: u32,

    /// Contig-level mismatch ceiling: reject a contig whose read-vs-contig mismatch rate
    /// exceeds this. On by default; the literal value `off` disables it.
    ///
    /// A contig is assembled FROM its supporting reads, so in a real fusion those reads are
    /// copies of one molecular species and should match the consensus they produced at about
    /// the sequencing error rate. Elevated disagreement means the read set attributed to the
    /// contig came from more than one locus.
    ///
    /// Unlike `--min-contig-molecules`, `0` here is the STRICTEST setting (reject any contig
    /// with a single mismatch), not "off" — off is the literal value `off`. A floor of 0
    /// means no floor; a ceiling of 0 means no tolerance.
    ///
    /// Where the shape of the distribution comes from: reads copied from one molecular
    /// species disagree with their consensus at about the sequencing error rate, so
    /// true-positive contigs sit well below `0.005`, while a contig assembled from more than
    /// one locus carries systematic disagreement far above it — which is what makes a
    /// mismatch-rate ceiling separate the two.
    ///
    /// Known limitation: a pooled rate with no error model. At the support
    /// floor it is effectively a count of about five mismatches, which a library with a higher
    /// error rate reaches by chance on a true contig now and then; and mismatches concentrated at
    /// the junction are diluted by the rest of a deep contig. An error-model test and a
    /// per-column gate are planned, not measured (docs/FUSION_FILTER.md, "Known limitation: the
    /// mismatch ceiling is a pooled rate"). CHANGES CALLS.
    #[arg(long, default_value = "0.005", help_heading = CALL_CHANGING)]
    pub max_contig_mm_rate: Ceiling,

    /// Require the weaker arm of a junction contig to carry at least this many CONSECUTIVE
    /// gene k-mers. `0` = off; the default is 6 (the default configuration).
    ///
    /// `kmers_a`/`kmers_b` report how much of each gene is on the contig; this asks whether
    /// any of it is contiguous. Junction detection accepts a single k-mer per side as a clean
    /// A→B transition, so a contig can be called a junction on 23 bp of coincidence per arm —
    /// an observed false-positive mode. A run of `r` k-mers means `r + k - 1` contiguous bases
    /// of that gene are present, which chance does not supply. The contig's assembled core
    /// (`len_core`) is built from k-mers at least two OBSERVATIONS carry (one molecule read from
    /// one end, molecules grouped by exact tag: copies with the same tag read from the same end,
    /// or untagged copies of an untagged read at one footprint, are one observation; a fragment's
    /// two mates are two), so such copies cannot lengthen the core's arm by themselves. A copy
    /// whose tag differs by one base, or that lacks the tag its original carries, is another
    /// observation and can. The run is measured after second-pass extension, whose added bases
    /// past the core can rest on a single credited recruit read.
    ///
    /// The LONGEST run on the WEAKER arm. Longest because a substitution knocks out up to `k`
    /// consecutive k-mers, so a real arm with one SNV splits in two and the max keeps it
    /// intact. Weaker because a fusion needs both genes genuinely present — a strong arm
    /// cannot vouch for a partner that is not there. Rejected contigs are tagged
    /// `contig_filter=shortarm`. CHANGES CALLS.
    /// Why this value, and its status: docs/CONSTANTS.md.
    #[arg(long, default_value_t = 6, help_heading = CALL_CHANGING)]
    pub min_arm_kmer_run: u32,

    /// Reject a junction contig whose own sequence is ONE locus rather than a junction. On by
    /// default; pass `--require-breakpoint false` to turn it off.
    ///
    /// At a real fusion junction the partner's sequence does not continue either gene, so each
    /// gene's reference stops spelling the contig there (the `breakpoint_a`/`breakpoint_b` the
    /// junction TSV reports). A contig one gene's reference spells straight across the
    /// "junction" has a junction in k-mer space only — a run of gene A's k-mers spelled inside
    /// gene B by paralog homology, read with a few mismatches (two members of one gene family).
    /// Such a contig clears every other gate: real molecules, a clean consensus, and arms the
    /// reference-window rescue admits because the paralog's sequence IS in the reference.
    /// Rejected contigs are tagged `contig_filter=nobreakpoint`. Read from the contig's sequence
    /// against the reference (needs `--reference` and a strand-annotated fusion index; without
    /// either no contig is read, `one_locus` is NA and nothing is rejected), never from the
    /// reads' alignment. One locus
    /// when EITHER a gene's reference spells the contig from its run to the contig's end, OR, read
    /// against both genes' references, a gene's reference explains the contig across the junction
    /// and through the partner's run at least as well as the partner's reference does there.
    /// Known limitations (docs/FUSION_FILTER.md): a true fusion whose partner continues the gene's
    /// sequence closely (>~76% identical) to the contig's end is rejected as one locus; and a
    /// paralog contig with a short decisive side, which only the first rule holds one locus, is
    /// not held when a base the gene's reference does not spell (a paralogous variant, a sample
    /// SNP) sits within its last few bases: it reads `no` with a wall NA, and the missing-wall
    /// guard (`contig_filter=wall_na`, which this switch does not turn off) rejects it instead.
    /// CHANGES CALLS.
    #[arg(long, default_value_t = true, num_args = 0..=1,
          default_missing_value = "true", action = clap::ArgAction::Set,
          help_heading = CALL_CHANGING)]
    pub require_breakpoint: bool,

    /// Locate a contig's junction by enumerating gene-label BOUNDARIES instead of requiring
    /// the contig's two gene blocks to be globally disjoint. On by default; pass
    /// `--junction-boundaries false` to fall back to the whole-contig rule.
    ///
    /// Junction detection normally asks one whole-contig question — is every A k-mer before
    /// every B k-mer? — so a contig carrying a second gene transition reports `nojunction`
    /// however clean its first one is: a real junction with long contiguous runs on both
    /// arms is discarded because the contig continues back into the first gene further
    /// along.
    ///
    /// With this on, the label track is grouped into per-gene blocks and every block-to-block
    /// transition becomes a candidate; the best one wins, ranked on its own flanking runs
    /// rather than on the rest of the contig. Contigs that already have a junction are
    /// unaffected — a globally disjoint track has exactly one transition, at the same offset
    /// the old rule returns — so this only adds junction contigs. It can still change calls
    /// elsewhere: a newly junctioned contig is repooled and can become a merged junction's
    /// representative.
    ///
    /// Orientation comes from the same scan and replaces the mean-k-mer-index comparison,
    /// which is a proxy for block order and is defeated by a B…A…B contig: one gene has mass
    /// at both ends, so its mean lands mid-contig beside the other's and the contig is left in
    /// the orientation junction detection refuses. CHANGES CALLS.
    #[arg(long, default_value_t = true, num_args = 0..=1,
          default_missing_value = "true", action = clap::ArgAction::Set,
          help_heading = CALL_CHANGING)]
    pub junction_boundaries: bool,

    /// Exclude marker-FOREIGN fragments from a contig's metrics. On by default (pass `--marker-metrics false` to disable). Requires
    /// `--reference-kmers`: the run refuses to start without it unless `--marker-metrics false`
    /// is passed (without a filter there are no markers). CHANGES CALLS: it changes the
    /// population the mismatch ceiling reads.
    ///
    /// A contig k-mer occurring in no reference locus is private to that contig — a junction
    /// creates `k - 1` of them, an allele-private variant up to `k` more. A fragment carrying
    /// one exactly came from this allele; a fragment placed ACROSS one while carrying a
    /// different base did not. The second is direct evidence a read was pooled into a contig it
    /// does not belong to, which is what inflates the mismatch rate on real calls.
    ///
    /// Only that second class is dropped. A fragment that never reached a marker is `Unknown`
    /// and is KEPT: on a long contig most fragments sit nowhere near a marker, and treating
    /// them as foreign would discard the bulk of a contig's support for failing to answer a
    /// question they were never asked. A no-call is not a different base: a fragment that
    /// reached markers only where its own bases are `N` (or any non-ACGT code) is `Unknown`
    /// too, since one `N` at either junction-flanking base sits in every marker of a clean
    /// junction.
    ///
    /// Markers are the novel k-mers a CLIPPED read of the contig actually carries. Assembly
    /// consumes untrimmed reads, so adapter read-through can be assembled in — and adapter is
    /// in no genome, which would make it a marker and confirm exactly the reads that read
    /// through. Requiring read support is where that is caught; it also drops k-mers the
    /// assembly walk invented, which no molecule can carry and which would otherwise make every
    /// read placed across them look foreign.
    ///
    /// This changes the POPULATION `--max-contig-mm-rate` is measured over, so that threshold is
    /// describing something different with it on. Re-derive it rather than carrying it across.
    ///
    /// It reaches the MISMATCH RATE only. The support counts are `--marker-support`'s side of
    /// the same rule — split so either exclusion can be switched off and measured on its own.
    ///
    /// ON BY DEFAULT — and it requires `--reference-kmers` (markers are contig k-mers the
    /// reference does not contain, so without the filter there are none). Pass
    /// `--marker-metrics false` to run without either.
    #[arg(long, default_value_t = true, num_args = 0..=1,
          default_missing_value = "true", action = clap::ArgAction::Set,
          help_heading = CALL_CHANGING)]
    pub marker_metrics: bool,

    /// A marker-`Foreign` fragment does not COUNT as support: spanning molecules whose CALLED
    /// bases (A/C/G/T; a no-call such as `N` contradicts nothing) contradict the contig at one
    /// of its private k-mers are excluded from the support counts
    /// (spanning, dedup, footprints, starts, UMIs), and so from the floors that read them
    /// (`--min-contig-molecules`, `--min-distinct-starts`, `--min-junction-spanning-molecules`).
    ///
    /// The rationale is the same as `--marker-metrics`, which asks the marker question of the
    /// mismatch rate: a fragment carrying the other base at a position only this contig has did
    /// not come from the molecule this contig claims to be. A fragment that is evidence AGAINST
    /// the contig cannot simultaneously be counted as a molecule vouching FOR it — yet without
    /// this flag it is, because the support counts predate markers. `Unknown` fragments count
    /// as always: most fragments never reach a marker, and exclusion needs positive evidence.
    ///
    /// The excluded molecules are still assembled over, still drawn by the report (behind its
    /// "show not-measured fragments" toggle), and still tallied in `n_span_foreign`, so a
    /// contig whose support was thinned this way says so rather than showing a smaller count
    /// with no explanation.
    ///
    /// ON BY DEFAULT, and it requires `--reference-kmers` (markers are contig k-mers the
    /// reference does not contain, so without the filter no fragment could be labelled
    /// `Foreign`): the run refuses to start without it unless `--marker-support false` is
    /// passed. Pass `--marker-support false` to count every spanning molecule regardless of its
    /// marker label. CHANGES CALLS.
    #[arg(long, default_value_t = true, num_args = 0..=1,
          default_missing_value = "true", action = clap::ArgAction::Set,
          help_heading = CALL_CHANGING)]
    pub marker_support: bool,

    /// Require the molecules spanning a junction to begin at at least this many DISTINCT
    /// contig positions. Default 2 (the default configuration); `0` = off.
    ///
    /// Copies of one molecule share a start; independently sheared molecules tile the contig,
    /// so one read defines its left edge and the rest begin after it. Every read beginning at
    /// the same base means no read reaches further left than any other, which is what one
    /// molecule looks like however many tags it carries.
    ///
    /// Blunter than `--max-contig-dup-ratio` on purpose, and answers a question the UMI
    /// cannot: a fragment that chimerised during library prep keeps the real molecule's tag at
    /// one end and picks up its partner's at the other, so the tags look independent while the
    /// positions do not. Grouped with the same ±2 bp window duplicate grouping uses, so jitter
    /// does not read as independence.
    ///
    /// Capture data concentrates endpoints through shearing and probe tiling, so genuine
    /// molecules can share a start — which is why the default asks for only 2 (the
    /// default configuration). Measure `n_starts` on your cohort's true positives
    /// before raising it. `0` = off. Rejected contigs are tagged `contig_filter=samestart`.
    /// CHANGES CALLS.
    #[arg(long, default_value_t = 2, help_heading = CALL_CHANGING)]
    pub min_distinct_starts: u32,

    /// Reject a contig whose spanning molecules are largely duplicates of each other —
    /// `dup_ratio` above this. `off` = off.
    ///
    /// Default `off`: at the default this gate never runs. *Change after v0.1.28:* the
    /// default was 1.0, which never
    /// fired: `dup_ratio` is `1 - distinct/spanning`, and a contig with any spanning molecule
    /// has at least one distinct one, so the ratio is always below 1. The default now says what
    /// it did; no call changes. Copies of one molecule are handled where support is counted (the
    /// floors count molecules, by tag and contig-space footprint), not by this gate. A value
    /// below 1 turns it on; no value has been measured for it. CHANGES CALLS when set below 1
    /// (`contig_filter=highdup`).
    ///
    /// What it measures when on: copies of ONE physical molecule place at the same contig
    /// coordinates. The aligner
    /// scattered them across the genome (a chimeric read has no contiguous placement), so
    /// neither duplicate marking nor UMI grouping — which keys on UMI *and position* —
    /// collapsed them, and each was counted as independent support. A high fraction means
    /// the support is one molecule seen repeatedly.
    ///
    /// A CEILING: `0` is the strictest setting (reject any duplication at all), and off is
    /// the literal value `off`. See `--max-contig-mm-rate` for why floors and ceilings differ.
    #[arg(long, default_value = "off", help_heading = CALL_CHANGING)]
    pub max_contig_dup_ratio: Ceiling,

    /// Ignore k-mers occurring more than this many times genome-wide when
    /// assigning reads to genes. Requires an index built with
    /// --check-genome-uniqueness (which records per-k-mer copy number); using
    /// this flag against an older index without that data is an error. Unset (the default):
    /// no cap, every index k-mer is used. When set, a k-mer whose copy number the index does not
    /// record is ignored too. CHANGES CALLS: gene assignment decides which pairs are candidates.
    #[arg(long, help_heading = CALL_CHANGING)]
    pub max_kmer_copies: Option<u32>,

    /// Require at least this many coherent FRAGMENTS among a CONTIG's spanning fragments (read
    /// names, after any --marker-support exclusion; copies of one molecule each count): a
    /// fragment is coherent when at least one of its reads shows a clean A-block→B-block k-mer
    /// partition with at least --min-anchor-kmers k-mers of each gene. Interleaved gene k-mers
    /// indicate homology/paralog artifacts rather than a real junction. Default: 0 (off).
    /// CHANGES CALLS when set above 0.
    /// Why this value, and its status: docs/CONSTANTS.md.
    ///
    /// Per CONTIG, over that contig's own claimants: a clean isoform cannot vouch for the
    /// artifact assembled beside it. Rejected contigs are TAGGED `contig_filter=lowcoherence`,
    /// never dropped — every contig stays in the output with its measurements intact, so a
    /// rejection can be inspected to find out why.
    ///
    /// This was a PAIR-level filter that DROPPED rows in earlier revisions. Candidates below the
    /// threshold vanished entirely, taking their breakpoint stats, evidence-BAM records and
    /// contigs with them, which made the decision unauditable.
    #[arg(long, default_value_t = 0, help_heading = CALL_CHANGING)]
    pub min_coherent_fragments: u32,

    /// Minimum k-mer hits from a gene for a read to be anchored in it. CHANGES CALLS.
    ///
    /// The per-read coherence test runs on every fragment unconditionally, so this threshold
    /// ALWAYS shapes the emitted `n_coherent_fragments` / `n_coherent` numbers. Through them it
    /// can change a contig VERDICT only with `--min-coherent-fragments`: at its default of 0 the
    /// `lowcoherence` check is off and nothing else reads the count. Raise
    /// `--min-coherent-fragments` above 0 and this flag becomes a filter input — a higher value
    /// here moves contigs into `contig_filter=lowcoherence`.
    ///
    /// It is live at the defaults in breakend chaining (--breakends) and breakend naming
    /// (--breakend-names), whatever `--min-coherent-fragments` is: a read is a breakend candidate
    /// only when it carries at least this many k-mer hits of its gene and fewer than this many of
    /// any second gene (a read anchored in two genes is pass 1's unit). CHANGES CALLS.
    /// Why this value, and its status: docs/CONSTANTS.md.
    ///
    /// (In earlier revisions this was live on a default command line, through the `dominant` rescue
    /// tier of the breakpoint-consensus filter. That filter, its tiers and the `chimera`
    /// verdict were all removed; a contig is admitted on contig support alone.)
    #[arg(long, default_value_t = 3, help_heading = CALL_CHANGING)]
    pub min_anchor_kmers: u32,

    /// Emit the per-call `n_unique_anchored` count (fragments anchored by a genome-unique
    /// k-mer on the higher-uniqueness partner). Turns on per-k-mer uniqueness tracking (so it
    /// requires an index built with --check-genome-uniqueness) and populates the
    /// `n_unique_anchored` output column.
    ///
    /// EMIT-ONLY — nothing filters on it. The unique-anchor filter that used to consume it
    /// was removed, so this records the raw evidence for offline analysis
    /// (n_unique_anchored / supporting_fragments) and tags nothing. Default: false.
    #[arg(
        long,
        default_value_t = false,
        help_heading = "Diagnostic / emit-only outputs"
    )]
    pub emit_unique_anchor: bool,

    /// Warn instead of failing when the fusion index was built with a
    /// different kintsugi version than the running binary, or records no version. The
    /// warning names both versions. Omitting this flag is the safe default: a version
    /// mismatch is an error so schema or algorithm changes do not silently corrupt results.
    /// It never bypasses the k-mer size check: an index with no recorded `kmer_size`, or a
    /// different one, is always refused.
    #[arg(long, default_value_t = false)]
    pub skip_version_check: bool,

    /// Refuse any fusion index, reference k-mer filter or reference positions sidecar whose
    /// identity cannot be fully checked: one with no build fingerprint, or one fingerprinted
    /// under schema 1 (before per-contig sequence digests). Every artifact the current `build-*`
    /// commands write carries a schema-2 fingerprint: the assembly it was built on (every
    /// contig's name, length and SAM `M5` sequence digest) and every build parameter. Also
    /// refuses what the default configuration excludes: a positions sidecar built at a
    /// sampling stride other than the default one, and a reference k-mer
    /// filter too small for its consumers, whose clean junction loses its intact novel run more
    /// often than the 0.1% budget. ON by default: it is part of the default
    /// configuration (docs/CONFIGURATION.md). `--require-artifact-fingerprints false` loads such
    /// artifacts with one warning each, and provenance records `unverified`; a run with it off
    /// is outside the default configuration. Either way, `--reference` is digested on every run, and a definite
    /// assembly or sequence mismatch between the artifacts, `--reference` and the BAM header
    /// (its `@SQ` lengths and, where present, `M5`) is always refused. Refuses a run, never
    /// changes a call.
    #[arg(long, default_value_t = true, num_args = 0..=1,
          default_missing_value = "true", action = clap::ArgAction::Set)]
    pub require_artifact_fingerprints: bool,
}

#[derive(Parser, Debug)]
pub struct ExtractGeneArgs {
    /// Input BAM or CRAM file. A BAM without its BGZF end-of-file block, or a CRAM without its
    /// EOF container, is refused at startup as truncated.
    #[arg(long)]
    pub bam: PathBuf,

    /// Fusion k-mer index produced by `kintsugi build-fusion-index`
    #[arg(long)]
    pub index: PathBuf,

    /// Reference FASTA (required for CRAM decoding; optional for BAM)
    #[arg(short = 'r', long)]
    pub reference: Option<PathBuf>,

    /// Sample identifier written to TSV output.
    /// If omitted, the BAM/CRAM header's one `@RG SM`, as `fusions` names it (a header naming
    /// several samples is refused without this flag). One field: no tab, newline or other
    /// control character.
    #[arg(long, value_parser = crate::sample_identity::parse_sample_id)]
    pub sample_id: Option<String>,

    /// Gene name(s) to extract reads for. Repeatable: --gene PAX3 --gene FOXO1
    #[arg(long = "gene", required = true)]
    pub genes: Vec<String>,

    /// Output BAM containing all reads from fragments with a k-mer hit to any target gene.
    /// Both reads of a pair are written even if only one read carries a k-mer hit.
    #[arg(short, long)]
    pub output: PathBuf,

    /// K-mer length — must match the value used in `kintsugi build-fusion-index`
    #[arg(long, default_value_t = 23)]
    pub kmer_size: u8,

    /// Minimum number of the read's k-mer windows that hit a target gene's index k-mers for the
    /// read to count as matching. Every window counts, a k-mer seen twice in the read included;
    /// it is not a count of distinct k-mers. Defaults to 1: any read with a single index k-mer
    /// from the target gene is captured.
    /// At k=23 a single k-mer match is already highly specific. Raise this only if you see
    /// false-positive reads from repetitive regions adjacent to the target gene.
    #[arg(long, default_value_t = 1)]
    pub min_kmer_hits: u32,

    /// Minimum mapping quality for reads to be considered during gene assignment.
    /// Defaults to 0 so that multimapping reads are not silently dropped. Reads with
    /// mapq=0 that contain unique k-mers are still highly likely to belong to the target
    /// gene; raise this only to restrict output to confidently-placed alignments. Applies to
    /// mapped reads only: unmapped reads (an unaligned BAM's every read) are always k-mer tested.
    #[arg(long, default_value_t = 0)]
    pub min_mapq: u8,

    /// Optional TSV with one row per k-mer hit from matching reads.
    /// Columns: gene_matched, sample_id, read_name, read_end, chrom, pos, kmer_hash, kmer_seq
    #[arg(long)]
    pub kmer_hits_output: Option<PathBuf>,

    /// Optional BAM for reads from fragments with no k-mer match to any target gene.
    /// When provided, every record in the input BAM appears in exactly one of
    /// --output (fragment has a k-mer hit) or --complement-output (fragment has none).
    /// A BAI index is created automatically alongside this file.
    #[arg(long)]
    pub complement_output: Option<PathBuf>,

    /// Diagnostic: dump per-read k-mer-matching detail for reads overlapping
    /// this region. Format: "chr:start-end" (1-based, inclusive). When set,
    /// every primary read whose alignment overlaps the region is logged with
    /// its k-mer extraction and match counts. Use this to debug "expected
    /// reads missing" scenarios.
    #[arg(long)]
    pub debug_region: Option<String>,
}

#[derive(Parser, Debug)]
pub struct LookupKmerArgs {
    /// Fusion index built by `kintsugi build-fusion-index` (DuckDB)
    #[arg(long)]
    pub index: PathBuf,

    /// K-mer sequence to look up (e.g. ACGTACGTACGTACGTACG). The canonical form
    /// (min of forward and reverse complement) is computed and queried against
    /// the index. Length must be 1–31.
    #[arg(long)]
    pub kmer: String,
}

#[derive(Parser, Debug)]
pub struct ScanReadArgs {
    /// Fusion index built by `kintsugi build-fusion-index` (DuckDB)
    #[arg(long)]
    pub index: PathBuf,

    /// Read sequence to scan (e.g. the SEQ field from a BAM record), upper or lower case. It is
    /// not validated: any character other than A, C, G or T (N included) resets the sliding
    /// window, as in fusions, so no k-mer spans it.
    #[arg(long)]
    pub read: String,

    /// K-mer size used when building the index.
    #[arg(long, default_value = "23")]
    pub kmer_size: u8,
}

#[derive(Parser, Debug)]
pub struct SharedKmersArgs {
    /// Gene annotation file (GTF or GenePred), same formats as build-fusion-index.
    /// Gene bodies are taken exactly as build-fusion-index would see them, so the
    /// shared set here is what cross-gene dedup removes from the index.
    #[arg(long)]
    pub gene_annotation: PathBuf,

    /// Reference FASTA (must be indexed with samtools faidx — .fai required)
    #[arg(long)]
    pub fasta: PathBuf,

    /// First gene name (must match a gene_name in the annotation)
    #[arg(long)]
    pub gene_a: String,

    /// Second gene name (must match a gene_name in the annotation)
    #[arg(long)]
    pub gene_b: String,

    /// K-mer length. Use the same value as the index you are debugging.
    #[arg(long, default_value_t = 23)]
    pub kmer_size: u8,

    /// Output TSV path. Writes to stdout when omitted.
    #[arg(short, long)]
    pub output: Option<PathBuf>,

    /// Maximum substitution (Hamming) distance allowed between a gene-A k-mer and
    /// a gene-B k-mer for them to be reported as a match. 0 (default) reports only
    /// exact shared k-mers; N > 0 additionally pairs *near*-identical k-mers that
    /// differ by up to N bases — useful for diverged paralogs that share little
    /// exact sequence. Each output row carries both sequences and their ab_dist.
    #[arg(long, default_value_t = 0)]
    pub edit_distance: u32,

    /// Scan the full reference FASTA and report, for each matched k-mer, how many
    /// times its canonical form occurs genome-wide (`ref_copies_a` / `ref_copies_b`
    /// columns). A value of 1 means the k-mer is unique to its gene body; higher
    /// counts mean it also occurs elsewhere (other genes, paralogs, repeats).
    /// Triggers a full-genome scan.
    #[arg(long, default_value_t = false)]
    pub check_reference: bool,

    /// Threads for the --check-reference genome scan. 0 uses all logical CPUs.
    /// No effect unless --check-reference is set.
    #[arg(long, default_value_t = 0)]
    pub threads: u32,

    /// Optional built fusion index (DuckDB). When given, each matched k-mer is
    /// annotated with whether it is an actual *index* k-mer for its gene
    /// (`in_index_a` / `in_index_b` columns) — i.e. one the fusion caller can vote
    /// on. The false-positive-driving pairs are those where `ab_dist > 0` and the
    /// voted gene's side is in the index. Must have the same k-mer size.
    #[arg(long)]
    pub index: Option<PathBuf>,
}

#[derive(Parser, Debug)]
pub struct DiagnoseFusionArgs {
    /// Evidence BAM produced by `kintsugi fusions --reads-output`
    /// (reads tagged `FX:Z:GENEA::GENEB`). May also be a CRAM with --reference. A BAM without its
    /// BGZF end-of-file block, or a CRAM without its EOF container, is refused at startup as
    /// truncated.
    #[arg(long)]
    pub reads: PathBuf,

    /// Fusion k-mer index (DuckDB) used to make the call. Must share the k-mer size.
    #[arg(long)]
    pub index: PathBuf,

    /// Reference FASTA (required only if --reads is a CRAM).
    #[arg(short = 'r', long)]
    pub reference: Option<PathBuf>,

    /// First gene of the suspected fusion pair.
    #[arg(long)]
    pub gene_a: String,

    /// Second gene of the suspected fusion pair.
    #[arg(long)]
    pub gene_b: String,

    /// K-mer length — must match the index and the original `fusions` run.
    #[arg(long, default_value_t = 23)]
    pub kmer_size: u8,

    /// Minimum k-mers from each gene for a spanning read to count as anchored on
    /// both sides (matches the `fusions --min-anchor-kmers` default).
    #[arg(long, default_value_t = 3)]
    pub min_anchor: u32,

    /// Human-readable diagnostic report. Writes to stdout when omitted.
    #[arg(short, long)]
    pub output: Option<PathBuf>,

    /// Optional per-read TSV with the gene-A/gene-B k-mer layout track for every
    /// evidence read. When omitted, a short preview is included in the report.
    #[arg(long)]
    pub per_read_output: Option<PathBuf>,
}

impl FusionsArgs {
    /// The provenance record: caller version, every VERDICT-AFFECTING parameter
    /// (resolved, not as-typed), the input identities, the run's guard switches and thread count
    /// (`--skip-version-check`, `--require-artifact-fingerprints`, `--threads`), and the few
    /// emit-only inputs that change what an output SAYS about the same calls (`--gene-annotation`
    /// names anatomy segments, `--vcf-breakends` adds VCF records, `--vcf-pass-only` removes the
    /// judged candidates from the VCF, `--emit-unique-anchor` fills a column, `--cytobands` and
    /// `--mane-summary` change the HTML report's drawing).
    /// Stamped into the calls parquet's key-value metadata, the `.provenance.json` sidecar and
    /// the VCF header, so an output is auditable from the output alone. The output
    /// switches are absent: they change no call. Some of them still change another output's
    /// content: `--fusion-vaf-output` fills the calls TSV's vaf columns and the VCF's VAF fields,
    /// `--fusion-contigs-output` or `--fusion-novel-kmers-output` fills the calls TSV's
    /// `contig_len` and `contig_mm_*` columns, `--min-novel-run` and `--molecules-min-span`
    /// choose rows of their own outputs, and `--report-pileup-min-fragments` which report candidates
    /// carry a pileup; none of these is recorded.
    /// NO timestamps, hostnames, or paths-of-the-day beyond the named inputs:
    /// outputs stay pure functions of inputs and parameters, which is what the determinism
    /// guarantee is made of.
    pub fn provenance(
        &self,
        second_pass_effective: bool,
        breakends_effective: bool,
        breakend_names_effective: bool,
        // The naming path's placement floor, when it ran (`named::ShortTails::floor`, derived
        // from k). Its per-sample counts of tails below the floor are results, not settings:
        // they go to the QC JSON.
        named_short_tails: Option<crate::fusions::NamedShortTails>,
        // What the load-time identity check read from the artifacts, --reference and the BAM
        // header (`artifact_identity::check_run`).
        identity: &crate::artifact_identity::RunIdentity,
        // The sample the outputs name, and the names the BAM header gives
        // (`sample_identity::resolve`): recorded so a run with no calls still names its sample.
        sample: &crate::sample_identity::SampleIdentity,
        // The reference k-mer filter as loaded: its estimated false-positive rate (from its
        // fill) and a clean junction's chance of losing its intact novel run (audit 8 G4-1).
        reference_kmers_quality: Option<(f64, f64)>,
    ) -> Vec<(String, String)> {
        fn s(v: impl ToString) -> String {
            v.to_string()
        }
        let ceiling = |c: &Ceiling| c.0.map(|v| v.to_string()).unwrap_or_else(|| "off".into());
        let opt_path = |p: &Option<std::path::PathBuf>| {
            p.as_ref()
                .map(|p| p.display().to_string())
                .unwrap_or_else(|| "none".into())
        };
        let mut kv = vec![
            ("kintsugi_version".into(), env!("CARGO_PKG_VERSION").into()),
            // The build behind the version: a development build many commits past a release
            // reports the same version string.
            (
                "kintsugi_commit".into(),
                crate::fusion_report::BUILD_COMMIT.into(),
            ),
            (
                "kintsugi_dirty".into(),
                crate::fusion_report::BUILD_DIRTY.into(),
            ),
            ("kmer_size".into(), s(self.kmer_size)),
            ("min_kmer_hits".into(), s(self.min_kmer_hits)),
            (
                "min_supporting_fragments".into(),
                s(self.min_supporting_fragments),
            ),
            (
                "max_kmer_copies".into(),
                self.max_kmer_copies
                    .map(|v| v.to_string())
                    .unwrap_or_else(|| "off".into()),
            ),
            (
                "min_coherent_fragments".into(),
                s(self.min_coherent_fragments),
            ),
            ("min_anchor_kmers".into(), s(self.min_anchor_kmers)),
            ("emit_unique_anchor".into(), s(self.emit_unique_anchor)),
            (
                "min_junction_spanning_molecules".into(),
                s(self.min_junction_spanning_molecules),
            ),
            (
                "junction_straddle_max_insert".into(),
                s(self.junction_straddle_max_insert),
            ),
            ("min_contig_molecules".into(), s(self.min_contig_molecules)),
            (
                "max_contig_mm_rate".into(),
                ceiling(&self.max_contig_mm_rate),
            ),
            ("min_arm_kmer_run".into(), s(self.min_arm_kmer_run)),
            // The reference windows the shortarm rescue re-measures in (with --reference).
            ("anatomy_pad".into(), s(self.anatomy_pad)),
            ("require_breakpoint".into(), s(self.require_breakpoint)),
            ("min_distinct_starts".into(), s(self.min_distinct_starts)),
            (
                "max_contig_dup_ratio".into(),
                ceiling(&self.max_contig_dup_ratio),
            ),
            ("junction_boundaries".into(), s(self.junction_boundaries)),
            ("seed_novel_first".into(), s(self.seed_novel_first)),
            ("fusion_repool_flips".into(), s(self.fusion_repool_flips)),
            (
                "fusion_repool_mismatches".into(),
                s(self.fusion_repool_mismatches),
            ),
            ("marker_metrics".into(), s(self.marker_metrics)),
            ("marker_support".into(), s(self.marker_support)),
            ("second_pass".into(), s(second_pass_effective)),
            (
                "second_pass_min_block".into(),
                s(self.second_pass_min_block),
            ),
            (
                "second_pass_min_crossing_windows".into(),
                s(self.second_pass_min_crossing_windows),
            ),
            (
                "second_pass_max_recruit_molecules".into(),
                s(self.second_pass_max_recruit_molecules),
            ),
            (
                "second_pass_min_recruit_molecules".into(),
                s(self.second_pass_min_recruit_molecules),
            ),
            ("breakends".into(), s(breakends_effective)),
            (
                "breakend_min_molecules".into(),
                s(self
                    .breakend_min_molecules
                    .unwrap_or(self.min_contig_molecules)),
            ),
            (
                "breakend_min_straddle_block".into(),
                s(self.breakend_min_straddle_block),
            ),
            (
                "breakend_max_per_gene".into(),
                s(self.breakend_max_per_gene),
            ),
            ("bridge_max_span".into(), s(self.bridge_max_span)),
            (
                "bridge_min_arm_molecules".into(),
                s(self.bridge_min_arm_molecules),
            ),
            ("breakend_placement".into(), self.breakend_placement.clone()),
            (
                "bridge_min_verified_arm_molecules".into(),
                s(self.bridge_min_verified_arm_molecules),
            ),
            ("breakend_names".into(), s(breakend_names_effective)),
            ("breakend_name_margin".into(), s(self.breakend_name_margin)),
            (
                "breakend_name_min_molecules".into(),
                s(self.breakend_name_min_molecules),
            ),
            // The placement floor (derived: k + the 3-k-mer placement floor - 1); `none` when
            // naming did not run.
            (
                "breakend_name_placement_floor".into(),
                named_short_tails.map_or_else(|| "none".into(), |t| s(t.floor)),
            ),
            ("vcf_breakends".into(), s(self.vcf_breakends)),
            ("vcf_pass_only".into(), s(self.vcf_pass_only)),
            // Which records are calling reads (`read_policy`): whether upstream duplicate
            // marking was honoured.
            (
                "keep_duplicate_flagged".into(),
                s(self.keep_duplicate_flagged),
            ),
            // Whether several primary records of one read were merged rather than refused
            // (audit 6 C6-047).
            (
                "allow_duplicate_primary_records".into(),
                s(self.allow_duplicate_primary_records),
            ),
            ("skip_version_check".into(), s(self.skip_version_check)),
            ("threads".into(), s(self.threads)),
            ("input_index".into(), self.index.display().to_string()),
            ("input_reference".into(), opt_path(&self.reference)),
            (
                "input_reference_kmers".into(),
                opt_path(&self.reference_kmers),
            ),
            (
                "input_reference_positions".into(),
                opt_path(&self.reference_positions),
            ),
            (
                "input_gene_annotation".into(),
                opt_path(&self.gene_annotation),
            ),
            ("input_cytobands".into(), opt_path(&self.cytobands)),
            ("input_mane_summary".into(), opt_path(&self.mane_summary)),
            (
                "require_artifact_fingerprints".into(),
                s(self.require_artifact_fingerprints),
            ),
        ];
        // Each artifact's builder version, the building binary's commit and dirty flag
        // (disclosed, not checked; `unrecorded` for one stamped before they were), verified
        // build fingerprint (`unverified` for one built before fingerprints), assembly (digest
        // and contig count), sequence content (digest over its contigs' M5; `unverified` for one
        // stamped under schema 1 or before fingerprints) and build parameters (JSON; for a
        // legacy artifact, every `meta` row it has). `none` for one not given.
        use crate::artifact_identity::RunIdentity as Id;
        let [v, c, d, f, a, ct, p] = Id::artifact_values(Some(&identity.index));
        kv.extend([
            ("index_builder_version".into(), v),
            ("index_builder_commit".into(), c),
            ("index_builder_dirty".into(), d),
            ("index_fingerprint".into(), f),
            ("index_assembly".into(), a),
            ("index_content".into(), ct),
            ("index_build_params".into(), p),
        ]);
        let [v, c, d, f, a, ct, p] = Id::artifact_values(identity.reference_kmers.as_ref());
        kv.extend([
            ("reference_kmers_builder_version".into(), v),
            ("reference_kmers_builder_commit".into(), c),
            ("reference_kmers_builder_dirty".into(), d),
            ("reference_kmers_fingerprint".into(), f),
            ("reference_kmers_assembly".into(), a),
            ("reference_kmers_content".into(), ct),
            ("reference_kmers_build_params".into(), p),
        ]);
        let (fpr, miss) = match reference_kmers_quality {
            Some((f, m)) => (format!("{f:.6}"), format!("{m:.6}")),
            None => ("none".into(), "none".into()),
        };
        kv.extend([
            ("reference_kmers_est_fpr".into(), fpr),
            ("reference_kmers_clean_junction_run_miss".into(), miss),
        ]);
        let [v, c, d, f, a, ct, p] = Id::artifact_values(identity.reference_positions.as_ref());
        kv.extend([
            ("reference_positions_builder_version".into(), v),
            ("reference_positions_builder_commit".into(), c),
            ("reference_positions_builder_dirty".into(), d),
            ("reference_positions_fingerprint".into(), f),
            ("reference_positions_assembly".into(), a),
            ("reference_positions_content".into(), ct),
            ("reference_positions_build_params".into(), p),
            (
                "reference_positions_sample_mod".into(),
                identity
                    .reference_positions
                    .as_ref()
                    .map_or("none", |a| {
                        a.params
                            .get("sample_mod")
                            .map_or("unrecorded", String::as_str)
                    })
                    .to_string(),
            ),
        ]);
        kv.extend([
            (
                "reference_assembly".into(),
                Id::side_value(&identity.reference),
            ),
            ("bam_assembly".into(), Id::side_value(&identity.bam)),
            ("assembly_check".into(), identity.assembly_check.clone()),
            // Sequence content (X-3): --reference digested this run, the BAM header's `@SQ M5`,
            // which sides were compared contig by contig, and one digest over what was compared.
            ("reference_content".into(), identity.reference_content()),
            ("bam_content".into(), identity.bam_content()),
            ("content_check".into(), identity.content.check.clone()),
            ("content_digest".into(), identity.content.digest.clone()),
        ]);
        kv.extend([
            ("sample_id".into(), sample.id.clone()),
            ("sample_id_source".into(), sample.source().into()),
            ("bam_sample_names".into(), sample.bam_samples_json()),
        ]);
        // Under --fastq, `bam` is backfilled with the imported TEMP uBAM path at
        // detect_fusions entry — a temp path is not provenance, the fastqs are.
        if self.fastq.is_empty() {
            kv.push((
                "input_bam".into(),
                self.bam
                    .as_deref()
                    .map(|b| b.display().to_string())
                    .unwrap_or_else(|| "none".into()),
            ));
        } else {
            kv.push((
                "input_fastq".into(),
                self.fastq
                    .iter()
                    .map(|p| p.display().to_string())
                    .collect::<Vec<_>>()
                    .join(","),
            ));
        }
        kv
    }

    /// The run's one rule for which records are calling reads (`read_policy`), carried to every
    /// read site of the run.
    pub(crate) fn read_policy(&self) -> crate::read_policy::ReadPolicy {
        crate::read_policy::ReadPolicy {
            keep_duplicate_flagged: self.keep_duplicate_flagged,
        }
    }

    /// The BAM the run reads. With `--fastq`, `detect_fusions` swaps in the imported
    /// temporary uBAM before anything else runs, so downstream code may assume a path.
    pub fn bam(&self) -> &std::path::Path {
        self.bam
            .as_deref()
            .expect("bam is resolved at detect_fusions entry (clap: --bam or --fastq)")
    }
}
