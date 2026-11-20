//! Output paths checked against the inputs and against each other, before a run of any
//! subcommand reads or writes anything (`fusions` from the start; every other subcommand since
//! audit 7 C7-027, when `extract-gene` replaced its input BAM and `diagnose-fusion` its evidence
//! BAM with a text report, exit 0).
//!
//! Every output is written to a temporary file and renamed onto its path (`out_file`), and the
//! rename replaces whatever is there. So an output flag that names an input (the BAM, its index,
//! the fusion index, the reference or its `.fai`, a filter, an annotation) replaces that input
//! when the run finishes, exit 0, and two output flags naming one path leave only the later
//! output there. A command-line or templating slip of that kind is refused here, a second in.
//!
//! Paths are compared after canonicalising (an output that does not exist yet by its
//! canonicalised directory and its name), and existing files also by device and inode, so a
//! relative path, a symlink or a hard link to an input is caught. An output that already exists
//! and is not a regular file (`/dev/null`, a FIFO) is written in place, not renamed onto, and is
//! not compared: several outputs may go to `/dev/null`.

use std::path::{Path, PathBuf};

use anyhow::{bail, Result};

use crate::cli::{
    BuildFusionIndexArgs, BuildReferenceKmersArgs, BuildReferencePositionsArgs, DiagnoseFusionArgs,
    ExtractGeneArgs, FilterPrimaryContigsArgs, FusionsArgs, GenotypeArgs, SharedKmersArgs, SvArgs,
    ViralArgs, ViralCountArgs, ViralIndexArgs, ViralJunctionsArgs,
};

/// A run's files: what it reads and what it writes, each labelled by the flag that names it.
pub(crate) struct RunPaths {
    inputs: Vec<(String, PathBuf)>,
    outputs: Vec<(String, PathBuf)>,
}

impl RunPaths {
    fn new() -> Self {
        RunPaths {
            inputs: Vec::new(),
            outputs: Vec::new(),
        }
    }
    fn input(mut self, flag: &str, p: &Path) -> Self {
        self.inputs.push((flag.into(), p.to_path_buf()));
        self
    }
    fn inputs<'a>(mut self, flag: &str, ps: impl IntoIterator<Item = &'a PathBuf>) -> Self {
        for p in ps {
            self.inputs.push((flag.into(), p.clone()));
        }
        self
    }
    fn input_opt(self, flag: &str, p: Option<&PathBuf>) -> Self {
        match p {
            Some(p) => self.input(flag, p),
            None => self,
        }
    }
    /// A BAM/CRAM and the index files htslib may read beside it.
    fn bam(mut self, flag: &str, bam: &Path) -> Self {
        self.inputs.extend(bam_inputs(flag, bam));
        self
    }
    /// A FASTA and its `.fai` / `.gzi`.
    fn fasta(mut self, flag: &str, fa: &Path) -> Self {
        self.inputs.extend(fasta_inputs(flag, fa));
        self
    }
    fn fasta_opt(self, flag: &str, fa: Option<&PathBuf>) -> Self {
        match fa {
            Some(fa) => self.fasta(flag, fa),
            None => self,
        }
    }
    fn output(mut self, flag: &str, p: &Path) -> Self {
        self.outputs.push((flag.into(), p.to_path_buf()));
        self
    }
    fn output_opt(self, flag: &str, p: Option<&PathBuf>) -> Self {
        match p {
            Some(p) => self.output(flag, p),
            None => self,
        }
    }
    /// A BAM output and the `.bai` written beside it.
    fn bam_output(self, flag: &str, p: &Path) -> Self {
        let bai = with_suffix(p, ".bai");
        self.output(flag, p)
            .output(&format!("{flag}'s index"), &bai)
    }
    /// Refuse the run when an output is one of its inputs or another output.
    pub(crate) fn refuse_overlaps(self) -> Result<()> {
        refuse_overlap(self.inputs, self.outputs)
    }
}

fn bam_inputs(flag: &str, bam: &Path) -> Vec<(String, PathBuf)> {
    let mut v = vec![(flag.to_string(), bam.to_path_buf())];
    for sfx in [".bai", ".csi", ".crai"] {
        v.push((format!("{flag}'s index ({sfx})"), with_suffix(bam, sfx)));
    }
    for ext in ["bai", "crai"] {
        v.push((format!("{flag}'s index (.{ext})"), bam.with_extension(ext)));
    }
    v
}

fn fasta_inputs(flag: &str, fa: &Path) -> Vec<(String, PathBuf)> {
    vec![
        (flag.to_string(), fa.to_path_buf()),
        (format!("{flag}'s .fai"), with_suffix(fa, ".fai")),
        (format!("{flag}'s .gzi"), with_suffix(fa, ".gzi")),
    ]
}

pub(crate) fn extract_gene(a: &ExtractGeneArgs) -> RunPaths {
    let mut r = RunPaths::new()
        .bam("--bam", &a.bam)
        .input("--index", &a.index)
        .fasta_opt("--reference", a.reference.as_ref())
        .bam_output("--output", &a.output)
        .output_opt("--kmer-hits-output", a.kmer_hits_output.as_ref());
    if let Some(c) = &a.complement_output {
        r = r.bam_output("--complement-output", c);
    }
    r
}

pub(crate) fn diagnose_fusion(a: &DiagnoseFusionArgs) -> RunPaths {
    RunPaths::new()
        .bam("--reads", &a.reads)
        .input("--index", &a.index)
        .fasta_opt("--reference", a.reference.as_ref())
        .output_opt("--output", a.output.as_ref())
        .output_opt("--per-read-output", a.per_read_output.as_ref())
}

pub(crate) fn build_fusion_index(a: &BuildFusionIndexArgs) -> RunPaths {
    RunPaths::new()
        .input("--gene-annotation", &a.gene_annotation)
        .fasta("--fasta", &a.fasta)
        .input_opt("--genes", a.genes.as_ref())
        .output("--output", &a.output)
        .output_opt("--copy-histogram-output", a.copy_histogram_output.as_ref())
        .output_opt("--bed-output", a.bed_output.as_ref())
        .output_opt("--bed-output-by-copies", a.bed_output_by_copies.as_ref())
        .output_opt("--gene-stats-output", a.gene_stats_output.as_ref())
}

pub(crate) fn build_reference_kmers(a: &BuildReferenceKmersArgs) -> RunPaths {
    RunPaths::new()
        .fasta("--fasta", &a.fasta)
        .output("--output", &a.output)
}

pub(crate) fn build_reference_positions(a: &BuildReferencePositionsArgs) -> RunPaths {
    RunPaths::new()
        .fasta("--fasta", &a.fasta)
        .output("--output", &a.output)
}

pub(crate) fn filter_primary_contigs(a: &FilterPrimaryContigsArgs) -> RunPaths {
    RunPaths::new()
        .fasta_opt("--fasta", a.fasta.as_ref())
        .input_opt("--annotation", a.annotation.as_ref())
        .output_opt("--out-fasta", a.out_fasta.as_ref())
        .output_opt("--out-annotation", a.out_annotation.as_ref())
}

pub(crate) fn shared_kmers(a: &SharedKmersArgs) -> RunPaths {
    RunPaths::new()
        .input("--gene-annotation", &a.gene_annotation)
        .fasta("--fasta", &a.fasta)
        .input_opt("--index", a.index.as_ref())
        .output_opt("--output", a.output.as_ref())
}

pub(crate) fn genotype(a: &GenotypeArgs) -> RunPaths {
    let mut r = RunPaths::new()
        .inputs("--novel", &a.novel)
        .inputs("--junctions", &a.junctions)
        .inputs("--breakends", &a.breakends)
        .inputs("--fastq", &a.fastq)
        .inputs("--contigs", &a.contigs)
        .inputs("--control", &a.control)
        .fasta_opt("--reference", a.reference.as_ref())
        .output("--output", &a.output)
        .output_opt("--html-report", a.html_report.as_ref());
    if let Some(b) = &a.bam {
        r = r.bam("--bam", b);
    }
    r
}

pub(crate) fn sv(a: &SvArgs) -> RunPaths {
    RunPaths::new()
        .bam("--bam", &a.bam)
        .input("--index", &a.index)
        .fasta("--reference", &a.reference)
        .input("--gene-annotation", &a.gene_annotation)
        .input_opt("--curated-genes", a.curated_genes.as_ref())
        .input_opt("--reference-kmers", a.reference_kmers.as_ref())
        .output("--output", &a.output)
        .output_opt("--jumps-output", a.jumps_output.as_ref())
        .output_opt("--stats-output", a.stats_output.as_ref())
}

pub(crate) fn viral_index(a: &ViralIndexArgs) -> RunPaths {
    RunPaths::new()
        .input("--viral-fasta", &a.viral_fasta)
        .input("--reference-kmers", &a.reference_kmers)
        .input_opt("--type-map", a.type_map.as_ref())
        .output("--output", &a.output)
        .output_opt("--summary-output", a.summary_output.as_ref())
}

pub(crate) fn viral_count(a: &ViralCountArgs) -> RunPaths {
    RunPaths::new()
        .bam("--bam", &a.bam)
        .input("--index", &a.index)
        .fasta_opt("--reference", a.reference.as_ref())
        .output("--output", &a.output)
}

pub(crate) fn viral_junctions(a: &ViralJunctionsArgs) -> RunPaths {
    RunPaths::new()
        .bam("--bam", &a.bam)
        .input("--index", &a.index)
        .input("--viral-fasta", &a.viral_fasta)
        .input_opt("--type-map", a.type_map.as_ref())
        .input_opt("--reference-positions", a.reference_positions.as_ref())
        .input_opt("--reference-kmers", a.reference_kmers.as_ref())
        .fasta_opt("--reference", a.reference.as_ref())
        .output("--output", &a.output)
}

pub(crate) fn viral(a: &ViralArgs) -> RunPaths {
    RunPaths::new()
        .bam("--bam", &a.bam)
        .input("--index", &a.index)
        .input("--viral-fasta", &a.viral_fasta)
        .input_opt("--type-map", a.type_map.as_ref())
        .input_opt("--reference-positions", a.reference_positions.as_ref())
        .input_opt("--reference-kmers", a.reference_kmers.as_ref())
        .fasta_opt("--reference", a.reference.as_ref())
        .output("--typing-output", &a.typing_output)
        .output("--junctions-output", &a.junctions_output)
        .output_opt("--html-report", a.html_report.as_ref())
        .output_opt("--sites-output", a.sites_output.as_ref())
}

/// `p` with `suffix` appended to its file name (`r.bam` + `.bai` = `r.bam.bai`).
fn with_suffix(p: &Path, suffix: &str) -> PathBuf {
    let mut s = p.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}

/// Every file the run reads, labelled by the flag that names it. Index sidecars are included:
/// the run (or htslib on its behalf) reads them, and they are what an output is most easily
/// pointed at by mistake.
fn inputs(args: &FusionsArgs) -> Vec<(String, PathBuf)> {
    let mut v: Vec<(String, PathBuf)> = Vec::new();
    if let Some(bam) = args.bam.as_deref() {
        v.push(("--bam".into(), bam.to_path_buf()));
        for sfx in [".bai", ".csi", ".crai"] {
            v.push((format!("--bam's index ({sfx})"), with_suffix(bam, sfx)));
        }
        for ext in ["bai", "crai"] {
            v.push((format!("--bam's index (.{ext})"), bam.with_extension(ext)));
        }
    }
    for fq in &args.fastq {
        v.push(("--fastq".into(), fq.clone()));
    }
    v.push(("--index".into(), args.index.clone()));
    if let Some(r) = args.reference.as_deref() {
        v.push(("--reference".into(), r.to_path_buf()));
        v.push(("--reference's .fai".into(), with_suffix(r, ".fai")));
        v.push(("--reference's .gzi".into(), with_suffix(r, ".gzi")));
    }
    for (flag, p) in [
        ("--reference-kmers", &args.reference_kmers),
        ("--reference-positions", &args.reference_positions),
        ("--gene-annotation", &args.gene_annotation),
        ("--cytobands", &args.cytobands),
        ("--mane-summary", &args.mane_summary),
    ] {
        if let Some(p) = p {
            v.push((flag.into(), p.clone()));
        }
    }
    v
}

/// The suffix `--output` must end with; the sidecars replace exactly this ending.
pub(crate) const CALLS_SUFFIX: &str = ".parquet";

/// Refuse a `fusions --output` that does not end in `.parquet`, before anything is read or
/// written: the files written beside it without flags of their own (the sidecars) are named by
/// replacing that ending, so without it they would have no well-defined name (docs/OUTPUTS.md,
/// "How output files are named"). *Change after v0.1.30:* the sidecars replaced whatever followed
/// the last dot, so `--output S1.fusions` wrote `S1.provenance.json`.
pub(crate) fn require_calls_suffix(output: &Path) -> Result<()> {
    let ok = output
        .file_name()
        .and_then(|n| n.to_str())
        .is_some_and(|n| n.len() > CALLS_SUFFIX.len() && n.ends_with(CALLS_SUFFIX));
    if !ok {
        bail!(
            "--output {} must end in {CALLS_SUFFIX}: the files written beside it are named by \
             replacing that ending (S1.fusions.parquet gives S1.fusions.provenance.json; \
             docs/OUTPUTS.md, \"How output files are named\").",
            output.display()
        );
    }
    Ok(())
}

/// A sidecar of the calls file: `--output` with its `.parquet` ending replaced by `.{name}`
/// (`S1.fusions.parquet` and `provenance.json` give `S1.fusions.provenance.json`). Assumes
/// `require_calls_suffix` passed; an `--output` without the ending gets `.{name}` appended.
pub(crate) fn sidecar(output: &Path, name: &str) -> PathBuf {
    let s = output.as_os_str().to_string_lossy();
    let stem = s.strip_suffix(CALLS_SUFFIX).unwrap_or(&s);
    PathBuf::from(format!("{stem}.{name}"))
}

/// How an output's file name is decided: the three rules of docs/OUTPUTS.md, "How output files
/// are named".
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum NamedBy {
    /// Written exactly where its own flag says.
    Flag(&'static str),
    /// An index: the indexed file's name (that flag's path) plus the standard suffix.
    Index {
        of: &'static str,
        suffix: &'static str,
    },
    /// A sidecar of the calls file: `--output` with `.parquet` replaced by `.{name}`.
    Sidecar(&'static str),
}

impl NamedBy {
    /// How docs/OUTPUTS.md's naming table writes the file in its first column.
    #[cfg(test)]
    fn doc_key(&self) -> String {
        match self {
            NamedBy::Flag(f) => format!("`{f}`"),
            NamedBy::Index { of, suffix } => format!("`<{of}>{suffix}`"),
            NamedBy::Sidecar(n) => format!("`<stem>.{n}`"),
        }
    }
}

/// Every file `fusions` can write, its path under `args`, and the rule that names it.
pub(crate) fn named_outputs(args: &FusionsArgs) -> Vec<(NamedBy, PathBuf)> {
    let mut v: Vec<(NamedBy, PathBuf)> = vec![
        (NamedBy::Flag("--output"), args.output.clone()),
        (
            NamedBy::Sidecar("provenance.json"),
            sidecar(&args.output, "provenance.json"),
        ),
        (
            NamedBy::Sidecar("run_record.json"),
            sidecar(&args.output, "run_record.json"),
        ),
    ];
    if !args.fastq.is_empty() {
        v.push((
            NamedBy::Sidecar("fastq_import.tmp.bam"),
            sidecar(&args.output, "fastq_import.tmp.bam"),
        ));
    }
    if let Some(r) = args.reads_output.as_deref() {
        v.push((NamedBy::Flag("--reads-output"), r.to_path_buf()));
        v.push((
            NamedBy::Index {
                of: "--reads-output",
                suffix: ".bai",
            },
            with_suffix(r, ".bai"),
        ));
    }
    if let Some(p) = args.vcf_output.as_deref() {
        v.push((NamedBy::Flag("--vcf-output"), p.to_path_buf()));
        if crate::fusions::vcf::is_bgzf_path(p) {
            v.push((
                NamedBy::Index {
                    of: "--vcf-output",
                    suffix: ".tbi",
                },
                with_suffix(p, ".tbi"),
            ));
        }
    }
    for (flag, p) in [
        ("--tsv-output", &args.tsv_output),
        ("--fusion-qc-output", &args.fusion_qc_output),
        ("--fusion-vaf-output", &args.fusion_vaf_output),
        ("--fusion-fragments-output", &args.fusion_fragments_output),
        ("--kmer-hits-output", &args.kmer_hits_output),
        (
            "--fusion-named-breakends-output",
            &args.fusion_named_breakends_output,
        ),
        ("--fusion-breakends-output", &args.fusion_breakends_output),
        (
            "--fusion-novel-kmers-output",
            &args.fusion_novel_kmers_output,
        ),
        ("--fusion-seams-output", &args.fusion_seams_output),
        ("--fusion-background-output", &args.fusion_background_output),
        ("--fusion-molecules-output", &args.fusion_molecules_output),
        ("--breakpoints-output", &args.breakpoints_output),
        ("--fusion-contigs-output", &args.fusion_contigs_output),
        ("--fusion-pool-fastq", &args.fusion_pool_fastq),
        ("--fusion-html-report", &args.fusion_html_report),
        ("--fusion-junction-calls", &args.fusion_junction_calls),
    ] {
        if let Some(p) = p {
            v.push((NamedBy::Flag(flag), p.clone()));
        }
    }
    v
}

/// Every file the run writes, labelled for the overlap refusal's messages.
fn outputs(args: &FusionsArgs) -> Vec<(String, PathBuf)> {
    named_outputs(args)
        .into_iter()
        .map(|(n, p)| {
            let label = match n {
                NamedBy::Flag(f) => f.to_string(),
                NamedBy::Index { of, suffix: ".tbi" } => format!("{of}'s tabix index (.tbi)"),
                NamedBy::Index { of, suffix } => format!("{of}'s index ({suffix})"),
                NamedBy::Sidecar("fastq_import.tmp.bam") => {
                    "the --fastq import's temporary BAM".to_string()
                }
                NamedBy::Sidecar(n) => {
                    let kind = n.split('.').next().unwrap_or(n);
                    format!("--output's {kind} sidecar (<stem>.{n})")
                }
            };
            (label, p)
        })
        .collect()
}

/// What a path refers to, for comparison: its canonical form (for a path that does not exist
/// yet, its directory's canonical form and its name; lexically absolute when even the directory
/// is missing, where the write fails on its own), and the device and inode of an existing file.
#[derive(Debug)]
struct Target {
    path: PathBuf,
    file_id: Option<(u64, u64)>,
}

impl Target {
    fn of(p: &Path) -> Target {
        let file_id = file_id(p);
        let path = std::fs::canonicalize(p).unwrap_or_else(|_| {
            let name = p.file_name().map(PathBuf::from).unwrap_or_default();
            let dir = match p.parent() {
                Some(d) if !d.as_os_str().is_empty() => d.to_path_buf(),
                _ => PathBuf::from("."),
            };
            match std::fs::canonicalize(&dir) {
                Ok(d) => d.join(name),
                Err(_) => std::path::absolute(p).unwrap_or_else(|_| p.to_path_buf()),
            }
        });
        Target { path, file_id }
    }

    fn same(&self, other: &Target) -> bool {
        self.path == other.path
            || (self.file_id.is_some() && self.file_id == other.file_id)
            || self.case_only_differs(other)
    }

    /// Whether the two paths differ only in letter case. On a case-insensitive filesystem (the
    /// macOS and Windows defaults) they are one file; a run's paths that differ only in case are
    /// refused on every filesystem rather than by probing the disk before anything is written
    /// (audit 7 C7-085: the check compared not-yet-written outputs as path strings).
    fn case_only_differs(&self, other: &Target) -> bool {
        self.path != other.path
            && self.path.to_string_lossy().to_lowercase()
                == other.path.to_string_lossy().to_lowercase()
    }
}

/// The note a refusal adds when the two paths differ only in letter case.
fn case_note(a: &Target, b: &Target) -> &'static str {
    if a.case_only_differs(b) {
        " (they differ only in letter case, which is one file on a case-insensitive filesystem)"
    } else {
        ""
    }
}

#[cfg(unix)]
fn file_id(p: &Path) -> Option<(u64, u64)> {
    use std::os::unix::fs::MetadataExt;
    std::fs::metadata(p).ok().map(|m| (m.dev(), m.ino()))
}

#[cfg(not(unix))]
fn file_id(_: &Path) -> Option<(u64, u64)> {
    None
}

/// An existing destination that is not a regular file: written in place (`out_file`), never
/// renamed onto.
fn is_special(p: &Path) -> bool {
    std::fs::metadata(p)
        .map(|m| !m.file_type().is_file())
        .unwrap_or(false)
}

/// Refuse a run whose outputs would overwrite one of its inputs or each other.
pub(crate) fn refuse_overlapping_paths(args: &FusionsArgs) -> Result<()> {
    refuse_overlap(inputs(args), outputs(args))
}

/// Refuse when an output is one of `ins` or an earlier output (see the module doc).
fn refuse_overlap(ins: Vec<(String, PathBuf)>, outs: Vec<(String, PathBuf)>) -> Result<()> {
    let ins: Vec<(String, PathBuf, Target)> = ins
        .into_iter()
        .map(|(l, p)| {
            let t = Target::of(&p);
            (l, p, t)
        })
        .collect();
    let mut seen: Vec<(String, PathBuf, Target)> = Vec::new();
    for (label, p) in outs {
        if is_special(&p) {
            continue;
        }
        let t = Target::of(&p);
        if let Some((il, ip, it)) = ins.iter().find(|(_, _, it)| it.same(&t)) {
            bail!(
                "{label} {} is the same file as {il} {}{}: the output would overwrite an input. \
                 Give every output a path of its own.",
                p.display(),
                ip.display(),
                case_note(it, &t)
            );
        }
        if let Some((ol, op, ot)) = seen.iter().find(|(_, _, ot)| ot.same(&t)) {
            bail!(
                "{ol} {} and {label} {} are the same file{}: one output would replace the other. \
                 Give every output a path of its own.",
                op.display(),
                p.display(),
                case_note(ot, &t)
            );
        }
        seen.push((label, p, t));
    }
    Ok(())
}

#[cfg(test)]
mod naming_tests {
    use super::*;

    const OUTPUTS_DOC: &str = include_str!("../docs/OUTPUTS.md");

    /// `fusions` with every output flag given, each at a path of its own under `d/`.
    fn all_outputs_args() -> FusionsArgs {
        let mut argv: Vec<String> = [
            "kintsugi",
            "fusions",
            "--fastq",
            "d/r1.fq",
            "d/r2.fq",
            "--sample-id",
            "S",
            "--index",
            "d/x.duckdb",
            "--output",
            "d/S1.fusions.parquet",
            "--vcf-output",
            "d/S1.fusions.vcf.gz",
            "--reference",
            "d/ref.fa",
        ]
        .map(String::from)
        .to_vec();
        for f in FLAGGED {
            if !["--output", "--vcf-output"].contains(f) {
                argv.push(f.to_string());
                argv.push(format!("d/{}", f.trim_start_matches('-')));
            }
        }
        let cli = <crate::cli::Cli as clap::Parser>::parse_from(argv);
        let crate::cli::Command::Fusions(a) = cli.command else {
            panic!("fusions")
        };
        a
    }

    /// Every flag that names a `fusions` output.
    const FLAGGED: &[&str] = &[
        "--output",
        "--reads-output",
        "--tsv-output",
        "--vcf-output",
        "--fusion-qc-output",
        "--fusion-vaf-output",
        "--fusion-fragments-output",
        "--kmer-hits-output",
        "--fusion-named-breakends-output",
        "--fusion-breakends-output",
        "--fusion-novel-kmers-output",
        "--fusion-seams-output",
        "--fusion-background-output",
        "--fusion-molecules-output",
        "--breakpoints-output",
        "--fusion-contigs-output",
        "--fusion-pool-fastq",
        "--fusion-html-report",
        "--fusion-junction-calls",
    ];

    /// Decision 4 (2026-11-04): every file `fusions` writes is named by one of three rules, and
    /// each file's path is exactly what its rule gives.
    #[test]
    fn every_fusions_output_follows_one_of_the_three_naming_rules() {
        let a = all_outputs_args();
        let outs = named_outputs(&a);
        let flag_path = |f: &str| -> PathBuf {
            outs.iter()
                .find(|(n, _)| matches!(n, NamedBy::Flag(x) if *x == f))
                .unwrap_or_else(|| panic!("{f} is not among the outputs"))
                .1
                .clone()
        };
        for (rule, path) in &outs {
            let want = match rule {
                NamedBy::Flag("--output") => PathBuf::from("d/S1.fusions.parquet"),
                NamedBy::Flag("--vcf-output") => PathBuf::from("d/S1.fusions.vcf.gz"),
                NamedBy::Flag(f) => PathBuf::from(format!("d/{}", f.trim_start_matches('-'))),
                NamedBy::Index { of, suffix } => with_suffix(&flag_path(of), suffix),
                NamedBy::Sidecar(n) => PathBuf::from(format!("d/S1.fusions.{n}")),
            };
            assert_eq!(path, &want, "{rule:?}");
        }
        for f in FLAGGED {
            flag_path(f);
        }
    }

    /// A sidecar replaces exactly `.parquet`, never whatever follows the last dot.
    #[test]
    fn a_sidecar_replaces_exactly_the_parquet_ending() {
        for (out, want) in [
            ("S1.fusions.parquet", "S1.fusions.provenance.json"),
            ("d/S1.v2.parquet", "d/S1.v2.provenance.json"),
            ("calls.parquet", "calls.provenance.json"),
        ] {
            assert_eq!(
                sidecar(Path::new(out), "provenance.json"),
                PathBuf::from(want)
            );
        }
        assert!(require_calls_suffix(Path::new("d/S1.fusions.parquet")).is_ok());
        for bad in ["S1.fusions", "S1", "S1.parquet.tsv", ".parquet", "d/"] {
            let e = require_calls_suffix(Path::new(bad))
                .unwrap_err()
                .to_string();
            assert!(e.contains("must end in .parquet"), "{bad}: {e}");
        }
    }

    /// The rows of docs/OUTPUTS.md's naming table: (first column, second column).
    fn naming_table() -> Vec<(String, String)> {
        let sec = OUTPUTS_DOC
            .split("\n## How output files are named\n")
            .nth(1)
            .expect("docs/OUTPUTS.md has a section \"How output files are named\"");
        let sec = sec.split("\n## ").next().unwrap();
        sec.lines()
            .filter(|l| l.starts_with("| `"))
            .map(|l| {
                let c: Vec<&str> = l.split('|').map(str::trim).collect();
                (c[1].to_string(), c[2].to_string())
            })
            .collect()
    }

    /// The naming table lists every file `fusions` can write, each under its rule, and nothing
    /// else, so the documentation cannot drift from `named_outputs`.
    #[test]
    fn the_naming_table_lists_every_output_under_its_rule() {
        let a = all_outputs_args();
        let mut want: Vec<(String, String)> = named_outputs(&a)
            .into_iter()
            .map(|(n, _)| {
                let rule = match n {
                    NamedBy::Flag(_) => "flag",
                    NamedBy::Index { .. } => "index",
                    NamedBy::Sidecar(_) => "sidecar",
                };
                (n.doc_key(), rule.to_string())
            })
            .collect();
        let mut got = naming_table();
        want.sort();
        got.sort();
        assert_eq!(got, want, "docs/OUTPUTS.md, \"How output files are named\"");
    }
}
