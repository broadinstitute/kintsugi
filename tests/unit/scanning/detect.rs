//! Unit tests for `src/fusions/mod.rs`: the argument checks `detect_fusions` makes before it
//! reads any input. Every input path below names a file that does not exist, so a test that
//! reaches an input fails on the missing file instead of on the message it asserts.
use crate::cli::FusionsArgs;
use crate::fusions::detect_fusions;
use clap::Parser;

/// Parse `kintsugi fusions` arguments (a BAM, an index and an output, plus `extra`).
fn args(dir: &std::path::Path, extra: &[&str]) -> FusionsArgs {
    let bam = dir.join("missing.bam");
    let index = dir.join("missing.index");
    let out = dir.join("out.fusions.parquet");
    let mut v: Vec<String> = vec![
        "fusions".into(),
        "--bam".into(),
        bam.display().to_string(),
        "--index".into(),
        index.display().to_string(),
        "--output".into(),
        out.display().to_string(),
    ];
    v.extend(extra.iter().map(|s| s.to_string()));
    FusionsArgs::try_parse_from(v).expect("arguments should parse")
}

fn refusal(extra: &[&str]) -> String {
    let dir = tempfile::tempdir().unwrap();
    let err = detect_fusions(&args(dir.path(), extra)).expect_err("the run must be refused");
    format!("{err:#}")
}

/// The flags that switch every call class that needs `--reference-kmers` off.
const NO_FILTER_CLASSES: [&str; 8] = [
    "--breakends",
    "false",
    "--breakend-names",
    "false",
    "--seed-novel-first",
    "false",
    "--marker-metrics",
    "false",
];

#[test]
fn a_kmer_size_of_zero_is_refused() {
    assert!(refusal(&["--kmer-size", "0"]).contains("--kmer-size must be between 1 and 31"));
}

#[test]
fn a_kmer_size_above_31_is_refused() {
    assert!(refusal(&["--kmer-size", "32"]).contains("--kmer-size must be between 1 and 31"));
}

#[test]
fn an_output_that_does_not_end_in_the_calls_suffix_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("missing.bam");
    let a = FusionsArgs::try_parse_from([
        "fusions",
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        "missing.index",
        "--output",
        dir.path().join("out.txt").to_str().unwrap(),
    ])
    .unwrap();
    let msg = format!("{:#}", detect_fusions(&a).unwrap_err());
    assert!(msg.contains("must end in"), "{msg}");
}

#[test]
fn explicit_breakends_without_a_reference_filter_is_refused() {
    assert!(refusal(&["--breakends", "true"]).contains("--breakends needs --reference-kmers"));
}

#[test]
fn the_removed_sa_breakend_placement_is_refused() {
    let mut extra = vec!["--breakend-placement", "sa"];
    extra.extend(["--breakends", "false"]);
    assert!(refusal(&extra).contains("--breakend-placement sa was removed"));
}

#[test]
fn chaining_with_a_filter_but_no_reference_positions_is_refused() {
    let msg = refusal(&["--reference-kmers", "filter.duckdb", "--breakends", "true"]);
    assert!(msg.contains("needs --reference-positions"), "{msg}");
}

#[test]
fn chaining_with_positions_but_no_reference_is_refused() {
    let msg = refusal(&[
        "--reference-kmers",
        "filter.duckdb",
        "--reference-positions",
        "positions.duckdb",
    ]);
    assert!(
        msg.contains("needs --reference (the indexed FASTA"),
        "{msg}"
    );
}

#[test]
fn naming_lists_every_input_it_is_missing() {
    let msg = refusal(&["--reference-kmers", "filter.duckdb", "--breakends", "false"]);
    assert!(msg.contains("breakend naming is on"), "{msg}");
    assert!(msg.contains("--reference, --reference-positions"), "{msg}");
    assert!(!msg.contains("--reference-kmers,"), "{msg}");
}

#[test]
fn a_novel_kmers_output_without_a_filter_is_refused() {
    let mut extra = vec!["--fusion-novel-kmers-output", "novel.tsv"];
    extra.extend(NO_FILTER_CLASSES);
    assert!(refusal(&extra).contains("--fusion-novel-kmers-output needs --reference-kmers"));
}

#[test]
fn an_explicit_second_pass_without_a_filter_is_refused() {
    let mut extra = vec!["--second-pass", "true"];
    extra.extend(NO_FILTER_CLASSES);
    assert!(refusal(&extra).contains("--second-pass needs --reference-kmers"));
}

#[test]
fn seed_novel_first_without_a_filter_is_refused() {
    let extra = ["--breakends", "false", "--breakend-names", "false"];
    assert!(refusal(&extra).contains("--seed-novel-first needs --reference-kmers"));
}

#[test]
fn marker_metrics_without_a_filter_is_refused() {
    let extra = [
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        "--seed-novel-first",
        "false",
    ];
    assert!(refusal(&extra).contains("--marker-metrics needs --reference-kmers"));
}

#[test]
fn marker_support_without_a_filter_is_refused() {
    let extra = [
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        "--seed-novel-first",
        "false",
        "--marker-metrics",
        "false",
    ];
    assert!(refusal(&extra).contains("--marker-support needs --reference-kmers"));
}

#[test]
fn fastq_input_refuses_a_vaf_output() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out.fusions.parquet");
    let a = FusionsArgs::try_parse_from([
        "fusions",
        "--fastq",
        "r1.fq",
        "--sample-id",
        "S1",
        "--index",
        "missing.index",
        "--output",
        out.to_str().unwrap(),
        "--fusion-vaf-output",
        dir.path().join("vaf.tsv").to_str().unwrap(),
    ])
    .unwrap();
    let msg = format!("{:#}", detect_fusions(&a).unwrap_err());
    assert!(msg.contains("cannot be computed from FASTQ input"), "{msg}");
}
