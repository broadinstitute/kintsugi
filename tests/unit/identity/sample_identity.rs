//! Tests for `src/sample_identity.rs`: the sample id a run reports and the `@RG SM` names.

use crate::sample_identity::{
    bam_samples, parse_sample_id, problem, resolve, resolve_for, SampleIdentity,
};

fn identity(id: &str, from_flag: bool, samples: &[&str]) -> SampleIdentity {
    SampleIdentity {
        id: id.to_string(),
        from_flag,
        bam_samples: samples.iter().map(|s| s.to_string()).collect(),
    }
}

#[test]
fn source_names_the_flag_or_the_read_group() {
    assert_eq!(identity("S", true, &[]).source(), "--sample-id");
    assert_eq!(identity("S", false, &["S"]).source(), "@RG SM");
}

#[test]
fn bam_samples_json_is_an_empty_array_without_read_groups() {
    assert_eq!(identity("S", true, &[]).bam_samples_json(), "[]");
}

#[test]
fn bam_samples_json_escapes_quotes_and_keeps_header_order() {
    let json = identity("S", true, &["b", "a\"q"]).bam_samples_json();
    assert_eq!(json, r#"["b","a\"q"]"#);
    let parsed: Vec<String> = serde_json::from_str(&json).unwrap();
    assert_eq!(parsed, vec!["b", "a\"q"]);
}

#[test]
fn problem_accepts_a_plain_id_and_describes_each_refusal() {
    assert_eq!(problem("S1"), None);
    assert_eq!(problem("  "), Some("it is empty".to_string()));
    let why = problem("S\t1").unwrap();
    assert!(why.contains("control character (\\t)"), "{why}");
    let why = problem("S\n1").unwrap();
    assert!(why.contains("control character (\\n)"), "{why}");
}

#[test]
fn parse_sample_id_error_says_what_an_id_must_be() {
    let e = parse_sample_id("a\tb").unwrap_err();
    assert!(e.contains("control character"), "{e}");
    assert!(e.contains("must be non-empty"), "{e}");
    assert!(parse_sample_id("  ")
        .unwrap_err()
        .starts_with("it is empty"));
}

#[test]
fn bam_samples_ignores_other_header_lines_and_read_groups_without_sm() {
    let text = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:10\tSM:notasample\n@RG\tID:x\n@RG\tID:y\tSM:B\n";
    assert_eq!(bam_samples(text), vec!["B"]);
    assert!(bam_samples("").is_empty());
}

#[test]
fn bam_samples_keeps_first_seen_order_and_drops_repeats() {
    let text = "@RG\tID:1\tSM:B\n@RG\tID:2\tSM:A\n@RG\tID:3\tSM:B\n";
    assert_eq!(bam_samples(text), vec!["B", "A"]);
}

#[test]
fn a_sample_id_that_differs_from_the_header_still_names_the_run() {
    // The header names S1 only; the flag wins and the header's name is recorded.
    let s = resolve(Some("OTHER"), "@RG\tID:a\tSM:S1\n").unwrap();
    assert_eq!(s.id, "OTHER");
    assert!(s.from_flag);
    assert_eq!(s.bam_samples, vec!["S1"]);
}

#[test]
fn a_sample_id_matching_one_of_several_header_samples_is_accepted() {
    let s = resolve(Some("S2"), "@RG\tID:a\tSM:S1\n@RG\tID:b\tSM:S2\n").unwrap();
    assert_eq!(s.id, "S2");
    assert_eq!(s.bam_samples, vec!["S1", "S2"]);
}

#[test]
fn a_sample_id_without_read_groups_records_no_header_samples() {
    let s = resolve(Some("S1"), "@HD\tVN:1.6\n").unwrap();
    assert!(s.from_flag);
    assert!(s.bam_samples.is_empty());
}

#[test]
fn an_unusable_sample_id_is_refused_by_resolve_too() {
    let e = resolve(Some("a\tb"), "").unwrap_err().to_string();
    assert!(e.contains("--sample-id"), "{e}");
    assert!(e.contains("control character"), "{e}");
}

#[test]
fn no_sample_id_and_no_read_group_names_the_missing_tag() {
    let e = resolve(None, "@HD\tVN:1.6\n").unwrap_err().to_string();
    assert!(e.contains("no SM tag"), "{e}");
}

#[test]
fn three_header_samples_are_all_listed_in_the_refusal() {
    let text = "@RG\tID:a\tSM:A\n@RG\tID:b\tSM:B\n@RG\tID:c\tSM:C\n";
    let e = resolve(None, text).unwrap_err().to_string();
    assert!(e.contains("3 samples (A, B, C)"), "{e}");
    assert!(e.contains("split the BAM by sample"), "{e}");
}

#[test]
fn a_header_sample_holding_a_control_character_is_refused_and_points_to_the_flag() {
    let e = resolve(None, "@RG\tID:a\tSM:S\u{7}1\n")
        .unwrap_err()
        .to_string();
    assert!(e.contains("Pass --sample-id"), "{e}");
}

fn write_bam(path: &std::path::Path, read_groups: &[(&str, &str)]) {
    use rust_htslib::bam;
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1").push_tag(b"LN", 100);
    header.push_record(&sq);
    for (id, sm) in read_groups {
        let mut rg = bam::header::HeaderRecord::new(b"RG");
        rg.push_tag(b"ID", *id).push_tag(b"SM", *sm);
        header.push_record(&rg);
    }
    drop(bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap());
}

fn fusions_args(bam: &std::path::Path, sample_id: Option<&str>) -> crate::cli::FusionsArgs {
    let mut argv: Vec<String> = [
        "kintsugi",
        "fusions",
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        "x.duckdb",
        "--output",
        "S1.fusions.parquet",
    ]
    .map(String::from)
    .to_vec();
    if let Some(id) = sample_id {
        argv.push("--sample-id".into());
        argv.push(id.into());
    }
    match <crate::cli::Cli as clap::Parser>::parse_from(argv).command {
        crate::cli::Command::Fusions(a) => a,
        _ => panic!("fusions"),
    }
}

#[test]
fn resolve_for_reads_the_sample_from_the_bam_header() {
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("in.bam");
    write_bam(&bam, &[("rg1", "S9")]);
    let s = resolve_for(&fusions_args(&bam, None)).unwrap();
    assert_eq!(s.id, "S9");
    assert!(!s.from_flag);
    assert_eq!(s.bam_samples, vec!["S9"]);
}

#[test]
fn resolve_for_prefers_the_flag_and_records_the_header_names() {
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("in.bam");
    write_bam(&bam, &[("rg1", "S9")]);
    let s = resolve_for(&fusions_args(&bam, Some("NAMED"))).unwrap();
    assert_eq!(s.id, "NAMED");
    assert_eq!(s.bam_samples, vec!["S9"]);
}

#[test]
fn resolve_for_refuses_a_header_without_read_groups_and_no_flag() {
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("in.bam");
    write_bam(&bam, &[]);
    let e = resolve_for(&fusions_args(&bam, None))
        .unwrap_err()
        .to_string();
    assert!(e.contains("no SM tag"), "{e}");
}

#[test]
fn resolve_for_reports_an_unreadable_bam() {
    let dir = tempfile::tempdir().unwrap();
    let e = resolve_for(&fusions_args(&dir.path().join("missing.bam"), None))
        .unwrap_err()
        .to_string();
    assert!(e.contains("failed to open BAM/CRAM"), "{e}");
}
