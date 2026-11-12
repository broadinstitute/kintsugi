//! Every subcommand refuses an output path that is one of its inputs (audit 7 C7-027).
//!
//! Outputs are written to a temporary file and renamed onto their paths, so an output flag that
//! names an input replaces the input when the run finishes. Only `fusions` checked: `extract-gene`
//! replaced its input BAM and `diagnose-fusion` its evidence BAM with a text report, exit 0. Each
//! case below points one output at one input; the run must fail before reading anything, name
//! both flags, and leave the input as it was.

#[allow(dead_code)]
mod common;

use common::run_kintsugi;
use tempfile::TempDir;

/// Runs `args` (with `{in}` standing for the input file's path) and checks the refusal.
fn refused(cmd: &[&str], args: &[&str], in_flag: &str, out_flag: &str) {
    let tmp = TempDir::new().unwrap();
    let input = tmp.path().join("input.dat");
    std::fs::write(&input, b"the input, unchanged").unwrap();
    // Every other file a command names: present, so nothing fails before the check would.
    let other = tmp.path().join("other.dat");
    std::fs::write(&other, b"x").unwrap();
    let ip = input.to_str().unwrap();
    let op = other.to_str().unwrap();
    let full: Vec<String> = cmd
        .iter()
        .chain(args.iter())
        .map(|a| a.replace("{in}", ip).replace("{other}", op))
        .collect();
    let refs: Vec<&str> = full.iter().map(String::as_str).collect();
    let o = run_kintsugi(&refs);
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(!o.status.success(), "{cmd:?} succeeded:\n{err}");
    assert!(
        err.contains("is the same file as") && err.contains(in_flag) && err.contains(out_flag),
        "{cmd:?}: no refusal naming {out_flag} and {in_flag}:\n{err}"
    );
    assert_eq!(
        std::fs::read(&input).unwrap(),
        b"the input, unchanged",
        "{cmd:?} touched its input"
    );
}

#[test]
fn every_subcommand_refuses_an_output_that_is_an_input() {
    refused(
        &["extract-gene"],
        &[
            "--bam", "{in}", "--index", "{other}", "--gene", "GENEA", "--output", "{in}",
        ],
        "--bam",
        "--output",
    );
    refused(
        &["extract-gene"],
        &[
            "--bam",
            "{other}",
            "--index",
            "{in}",
            "--gene",
            "GENEA",
            "--output",
            "{other}.out.bam",
            "--complement-output",
            "{in}",
        ],
        "--index",
        "--complement-output",
    );
    refused(
        &["diagnose-fusion"],
        &[
            "--reads", "{in}", "--index", "{other}", "--gene-a", "A", "--gene-b", "B", "--output",
            "{in}",
        ],
        "--reads",
        "--output",
    );
    refused(
        &["build-fusion-index"],
        &[
            "--gene-annotation",
            "{in}",
            "--fasta",
            "{other}",
            "--output",
            "{other}.idx",
            "--gene-stats-output",
            "{in}",
        ],
        "--gene-annotation",
        "--gene-stats-output",
    );
    refused(
        &["build-reference-kmers"],
        &["--fasta", "{in}", "--output", "{in}"],
        "--fasta",
        "--output",
    );
    refused(
        &["build-reference-positions"],
        &["--fasta", "{in}", "--output", "{in}"],
        "--fasta",
        "--output",
    );
    refused(
        &["filter-primary-contigs"],
        &["--fasta", "{in}", "--out-fasta", "{in}"],
        "--fasta",
        "--out-fasta",
    );
    refused(
        &["shared-kmers"],
        &[
            "--gene-annotation",
            "{other}",
            "--fasta",
            "{in}",
            "--gene-a",
            "A",
            "--gene-b",
            "B",
            "--output",
            "{in}",
        ],
        "--fasta",
        "--output",
    );
    refused(
        &["genotype"],
        &[
            "--breakends",
            "{in}",
            "--fastq",
            "{other}",
            "--sample-id",
            "S",
            "--output",
            "{in}",
        ],
        "--breakends",
        "--output",
    );
    refused(
        &["experimental", "sv"],
        &[
            "--bam",
            "{other}",
            "--index",
            "{other}",
            "--sample-id",
            "S",
            "--reference",
            "{other}",
            "--gene-annotation",
            "{in}",
            "--output",
            "{in}",
        ],
        "--gene-annotation",
        "--output",
    );
}
