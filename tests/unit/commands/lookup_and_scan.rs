//! Tests for `src/lookup_kmer.rs` and `src/scan_read.rs`: the `lookup-kmer` and `scan-read`
//! commands. Both print to stdout, so the output checks run the built binary; the in-process
//! calls pin the return values and the errors.
use std::process::Command;

use super::fixtures::*;
use crate::cli::{LookupKmerArgs, ScanReadArgs};

const K: usize = 15;

fn kintsugi(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kintsugi"))
        .args(args)
        .output()
        .unwrap()
}

/// The data lines of a run's stdout: the binary also writes its INFO/WARN log lines there.
fn data(stdout: Vec<u8>) -> String {
    String::from_utf8(stdout)
        .unwrap()
        .lines()
        .filter(|l| !(l.contains("Z  INFO ") || l.contains("Z  WARN ")))
        .map(|l| format!("{l}\n"))
        .collect()
}

fn lookup(idx: &std::path::Path, kmer: &str) -> anyhow::Result<()> {
    let a: LookupKmerArgs = parse(&["--index", s(idx), "--kmer", kmer]);
    crate::lookup_kmer::lookup_kmer(&a)
}

fn scan(idx: &std::path::Path, read: &str, k: &str) -> anyhow::Result<()> {
    let a: ScanReadArgs = parse(&["--index", s(idx), "--read", read, "--kmer-size", k]);
    crate::scan_read::scan_read(&a)
}

#[test]
fn lookup_prints_the_canonical_hash_and_the_gene_and_position_of_an_indexed_kmer() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    // The window starting at 0-based 150, which lies in gene A (100..400), written on the
    // reverse strand: the lookup canonicalises it.
    let fwd = g.at(150, 150 + K);
    let query = revcomp(&fwd);
    lookup(&idx, &query).unwrap();
    let out = kintsugi(&["lookup-kmer", "--index", s(&idx), "--kmer", &query]);
    assert!(out.status.success());
    let text = data(out.stdout);
    let c = canonical(&fwd);
    let want = format!(
        "kmer\t{query}\nk\t15\ncanonical_hash_u64\t{h}\ncanonical_hash_signed\t{h}\n\ngene_name\tchrom\tpos_0based\nGENEA\tchr1\t150\n",
        h = hash_of(&c)
    );
    assert_eq!(text, want);
}

/// The log goes to stderr, so stdout holds the command's output and nothing else (#36).
#[test]
fn lookup_prints_no_log_lines_on_stdout() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let query = g.at(150, 150 + K);
    let out = kintsugi(&["lookup-kmer", "--index", s(&idx), "--kmer", &query]);
    assert!(out.status.success());
    let stdout = String::from_utf8(out.stdout.clone()).unwrap();
    assert_eq!(
        stdout,
        data(out.stdout),
        "a log line reached stdout:\n{stdout}"
    );
}

#[test]
fn lookup_of_an_absent_kmer_prints_a_dotted_row() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let absent = dna(999, K);
    lookup(&idx, &absent).unwrap();
    let out = kintsugi(&["lookup-kmer", "--index", s(&idx), "--kmer", &absent]);
    let text = data(out.stdout);
    assert!(
        text.ends_with("gene_name\tchrom\tpos_0based\n.\t.\t.\n"),
        "{text}"
    );
}

#[test]
fn lookup_trims_the_kmer_and_accepts_lower_case() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let kmer = g.at(150, 150 + K).to_lowercase();
    lookup(&idx, &format!("  {kmer}\n")).unwrap();
    let out = kintsugi(&[
        "lookup-kmer",
        "--index",
        s(&idx),
        "--kmer",
        &format!(" {kmer} "),
    ]);
    let text = data(out.stdout);
    assert!(
        text.starts_with(&format!("kmer\t{kmer}\nk\t15\n")),
        "{text}"
    );
    assert!(text.contains("GENEA\tchr1\t150"));
}

#[test]
fn lookup_rejects_bad_bases_and_lengths_before_opening_the_index() {
    let missing = std::path::Path::new("/nonexistent/idx.duckdb");
    let e = lookup(missing, "ACGNT").unwrap_err().to_string();
    assert!(
        e.contains("invalid base 'N' at position 3 in k-mer 'ACGNT'"),
        "{e}"
    );
    let e = lookup(missing, "").unwrap_err().to_string();
    assert!(
        e.contains("k-mer length must be 1") && e.contains("got 0"),
        "{e}"
    );
    let e = lookup(missing, &"A".repeat(32)).unwrap_err().to_string();
    assert!(e.contains("got 32"), "{e}");
}

#[test]
fn lookup_at_the_wrong_length_names_the_index_kmer_size() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let e = format!("{:#}", lookup(&idx, "ACGTACGTACG").unwrap_err());
    assert!(
        e.contains("does not match the index (built with k=15)"),
        "{e}"
    );
}

#[test]
fn lookup_without_an_index_file_says_so() {
    let e = lookup(
        std::path::Path::new("/nonexistent/idx.duckdb"),
        "ACGTACGTACGTACG",
    )
    .unwrap_err()
    .to_string();
    assert!(e.contains("fusion index not found"), "{e}");
}

#[test]
fn scan_prints_one_row_per_matching_window_and_counts_them_on_stderr() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    // 40 bases of gene A from 0-based 120, with an N at read position 15: windows 1..=15 cover
    // it and never match, leaving starts 0 and 16..=25.
    let mut read: Vec<u8> = g.at(120, 160).into_bytes();
    read[15] = b'N';
    let read = String::from_utf8(read).unwrap();
    scan(&idx, &read, "15").unwrap();
    let out = kintsugi(&[
        "scan-read",
        "--index",
        s(&idx),
        "--read",
        &read,
        "--kmer-size",
        "15",
    ]);
    assert!(out.status.success());
    let text = data(out.stdout);
    let mut want = String::from("offset\tkmer\tgene\tchrom\tpos_0based\n");
    for start in std::iter::once(0).chain(16..=25) {
        want.push_str(&format!(
            "{start}\t{}\tGENEA\tchr1\t{}\n",
            &read[start..start + K],
            120 + start
        ));
    }
    assert_eq!(text, want);
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(
        err.contains("scan complete: 11/26 k-mers matched (k=15)"),
        "{err}"
    );
}

#[test]
fn scan_keeps_the_reads_case_in_the_kmer_column() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let read = g.at(120, 135).to_lowercase();
    let out = kintsugi(&[
        "scan-read",
        "--index",
        s(&idx),
        "--read",
        &read,
        "--kmer-size",
        "15",
    ]);
    let text = data(out.stdout);
    assert_eq!(
        text,
        format!("offset\tkmer\tgene\tchrom\tpos_0based\n0\t{read}\tGENEA\tchr1\t120\n")
    );
}

#[test]
fn scan_of_a_read_shorter_than_k_matches_nothing() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    scan(&idx, "ACGTACG", "15").unwrap();
    let out = kintsugi(&[
        "scan-read",
        "--index",
        s(&idx),
        "--read",
        "ACGTACG",
        "--kmer-size",
        "15",
    ]);
    assert_eq!(data(out.stdout), "offset\tkmer\tgene\tchrom\tpos_0based\n");
    assert!(String::from_utf8(out.stderr)
        .unwrap()
        .contains("scan complete: 0/0 k-mers matched (k=15)"));
}

#[test]
fn scan_rejects_a_kmer_size_outside_one_to_thirty_one_and_a_mismatched_index() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    for k in ["0", "32"] {
        let e = scan(&idx, "ACGT", k).unwrap_err().to_string();
        assert!(e.contains("--kmer-size must be 1"), "{e}");
    }
    let e = format!("{:#}", scan(&idx, "ACGTACGTACGTACGTA", "13").unwrap_err());
    assert!(
        e.contains("--kmer-size 13 does not match the index (built with k=15)"),
        "{e}"
    );
}
