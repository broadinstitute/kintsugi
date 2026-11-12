//! `--gene-padding` widens a gene's k-mer extraction window into its own flanks, never into
//! another gene's body (audit 7 C7-022).
//!
//! The fixture: chr1 with GENEA at [500, 800) and GENEB at [850, 1150) (0-based, half-open), 50 bp
//! apart, built at `--gene-padding 150`. Unclipped, GENEA's window [350, 950) annexes 100 bp of
//! GENEB's body, and with both genes on the panel the overlap of the two windows ([700, 950)) is
//! claimed by both and pruned, so each gene loses the facing end of its own body. A pad stops at
//! the nearest other annotated gene body, panel gene or not; where nothing borders it, it is kept.

#[allow(dead_code)]
mod common;

use common::assert_kintsugi_success;
use std::collections::{HashMap, HashSet};
use std::path::Path;
use tempfile::TempDir;

/// Pseudo-random bases (xorshift). Seeds must be distinct ODD numbers.
fn gen_seq(seed: u64, n: usize) -> Vec<u8> {
    let mut x = seed | 1;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x & 3) as usize]
        })
        .collect()
}

const K: usize = 23;
const A: (usize, usize) = (500, 800);
const B: (usize, usize) = (850, 1150);
const PAD: usize = 150;

fn write_fixture(dir: &Path) {
    let seq = gen_seq(401, 2_000);
    std::fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap()),
    )
    .unwrap();
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!("chr1\t{}\t6\t{}\t{}\n", seq.len(), seq.len(), seq.len() + 1),
    )
    .unwrap();
    std::fs::write(
        dir.join("genes.gtf"),
        format!(
            "chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"GENEA\";\n\
             chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"GENEB\";\n",
            A.0 + 1,
            A.1,
            B.0 + 1,
            B.1
        ),
    )
    .unwrap();
}

/// Builds the index for `panel` and returns each gene's k-mer start positions and its gene-stats
/// row.
/// Each gene's k-mer start positions, and each gene's gene-stats row.
type Built = (
    HashMap<String, HashSet<i64>>,
    HashMap<String, HashMap<String, String>>,
);

fn build(dir: &Path, panel: &[&str]) -> Built {
    let p = |f: &str| dir.join(f).to_str().unwrap().to_string();
    std::fs::write(dir.join("panel.txt"), panel.join("\n") + "\n").unwrap();
    let _ = std::fs::remove_file(dir.join("idx.duckdb"));
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        &p("genes.gtf"),
        "--fasta",
        &p("ref.fa"),
        "--kmer-size",
        "23",
        "--min-gene-kmers",
        "1",
        "--genes",
        &p("panel.txt"),
        "--gene-padding",
        &PAD.to_string(),
        "--gene-stats-output",
        &p("stats.tsv"),
        "--output",
        &p("idx.duckdb"),
    ]);
    let conn = duckdb::Connection::open(dir.join("idx.duckdb")).unwrap();
    let mut stmt = conn
        .prepare(
            "SELECT g.gene_name, p.pos FROM kmers k JOIN genes g USING(gene_index) \
             JOIN kmer_positions p USING(kmer_hash)",
        )
        .unwrap();
    let mut pos: HashMap<String, HashSet<i64>> = HashMap::new();
    for r in stmt
        .query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, i64>(1)?)))
        .unwrap()
    {
        let (g, p) = r.unwrap();
        pos.entry(g).or_default().insert(p);
    }
    let text = std::fs::read_to_string(dir.join("stats.tsv")).unwrap();
    let mut lines = text.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let stats = lines
        .map(|l| {
            let row: HashMap<String, String> = hdr
                .iter()
                .zip(l.split('\t'))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect();
            (row["gene"].clone(), row)
        })
        .collect();
    (pos, stats)
}

/// Every k-mer start inside `[lo, hi)` whose window stays inside it.
fn windows(lo: usize, hi: usize) -> HashSet<i64> {
    (lo..=hi - K).map(|p| p as i64).collect()
}

#[test]
fn a_pad_never_annexes_a_neighbouring_genes_body() {
    let tmp = TempDir::new().unwrap();
    write_fixture(tmp.path());
    let (pos, stats) = build(tmp.path(), &["GENEA"]);
    let a = &pos["GENEA"];
    // No GENEA k-mer reads a single base of GENEB's body, though GENEB is not on the panel.
    let max_end = a.iter().map(|&p| p as usize + K).max().unwrap();
    assert!(
        max_end <= B.0,
        "GENEA reaches {max_end}, into GENEB at {}",
        B.0
    );
    // Its own flanks are padded: the whole left pad, and the gap on the right.
    assert!(
        a.is_superset(&windows(A.0 - PAD, B.0)),
        "GENEA lost its own flank"
    );
    // The gene-stats row says how far each side was padded and what stopped it.
    let s = &stats["GENEA"];
    assert_eq!(s["pad_left_bp"], PAD.to_string());
    assert_eq!(s["pad_right_bp"], (B.0 - A.1).to_string());
    assert_eq!(s["pad_clipped_by"], "GENEB");
}

#[test]
fn neighbouring_panel_genes_keep_their_own_bodies() {
    let tmp = TempDir::new().unwrap();
    write_fixture(tmp.path());
    let (pos, stats) = build(tmp.path(), &["GENEA", "GENEB"]);
    // Each gene keeps every k-mer of its own body: neither pad reaches the other, so nothing
    // they face is shared and pruned.
    assert!(
        pos["GENEA"].is_superset(&windows(A.0, A.1)),
        "GENEA lost part of its own body"
    );
    assert!(
        pos["GENEB"].is_superset(&windows(B.0, B.1)),
        "GENEB lost part of its own body"
    );
    assert_eq!(stats["GENEA"]["pad_clipped_by"], "GENEB");
    assert_eq!(stats["GENEB"]["pad_clipped_by"], "GENEA");
    assert_eq!(stats["GENEB"]["pad_left_bp"], (B.0 - A.1).to_string());
    assert_eq!(stats["GENEB"]["pad_right_bp"], PAD.to_string());
}
