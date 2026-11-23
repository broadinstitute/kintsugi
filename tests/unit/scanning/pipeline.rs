//! Unit tests for `src/fusions/mod.rs`, `scan.rs`, `emit.rs` and `reads.rs` through
//! `detect_fusions` on `--fastq` input: the whole call path on a two-gene fixture built in the
//! test (an index built in-process, reads written as FASTQ).
use crate::build_fusion_index::build_fusion_index;
use crate::cli::{BuildFusionIndexArgs, FusionsArgs};
use crate::fusions::detect_fusions;
use clap::Parser;
use std::path::Path;

/// Pseudo-random bases (xorshift). Seeds must be distinct odd numbers.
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

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

const GENE_START: usize = 1000;
const BODY: usize = 300;

/// A genome of chr1 (GENEA at 1001-1300) and chr2 (GENEB at 1001-1300), its `.fai` and its
/// annotation, written into `dir`. Returns GENEA's and GENEB's bodies.
fn write_genome(dir: &Path) -> (Vec<u8>, Vec<u8>) {
    let chroms = [("chr1", gen_seq(501, 5_000)), ("chr2", gen_seq(503, 5_000))];
    let (mut fa, mut fai, mut offset) = (String::new(), String::new(), 0usize);
    for (name, c) in &chroms {
        let header = format!(">{name}\n");
        offset += header.len();
        fa.push_str(&header);
        fa.push_str(std::str::from_utf8(c).unwrap());
        fa.push('\n');
        fai.push_str(&format!(
            "{name}\t{}\t{offset}\t{}\t{}\n",
            c.len(),
            c.len(),
            c.len() + 1
        ));
        offset += c.len() + 1;
    }
    std::fs::write(dir.join("ref.fa"), fa).unwrap();
    std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
    std::fs::write(
        dir.join("genes.gtf"),
        format!(
            "chr1\tt\tgene\t{0}\t{1}\t.\t+\t.\tgene_name \"GENEA\";\n\
             chr2\tt\tgene\t{0}\t{1}\t.\t+\t.\tgene_name \"GENEB\";\n",
            GENE_START + 1,
            GENE_START + BODY
        ),
    )
    .unwrap();
    let body = |i: usize| chroms[i].1[GENE_START..GENE_START + BODY].to_vec();
    (body(0), body(1))
}

fn build_index(dir: &Path) {
    let p = |f: &str| dir.join(f).display().to_string();
    let args = BuildFusionIndexArgs::try_parse_from([
        "build-fusion-index",
        "--gene-annotation",
        &p("genes.gtf"),
        "--fasta",
        &p("ref.fa"),
        "--kmer-size",
        "23",
        "--min-gene-kmers",
        "1",
        "--output",
        &p("idx.duckdb"),
    ])
    .unwrap();
    build_fusion_index(&args).unwrap();
}

fn fastq_record(name: &str, seq: &[u8]) -> String {
    format!(
        "@{name}\n{}\n+\n{}\n",
        std::str::from_utf8(seq).unwrap(),
        "I".repeat(seq.len())
    )
}

/// Flags that keep a run to the pair path (no reference filter, no breakend classes).
fn base_flags(dir: &Path) -> Vec<String> {
    let p = |f: &str| dir.join(f).display().to_string();
    let mut v: Vec<String> = ["fusions", "--index"].map(String::from).to_vec();
    v.push(p("idx.duckdb"));
    for (flag, val) in [
        ("--breakends", "false"),
        ("--breakend-names", "false"),
        ("--seed-novel-first", "false"),
        ("--marker-metrics", "false"),
        ("--marker-support", "false"),
        ("--min-junction-spanning-molecules", "1"),
        ("--min-contig-molecules", "0"),
        ("--min-arm-kmer-run", "0"),
        ("--min-distinct-starts", "0"),
        ("--junction-boundaries", "false"),
        ("--require-artifact-fingerprints", "false"),
        ("--max-contig-mm-rate", "off"),
        ("--max-contig-dup-ratio", "off"),
        ("--sample-id", "SAMPLE01"),
        ("--output", &p("calls.fusions.parquet")),
        ("--tsv-output", &p("calls.tsv")),
    ] {
        v.push(flag.to_string());
        v.push(val.to_string());
    }
    v
}

/// Column `name` of the row of a TSV whose `gene_a` and `gene_b` are `a` and `b`.
fn cell(tsv: &str, a: &str, b: &str, name: &str) -> String {
    let mut lines = tsv.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| header.iter().position(|h| *h == n).unwrap();
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        if f[col("gene_a")] == a && f[col("gene_b")] == b {
            return f[col(name)].to_string();
        }
    }
    panic!("no row {a}::{b} in\n{tsv}");
}

#[test]
fn paired_fastq_reads_across_a_join_are_called_as_supporting_fragments_and_the_import_is_removed() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let (a, b) = write_genome(dir);
    build_index(dir);
    let der = [a, b].concat();
    // Six fragments: mate 1 crosses the GENEA/GENEB join (offset 300) by 20 to 120 bases, mate 2
    // is the reverse complement of the 100 bases that follow it, all inside GENEB.
    let (mut r1, mut r2) = (String::new(), String::new());
    for m in 0..6usize {
        let s = 170 + 20 * m;
        r1.push_str(&fastq_record(&format!("frag{m}/1"), &der[s..s + 150]));
        r2.push_str(&fastq_record(
            &format!("frag{m}/2"),
            &rc(&der[s + 160..s + 260]),
        ));
    }
    std::fs::write(dir.join("r1.fq"), r1).unwrap();
    std::fs::write(dir.join("r2.fq"), r2).unwrap();
    let mut flags = base_flags(dir);
    flags.extend(
        [
            "--fastq",
            &dir.join("r1.fq").display().to_string(),
            &dir.join("r2.fq").display().to_string(),
            // A scan thread count other than one is a warning on FASTQ input, not an error.
            "--threads",
            "4",
        ]
        .map(String::from),
    );
    let args = FusionsArgs::try_parse_from(flags).unwrap();
    detect_fusions(&args).expect("the run should succeed");

    let tsv = std::fs::read_to_string(dir.join("calls.tsv")).unwrap();
    assert_eq!(cell(&tsv, "GENEA", "GENEB", "supporting_fragments"), "6");
    // The temporary uBAM the reads were imported to does not outlive the run.
    let leftovers: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().to_string())
        .filter(|n| n.contains("fastq_import"))
        .collect();
    assert!(leftovers.is_empty(), "left behind: {leftovers:?}");
}

#[test]
fn single_end_fastq_reads_across_a_join_are_called_too() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let (a, b) = write_genome(dir);
    build_index(dir);
    let der = [a, b].concat();
    let mut r1 = String::new();
    for m in 0..4usize {
        let s = 180 + 25 * m;
        let seq = if m % 2 == 1 {
            rc(&der[s..s + 150])
        } else {
            der[s..s + 150].to_vec()
        };
        r1.push_str(&fastq_record(&format!("read{m}"), &seq));
    }
    std::fs::write(dir.join("r1.fq"), r1).unwrap();
    let mut flags = base_flags(dir);
    flags.extend(["--fastq", &dir.join("r1.fq").display().to_string()].map(String::from));
    let args = FusionsArgs::try_parse_from(flags).unwrap();
    detect_fusions(&args).expect("the run should succeed");
    let tsv = std::fs::read_to_string(dir.join("calls.tsv")).unwrap();
    assert_eq!(cell(&tsv, "GENEA", "GENEB", "supporting_fragments"), "4");
}

#[test]
fn reads_from_a_single_gene_make_no_call() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let (a, _b) = write_genome(dir);
    build_index(dir);
    let mut r1 = String::new();
    for m in 0..4usize {
        let s = 10 * m;
        r1.push_str(&fastq_record(&format!("read{m}"), &a[s..s + 150]));
    }
    std::fs::write(dir.join("r1.fq"), r1).unwrap();
    let mut flags = base_flags(dir);
    flags.extend(["--fastq", &dir.join("r1.fq").display().to_string()].map(String::from));
    let args = FusionsArgs::try_parse_from(flags).unwrap();
    detect_fusions(&args).expect("the run should succeed");
    let tsv = std::fs::read_to_string(dir.join("calls.tsv")).unwrap();
    // The header only: no pair has a fragment carrying both genes.
    assert_eq!(tsv.lines().count(), 1, "{tsv}");
}
