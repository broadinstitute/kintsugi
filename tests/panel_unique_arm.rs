//! A junction arm identified by panel-unique k-mers only is disclosed as such: its gene is
//! certain, its locus is not.
//!
//! `--panel-unique-genes` keeps a repeat-embedded gene in the index on panel-uniqueness alone (its
//! k-mers are in no other panel gene, though they occur more than once in the genome). A junction
//! whose arm is such a gene is callable, and the arm's wall is written at the annotated copy's
//! coordinate; the bases could be any copy. The junction TSV, the calls TSV, the VCF and the
//! report say so (`panel_unique_arm`, `KS_PANEL_UNIQUE`).
//!
//! The fixture: SOLO on chr1, REPEAT on chr2, both 300 bp. With `dup`, chr2 also carries an exact,
//! unannotated copy of REPEAT's body, so every REPEAT k-mer occurs twice in the genome and the
//! index keeps REPEAT only through the exemption. Without it REPEAT is single-copy (the control:
//! same exemption, same reads, nothing to disclose). Ten molecules read across the SOLO::REPEAT
//! join, starts evenly spaced, odd ones stored reverse-complemented, each its own RX tag.

#[allow(dead_code)]
mod common;

use common::assert_kintsugi_success;
use std::collections::HashMap;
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

/// Gene bodies start at offset 1000 of their chromosome; REPEAT's copy (with `dup`) at 3000.
const GENE_START: usize = 1000;
const COPY_START: usize = 3000;
const BODY: usize = 300;

fn write_fixture(dir: &Path, dup: bool) {
    use rust_htslib::bam;
    let mut chr1 = gen_seq(301, 5_000);
    let mut chr2 = gen_seq(303, 5_000);
    let solo = gen_seq(305, BODY);
    let repeat = gen_seq(307, BODY);
    chr1[GENE_START..GENE_START + BODY].copy_from_slice(&solo);
    chr2[GENE_START..GENE_START + BODY].copy_from_slice(&repeat);
    if dup {
        chr2[COPY_START..COPY_START + BODY].copy_from_slice(&repeat);
    }
    let chroms = [chr1, chr2];
    let (mut fa, mut fai, mut offset) = (String::new(), String::new(), 0usize);
    for (i, c) in chroms.iter().enumerate() {
        let header = format!(">chr{}\n", i + 1);
        offset += header.len();
        fa.push_str(&header);
        fa.push_str(std::str::from_utf8(c).unwrap());
        fa.push('\n');
        fai.push_str(&format!(
            "chr{}\t{}\t{}\t{}\t{}\n",
            i + 1,
            c.len(),
            offset,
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
            "chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"SOLO\";\n\
             chr2\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"REPEAT\";\n",
            GENE_START + 1,
            GENE_START + BODY,
            GENE_START + 1,
            GENE_START + BODY
        ),
    )
    .unwrap();

    // The derivative: SOLO's body, then REPEAT's.
    let der = [&solo[..], &repeat[..]].concat();
    let mut header = bam::Header::new();
    for (i, c) in chroms.iter().enumerate() {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", format!("chr{}", i + 1));
        sq.push_tag(b"LN", c.len() as i64);
        header.push_record(&sq);
    }
    let mut w = bam::Writer::from_path(dir.join("reads.bam"), &header, bam::Format::Bam).unwrap();
    let n = 10usize;
    for m in 0..n {
        // Each read crosses the join (offset 300) by 20 to 130 bases.
        let s = 170 + (110 * m) / n;
        let r = &der[s..s + 150];
        let seq = if m % 2 == 1 { rc(r) } else { r.to_vec() };
        let half = |v: usize| -> String {
            (0..5)
                .map(|i| b"ACGT"[(v >> (2 * i)) & 3] as char)
                .collect()
        };
        let umi = format!("{}+{}", half(m + 1), half((m + 1) * 7));
        let mut rec = bam::record::Record::new();
        rec.set(
            format!("mol{m}").as_bytes(),
            None,
            &seq,
            &vec![40u8; seq.len()],
        );
        rec.set_tid(-1);
        rec.set_pos(-1);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(4);
        rec.push_aux(b"RX", bam::record::Aux::String(&umi)).unwrap();
        w.write(&rec).unwrap();
    }
}

/// A TSV's rows, each a header-keyed map.
fn tsv_rows(path: &Path) -> Vec<HashMap<String, String>> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            hdr.iter()
                .zip(l.split('\t'))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect()
        })
        .collect()
}

struct Run {
    junctions: Vec<HashMap<String, String>>,
    calls: Vec<HashMap<String, String>>,
    vcf: String,
    report: String,
}

fn run(dup: bool) -> Run {
    let tmp = TempDir::new().unwrap();
    let dir = tmp.path();
    write_fixture(dir, dup);
    let p = |f: &str| dir.join(f).to_str().unwrap().to_string();
    // The index recipe's genome filter: one copy at most, REPEAT exempted.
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
        "--check-genome-uniqueness",
        "--max-genome-copies",
        "1",
        "--panel-unique-genes",
        "REPEAT",
        "--output",
        &p("idx.duckdb"),
    ]);
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        &p("ref.fa"),
        "--output",
        &p("ref.duckdb"),
        "--bits-per-kmer",
        "16",
    ]);
    // The defaults otherwise; breakend chaining and naming off (they need reference
    // positions and are not what this tests).
    assert_kintsugi_success(&[
        "fusions",
        "--bam",
        &p("reads.bam"),
        "--index",
        &p("idx.duckdb"),
        "--reference",
        &p("ref.fa"),
        "--reference-kmers",
        &p("ref.duckdb"),
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        "--anatomy-pad",
        "0",
        "--sample-id",
        "SAMPLE01",
        "--output",
        &p("calls.parquet"),
        "--tsv-output",
        &p("calls.tsv"),
        "--fusion-junction-calls",
        &p("junctions.tsv"),
        "--vcf-output",
        &p("calls.vcf"),
        "--fusion-html-report",
        &p("report.html"),
    ]);
    Run {
        junctions: tsv_rows(&dir.join("junctions.tsv")),
        calls: tsv_rows(&dir.join("calls.tsv")),
        vcf: std::fs::read_to_string(dir.join("calls.vcf")).unwrap(),
        report: std::fs::read_to_string(dir.join("report.html")).unwrap(),
    }
}

/// The VCF's records (not the header) of the SOLO::REPEAT junction.
fn junction_records(vcf: &str) -> Vec<&str> {
    vcf.lines()
        .filter(|l| !l.starts_with('#') && l.contains("KS_TYPE=junction"))
        .collect()
}

#[test]
fn an_arm_identified_by_panel_unique_kmers_only_is_disclosed() {
    let r = run(true);
    let ctx = format!("{:#?}\n{:#?}\n{}", r.junctions, r.calls, r.vcf);
    // The fixture's shape: one junction, one call, of the pair.
    assert_eq!(r.junctions.len(), 1, "{ctx}");
    assert_eq!(r.calls.len(), 1, "{ctx}");
    // Callable: the exemption is what lets REPEAT's arm stand at all.
    assert_eq!(r.junctions[0]["junction_pass"], "true", "{ctx}");
    assert_eq!(r.calls[0]["filter"], "PASS", "{ctx}");
    assert_eq!(r.junctions[0]["panel_unique_arm"], "REPEAT", "{ctx}");
    assert_eq!(r.calls[0]["panel_unique_arm"], "REPEAT", "{ctx}");
    // The VCF declares the key and carries it on the junction's records.
    assert!(
        r.vcf
            .lines()
            .any(|l| l.starts_with("##INFO=<ID=KS_PANEL_UNIQUE,")),
        "{ctx}"
    );
    let recs = junction_records(&r.vcf);
    assert!(!recs.is_empty(), "{ctx}");
    assert!(
        recs.iter().all(|l| l.contains("KS_PANEL_UNIQUE=REPEAT")),
        "{ctx}"
    );
    // The report's payload carries it for the call card.
    assert!(
        r.report.contains("\"panel_unique_arm\":\"REPEAT\""),
        "report payload lacks the disclosure"
    );
}

#[test]
fn a_single_copy_arm_is_not_disclosed() {
    let r = run(false);
    let ctx = format!("{:#?}\n{:#?}\n{}", r.junctions, r.calls, r.vcf);
    assert_eq!(r.junctions.len(), 1, "{ctx}");
    assert_eq!(r.calls.len(), 1, "{ctx}");
    assert_eq!(r.junctions[0]["junction_pass"], "true", "{ctx}");
    assert_eq!(r.calls[0]["filter"], "PASS", "{ctx}");
    assert_eq!(r.junctions[0]["panel_unique_arm"], "none", "{ctx}");
    assert_eq!(r.calls[0]["panel_unique_arm"], "none", "{ctx}");
    let recs = junction_records(&r.vcf);
    assert!(!recs.is_empty(), "{ctx}");
    assert!(recs.iter().all(|l| !l.contains("KS_PANEL_UNIQUE")), "{ctx}");
    assert!(
        !r.report.contains("\"panel_unique_arm\":\"SOLO\"")
            && !r.report.contains("\"panel_unique_arm\":\"REPEAT\""),
        "a single-copy call is not disclosed"
    );
}

/// Audit 8 G4-3 (Mark: an error): a `--panel-unique-genes` entry that names no gene of the index
/// is refused, naming it. A typo (a space after a comma, which quoting now keeps in the name) used
/// to drop that gene's exemption with one warning, and a repeat-embedded gene then lost its
/// k-mers to the genome filter without the build failing.
#[test]
fn a_panel_unique_gene_that_names_no_gene_is_an_error() {
    let tmp = TempDir::new().unwrap();
    let dir = tmp.path();
    write_fixture(dir, true);
    let p = |f: &str| dir.join(f).to_str().unwrap().to_string();
    let o = common::run_kintsugi(&[
        "build-fusion-index",
        "--gene-annotation",
        &p("genes.gtf"),
        "--fasta",
        &p("ref.fa"),
        "--kmer-size",
        "23",
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--max-genome-copies",
        "1",
        "--panel-unique-genes",
        "SOLO, REPEAT",
        "--output",
        &p("idx.duckdb"),
    ]);
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(!o.status.success(), "{err}");
    assert!(
        err.contains("--panel-unique-genes") && err.contains("\" REPEAT\""),
        "names the entry as given: {err}"
    );
}
