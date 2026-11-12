//! The outputs of record do not depend on the order of the reference FASTA's chromosomes (audit 7
//! C7-062).
//!
//! Genes were numbered in the FASTA's chromosome order, and a junction contig is stored with the
//! lower-numbered gene first, so an index rebuilt from the same genome with its chromosomes in
//! another order wrote the same junction on the other strand (`contig_strand`,
//! `junction_offset`, `KS_CONTIG`, the contigs FASTA). Genes are now numbered in a fixed
//! chromosome order (1-22, X, Y, M, then any other name), whatever order the FASTA lists them in.
//!
//! The fixture: GENEA on chr1 and GENEB on chr2, both 300 bp. Ten molecules read across the
//! GENEA::GENEB join, odd ones stored reverse-complemented, each its own RX tag. The same genome is
//! written twice, chr1 first and chr2 first, and each copy builds its own index and reference
//! k-mer filter; the same reads are called against each.

#[allow(dead_code)]
mod common;

use common::assert_kintsugi_success;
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

/// Gene bodies start at offset 1000 of their chromosome.
const GENE_START: usize = 1000;
const BODY: usize = 300;

/// The two chromosomes, chr1 carrying GENEA and chr2 GENEB.
fn chroms() -> [(String, Vec<u8>); 2] {
    [(1, 501), (2, 503)].map(|(i, seed)| (format!("chr{i}"), gen_seq(seed, 5_000)))
}

/// Writes the genome with its chromosomes in `order` (indices into [`chroms`]), the annotation
/// and the reads into `dir`.
fn write_fixture(dir: &Path, order: [usize; 2]) {
    use rust_htslib::bam;
    let chroms = chroms();
    let (mut fa, mut fai, mut offset) = (String::new(), String::new(), 0usize);
    for &i in &order {
        let (name, c) = &chroms[i];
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
            "chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"GENEA\";\n\
             chr2\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"GENEB\";\n",
            GENE_START + 1,
            GENE_START + BODY,
            GENE_START + 1,
            GENE_START + BODY
        ),
    )
    .unwrap();

    // The derivative: GENEA's body, then GENEB's.
    let body = |i: usize| chroms[i].1[GENE_START..GENE_START + BODY].to_vec();
    let der = [body(0), body(1)].concat();
    // The reads' header lists the chromosomes as the FASTA does.
    let mut header = bam::Header::new();
    for &i in &order {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", chroms[i].0.clone());
        sq.push_tag(b"LN", chroms[i].1.len() as i64);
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

/// The outputs of one build and call: the junction TSV, the calls TSV, the VCF's records and the
/// contigs FASTA. The VCF's records are sorted: its header's `##contig` lines, and so its record
/// order, follow the reference by the VCF specification; the records themselves must not.
struct Outputs {
    junctions: String,
    calls: String,
    vcf_records: String,
    contigs: String,
}

fn run(order: [usize; 2]) -> Outputs {
    let tmp = TempDir::new().unwrap();
    let dir = tmp.path();
    write_fixture(dir, order);
    let p = |f: &str| dir.join(f).to_str().unwrap().to_string();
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
        "--fusion-contigs-output",
        &p("contigs.fa"),
    ]);
    let read = |f: &str| std::fs::read_to_string(dir.join(f)).unwrap();
    Outputs {
        junctions: read("junctions.tsv"),
        calls: read("calls.tsv"),
        vcf_records: {
            let vcf = read("calls.vcf");
            let mut recs: Vec<&str> = vcf.lines().filter(|l| !l.starts_with('#')).collect();
            recs.sort_unstable();
            recs.join("\n")
        },
        contigs: read("contigs.fa"),
    }
}

#[test]
fn the_same_genome_in_another_chromosome_order_writes_the_same_outputs() {
    let (fwd, rev) = (run([0, 1]), run([1, 0]));
    // The fixture's shape: one junction, called.
    assert_eq!(fwd.junctions.lines().count(), 2, "{}", fwd.junctions);
    assert!(
        fwd.vcf_records.contains("KS_TYPE=junction"),
        "{}",
        fwd.vcf_records
    );
    assert_eq!(fwd.junctions, rev.junctions, "junction TSV");
    assert_eq!(fwd.calls, rev.calls, "calls TSV");
    assert_eq!(fwd.vcf_records, rev.vcf_records, "VCF records");
    assert_eq!(fwd.contigs, rev.contigs, "contigs FASTA");
}
