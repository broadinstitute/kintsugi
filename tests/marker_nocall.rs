//! A no-call at the junction in one supporting read must not cost the call its molecule.
//!
//! Every marker of a clean junction is a window straddling the join, so all of them contain the
//! last 5' base and the first 3' base. A read with an `N` at either one cannot carry any marker,
//! however it was sequenced. It used to be labelled marker-`Foreign` ("placed across a marker and
//! disagreeing"), and `--marker-support` (on by default) then removed the molecule from the
//! support counts: a call held at the molecule floor went PASS -> lowfrag on one masked consensus
//! base. A no-call is a base the instrument did not read, so the run with it must be the run
//! without it.

#[allow(dead_code)]
mod common;

use common::{assert_kintsugi_success, fusions_args};
use std::path::{Path, PathBuf};
use tempfile::TempDir;

fn gen_seq(seed: u64, n: usize) -> String {
    let mut x = seed | 1;
    let mut s = String::with_capacity(n);
    for _ in 0..n {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        s.push(b"ACGT"[(x & 3) as usize] as char);
    }
    s
}

/// Two genes on chr1; three molecules span the junction from distinct starts (the floor of 3).
/// `nocall`: (molecule, offset from the first 3' base) of a base set to `N`.
fn build(dir: &Path, nocall: Option<(usize, i64)>) -> (PathBuf, PathBuf, PathBuf) {
    use rust_htslib::bam;
    let lead = gen_seq(11, 100);
    let gene_a = gen_seq(12, 300);
    let mid = gen_seq(13, 200);
    let gene_b = gen_seq(14, 300);
    let tail = gen_seq(15, 100);
    let seq = format!("{lead}{gene_a}{mid}{gene_b}{tail}");
    let len = seq.len();
    let fa = dir.join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();
    let gtf = dir.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", len as i64);
    header.push_record(&sq);
    let bam_path = dir.join("reads.bam");
    {
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for (m, shift) in [0usize, 7, 14].into_iter().enumerate() {
            // 70 bp of gene A then 70 of gene B, the join moving by `shift` between molecules.
            let a0 = 300 - 70 + shift;
            let mut read = format!("{}{}", &gene_a[a0..300], &gene_b[..70 + shift]).into_bytes();
            let first3 = 300 - a0;
            if let Some((which, off)) = nocall {
                if which == m {
                    read[(first3 as i64 + off) as usize] = b'N';
                }
            }
            let mut rec = bam::record::Record::new();
            rec.set(
                format!("mol{m}").as_bytes(),
                None,
                &read,
                &vec![30u8; read.len()],
            );
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(4);
            rec.push_aux(b"RX", bam::record::Aux::String(&format!("AAC{m}GT")))
                .unwrap();
            w.write(&rec).unwrap();
        }
    }
    let index = dir.join("idx.duckdb");
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fa.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--output",
        index.to_str().unwrap(),
    ]);
    let filter = dir.join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fa.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    (index, filter, bam_path)
}

/// The calls TSV row and the junction contig's FASTA header for GENEA::GENEB.
fn run(dir: &Path, nocall: Option<(usize, i64)>) -> (String, String) {
    let (index, filter, bam) = build(dir, nocall);
    let tsv = dir.join("calls.tsv");
    let fasta = dir.join("contigs.fa");
    let argv = fusions_args(&[
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--reference-kmers",
        filter.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        dir.join("calls.parquet").to_str().unwrap(),
        "--tsv-output",
        tsv.to_str().unwrap(),
        "--fusion-contigs-output",
        fasta.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-kmer-hits",
        "1",
        // The default marker rules and the 3-molecule floor; not a breakend test.
        "--marker-metrics",
        "true",
        "--marker-support",
        "true",
        "--min-junction-spanning-molecules",
        "3",
        "--min-contig-molecules",
        "3",
        "--breakends",
        "false",
        "--breakend-names",
        "false",
    ]);
    assert_kintsugi_success(&argv.iter().map(String::as_str).collect::<Vec<_>>());
    let row = std::fs::read_to_string(&tsv)
        .unwrap()
        .lines()
        .find(|l| l.contains("GENEA\tGENEB"))
        .expect("a GENEA::GENEB call")
        .to_string();
    let hdr = std::fs::read_to_string(&fasta)
        .unwrap()
        .lines()
        .find(|l| l.contains("GENEA::GENEB") && l.contains("role=junction"))
        .expect("a GENEA::GENEB junction contig")
        .to_string();
    (row, hdr)
}

fn field<'a>(hdr: &'a str, key: &str) -> &'a str {
    hdr.split(' ')
        .find_map(|f| f.strip_prefix(&format!("{key}=")))
        .unwrap_or_else(|| panic!("no {key} in {hdr}"))
}

#[test]
fn a_no_call_at_either_junction_flanking_base_keeps_the_molecule() {
    let clean = TempDir::new().unwrap();
    let (row0, hdr0) = run(clean.path(), None);
    assert!(
        row0.contains("\tPASS\t"),
        "fixture: PASS at the floor\n{row0}"
    );
    assert_eq!(field(&hdr0, "n_span_dedup"), "3", "{hdr0}");
    for off in [0i64, -1] {
        let d = TempDir::new().unwrap();
        let (row, hdr) = run(d.path(), Some((2, off)));
        assert_eq!(
            field(&hdr, "n_span_foreign"),
            "0",
            "N at first-3' {off:+}: a no-call is not evidence the molecule is foreign\n{hdr}"
        );
        assert_eq!(field(&hdr, "n_span_dedup"), "3", "{hdr}");
        assert_eq!(
            field(&hdr, "contig_filter"),
            "PASS",
            "N at first-3' {off:+}\n{hdr}"
        );
        assert!(row.contains("\tPASS\t"), "N at first-3' {off:+}\n{row}");
    }
}
