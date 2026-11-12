//! An exact coverage tie next to the junction must not lose the junction contig.
//!
//! Half of a fusion's molecules carry one substitution a few bases past the junction. The greedy
//! walk meets two equally covered out-edges while its last k-mers still straddle the join and
//! used to stop there, before any full partner k-mer: the pair assembled two arms and the third
//! allele's stub, and a fusion with enough molecules to pass every gate read `nocontig`. Unequal
//! splits were never affected (a strictly better-covered edge is taken), so the loss needed an
//! exact tie: 2/2, 3/3 — the low-count calls the molecule floor is meant to admit.

#[allow(dead_code)]
mod common;

use common::{assert_kintsugi_success, fusions_args};
use std::path::Path;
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

/// Runs `fusions` on `n` molecules spanning a GENEA::GENEB junction from distinct starts, every
/// odd one carrying a substitution `d` bases past the first 3' base; returns the calls TSV row
/// and the junction contig's FASTA header.
fn run(dir: &Path, n: usize, d: usize) -> (String, String) {
    use rust_htslib::bam;
    let lead = gen_seq(21, 100);
    let gene_a = gen_seq(22, 300);
    let mid = gen_seq(23, 200);
    let gene_b = gen_seq(24, 300);
    let tail = gen_seq(25, 100);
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
        let fusion = format!("{gene_a}{gene_b}").into_bytes();
        for m in 0..n {
            let mut f = fusion.clone();
            if m % 2 == 1 {
                let i = 300 + d;
                f[i] = if f[i] == b'A' { b'C' } else { b'A' };
            }
            let start = 220 + 6 * m;
            let read = &f[start..start + 150];
            let mut rec = bam::record::Record::new();
            rec.set(
                format!("mol{m}").as_bytes(),
                None,
                read,
                &vec![30u8; read.len()],
            );
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(4);
            rec.push_aux(b"RX", bam::record::Aux::String(&format!("ACG{m}TT")))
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
    let tsv = dir.join("calls.tsv");
    let contigs = dir.join("contigs.fa");
    let argv = fusions_args(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        dir.join("calls.parquet").to_str().unwrap(),
        "--tsv-output",
        tsv.to_str().unwrap(),
        "--fusion-contigs-output",
        contigs.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-kmer-hits",
        "1",
        "--min-junction-spanning-molecules",
        "3",
        "--min-contig-molecules",
        "3",
        // The default assembly and marker rules (novel-first seeding needs the filter); not a
        // breakend test.
        "--reference-kmers",
        filter.to_str().unwrap(),
        "--seed-novel-first",
        "true",
        "--marker-metrics",
        "true",
        "--marker-support",
        "true",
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
    let hdr = std::fs::read_to_string(&contigs)
        .unwrap()
        .lines()
        .find(|l| l.contains("GENEA::GENEB") && l.contains("role=junction"))
        .unwrap_or_else(|| panic!("no junction contig (n={n} d={d}); call row:\n{row}"))
        .to_string();
    (row, hdr)
}

#[test]
fn a_two_two_split_next_to_the_junction_is_called_with_every_molecule() {
    for (n, d) in [(4usize, 5usize), (4, 12), (6, 5)] {
        let dir = TempDir::new().unwrap();
        let (row, hdr) = run(dir.path(), n, d);
        assert!(row.contains("\tPASS\t"), "n={n} d={d}\n{row}");
        assert!(
            hdr.contains(&format!(" n_span_dedup={n} ")),
            "every molecule spans the junction contig (n={n} d={d})\n{hdr}"
        );
    }
}
