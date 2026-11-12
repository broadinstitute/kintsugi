//! `extract-gene` tests unmapped reads for target k-mers like any other read (audit 7 C7-090).
//!
//! *Change after v0.1.27:* it skipped every unmapped record (0x4) before the k-mer test, so an
//! unaligned BAM (uBAM) produced an empty extract and exit 0. Unmapped reads now reach the k-mer
//! test, as in `fusions`; `--min-mapq` applies to mapped reads only (an unmapped read's MAPQ means
//! nothing).

#[allow(dead_code)]
mod common;
use common::*;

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

/// chr1 = lead (100) + GENEA (300) + spacer (200) + GENEB (300) + tail (100), and an index.
fn fixture() -> (TempDir, PathBuf) {
    let dir = TempDir::new().unwrap();
    let seq = format!(
        "{}{}{}{}{}",
        gen_seq(11, 100),
        gen_seq(12, 300),
        gen_seq(13, 200),
        gen_seq(14, 300),
        gen_seq(15, 100)
    );
    let len = seq.len();
    let fasta = dir.path().join("ref.fa");
    std::fs::write(&fasta, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();
    let gtf = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let index = dir.path().join("idx.duckdb");
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--output",
        index.to_str().unwrap(),
    ]);
    (dir, index)
}

/// An unaligned BAM (no @SQ) holding one unmapped read: GENEA's last 60 bases then GENEB's first 60.
fn write_ubam(dir: &Path) -> PathBuf {
    use rust_htslib::bam;
    let mut header = bam::Header::new();
    let mut hd = bam::header::HeaderRecord::new(b"HD");
    hd.push_tag(b"VN", "1.6").push_tag(b"SO", "unsorted");
    header.push_record(&hd);
    let mut rg = bam::header::HeaderRecord::new(b"RG");
    rg.push_tag(b"ID", "rg1").push_tag(b"SM", "S1");
    header.push_record(&rg);
    let path = dir.join("in.ubam.bam");
    let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
    let span = format!(
        "{}{}",
        &gen_seq(12, 300)[240..300],
        &gen_seq(14, 300)[0..60]
    );
    let qual = vec![30u8; span.len()];
    let mut rec = bam::Record::new();
    rec.set(b"frag0", None, span.as_bytes(), &qual);
    rec.set_tid(-1);
    rec.set_pos(-1);
    rec.set_mtid(-1);
    rec.set_mpos(-1);
    rec.set_flags(4);
    w.write(&rec).unwrap();
    path
}

fn n_records(p: &Path) -> usize {
    use rust_htslib::bam::Read;
    let mut r = rust_htslib::bam::Reader::from_path(p).unwrap();
    r.records().count()
}

#[test]
fn an_unaligned_bam_yields_its_matching_reads() {
    let (dir, index) = fixture();
    let ubam = write_ubam(dir.path());
    for extra in [&[][..], &["--min-mapq", "20"][..]] {
        let out = dir.path().join(format!("out{}.bam", extra.len()));
        let mut args = vec![
            "extract-gene",
            "--bam",
            ubam.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--gene",
            "GENEA",
            "--output",
            out.to_str().unwrap(),
        ];
        args.extend_from_slice(extra);
        assert_kintsugi_success(&args);
        assert_eq!(
            n_records(&out),
            1,
            "the unmapped junction read carries GENEA k-mers ({extra:?})"
        );
    }
}
