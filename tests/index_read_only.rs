//! The fusion index is an input: every command opens it read-only (audit 7 C7-084).
//!
//! *Change after v0.1.27:* `fusions` and the diagnostic commands opened it read-write, so a
//! read-only index (a deployment's locked copy) was refused, a mistyped `--index` given to
//! a diagnostic command created an empty DuckDB file before being refused, and two runs on one
//! index conflicted on DuckDB's write lock (which is why runners copied the index once per process).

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

/// chr1 = lead (100) + GENEA (300) + spacer (200) + GENEB (300) + tail (100), its `.fai`, a GTF
/// and a fusion index over the two genes; returns (dir, index, chr1 length).
fn fixture() -> (TempDir, PathBuf, usize) {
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
    (dir, index, len)
}

/// A BAM over chr1 holding one mapped junction read (GENEA's last 60 bases then GENEB's first 60).
fn write_bam(dir: &Path, len: usize) -> PathBuf {
    use rust_htslib::bam;
    let mut header = bam::Header::new();
    let mut hd = bam::header::HeaderRecord::new(b"HD");
    hd.push_tag(b"VN", "1.6").push_tag(b"SO", "unsorted");
    header.push_record(&hd);
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1").push_tag(b"LN", len as i64);
    header.push_record(&sq);
    let path = dir.join("in.bam");
    let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
    let span = format!(
        "{}{}",
        &gen_seq(12, 300)[240..300],
        &gen_seq(14, 300)[0..60]
    );
    let qual = vec![30u8; span.len()];
    let cigar = bam::record::CigarString(vec![bam::record::Cigar::Match(span.len() as u32)]);
    let mut rec = bam::Record::new();
    rec.set(b"frag0", Some(&cigar), span.as_bytes(), &qual);
    rec.set_tid(0);
    rec.set_pos(340);
    rec.set_mapq(60);
    rec.set_flags(0);
    w.write(&rec).unwrap();
    path
}

fn make_read_only(p: &Path) {
    let mut perm = std::fs::metadata(p).unwrap().permissions();
    perm.set_readonly(true);
    std::fs::set_permissions(p, perm).unwrap();
}

/// A k-mer of GENEA, for the diagnostic lookup.
fn genea_kmer() -> String {
    gen_seq(12, 300)[100..123].to_string()
}

/// `fusions` with a path that names no file refuses it, and leaves no file behind. (`fusions`
/// already checked its input paths before opening the index; this pins that it still does.)
#[test]
fn fusions_refuses_a_missing_index_without_creating_it() {
    let (dir, _index, len) = fixture();
    let bam = write_bam(dir.path(), len);
    let missing = dir.path().join("mistyped_idx.duckdb");
    let out = dir.path().join("out.parquet");
    let o = run_fusions(&[
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        missing.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--sample-id",
        "S1",
    ]);
    assert!(!o.status.success(), "a missing index must be refused");
    assert!(
        !missing.exists(),
        "refusing a missing index must not create it: {}",
        String::from_utf8_lossy(&o.stderr)
    );
}

/// The diagnostic commands open the index through one helper, which created an empty DuckDB at a
/// mistyped path before refusing it for having no `meta` table.
#[test]
fn lookup_kmer_refuses_a_missing_index_without_creating_it() {
    let (dir, _index, _len) = fixture();
    let missing = dir.path().join("mistyped_idx.duckdb");
    let o = run_kintsugi(&[
        "lookup-kmer",
        "--index",
        missing.to_str().unwrap(),
        "--kmer",
        &genea_kmer(),
    ]);
    assert!(!o.status.success(), "a missing index must be refused");
    assert!(
        !missing.exists(),
        "refusing a missing index must not create it"
    );
}

/// A read-only index file is a valid input to every command that reads it.
#[test]
fn a_read_only_index_is_accepted() {
    let (dir, index, len) = fixture();
    make_read_only(&index);
    let o = run_kintsugi(&[
        "lookup-kmer",
        "--index",
        index.to_str().unwrap(),
        "--kmer",
        &genea_kmer(),
    ]);
    assert!(
        o.status.success(),
        "lookup-kmer on a read-only index: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(String::from_utf8_lossy(&o.stdout).contains("GENEA"));

    let bam = write_bam(dir.path(), len);
    let out = dir.path().join("out.parquet");
    assert_fusions_success(&[
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--sample-id",
        "S1",
    ]);
}

/// Two runs hold one index open at the same time: read-only opens share it.
#[test]
fn two_runs_can_read_one_index_at_once() {
    let (dir, index, len) = fixture();
    let bam = write_bam(dir.path(), len);
    let bin = env!("CARGO_BIN_EXE_kintsugi");
    let spawn = |tag: &str| {
        let out = dir.path().join(format!("{tag}.parquet"));
        std::process::Command::new(bin)
            .args(fusions_args(&[
                "--bam",
                bam.to_str().unwrap(),
                "--index",
                index.to_str().unwrap(),
                "--output",
                out.to_str().unwrap(),
                "--sample-id",
                "S1",
            ]))
            .output()
            .unwrap()
    };
    let (a, b) = std::thread::scope(|s| {
        let a = s.spawn(|| spawn("a"));
        let b = s.spawn(|| spawn("b"));
        (a.join().unwrap(), b.join().unwrap())
    });
    for (tag, o) in [("a", a), ("b", b)] {
        assert!(
            o.status.success(),
            "run {tag}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
    }
}
