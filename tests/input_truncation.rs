//! A sequencing input that lost its tail is refused, in every command that reads one.
//!
//! htslib's BAM writer ends each BGZF block at a record boundary, so a BAM cut at a block
//! boundary is a shorter BAM that decodes cleanly: without a check, every pass reads the same
//! prefix and the run exits 0 with the molecules in the lost blocks missing from every output.
//! The format's end-of-file marker (the 28-byte empty BGZF block; the CRAM end-of-file container)
//! is what tells the two apart. These tests cut real files at a block boundary and at the marker
//! itself and assert a refusal that names the file, with nothing written; and that the intact file
//! of each command is not refused.

#[allow(dead_code)]
mod common;

use common::{run_fusions, run_kintsugi};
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

struct Fx {
    dir: TempDir,
    fa: PathBuf,
    gtf: PathBuf,
    index: PathBuf,
    bam: PathBuf,
    junction: String,
}

/// Two genes on chr1, junction reads (last 60 bp of A + first 60 bp of B) written LAST after
/// enough filler to span several BGZF blocks, so a cut at the last block boundary removes them.
fn fixture() -> Fx {
    use rust_htslib::bam;
    let dir = TempDir::new().unwrap();
    let lead = gen_seq(11, 100);
    let gene_a = gen_seq(12, 300);
    let mid = gen_seq(13, 200);
    let gene_b = gen_seq(14, 300);
    let tail = gen_seq(15, 100);
    let seq = format!("{lead}{gene_a}{mid}{gene_b}{tail}");
    let len = seq.len();
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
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
    let junction = format!("{}{}", &gene_a[240..300], &gene_b[0..60]);

    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", len as i64);
    header.push_record(&sq);
    let bam_path = dir.path().join("reads.bam");
    {
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let mut put = |name: &str, s: &str| {
            let mut rec = bam::record::Record::new();
            rec.set(name.as_bytes(), None, s.as_bytes(), &vec![30u8; s.len()]);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(4);
            w.write(&rec).unwrap();
        };
        for i in 0..3000u64 {
            put(&format!("filler{i}"), &gen_seq(1000 + i, 150));
        }
        for i in 0..6 {
            put(&format!("frag{i}"), &junction);
        }
    }
    let index = dir.path().join("idx.duckdb");
    let out = run_kintsugi(&[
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
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    Fx {
        dir,
        fa,
        gtf,
        index,
        bam: bam_path,
        junction,
    }
}

/// Offsets of every BGZF block in `bytes` (BSIZE at bytes 16-17 of each block header).
fn bgzf_blocks(bytes: &[u8]) -> Vec<usize> {
    let mut at = 0;
    let mut out = Vec::new();
    while at + 18 <= bytes.len() {
        assert_eq!(
            &bytes[at..at + 4],
            &[0x1f, 0x8b, 0x08, 0x04],
            "BGZF header at {at}"
        );
        out.push(at);
        at += u16::from_le_bytes([bytes[at + 16], bytes[at + 17]]) as usize + 1;
    }
    out
}

/// The two truncations of `src`: cut at the start of its last DATA block (whole records lost,
/// the file still decodes cleanly), and only the 28-byte end-of-file block removed.
fn truncations(src: &Path, dir: &Path, stem: &str) -> [PathBuf; 2] {
    let bytes = std::fs::read(src).unwrap();
    let blocks = bgzf_blocks(&bytes);
    assert!(
        blocks.len() >= 4,
        "fixture must span several blocks, got {}",
        blocks.len()
    );
    let last_data = blocks[blocks.len() - 2];
    let at_block = dir.join(format!("{stem}.cut_at_block.bam"));
    std::fs::write(&at_block, &bytes[..last_data]).unwrap();
    let no_eof = dir.join(format!("{stem}.no_eof.bam"));
    std::fs::write(&no_eof, &bytes[..bytes.len() - 28]).unwrap();
    [at_block, no_eof]
}

fn stderr(out: &std::process::Output) -> String {
    String::from_utf8_lossy(&out.stderr).into_owned()
}

fn assert_refused(out: &std::process::Output, file: &Path) {
    let e = stderr(out);
    assert!(!out.status.success(), "a truncated input must fail the run");
    assert!(
        e.contains("is truncated") && e.contains(&*file.to_string_lossy()),
        "the refusal must name the file and say it is truncated:\n{e}"
    );
}

fn fusions_run(fx: &Fx, input: &[&str], out_dir: &Path) -> std::process::Output {
    std::fs::create_dir_all(out_dir).unwrap();
    let mut args: Vec<String> = input.iter().map(|s| s.to_string()).collect();
    for (flag, file) in [
        ("--output", "calls.parquet"),
        ("--tsv-output", "calls.tsv"),
        ("--fusion-contigs-output", "contigs.fa"),
    ] {
        args.push(flag.into());
        args.push(out_dir.join(file).to_string_lossy().into_owned());
    }
    args.extend(
        [
            "--index",
            fx.index.to_str().unwrap(),
            "--sample-id",
            "S1",
            "--min-supporting-fragments",
            "1",
            "--min-kmer-hits",
            "1",
        ]
        .iter()
        .map(|s| s.to_string()),
    );
    run_fusions(&args.iter().map(String::as_str).collect::<Vec<_>>())
}

#[test]
fn fusions_refuses_a_bam_cut_at_a_block_boundary_and_reads_the_intact_one() {
    let fx = fixture();
    let ok_dir = fx.dir.path().join("ok");
    let ok = fusions_run(&fx, &["--bam", fx.bam.to_str().unwrap()], &ok_dir);
    assert!(ok.status.success(), "{}", stderr(&ok));
    let tsv = std::fs::read_to_string(ok_dir.join("calls.tsv")).unwrap();
    assert!(
        tsv.contains("GENEA\tGENEB"),
        "intact input calls the fusion:\n{tsv}"
    );

    for (i, cut) in truncations(&fx.bam, fx.dir.path(), "reads")
        .iter()
        .enumerate()
    {
        let out_dir = fx.dir.path().join(format!("cut{i}"));
        let out = fusions_run(&fx, &["--bam", cut.to_str().unwrap()], &out_dir);
        assert_refused(&out, cut);
        assert_eq!(
            std::fs::read_dir(&out_dir).unwrap().count(),
            0,
            "nothing is written for a refused input"
        );
    }
}

#[test]
fn fusions_refuses_a_truncated_bgzipped_fastq() {
    let fx = fixture();
    use std::io::Write;
    let fq = fx.dir.path().join("r1.fastq.gz");
    {
        let mut w = rust_htslib::bgzf::Writer::from_path(&fq).unwrap();
        for i in 0..6 {
            let q = "I".repeat(fx.junction.len());
            write!(w, "@frag{i}\n{}\n+\n{q}\n", fx.junction).unwrap();
        }
    }
    let ok = fusions_run(
        &fx,
        &["--fastq", fq.to_str().unwrap()],
        &fx.dir.path().join("ok"),
    );
    assert!(ok.status.success(), "{}", stderr(&ok));
    let bytes = std::fs::read(&fq).unwrap();
    let cut = fx.dir.path().join("cut.fastq.gz");
    std::fs::write(&cut, &bytes[..bytes.len() - 28]).unwrap();
    let out_dir = fx.dir.path().join("cut");
    let out = fusions_run(&fx, &["--fastq", cut.to_str().unwrap()], &out_dir);
    assert_refused(&out, &cut);
    assert_eq!(std::fs::read_dir(&out_dir).unwrap().count(), 0);
}

/// A bgzipped FASTQ whose blocks end on record boundaries (as `samtools fastq` writes them), cut
/// at the start of its last data block: what is left decodes as a clean, shorter FASTQ, so
/// without the check the run exits 0 with the fusion's reads missing. It is refused, naming the
/// file, with nothing written.
#[test]
fn fusions_refuses_a_bgzipped_fastq_cut_at_a_record_aligned_block() {
    let fx = fixture();
    use std::io::Write;
    let fq = fx.dir.path().join("aligned.fastq.gz");
    {
        let mut w = rust_htslib::bgzf::Writer::from_path(&fq).unwrap();
        for i in 0..4u64 {
            let s = gen_seq(5000 + i, 150);
            write!(w, "@filler{i}\n{s}\n+\n{}\n", "I".repeat(150)).unwrap();
            // End the block here, on a record boundary.
            w.flush().unwrap();
        }
        for i in 0..6 {
            let q = "I".repeat(fx.junction.len());
            write!(w, "@frag{i}\n{}\n+\n{q}\n", fx.junction).unwrap();
        }
    }
    let bytes = std::fs::read(&fq).unwrap();
    let blocks = bgzf_blocks(&bytes);
    // Four filler blocks, the fusion's block, the end-of-file block.
    assert!(blocks.len() >= 6, "only {} BGZF blocks", blocks.len());
    assert_eq!(bytes.len() - blocks[blocks.len() - 1], 28);
    let ok = fusions_run(
        &fx,
        &["--fastq", fq.to_str().unwrap()],
        &fx.dir.path().join("ok_aligned"),
    );
    assert!(ok.status.success(), "{}", stderr(&ok));
    let cut = fx.dir.path().join("aligned_cut.fastq.gz");
    std::fs::write(&cut, &bytes[..blocks[blocks.len() - 2]]).unwrap();
    let out_dir = fx.dir.path().join("aligned_cut");
    let out = fusions_run(&fx, &["--fastq", cut.to_str().unwrap()], &out_dir);
    assert_refused(&out, &cut);
    assert_eq!(std::fs::read_dir(&out_dir).unwrap().count(), 0);
}

#[test]
fn fusions_refuses_a_cram_without_its_eof_container() {
    use rust_htslib::bam::{self, Read};
    let fx = fixture();
    let cram = fx.dir.path().join("reads.cram");
    {
        let r = bam::Reader::from_path(&fx.bam).unwrap();
        let header = bam::Header::from_template(r.header());
        let mut w = bam::Writer::from_path(&cram, &header, bam::Format::Cram).unwrap();
        w.set_reference(&fx.fa).unwrap();
        let mut r = bam::Reader::from_path(&fx.bam).unwrap();
        for rec in r.records() {
            w.write(&rec.unwrap()).unwrap();
        }
    }
    let input = |p: &Path| {
        vec![
            "--bam".to_string(),
            p.to_string_lossy().into_owned(),
            "--reference".to_string(),
            fx.fa.to_string_lossy().into_owned(),
        ]
    };
    let ok_args = input(&cram);
    let ok = fusions_run(
        &fx,
        &ok_args.iter().map(String::as_str).collect::<Vec<_>>(),
        &fx.dir.path().join("ok"),
    );
    assert!(ok.status.success(), "{}", stderr(&ok));
    let bytes = std::fs::read(&cram).unwrap();
    let cut = fx.dir.path().join("cut.cram");
    std::fs::write(&cut, &bytes[..bytes.len() - 38]).unwrap();
    let cut_args = input(&cut);
    let out = fusions_run(
        &fx,
        &cut_args.iter().map(String::as_str).collect::<Vec<_>>(),
        &fx.dir.path().join("cut"),
    );
    assert_refused(&out, &cut);
}

/// The other commands that read a BAM refuse the same cut, before reading anything else; the
/// intact file is never refused (some of these runs fail later for want of their other inputs,
/// which is not what is under test, so only the absence of the refusal is asserted for them).
#[test]
fn every_other_reader_of_a_bam_refuses_the_cut() {
    let fx = fixture();
    let [cut, no_eof] = truncations(&fx.bam, fx.dir.path(), "reads");
    let d = fx.dir.path();
    let missing = d.join("absent.tsv");
    let cmd = |bam: &Path| -> Vec<Vec<String>> {
        let b = bam.to_string_lossy().into_owned();
        let s = |x: &str| x.to_string();
        let p = |x: &Path| x.to_string_lossy().into_owned();
        vec![
            vec![
                s("genotype"),
                s("--novel"),
                p(&missing),
                s("--junctions"),
                p(&missing),
                s("--bam"),
                b.clone(),
                s("--output"),
                p(&d.join("g.tsv")),
            ],
            vec![
                s("extract-gene"),
                s("--bam"),
                b.clone(),
                s("--index"),
                p(&fx.index),
                s("--gene"),
                s("GENEA"),
                s("--output"),
                p(&d.join("x.bam")),
            ],
            vec![
                s("diagnose-fusion"),
                s("--reads"),
                b.clone(),
                s("--index"),
                p(&fx.index),
                s("--gene-a"),
                s("GENEA"),
                s("--gene-b"),
                s("GENEB"),
                s("--output"),
                p(&d.join("diag.tsv")),
            ],
            vec![
                s("experimental"),
                s("sv"),
                s("--bam"),
                b,
                s("--index"),
                p(&fx.index),
                s("--reference"),
                p(&fx.fa),
                s("--gene-annotation"),
                p(&fx.gtf),
                s("--sample-id"),
                s("S1"),
                s("--output"),
                p(&d.join("sv.tsv")),
            ],
        ]
    };
    for args in cmd(&fx.bam) {
        let out = run_kintsugi(&args.iter().map(String::as_str).collect::<Vec<_>>());
        assert!(
            !stderr(&out).contains("is truncated"),
            "{} refused the intact BAM:\n{}",
            args[0],
            stderr(&out)
        );
    }
    for bad in [&cut, &no_eof] {
        for args in cmd(bad) {
            let out = run_kintsugi(&args.iter().map(String::as_str).collect::<Vec<_>>());
            assert_refused(&out, bad);
        }
    }
}
