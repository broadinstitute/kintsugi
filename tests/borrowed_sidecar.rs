//! Audit 7 D4-2: the named-tail certificate scans the reference's nuclear primary contigs
//! (chr1-22, X, Y or 1-22, X, Y). A reference with none of them (contigs named by accession or
//! scaffold) gives it nothing to scan, and an empty scan used to PASS every tail it had to
//! search for. The positions-sidecar builder already refuses such a genome; the way around it was
//! a sidecar built from a differently named FASTA, which the identity check only warned about.
//!
//! Now: breakend naming refuses a reference without primary contigs at startup, and an input
//! that shares no contig name with the others (the positions sidecar with anything, or any
//! artifact with `--reference`) is refused like a naming mismatch. Synthetic sequence throughout.
#[allow(dead_code)]
mod common;
use common::assert_kintsugi_success;
use rust_htslib::bam;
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

fn write_fasta(path: &Path, name: &str, seq: &str) {
    std::fs::write(path, format!(">{name}\n{seq}\n")).unwrap();
    std::fs::write(
        format!("{}.fai", path.display()),
        format!(
            "{name}\t{}\t{}\t{}\t{}\n",
            seq.len(),
            name.len() + 2,
            seq.len(),
            seq.len() + 1
        ),
    )
    .unwrap();
}

/// One genome under a scaffold name: its FASTA, index, filter, a BAM of junction reads, and a
/// positions sidecar BORROWED from the same bases under the name `chr1`.
struct Fx {
    dir: TempDir,
    fasta: PathBuf,
    index: PathBuf,
    filter: PathBuf,
    borrowed: PathBuf,
    bam: PathBuf,
}

fn fixture() -> Fx {
    let dir = TempDir::new().unwrap();
    let d = dir.path();
    let (gene_a, gene_b) = (gen_seq(101, 300), gen_seq(103, 300));
    let genome = format!(
        "{}{gene_a}{}{gene_b}{}",
        gen_seq(107, 100),
        gen_seq(109, 1000),
        gen_seq(111, 100)
    );
    let fasta = d.join("scaffold.fa");
    write_fasta(&fasta, "scaffold_1", &genome);
    let chr_named = d.join("chr_named.fa");
    write_fasta(&chr_named, "chr1", &genome);
    let gtf = d.join("genes.gtf");
    std::fs::write(
        &gtf,
        "scaffold_1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         scaffold_1\tt\tgene\t1401\t1700\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let index = d.join("idx.duckdb");
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--output",
        index.to_str().unwrap(),
    ]);
    let filter = d.join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    // The builder refuses the scaffold-named genome itself (pinned in reference_positions'
    // unit tests); the sidecar here is built from the chr-named copy.
    let borrowed = d.join("borrowed.positions.duckdb");
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        chr_named.to_str().unwrap(),
        "--output",
        borrowed.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);
    let bam_path = d.join("reads.bam");
    {
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "scaffold_1");
        sq.push_tag(b"LN", genome.len() as i64);
        header.push_record(&sq);
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let junction = format!("{}{}", &gene_a[180..300], &gene_b[0..100]);
        for i in 0..20 {
            let seq = &junction[i * 3..i * 3 + 150];
            let mut rec = bam::Record::new();
            rec.set(
                format!("m{i}").as_bytes(),
                None,
                seq.as_bytes(),
                &[30u8; 150],
            );
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(0x4);
            w.write(&rec).unwrap();
        }
    }
    Fx {
        dir,
        fasta,
        index,
        filter,
        borrowed,
        bam: bam_path,
    }
}

fn fusions(fx: &Fx, extra: &[&str]) -> (bool, String, PathBuf) {
    let out = fx.dir.path().join("calls.parquet");
    let mut args = vec![
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        fx.bam.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        fx.borrowed.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        out.to_str().unwrap(),
    ];
    args.extend_from_slice(extra);
    let o = common::run_kintsugi(&args);
    (
        o.status.success(),
        String::from_utf8_lossy(&o.stderr).into_owned(),
        out,
    )
}

/// Breakend naming on (the default with `--reference-kmers`): the scaffold-named reference has no
/// primary contig for the certificate to scan, so the run stops at startup, before the index.
#[test]
fn naming_refuses_a_reference_without_primary_contigs_at_startup() {
    let fx = fixture();
    let (ok, err, out) = fusions(&fx, &[]);
    assert!(!ok, "must be refused:\n{err}");
    assert!(
        err.contains("has no primary contigs") && err.contains("certificate"),
        "the refusal says why:\n{err}"
    );
    assert!(!err.contains("loading fusion k-mer index"), "{err}");
    assert!(!out.exists());
}

/// With naming and chaining off the certificate never runs, but the borrowed sidecar still shares
/// no contig name with the index, the filter, `--reference` or the BAM: refused by the identity
/// check (it used to be a warning), before the index loads.
#[test]
fn a_borrowed_sidecar_sharing_no_contig_name_is_refused() {
    let fx = fixture();
    let (ok, err, out) = fusions(&fx, &["--breakend-names", "false", "--breakends", "false"]);
    assert!(!ok, "must be refused:\n{err}");
    assert!(
        err.contains("Error: the run's inputs share no contig name")
            && err.contains("reference positions sidecar"),
        "the identity check refuses the sidecar:\n{err}"
    );
    assert!(!err.contains("loading fusion k-mer index"), "{err}");
    assert!(!out.exists());
}
