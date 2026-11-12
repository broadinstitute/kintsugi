//! A VCF run whose positions sidecar can place a tail on a chromosome `--reference` lacks is
//! refused at startup (audit 7 C7-073).
//!
//! *Change after v0.1.27:* the identity check accepts a sidecar that shares chromosomes with
//! `--reference` (a full-genome sidecar beside a panel-only reference passes). A tail placed on a
//! chromosome outside the reference then reached the VCF writer, which needs that chromosome's
//! reference base and stopped the run after every other output was written, discarding the
//! staged evidence BAM. With `--vcf-output` the sidecar's chromosomes must all be in
//! `--reference`, checked in a second, before any work.
#[allow(dead_code)]
mod common;
use common::*;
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

fn write_fasta(path: &Path, contigs: &[(&str, &str)]) {
    let mut body = String::new();
    let mut fai = String::new();
    for (name, seq) in contigs {
        let hdr = format!(">{name}\n");
        let offset = body.len() + hdr.len();
        body.push_str(&hdr);
        body.push_str(seq);
        body.push('\n');
        fai.push_str(&format!(
            "{name}\t{}\t{offset}\t{}\t{}\n",
            seq.len(),
            seq.len(),
            seq.len() + 1
        ));
    }
    std::fs::write(path, body).unwrap();
    std::fs::write(format!("{}.fai", path.display()), fai).unwrap();
}

struct Fx {
    dir: TempDir,
    panel: PathBuf,
    index: PathBuf,
    filter: PathBuf,
    full_sidecar: PathBuf,
    unplaced_sidecar: PathBuf,
    bam: PathBuf,
}

/// chr1 carries GENEA and GENEB; the "full" genome adds chr2. The reference, index and filter are
/// built from chr1 alone; the positions sidecar from chr1 + chr2.
fn fixture() -> Fx {
    let dir = TempDir::new().unwrap();
    let d = dir.path();
    let (gene_a, gene_b) = (gen_seq(101, 300), gen_seq(103, 300));
    let chr1 = format!(
        "{}{gene_a}{}{gene_b}{}",
        gen_seq(107, 100),
        gen_seq(109, 1000),
        gen_seq(111, 100)
    );
    let chr2 = gen_seq(113, 2000);
    let panel = d.join("panel.fa");
    write_fasta(&panel, &[("chr1", &chr1)]);
    let full = d.join("full.fa");
    write_fasta(&full, &[("chr1", &chr1), ("chr2", &chr2)]);
    // chr1 and an unplaced contig: the sidecar's source FASTA lists it, but the sidecar keeps only
    // nuclear primary contigs, so no tail can be placed on it.
    let unplaced = d.join("unplaced.fa");
    write_fasta(&unplaced, &[("chr1", &chr1), ("chrUn_KI270000v1", &chr2)]);
    let gtf = d.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t1401\t1700\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let index = d.join("idx.duckdb");
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        panel.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--output",
        index.to_str().unwrap(),
    ]);
    let filter = d.join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        panel.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    let full_sidecar = d.join("full.positions.duckdb");
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        full.to_str().unwrap(),
        "--output",
        full_sidecar.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);
    let unplaced_sidecar = d.join("unplaced.positions.duckdb");
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        unplaced.to_str().unwrap(),
        "--output",
        unplaced_sidecar.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);
    let bam_path = d.join("reads.bam");
    {
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", chr1.len() as i64);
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
        panel,
        index,
        filter,
        full_sidecar,
        unplaced_sidecar,
        bam: bam_path,
    }
}

fn run(fx: &Fx, extra: &[&str]) -> (std::process::Output, PathBuf) {
    run_with(fx, &fx.full_sidecar, extra)
}

fn run_with(fx: &Fx, sidecar: &Path, extra: &[&str]) -> (std::process::Output, PathBuf) {
    let out = fx.dir.path().join("calls.parquet");
    let reads = fx.dir.path().join("evidence.bam");
    let mut args = vec![
        "--bam",
        fx.bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--reference",
        fx.panel.to_str().unwrap(),
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        sidecar.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--reads-output",
        reads.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--seed-novel-first",
        "true",
        "--marker-metrics",
        "true",
        "--marker-support",
        "true",
    ];
    args.extend_from_slice(extra);
    (run_fusions(&args), out)
}

#[test]
fn a_vcf_run_refuses_a_sidecar_placing_on_a_chromosome_the_reference_lacks() {
    let fx = fixture();
    let vcf = fx.dir.path().join("calls.vcf");
    let (o, out) = run(&fx, &["--vcf-output", vcf.to_str().unwrap()]);
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(!o.status.success(), "{err}");
    assert!(
        err.contains("chr2") && err.contains("--vcf-output") && err.contains("--reference"),
        "{err}"
    );
    assert!(
        !out.exists() && !vcf.exists(),
        "refused before any output: {err}"
    );
}

/// The check reads the chromosomes the sidecar can place on (its nuclear primary contigs), not
/// every contig of the FASTA it was built from (fix review F4-1): a sidecar built from a FASTA with
/// an unplaced contig, beside a --reference without it, places nothing there and must run.
#[test]
fn a_vcf_run_accepts_a_sidecar_whose_extra_contigs_it_cannot_place_on() {
    let fx = fixture();
    let vcf = fx.dir.path().join("calls.vcf");
    let (o, out) = run_with(
        &fx,
        &fx.unplaced_sidecar,
        &["--vcf-output", vcf.to_str().unwrap()],
    );
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(o.status.success(), "{err}");
    assert!(out.exists() && vcf.exists(), "{err}");
}
