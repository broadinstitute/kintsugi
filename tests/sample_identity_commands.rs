//! `genotype` and `extract-gene` name their sample by the same rules as `fusions` (audit 7 C7-086).
//!
//! *Change after v0.1.27:* the sample-identity rules (`--sample-id` must be one field; without it,
//! the BAM header's one `@RG SM`, and a header naming several samples is refused) applied to
//! `fusions` only. `genotype` accepted any `--sample-id` and otherwise named the sample after the
//! BAM's file stem (a renamed file relabelled every row); `extract-gene` accepted any
//! `--sample-id` and otherwise took the first `@RG SM` it found.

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

/// A BAM over chr1 (`len` bases) whose header's read groups name `samples`, holding one mapped
/// read of `seq` at `pos`.
fn write_bam(path: &Path, len: usize, samples: &[&str], seq: &str, pos: i64) {
    let mut header = bam::Header::new();
    let mut hd = bam::header::HeaderRecord::new(b"HD");
    hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
    header.push_record(&hd);
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1").push_tag(b"LN", len as i64);
    header.push_record(&sq);
    for (i, sm) in samples.iter().enumerate() {
        let mut rg = bam::header::HeaderRecord::new(b"RG");
        rg.push_tag(b"ID", format!("rg{i}")).push_tag(b"SM", *sm);
        header.push_record(&rg);
    }
    let mut w = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
    let cigar = bam::record::CigarString(vec![bam::record::Cigar::Match(seq.len() as u32)]);
    let mut rec = bam::Record::new();
    rec.set(b"r0", Some(&cigar), seq.as_bytes(), &vec![30u8; seq.len()]);
    rec.set_tid(0);
    rec.set_pos(pos);
    rec.set_mapq(60);
    rec.set_mtid(-1);
    rec.set_mpos(-1);
    rec.set_flags(0);
    w.write(&rec).unwrap();
}

// ─── genotype ─────────────────────────────────────────────────────────────────────────────────

/// A diagnostic's novel run and junction row for a GENEA::GENEB junction on a 1.6 kb chr1.
struct Gt {
    dir: TempDir,
    novel: PathBuf,
    junctions: PathBuf,
    genome: String,
}

fn genotype_fixture() -> Gt {
    let dir = TempDir::new().unwrap();
    let genome = format!(
        "{}{}{}{}{}",
        gen_seq(61, 100),
        gen_seq(62, 600),
        gen_seq(63, 200),
        gen_seq(64, 600),
        gen_seq(65, 100)
    );
    let (bp_a, bp_b) = (700usize, 900usize);
    let run = format!("{}{}", &genome[bp_a - 20..bp_a], &genome[bp_b..bp_b + 20]);
    let novel = dir.path().join("dx.novel.tsv");
    std::fs::write(
        &novel,
        format!(
            "sample_id\tgene_a\tgene_b\tcontig\trole\tcontig_filter\toffset\tn_kmers\tseq\n\
             DX\tGENEA\tGENEB\t0\tjunction\tPASS\t20\t18\t{run}\n"
        ),
    )
    .unwrap();
    let junctions = dir.path().join("dx.junctions.tsv");
    std::fs::write(
        &junctions,
        format!(
            "sample_id\tgene_a\tgene_b\tchrom_a\tbreakpoint_a\tchrom_b\tbreakpoint_b\tisoform\t\
             n_isoforms\tcontig_idx\tcontig_len\tjunction_offset\tn_spanning\tn_contigs_merged\t\
             supporting_fragments\tpair_filter\tjunction_filter\tjunction_pass\tbp_a_modal_n\tbp_b_modal_n\tjunction_interval\n\
             DX\tGENEA\tGENEB\tchr1\t{bp_a}\tchr1\t{bp_b}\t0\t1\t0\t80\t40\t9\t1\t9\tPASS\tPASS\ttrue\t9\t9\t39-40\n"
        ),
    )
    .unwrap();
    Gt {
        dir,
        novel,
        junctions,
        genome,
    }
}

fn run_genotype(
    fx: &Gt,
    input: &[&str],
    extra: &[&str],
    tag: &str,
) -> (std::process::Output, PathBuf) {
    let out = fx.dir.path().join(format!("{tag}.tsv"));
    let mut args = vec![
        "genotype",
        "--novel",
        fx.novel.to_str().unwrap(),
        "--junctions",
        fx.junctions.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ];
    args.extend_from_slice(input);
    args.extend_from_slice(extra);
    (run_kintsugi(&args), out)
}

/// The sample_id column of a genotype TSV's rows.
fn row_samples(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("sample_id"))
        .map(|l| l.split('\t').next().unwrap().to_string())
        .collect()
}

#[test]
fn genotype_names_the_sample_by_its_read_group_not_its_file_name() {
    let fx = genotype_fixture();
    let bam = fx.dir.path().join("renamed.bam");
    write_bam(&bam, fx.genome.len(), &["S1"], &fx.genome[100..220], 100);
    let (o, out) = run_genotype(&fx, &["--bam", bam.to_str().unwrap()], &[], "t");
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let samples = row_samples(&out);
    assert!(!samples.is_empty());
    assert!(samples.iter().all(|s| s == "S1"), "{samples:?}");
}

#[test]
fn genotype_refuses_a_header_naming_two_samples_without_sample_id() {
    let fx = genotype_fixture();
    let bam = fx.dir.path().join("two.bam");
    write_bam(
        &bam,
        fx.genome.len(),
        &["S1", "S2"],
        &fx.genome[100..220],
        100,
    );
    let (o, out) = run_genotype(&fx, &["--bam", bam.to_str().unwrap()], &[], "t");
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(!o.status.success(), "{err}");
    assert!(err.contains("S1") && err.contains("S2"), "{err}");
    assert!(!out.exists());
}

#[test]
fn genotype_refuses_a_sample_id_that_would_break_its_outputs() {
    let fx = genotype_fixture();
    let bam = fx.dir.path().join("in.bam");
    write_bam(&bam, fx.genome.len(), &["S1"], &fx.genome[100..220], 100);
    let (o, out) = run_genotype(
        &fx,
        &["--bam", bam.to_str().unwrap()],
        &["--sample-id", "S1\tX"],
        "t",
    );
    assert_eq!(
        o.status.code(),
        Some(2),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(!out.exists());
}

#[test]
fn genotype_fastq_input_needs_a_sample_id() {
    let fx = genotype_fixture();
    let fq = fx.dir.path().join("r.fq");
    let read = &fx.genome[100..220];
    std::fs::write(&fq, format!("@r1\n{read}\n+\n{}\n", "I".repeat(read.len()))).unwrap();
    let (o, out) = run_genotype(&fx, &["--fastq", fq.to_str().unwrap()], &[], "t");
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(!o.status.success(), "{err}");
    assert!(err.contains("--sample-id"), "{err}");
    assert!(!out.exists());
}

// ─── extract-gene ─────────────────────────────────────────────────────────────────────────────

/// chr1 = lead (100) + GENEA (300) + spacer (200) + GENEB (300) + tail (100), and an index.
fn index_fixture() -> (TempDir, PathBuf, String) {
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
    (dir, index, seq)
}

fn run_extract(
    dir: &Path,
    index: &Path,
    bam: &Path,
    extra: &[&str],
) -> (std::process::Output, PathBuf) {
    let out = dir.join("out.bam");
    let mut args = vec![
        "extract-gene",
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--gene",
        "GENEA",
        "--output",
        out.to_str().unwrap(),
    ];
    args.extend_from_slice(extra);
    (run_kintsugi(&args), out)
}

#[test]
fn extract_gene_refuses_a_header_naming_two_samples_without_sample_id() {
    let (dir, index, seq) = index_fixture();
    let bam = dir.path().join("two.bam");
    write_bam(&bam, seq.len(), &["S1", "S2"], &seq[150..270], 150);
    let (o, out) = run_extract(dir.path(), &index, &bam, &[]);
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(!o.status.success(), "it used to take the first: {err}");
    assert!(err.contains("S1") && err.contains("S2"), "{err}");
    assert!(!out.exists());
}

#[test]
fn extract_gene_refuses_a_sample_id_that_would_break_its_outputs() {
    let (dir, index, seq) = index_fixture();
    let bam = dir.path().join("in.bam");
    write_bam(&bam, seq.len(), &["S1"], &seq[150..270], 150);
    let (o, out) = run_extract(dir.path(), &index, &bam, &["--sample-id", "S1\nX"]);
    assert_eq!(
        o.status.code(),
        Some(2),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(!out.exists());
}

/// `genotype --kmer-size` must be the k the diagnostic run used, and a k-mer is at most 31
/// bases (docs audit §6.2). A value above 31 stopped the run with a panic, and a wrong k in range
/// derived a different signature without a word. Now clap refuses 0 and 32, and a k the
/// novel-runs TSV contradicts (each row's `seq` length minus `n_kmers` plus one) is refused at
/// startup, naming both.
#[test]
fn genotype_refuses_a_kmer_size_out_of_range_or_unlike_its_inputs() {
    let fx = genotype_fixture();
    let bam = fx.dir.path().join("k.bam");
    write_bam(&bam, fx.genome.len(), &["S1"], &fx.genome[100..220], 100);
    for bad in ["0", "32"] {
        let (o, _) = run_genotype(
            &fx,
            &["--bam", bam.to_str().unwrap()],
            &["--kmer-size", bad],
            &format!("k{bad}"),
        );
        let err = String::from_utf8_lossy(&o.stderr);
        assert_eq!(
            o.status.code(),
            Some(2),
            "a usage error, not a panic: {err}"
        );
        assert!(err.contains("--kmer-size"), "{err}");
        assert!(!err.contains("panicked"), "{err}");
    }
    let (o, _) = run_genotype(
        &fx,
        &["--bam", bam.to_str().unwrap()],
        &["--kmer-size", "21"],
        "k21",
    );
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        !o.status.success(),
        "k 21 against a k-23 novel-runs TSV: {err}"
    );
    assert!(
        err.contains("--kmer-size 21") && err.contains("k = 23"),
        "{err}"
    );
    // The right k runs.
    let (o, _) = run_genotype(
        &fx,
        &["--bam", bam.to_str().unwrap()],
        &["--kmer-size", "23"],
        "k23",
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
}
