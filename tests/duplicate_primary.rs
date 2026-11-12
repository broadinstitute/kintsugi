//! Audit 6 C6-047: several PRIMARY records under one read name for the same mate.
//!
//! The SAM specification requires exactly one primary line per read: a read's secondary (0x100)
//! and supplementary (0x800) lines are the aligner's other placements of it, and every other line
//! of a read name is its mate. Two primary read-1 records under one name are two reads that
//! upstream processing gave one name (lanes or files merged without unique read names, an input
//! concatenated with itself). Kintsugi groups a fragment's reads by name, so it would merge them
//! into one fragment and undercount support, which can turn a call at the floor. Among the
//! records it collects (every gene-assigned calling read of pass 1, and every calling read of a
//! candidate fragment) such a collision is an error by default, naming the read and the mate and
//! the upstream cause; `--allow-duplicate-primary-records` (off by default) restores the merge,
//! with a warning, and qc.json counts the records merged (`n_duplicate_primary_records`, always
//! written, 0 included: each record beyond the first under one name and mate counts once).
//!
//! The fixture: twenty molecules of one GENEA::GENEB junction, one read-1 record each at twenty
//! distinct starts. Synthetic sequence throughout.
#[allow(dead_code)]
mod common;
use common::assert_kintsugi_success;
use rust_htslib::bam;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

/// The opt-in flag.
const ALLOW: &str = "--allow-duplicate-primary-records";

fn fusion_gen_seq(seed: u64, n: usize) -> String {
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

/// GENEA and GENEB of the fixture genome (chr1:101-400 and chr1:1401-1700).
fn genes() -> (String, String) {
    (fusion_gen_seq(101, 300), fusion_gen_seq(103, 300))
}

/// The fixture genome, its gene annotation, fusion index, reference k-mer filter and reference
/// positions: (fasta, index, filter, positions).
fn reference(dir: &Path) -> (PathBuf, PathBuf, PathBuf, PathBuf) {
    let lead = fusion_gen_seq(107, 100);
    let (gene_a, gene_b) = genes();
    let mid = fusion_gen_seq(109, 1000);
    let tail = fusion_gen_seq(111, 100);
    let genome = format!("{lead}{gene_a}{mid}{gene_b}{tail}");
    let fa = dir.join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{genome}\n")).unwrap();
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!(
            "chr1\t{}\t6\t{}\t{}\n",
            genome.len(),
            genome.len(),
            genome.len() + 1
        ),
    )
    .unwrap();
    let gtf = dir.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t1401\t1700\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();

    let index = dir.join("idx.duckdb");
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fa.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--edit-distance-filter",
        "1",
        "--gene-padding",
        "150",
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
    let positions = dir.join("positions.duckdb");
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        fa.to_str().unwrap(),
        "--output",
        positions.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);
    (fa, index, filter, positions)
}

/// One record of the fixture: name, bases, extra SAM flags.
struct Read {
    name: String,
    seq: String,
    flags: u16,
}

/// Twenty molecules of the junction at twenty distinct starts, each one read-1 record
/// (paired, both ends unmapped, the mate absent: only read 1 is under test).
fn molecules() -> Vec<Read> {
    let (gene_a, gene_b) = genes();
    let junction = format!("{}{}", &gene_a[180..300], &gene_b[0..100]);
    (0..20)
        .map(|i| {
            let start = i * 3;
            Read {
                name: format!("m{i}"),
                seq: junction[start..start + 150].to_string(),
                flags: 0,
            }
        })
        .collect()
}

/// Read 1, paired, both ends unmapped.
const R1: u16 = 0x1 | 0x4 | 0x8 | 0x40;

fn write_bam(path: &Path, reads: &[Read]) {
    let genome_len = 100 + 300 + 1000 + 300 + 100;
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", genome_len as i64);
    header.push_record(&sq);
    let mut writer = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
    for r in reads {
        let mut rec = bam::record::Record::new();
        rec.set(
            r.name.as_bytes(),
            None,
            r.seq.as_bytes(),
            &vec![30u8; r.seq.len()],
        );
        rec.set_tid(-1);
        rec.set_pos(-1);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(R1 | r.flags);
        writer.write(&rec).unwrap();
    }
}

/// What one run left behind.
struct Run {
    ok: bool,
    log: String,
    qc: Option<serde_json::Value>,
    tsv: String,
    provenance: String,
}

/// `fusions` on `reads` at the defaults plus `extra`, writing under `<tag>.*`.
fn run(
    dir: &Path,
    (fa, index, filter, positions): &(PathBuf, PathBuf, PathBuf, PathBuf),
    reads: &[Read],
    tag: &str,
    extra: &[&str],
) -> Run {
    let bam = dir.join(format!("{tag}.bam"));
    write_bam(&bam, reads);
    let out = |ext: &str| {
        dir.join(format!("{tag}.{ext}"))
            .to_str()
            .unwrap()
            .to_string()
    };
    let (output, tsv, qc) = (out("parquet"), out("tsv"), out("qc.json"));
    let mut args = vec![
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        bam.to_str().unwrap(),
        "--reference",
        fa.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--reference-kmers",
        filter.to_str().unwrap(),
        "--reference-positions",
        positions.to_str().unwrap(),
        "--sample-id",
        "DUPPRI",
        "--output",
        &output,
        "--tsv-output",
        &tsv,
        "--fusion-qc-output",
        &qc,
    ];
    args.extend_from_slice(extra);
    let o = common::run_kintsugi(&args);
    let read =
        |ext: &str| std::fs::read_to_string(dir.join(format!("{tag}.{ext}"))).unwrap_or_default();
    let qc_text = read("qc.json");
    Run {
        ok: o.status.success(),
        log: format!(
            "{}\n{}",
            String::from_utf8_lossy(&o.stdout),
            String::from_utf8_lossy(&o.stderr)
        ),
        qc: (!qc_text.is_empty()).then(|| serde_json::from_str(&qc_text).unwrap()),
        tsv: read("tsv"),
        provenance: read("provenance.json"),
    }
}

/// The GENEA::GENEB row's `supporting_fragments`, 0 when there is no row.
fn support(tsv: &str) -> u64 {
    let mut lines = tsv.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |name: &str| header.iter().position(|h| *h == name).unwrap();
    lines
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|f| {
            let pair = [f[col("gene_a")], f[col("gene_b")]];
            pair == ["GENEA", "GENEB"] || pair == ["GENEB", "GENEA"]
        })
        .map_or(0, |f| f[col("supporting_fragments")].parse().unwrap())
}

/// Molecule 1's record renamed `m0`: two primary read-1 records under one name.
fn colliding() -> Vec<Read> {
    let mut reads = molecules();
    reads[1].name = "m0".into();
    reads
}

/// By default the collision stops the run: the error names the read, the mate, the flag that
/// overrides it and the upstream cause, and no output of record is written.
#[test]
fn two_primary_read1_records_under_one_name_stop_the_run() {
    let dir = TempDir::new().unwrap();
    let refs = reference(dir.path());
    let r = run(dir.path(), &refs, &colliding(), "collide", &[]);
    assert!(!r.ok, "must fail:\n{}", r.log);
    assert!(
        r.log.contains("`m0`") && r.log.contains("read 1") && r.log.contains(ALLOW),
        "the error names the read, the mate and the opt-in:\n{}",
        r.log
    );
    assert!(
        r.log.contains("unique read names"),
        "the error names the upstream cause:\n{}",
        r.log
    );
    assert!(r.qc.is_none(), "no qc.json");
    assert!(r.tsv.is_empty(), "no calls TSV");
}

/// With the opt-in the run merges the two records as it always did: one fragment fewer, a
/// warning, and qc.json counts the one record merged (the second under `m0`, read 1);
/// provenance and qc.json record the flag.
#[test]
fn with_the_opt_in_the_records_merge_with_a_warning_and_a_count() {
    let dir = TempDir::new().unwrap();
    let refs = reference(dir.path());
    let r = run(dir.path(), &refs, &colliding(), "allowed", &[ALLOW]);
    assert!(r.ok, "{}", r.log);
    let qc = r.qc.as_ref().unwrap();
    assert_eq!(qc["n_duplicate_primary_records"], 1, "{qc}");
    assert_eq!(qc["allow_duplicate_primary_records"], true, "{qc}");
    assert!(
        r.log.contains("duplicate primary records") && r.log.contains("`m0`"),
        "warned:\n{}",
        r.log
    );
    assert_eq!(
        support(&r.tsv),
        19,
        "two reads under one name are one fragment\n{}",
        r.tsv
    );
    assert!(
        r.provenance
            .contains("\"allow_duplicate_primary_records\": \"true\""),
        "{}",
        r.provenance
    );
}

/// Secondary and supplementary copies of a read are the aligner's other placements of it, legal
/// under its name: no error, nothing counted, nothing merged.
#[test]
fn secondary_and_supplementary_copies_are_not_a_collision() {
    let dir = TempDir::new().unwrap();
    let refs = reference(dir.path());
    let mut reads = molecules();
    for extra in [0x100u16, 0x800] {
        reads.push(Read {
            name: "m0".into(),
            seq: reads[0].seq.clone(),
            flags: extra,
        });
    }
    let r = run(dir.path(), &refs, &reads, "copies", &[]);
    assert!(r.ok, "{}", r.log);
    let qc = r.qc.as_ref().unwrap();
    assert_eq!(qc["n_duplicate_primary_records"], 0, "{qc}");
    assert_eq!(qc["allow_duplicate_primary_records"], false, "{qc}");
    assert_eq!(support(&r.tsv), 20, "{}", r.tsv);
    assert!(
        r.provenance
            .contains("\"allow_duplicate_primary_records\": \"false\""),
        "{}",
        r.provenance
    );
}

/// A clean input with the opt-in: the count is written as 0, nothing is warned.
#[test]
fn a_clean_input_with_the_opt_in_counts_zero() {
    let dir = TempDir::new().unwrap();
    let refs = reference(dir.path());
    let r = run(dir.path(), &refs, &molecules(), "clean", &[ALLOW]);
    assert!(r.ok, "{}", r.log);
    let qc = r.qc.as_ref().unwrap();
    assert_eq!(qc["n_duplicate_primary_records"], 0, "{qc}");
    assert_eq!(qc["allow_duplicate_primary_records"], true, "{qc}");
    assert!(!r.log.contains("duplicate primary records"), "{}", r.log);
    assert_eq!(support(&r.tsv), 20, "{}", r.tsv);
}
