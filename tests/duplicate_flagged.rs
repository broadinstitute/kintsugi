//! C6-099-DUP: duplicate-flagged (0x400) records on UMI input.
//!
//! By default every calling step honours upstream duplicate marking: a duplicate-flagged record
//! is not a calling read (`read_policy`). That marking is derived from the aligner's placements
//! of each read and its mate, so on UMI-consensus input, where every record is already one
//! molecule, a marked record is a molecule the caller never sees. The run cannot tell a correct
//! marking from a wrong one, so it says what it skipped: qc.json `n_duplicate_flagged_skipped`
//! (always written, 0 included) and, when the input carries UMIs, a warning naming the count and
//! `--keep-duplicate-flagged`. That flag (off by default) makes duplicate-flagged records calling
//! reads again, so copies of one molecule are grouped by Kintsugi's own molecule identity
//! instead; qc.json and provenance record it, and qc.json counts the duplicate-flagged records
//! it admitted (`n_duplicate_flagged_kept`, always written), so it is complete either way.
//!
//! The fixture: twenty molecules of one GENEA::GENEB junction, one unpaired record each at
//! twenty distinct starts. Synthetic sequence throughout.
#[allow(dead_code)]
mod common;
use common::assert_kintsugi_success;
use rust_htslib::bam;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

/// The consensus warning's fixed text.
const WARNING: &str = "UMI-consensus input must not be duplicate-marked";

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

/// One read of the fixture: name, bases, extra SAM flags (0 or 0x400), RX tag if any.
struct Read {
    name: String,
    seq: String,
    flags: u16,
    rx: Option<String>,
}

/// Twenty molecules of the junction at twenty distinct starts. `dup(i)` says whether molecule
/// `i`'s record is duplicate-flagged; `rx(i)` gives its RX tag, if any.
fn molecules(dup: impl Fn(usize) -> bool, rx: impl Fn(usize) -> Option<String>) -> Vec<Read> {
    let (gene_a, gene_b) = genes();
    let junction = format!("{}{}", &gene_a[180..300], &gene_b[0..100]);
    (0..20)
        .map(|i| {
            let start = i * 3;
            Read {
                name: format!("m{i}"),
                seq: junction[start..start + 150].to_string(),
                flags: if dup(i) { 0x400 } else { 0 },
                rx: rx(i),
            }
        })
        .collect()
}

/// A distinct duplex-shaped UMI per molecule.
fn umi(i: usize) -> Option<String> {
    let bases: String = (0..4)
        .map(|b| b"ACGT"[(i >> (2 * b)) & 3] as char)
        .collect();
    Some(format!("{bases}-TTGA"))
}

/// Molecules 2..20 duplicate-flagged: 18 records, leaving two molecules unmarked.
fn eighteen_marked(i: usize) -> bool {
    i >= 2
}

/// One unmapped, unpaired record per read, in the order given.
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
        rec.set_flags(0x4 | r.flags);
        if let Some(u) = &r.rx {
            rec.push_aux(b"RX", bam::record::Aux::String(u)).unwrap();
        }
        writer.write(&rec).unwrap();
    }
}

/// What one run left behind: its log, qc.json, calls TSV and provenance sidecar.
struct Run {
    log: String,
    qc: serde_json::Value,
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
        "DUP",
        "--output",
        &output,
        "--tsv-output",
        &tsv,
        "--fusion-qc-output",
        &qc,
    ];
    args.extend_from_slice(extra);
    let o = common::run_kintsugi(&args);
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(o.status.success(), "{tag}: {log}");
    let read = |ext: &str| std::fs::read_to_string(dir.join(format!("{tag}.{ext}"))).unwrap();
    Run {
        qc: serde_json::from_str(&read("qc.json")).unwrap(),
        tsv: read("tsv"),
        provenance: read("provenance.json"),
        log,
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

/// (a) and (b). UMI input with eighteen of twenty molecules duplicate-flagged: by default the
/// eighteen are skipped, counted in qc.json and warned on, and two molecules cannot pass. With
/// `--keep-duplicate-flagged` they are calling reads: support rises to all twenty, the call
/// passes, nothing is counted as skipped, and qc.json and provenance record the flag.
#[test]
fn duplicate_flagged_umi_records_are_counted_warned_and_kept_on_request() {
    let dir = TempDir::new().unwrap();
    let refs = reference(dir.path());
    let reads = molecules(eighteen_marked, umi);

    let def = run(dir.path(), &refs, &reads, "default", &[]);
    assert_eq!(def.qc["n_duplicate_flagged_skipped"], 18, "{}", def.qc);
    assert_eq!(def.qc["n_duplicate_flagged_kept"], 0, "{}", def.qc);
    assert_eq!(def.qc["keep_duplicate_flagged"], false, "{}", def.qc);
    assert!(
        def.log.contains(WARNING) && def.log.contains("--keep-duplicate-flagged"),
        "UMI input with duplicate-flagged records must warn:\n{}",
        def.log
    );
    // The census sees calling records only: the two unmarked molecules.
    assert_eq!(def.qc["umi_source"]["n_records_rx"], 2, "{}", def.qc);
    assert_eq!(support(&def.tsv), 2, "{}", def.tsv);
    assert!(!def.tsv.contains("\tPASS\t"), "{}", def.tsv);
    assert!(
        def.provenance
            .contains("\"keep_duplicate_flagged\": \"false\""),
        "{}",
        def.provenance
    );

    let keep = run(
        dir.path(),
        &refs,
        &reads,
        "keep",
        &["--keep-duplicate-flagged"],
    );
    assert_eq!(keep.qc["n_duplicate_flagged_skipped"], 0, "{}", keep.qc);
    assert_eq!(keep.qc["n_duplicate_flagged_kept"], 18, "{}", keep.qc);
    assert_eq!(keep.qc["keep_duplicate_flagged"], true, "{}", keep.qc);
    assert!(!keep.log.contains(WARNING), "{}", keep.log);
    assert_eq!(keep.qc["umi_source"]["n_records_rx"], 20, "{}", keep.qc);
    assert_eq!(support(&keep.tsv), 20, "{}", keep.tsv);
    assert!(
        keep.tsv.contains("\tPASS\t"),
        "twenty distinct molecules pass once their records are calling reads\n{}",
        keep.tsv
    );
    assert!(
        keep.provenance
            .contains("\"keep_duplicate_flagged\": \"true\""),
        "{}",
        keep.provenance
    );
}

/// (c) The same UMI input with no duplicate flag: the count is written as 0 and nothing is
/// warned.
#[test]
fn input_without_duplicate_flags_writes_a_zero_count_and_no_warning() {
    let dir = TempDir::new().unwrap();
    let refs = reference(dir.path());
    let r = run(dir.path(), &refs, &molecules(|_| false, umi), "clean", &[]);
    assert_eq!(r.qc["n_duplicate_flagged_skipped"], 0, "{}", r.qc);
    assert_eq!(r.qc["n_duplicate_flagged_kept"], 0, "{}", r.qc);
    assert_eq!(r.qc["keep_duplicate_flagged"], false, "{}", r.qc);
    assert!(!r.log.contains(WARNING), "{}", r.log);
    assert_eq!(support(&r.tsv), 20, "{}", r.tsv);
}

/// (d) Input with no UMI (no RX, no read-name UMI) and duplicate flags: ordinary
/// duplicate-marked data, for which skipping the marked copies is the point. The count is
/// written; the consensus warning is not.
#[test]
fn duplicate_flags_without_umis_are_counted_without_the_consensus_warning() {
    let dir = TempDir::new().unwrap();
    let refs = reference(dir.path());
    let r = run(
        dir.path(),
        &refs,
        &molecules(eighteen_marked, |_| None),
        "plain",
        &[],
    );
    assert_eq!(r.qc["umi_source"]["source"], "none", "{}", r.qc);
    assert_eq!(r.qc["n_duplicate_flagged_skipped"], 18, "{}", r.qc);
    assert_eq!(r.qc["n_duplicate_flagged_kept"], 0, "{}", r.qc);
    assert!(!r.log.contains(WARNING), "{}", r.log);
    assert_eq!(support(&r.tsv), 2, "{}", r.tsv);
}

/// Every UMI-tagged record is duplicate-flagged; the records left unflagged carry no UMI. The
/// calling records alone show no UMI (`umi_source` is `none`, as before: the census every
/// molecule counter reads is over calling records only), but the input carries UMIs, and they
/// are on exactly the records the flag removed. The warning reads every record pass 1 read,
/// the skipped duplicate-flagged ones included, so it fires.
#[test]
fn the_warning_fires_when_every_umi_tagged_record_is_duplicate_flagged() {
    let dir = TempDir::new().unwrap();
    let refs = reference(dir.path());
    let reads = molecules(eighteen_marked, |i| if i >= 2 { umi(i) } else { None });
    let r = run(dir.path(), &refs, &reads, "allflagged", &[]);
    assert_eq!(r.qc["umi_source"]["source"], "none", "{}", r.qc);
    assert_eq!(r.qc["umi_source"]["n_records_rx"], 0, "{}", r.qc);
    assert_eq!(r.qc["n_duplicate_flagged_skipped"], 18, "{}", r.qc);
    assert!(
        r.log.contains(WARNING),
        "the UMIs are on the skipped records; the warning must still fire:\n{}",
        r.log
    );
}
