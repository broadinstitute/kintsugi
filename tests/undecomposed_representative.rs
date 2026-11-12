//! A gate-failed PASS call is written through a junction that decomposes (critic X-1 of the
//! audit 6 fix review).
//!
//! A PASS call none of whose junctions clears the spanning gate is written to the VCF through its
//! representative junction (`FILTER=junction_span`), whose anatomy places the call record. The
//! representative is the strongest own-PASS junction by independent molecules, chosen before any
//! of the call's junctions has an anatomy. When that junction cannot be decomposed, the call had
//! no VCF call record at 3d04848, although another own-PASS junction decomposes (f7d38ea wrote the
//! call through it): the strongest junction that decomposes now represents the call. A call whose
//! strongest junction decomposes keeps it.
//!
//! The fixture: GENEA (chr1:101-400) :: GENEB (chr1:601-900), three junctions, unaligned
//! single-end reads with no UMI:
//! - `pad`: GENEA's arm lies in its index padding (chr1:441-500, past the annotated gene), five
//!   molecules. With `--anatomy-pad 0` the anatomy's window for GENEA does not reach it, so it
//!   does not decompose; with the default pad it does.
//! - `strong`: GENEA's last 60 bases :: GENEB's first 60, four molecules read three times each.
//! - `weak`: elsewhere in both genes, three molecules.
//!
//! The index is built with `--gene-padding 100`. With `--min-junction-spanning-molecules 13` no junction
//! clears the gate; the call is PASS on its own verdicts. Synthetic sequence throughout
//! (xorshift); GENEA and GENEB are illustrative names.
#[allow(dead_code)]
mod common;
use common::assert_kintsugi_success;
use rust_htslib::bam;
use std::collections::HashMap;
use std::path::Path;
use tempfile::TempDir;

fn gen_seq(seed: u64, n: usize) -> Vec<u8> {
    let mut x = seed | 1;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x & 3) as usize]
        })
        .collect()
}

/// The genome, annotation, the three indexes (index padding 100) and the reads, in `dir`.
fn build(dir: &Path) {
    let (lead, ga, mid, gb, tail) = (
        gen_seq(31, 100),
        gen_seq(33, 300),
        gen_seq(35, 200),
        gen_seq(37, 300),
        gen_seq(39, 100),
    );
    let seq = [&lead[..], &ga, &mid, &gb, &tail].concat();
    std::fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&seq)),
    )
    .unwrap();
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!("chr1\t{0}\t6\t{0}\t{1}\n", seq.len(), seq.len() + 1),
    )
    .unwrap();
    std::fs::write(
        dir.join("genes.gtf"),
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let strong = [&ga[240..300], &gb[0..60]].concat();
    let weak = [&ga[60..120], &gb[180..240]].concat();
    let pad = [&seq[440..500], &gb[100..160]].concat();
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", seq.len() as i64);
    header.push_record(&sq);
    let mut w = bam::Writer::from_path(dir.join("reads.bam"), &header, bam::Format::Bam).unwrap();
    // (tag, junction sequence, distinct starts, copies per start)
    for (tag, s, n_starts, copies) in [("p", &pad, 5, 1), ("s", &strong, 4, 3), ("w", &weak, 3, 1)]
    {
        let mut i = 0;
        for st in 0..n_starts {
            for _ in 0..copies {
                let frag = &s[st * 4..];
                let mut rec = bam::Record::new();
                rec.set(
                    format!("{tag}frag{i}").as_bytes(),
                    None,
                    frag,
                    &vec![30u8; frag.len()],
                );
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                rec.set_flags(0x4);
                w.write(&rec).unwrap();
                i += 1;
            }
        }
    }
    let p = |f: &str| dir.join(f).to_str().unwrap().to_string();
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        &p("genes.gtf"),
        "--fasta",
        &p("ref.fa"),
        "--min-gene-kmers",
        "1",
        "--gene-padding",
        "100",
        "--output",
        &p("idx.duckdb"),
    ]);
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        &p("ref.fa"),
        "--output",
        &p("ref.duckdb"),
        "--bits-per-kmer",
        "16",
    ]);
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        &p("ref.fa"),
        "--output",
        &p("ref.positions.duckdb"),
        "--sample-mod",
        "1",
    ]);
}

type Row = HashMap<String, String>;

fn tsv(path: &Path) -> Vec<Row> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            hdr.iter()
                .zip(l.split('\t'))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect()
        })
        .collect()
}

/// What one run says: the junction TSV rows, the breakpoints TSV's first isoform, the
/// `(KS_ISOFORM, FILTER)` of every VCF junction record, the qc.json and the log.
struct Outcome {
    junctions: Vec<Row>,
    bp_first: String,
    vcf: Vec<(String, String)>,
    qc: String,
    log: String,
}

fn run(dir: &Path, out: &str, extra: &[&str]) -> Outcome {
    let p = |f: &str| dir.join(f).to_str().unwrap().to_string();
    let o = |f: &str| dir.join(out).join(f).to_str().unwrap().to_string();
    std::fs::create_dir_all(dir.join(out)).unwrap();
    let mut args: Vec<String> = [
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        &p("reads.bam"),
        "--index",
        &p("idx.duckdb"),
        "--reference",
        &p("ref.fa"),
        "--reference-kmers",
        &p("ref.duckdb"),
        "--reference-positions",
        &p("ref.positions.duckdb"),
        "--sample-id",
        "SYNTH01",
        "--output",
        &o("calls.parquet"),
        "--tsv-output",
        &o("calls.tsv"),
        "--vcf-output",
        &o("calls.vcf"),
        "--fusion-junction-calls",
        &o("junctions.tsv"),
        "--breakpoints-output",
        &o("bp.tsv"),
        "--fusion-qc-output",
        &o("qc.json"),
        "--min-kmer-hits",
        "1",
        "--min-supporting-fragments",
        "1",
        "--min-coherent-fragments",
        "0",
        "--min-contig-molecules",
        "3",
        "--breakend-name-margin",
        "2",
        "--min-junction-spanning-molecules",
        "13",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    args.extend(extra.iter().map(|s| s.to_string()));
    let r = common::run_kintsugi(&args.iter().map(String::as_str).collect::<Vec<_>>());
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&r.stdout),
        String::from_utf8_lossy(&r.stderr)
    );
    assert!(r.status.success(), "{log}");
    let vcf = std::fs::read_to_string(o("calls.vcf"))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let iso = f[7]
                .split(';')
                .find_map(|kv| kv.strip_prefix("KS_ISOFORM="))
                .unwrap_or("")
                .to_string();
            (iso, f[6].to_string())
        })
        .collect();
    Outcome {
        junctions: tsv(Path::new(&o("junctions.tsv"))),
        bp_first: tsv(Path::new(&o("bp.tsv")))[0]["isoform"].clone(),
        vcf,
        qc: std::fs::read_to_string(o("qc.json")).unwrap(),
        log,
    }
}

impl Outcome {
    fn row(&self, isoform: &str) -> &Row {
        self.junctions
            .iter()
            .find(|r| r["isoform"] == isoform)
            .unwrap_or_else(|| panic!("isoform {isoform}: {:#?}", self.junctions))
    }

    /// The isoform of the call's flagged record (`junction_span`), the one it is written through.
    fn flagged(&self) -> Vec<String> {
        let mut v: Vec<String> = self
            .vcf
            .iter()
            .filter(|(_, f)| f == "junction_span")
            .map(|(i, _)| i.clone())
            .collect();
        v.dedup();
        v
    }
}

/// X-1. At `--anatomy-pad 0` the padding junction (isoform 1, five molecules, the strongest by
/// independent molecules) does not decompose; the strong junction (isoform 0, four molecules)
/// does. At 3d04848 the padding junction represented the call and was written from its walls
/// (no call record, `n_pass_calls_without_vcf_record: 1`, and a WARN that none of the call's
/// junctions decomposed), while isoform 0 was never decomposed. The representative is now the
/// strongest own-PASS junction that decomposes, isoform 0: the VCF's call record, the
/// breakpoints TSV's first row and the junction TSV's anatomy name it, and the X1 count is 0.
#[test]
fn a_gate_failed_call_is_written_through_a_junction_that_decomposes() {
    let dir = TempDir::new().unwrap();
    build(dir.path());
    let o = run(dir.path(), "pad0", &["--anatomy-pad", "0"]);
    let ctx = format!("{:#?}\n{:?}\n{}\n{}", o.junctions, o.vcf, o.qc, o.log);
    // The fixture's shape: three own-PASS junctions, none past the gate; isoform 1 the padding
    // junction, the strongest by molecules.
    assert_eq!(o.junctions.len(), 3, "{ctx}");
    assert!(
        o.junctions
            .iter()
            .all(|r| r["junction_filter"] == "PASS" && r["junction_pass"] == "false"),
        "{ctx}"
    );
    assert_eq!(o.row("1")["breakpoint_a"], "501", "{ctx}");

    assert_eq!(o.flagged(), vec!["0".to_string()], "{ctx}");
    assert_eq!(o.bp_first, "0", "{ctx}");
    assert_eq!(o.row("0")["anatomy"], "simple", "{ctx}");
    assert!(
        !o.qc.contains("n_pass_calls_without_vcf_record"),
        "every PASS call has a VCF call record: {ctx}"
    );
    assert!(
        !o.log.contains("PASS calls with no VCF call record"),
        "{ctx}"
    );
}

/// A call whose strongest junction decomposes keeps it: at the default anatomy pad the padding
/// junction decomposes and represents the call, as at 3d04848.
#[test]
fn a_representative_that_decomposes_is_kept() {
    let dir = TempDir::new().unwrap();
    build(dir.path());
    let o = run(dir.path(), "pad", &[]);
    let ctx = format!("{:#?}\n{:?}\n{}\n{}", o.junctions, o.vcf, o.qc, o.log);
    assert_eq!(o.flagged(), vec!["1".to_string()], "{ctx}");
    assert_eq!(o.bp_first, "1", "{ctx}");
    assert_eq!(o.row("1")["anatomy"], "simple", "{ctx}");
    assert!(!o.qc.contains("n_pass_calls_without_vcf_record"), "{ctx}");
}
