//! Second-pass recruits are counted as MOLECULES by the rule pass-1 molecules are (audit 7,
//! C7-003): one definition of a molecule.
//!
//! A contig's pass-1 support is `min(footprint diversity, distinct tags + untagged)`
//! (`ContigEvidence::independent`): copies of one molecule at one contig footprint count once,
//! whatever their tags say. Credited recruits were deduplicated among themselves by exact
//! normalised tag only, an untagged recruit counting as itself, so ONE recruit molecule present as
//! two records (two untagged copies, or two consensus records whose UMIs differ by one base)
//! cleared `--second-pass-min-recruit-molecules 2` and turned a two-molecule contig into a PASS call. And a
//! pass-1 molecule's second record arriving under another name was a recount only on an exact
//! tag, so with its UMI one base off it was a fresh recruit.
//!
//! The fixture: two random chromosomes, GENEA (chr1 2001-5000) and GENEB (chr2 2001-5000), one
//! clean junction GENEA[..1500) :: GENEB[1000..). Paired 150-base reads:
//! - organic molecules (pass 1): read 1 is `g` bases of GENEA and `150 - g` of GENEB, read 2 200
//!   bases downstream in GENEB; two of them, one short of the default three-molecule floor;
//! - recruits: read 1 is `a` bases of GENEA and `b` (< k) of GENEB, so it carries no GENEB k-mer
//!   and pass 1 cannot admit it, but it spans the junction with `b` junction-crossing windows;
//!   read 2 upstream in GENEA.
//!
//! Copies are identical bases at identical positions under two plain read names, neither
//! duplicate-flagged. Synthetic sequence throughout (xorshift); the gene names are illustrative.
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

/// GENEA's first base after its 5' part, and GENEB's first included base, in gene offsets.
const X: usize = 1500;
const Y: usize = 1000;
const GENE_START: usize = 2000;

/// The organic molecules' tags, the same one base off (the last base of the second half), the
/// recruit's tag and its one-base-off neighbour.
const U0: &str = "AACGT+CCATG";
const U1: &str = "CAGTA+GGTCA";
const U0X: &str = "AACGT+CCATT";
const U1X: &str = "CAGTA+GGTCC";
const UR: &str = "GATCA+TGACG";
const URX: &str = "GATCA+TGACT";
/// A second recruit's tag, unrelated to the others, and a third.
const UR2: &str = "TTCAG+ACGAT";
const UR3: &str = "CCGAT+GATTC";

fn chroms() -> Vec<(String, Vec<u8>)> {
    (1..=2)
        .map(|i| (format!("chr{i}"), gen_seq(901 + 2 * i as u64, 12_000)))
        .collect()
}

/// One read of a pair: (name, tag, bases as on the reference's forward strand, chromosome index,
/// 0-based position, CIGAR, read 1?, reverse?, mate chromosome, mate position, mate reverse?,
/// extra flags).
struct Read {
    name: String,
    umi: Option<&'static str>,
    seq: Vec<u8>,
    tid: usize,
    pos: usize,
    cigar: String,
    first: bool,
    reverse: bool,
    mtid: usize,
    mpos: usize,
    mreverse: bool,
    extra: u16,
}

#[allow(clippy::too_many_arguments)]
fn pair(
    reads: &mut Vec<Read>,
    name: &str,
    umi: Option<&'static str>,
    r1: Vec<u8>,
    aln1: (usize, usize, String),
    r2: Vec<u8>,
    aln2: (usize, usize, String),
    extra: u16,
) {
    reads.push(Read {
        name: name.to_string(),
        umi,
        seq: r1,
        tid: aln1.0,
        pos: aln1.1,
        cigar: aln1.2.clone(),
        first: true,
        reverse: false,
        mtid: aln2.0,
        mpos: aln2.1,
        mreverse: true,
        extra,
    });
    reads.push(Read {
        name: name.to_string(),
        umi,
        seq: r2,
        tid: aln2.0,
        pos: aln2.1,
        cigar: aln2.2,
        first: false,
        reverse: true,
        mtid: aln1.0,
        mpos: aln1.1,
        mreverse: false,
        extra,
    });
}

/// An organic molecule: read 1 `g` bases of GENEA then `150 - g` of GENEB (both genes' k-mers).
fn organic(
    cs: &[(String, Vec<u8>)],
    reads: &mut Vec<Read>,
    name: &str,
    umi: Option<&'static str>,
    g: usize,
) {
    let a = &cs[0].1[GENE_START..GENE_START + 3000];
    let b = &cs[1].1[GENE_START..GENE_START + 3000];
    let fl = 150 - g;
    let r1 = [&a[X - g..X], &b[Y..Y + fl]].concat();
    let aln1 = if g >= fl {
        (0, GENE_START + X - g, format!("{g}M{fl}S"))
    } else {
        (1, GENE_START + Y, format!("{g}S{fl}M"))
    };
    let r2lo = Y + 200;
    let r2 = b[r2lo..r2lo + 150].to_vec();
    pair(
        reads,
        name,
        umi,
        r1,
        aln1,
        r2,
        (1, GENE_START + r2lo, "150M".into()),
        0,
    );
}

/// A recruit: read 1 `a` bases of GENEA then `b` (< k) of GENEB; read 2 upstream in GENEA.
#[allow(clippy::too_many_arguments)]
fn recruit(
    cs: &[(String, Vec<u8>)],
    reads: &mut Vec<Read>,
    name: &str,
    umi: Option<&'static str>,
    a_len: usize,
    b_len: usize,
    extra: u16,
) {
    let a = &cs[0].1[GENE_START..GENE_START + 3000];
    let b = &cs[1].1[GENE_START..GENE_START + 3000];
    let r1 = [&a[X - a_len..X], &b[Y..Y + b_len]].concat();
    let aln1 = (0, GENE_START + X - a_len, format!("{a_len}M{b_len}S"));
    let r2lo = X - a_len - 200;
    let r2 = a[r2lo..r2lo + 150].to_vec();
    pair(
        reads,
        name,
        umi,
        r1,
        aln1,
        r2,
        (0, GENE_START + r2lo, "150M".into()),
        extra,
    );
}

/// The audit's datasets, and a positive control.
fn dataset(name: &str, cs: &[(String, Vec<u8>)]) -> Vec<Read> {
    let mut r = Vec::new();
    let tagged = !name.starts_with('a') && !name.starts_with('d');
    let (u0, u1) = if tagged {
        (Some(U0), Some(U1))
    } else {
        (None, None)
    };
    match name {
        "d_organic_2copy" => {
            organic(cs, &mut r, "s0", None, 60);
            organic(cs, &mut r, "s1a", None, 85);
            organic(cs, &mut r, "s1b", None, 85);
            return r;
        }
        _ => {
            organic(cs, &mut r, "s0", u0, 60);
            organic(cs, &mut r, "s1", u1, 85);
        }
    }
    match name {
        "a1_untag_1copy" => recruit(cs, &mut r, "r0a", None, 130, 10, 0),
        "a2_untag_2copy" => {
            recruit(cs, &mut r, "r0a", None, 130, 10, 0);
            recruit(cs, &mut r, "r0b", None, 130, 10, 0);
        }
        "a3_untag_2copy_dup" => {
            recruit(cs, &mut r, "r0a", None, 130, 10, 0);
            recruit(cs, &mut r, "r0b", None, 130, 10, 0x400);
        }
        "b1_rx_same" => {
            recruit(cs, &mut r, "r0a", Some(UR), 130, 10, 0);
            recruit(cs, &mut r, "r0b", Some(UR), 130, 10, 0);
        }
        "b2_rx_split" => {
            recruit(cs, &mut r, "r0a", Some(UR), 130, 10, 0);
            recruit(cs, &mut r, "r0b", Some(URX), 130, 10, 0);
        }
        "c1_recount_exact" => {
            recruit(cs, &mut r, "s0b", Some(U0), 130, 10, 0);
            recruit(cs, &mut r, "s1b", Some(U1), 124, 12, 0);
        }
        "c2_recount_split" => {
            recruit(cs, &mut r, "s0b", Some(U0X), 130, 10, 0);
            recruit(cs, &mut r, "s1b", Some(U1X), 124, 12, 0);
        }
        "e_two_recruits" => {
            recruit(cs, &mut r, "r0", Some(UR), 130, 10, 0);
            recruit(cs, &mut r, "r1", Some(UR2), 110, 12, 0);
        }
        "g1_same_end" => {
            recruit(cs, &mut r, "r0", Some(UR), 130, 10, 0);
            recruit(cs, &mut r, "r1", Some(UR2), 130, 10, 0);
        }
        "g2_end_2apart" => {
            recruit(cs, &mut r, "r0", Some(UR), 130, 10, 0);
            recruit(cs, &mut r, "r1", Some(UR2), 128, 12, 0);
        }
        "g7_three_10_11_12" => {
            recruit(cs, &mut r, "r0", Some(UR), 130, 10, 0);
            recruit(cs, &mut r, "r1", Some(UR2), 129, 11, 0);
            recruit(cs, &mut r, "r2", Some(UR3), 128, 12, 0);
        }
        other => panic!("no dataset {other}"),
    }
    r
}

fn write_bam(path: &Path, cs: &[(String, Vec<u8>)], reads: &[Read]) {
    use rust_htslib::bam::{record::Aux, record::CigarString};
    let mut header = bam::Header::new();
    for (name, seq) in cs {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", name);
        sq.push_tag(b"LN", seq.len() as i64);
        header.push_record(&sq);
    }
    let mut out: Vec<bam::Record> = reads
        .iter()
        .map(|r| {
            let mut rec = bam::Record::new();
            let cig = CigarString::try_from(r.cigar.as_bytes()).unwrap();
            rec.set(
                r.name.as_bytes(),
                Some(&cig),
                &r.seq,
                &vec![40u8; r.seq.len()],
            );
            rec.set_tid(r.tid as i32);
            rec.set_pos(r.pos as i64);
            rec.set_mapq(60);
            rec.set_mtid(r.mtid as i32);
            rec.set_mpos(r.mpos as i64);
            let mut flags: u16 = 0x1 | if r.first { 0x40 } else { 0x80 };
            if r.reverse {
                flags |= 0x10;
            }
            if r.mreverse {
                flags |= 0x20;
            }
            rec.set_flags(flags | r.extra);
            if let Some(u) = r.umi {
                rec.push_aux(b"RX", Aux::String(u)).unwrap();
            }
            rec
        })
        .collect();
    out.sort_by_key(|r| (r.tid(), r.pos(), r.qname().to_vec(), r.flags()));
    {
        let mut w = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
        for r in &out {
            w.write(r).unwrap();
        }
    }
    bam::index::build(path, None, bam::index::Type::Bai, 1).unwrap();
}

/// The reference artifacts, built as the recommended index is.
fn build_reference(d: &Path, cs: &[(String, Vec<u8>)]) {
    let mut fa = String::new();
    let mut fai = String::new();
    let mut offset = 0usize;
    for (name, c) in cs {
        let header = format!(">{name}\n");
        offset += header.len();
        fa.push_str(&header);
        fa.push_str(std::str::from_utf8(c).unwrap());
        fa.push('\n');
        fai.push_str(&format!(
            "{name}\t{}\t{offset}\t{}\t{}\n",
            c.len(),
            c.len(),
            c.len() + 1
        ));
        offset += c.len() + 1;
    }
    std::fs::write(d.join("ref.fa"), fa).unwrap();
    std::fs::write(d.join("ref.fa.fai"), fai).unwrap();
    std::fs::write(
        d.join("genes.gtf"),
        "chr1\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr2\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let p = |f: &str| d.join(f).to_str().unwrap().to_string();
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        &p("genes.gtf"),
        "--fasta",
        &p("ref.fa"),
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--max-genome-copies",
        "1",
        "--edit-distance-filter",
        "1",
        "--gene-padding",
        "150",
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
        &p("positions.duckdb"),
        "--sample-mod",
        "1",
    ]);
}

/// What one run at the defaults says about the GENEA/GENEB junction: the calls TSV's
/// `filter`, the junction contig's `n_recruited` and `n_recruit_raw`, and the log's `n_recounts`.
#[derive(Debug, PartialEq, Eq)]
struct Outcome {
    filter: String,
    n_recruited: usize,
    n_recruit_raw: usize,
    n_recounts: usize,
}

fn run(d: &Path, ds: &str) -> (Outcome, String) {
    let p = |f: &str| d.join(f).to_str().unwrap().to_string();
    let o = common::run_kintsugi(&[
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        &p(&format!("{ds}.bam")),
        "--index",
        &p("idx.duckdb"),
        "--reference-kmers",
        &p("ref.duckdb"),
        "--reference-positions",
        &p("positions.duckdb"),
        "--reference",
        &p("ref.fa"),
        "--sample-id",
        "SYNTH",
        "--output",
        &p(&format!("{ds}.parquet")),
        "--tsv-output",
        &p(&format!("{ds}.tsv")),
        "--fusion-contigs-output",
        &p(&format!("{ds}.fa")),
    ]);
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(o.status.success(), "{log}");
    let text = std::fs::read_to_string(d.join(format!("{ds}.tsv"))).unwrap();
    let mut lines = text.lines();
    let cols: Vec<&str> = lines.next().expect("a header").split('\t').collect();
    let rows: Vec<HashMap<&str, &str>> = lines
        .map(|l| cols.iter().copied().zip(l.split('\t')).collect())
        .collect();
    let call: Vec<_> = rows
        .iter()
        .filter(|r| r.values().any(|v| *v == "GENEA") && r.values().any(|v| *v == "GENEB"))
        .collect();
    assert_eq!(call.len(), 1, "one GENEA/GENEB call: {rows:?}\n{log}");
    let fa = std::fs::read_to_string(d.join(format!("{ds}.fa"))).unwrap();
    common::assert_credited_recruits_within_cap(&fa);
    let head: HashMap<String, String> = fa
        .lines()
        .find(|l| l.starts_with('>') && l.contains("role=junction"))
        .expect("a junction contig")
        .split_whitespace()
        .filter_map(|t| t.split_once('='))
        .map(|(k, v)| (k.to_string(), v.to_string()))
        .collect();
    let recounts = log
        .split_whitespace()
        .find_map(|t| t.strip_prefix("n_recounts="))
        .map_or(0, |v| {
            v.trim_matches(|c: char| !c.is_ascii_digit())
                .parse()
                .unwrap()
        });
    (
        Outcome {
            filter: call[0]["filter"].to_string(),
            n_recruited: head["n_recruited"].parse().unwrap(),
            n_recruit_raw: head["n_recruit_raw"].parse().unwrap(),
            n_recounts: recounts,
        },
        log,
    )
}

fn outcome(filter: &str, n_recruited: usize, n_recruit_raw: usize, n_recounts: usize) -> Outcome {
    Outcome {
        filter: filter.to_string(),
        n_recruited,
        n_recruit_raw,
        n_recounts,
    }
}

/// Every dataset, one run each, against the expected outcome:
/// - a2 (one recruit molecule as two untagged copies at one footprint), b2 (two copies whose RX
///   differ by one base) and c2 (each pass-1 molecule's second record, recruit-shaped, its RX one
///   base off): the copies are one molecule, so the contig keeps its two organic molecules and
///   one recruit molecule, under `--second-pass-min-recruit-molecules 2`: nothing is credited and the call
///   is lowfrag. c2's two records are recounts, like c1's. Before (audit 7 C7-003), a2 and b2
///   credited 2 recruits and c2 2 fresh recruits, and each call PASSed.
/// - controls, unchanged: a1 (one copy), a3 (the second copy duplicate-flagged, so not a
///   calling read), b1 (two copies, the same RX), c1 (exact-RX second records: 2 recounts), d
///   (an organic molecule as two copies: counted once by the organic rule).
/// - e, the positive control: two recruits at different footprints with distinct tags are two
///   molecules, credited 2, and the call PASSes.
/// - g1, g2, g7 (fix review F1-1): distinct recruits (unrelated tags) whose single crossing reads
///   sit at one footprint, 2 bases apart, or at 0/1/2 bases are 2, 2 and 3 molecules: a recruit's
///   footprint is one read pinned by its < k partner overhang, so position alone cannot tell two
///   recruits apart, and the tag must be heard. Before, they collapsed to one and the call was
///   lowfrag (the organic min(footprints, tags) over single-read footprints).
///
/// `n_recruit_raw` is the flood cap's count, which deduplicates by exact tag (untagged records
/// count as themselves): a superset of what is credited, unchanged by this fix.
#[test]
fn a_recruit_molecule_present_as_two_records_counts_once() {
    let tmp = TempDir::new().unwrap();
    let d = tmp.path();
    let cs = chroms();
    build_reference(d, &cs);
    let want = [
        ("a1_untag_1copy", outcome("lowfrag", 0, 1, 0)),
        ("a2_untag_2copy", outcome("lowfrag", 0, 2, 0)),
        ("a3_untag_2copy_dup", outcome("lowfrag", 0, 1, 0)),
        ("b1_rx_same", outcome("lowfrag", 0, 1, 0)),
        ("b2_rx_split", outcome("lowfrag", 0, 2, 0)),
        ("c1_recount_exact", outcome("lowfrag", 0, 0, 2)),
        ("c2_recount_split", outcome("lowfrag", 0, 0, 2)),
        ("d_organic_2copy", outcome("lowfrag", 0, 0, 0)),
        ("e_two_recruits", outcome("PASS", 2, 2, 0)),
        ("g1_same_end", outcome("PASS", 2, 2, 0)),
        ("g2_end_2apart", outcome("PASS", 2, 2, 0)),
        ("g7_three_10_11_12", outcome("PASS", 3, 3, 0)),
    ];
    let mut got = Vec::new();
    let mut logs = String::new();
    for (ds, _) in &want {
        write_bam(&d.join(format!("{ds}.bam")), &cs, &dataset(ds, &cs));
        let (o, log) = run(d, ds);
        got.push((ds.to_string(), o));
        logs.push_str(&log);
    }
    let want: Vec<(String, Outcome)> = want.into_iter().map(|(n, o)| (n.to_string(), o)).collect();
    assert_eq!(
        format!("{got:#?}"),
        format!("{want:#?}"),
        "(dataset, outcome)\n{logs}"
    );
}

/// The output check of the "every credited recruit is counted by the cap" invariant fires on a
/// header that breaks it and passes one that keeps it.
#[test]
#[should_panic(expected = "credited recruits beyond the flood cap's count")]
fn the_cap_invariant_check_catches_a_credited_recruit_the_cap_missed() {
    common::assert_credited_recruits_within_cap(">c n_recruited=2 n_recruit_raw=2\nACGT\n");
    common::assert_credited_recruits_within_cap(">c n_recruited=3 n_recruit_raw=2\nACGT\n");
}
