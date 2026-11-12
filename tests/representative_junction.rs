//! Every passing junction of a gene pair, in every pair-level view (audit 6 C6-023).
//!
//! A pair with two passing junctions used to be described by one of them, chosen by two rules:
//! the call card took the strongest, the breakpoints TSV, the report's modal block and the VAF
//! anchor the one whose alignment-derived estimates spread least. Now the card and the
//! breakpoints TSV list every passing junction, strongest first, labelled with the VCF's events;
//! the calls TSV (one row per pair) says how many there are; and the order reads no alignment.
//!
//! Synthetic fixture: GENEA (+, chr1) :: GENEB (+, chr2) joined at two places, same 5'->3' order.
//! - J1, strong: GENEA sense 1500 | GENEB sense 1000, 12 molecules. Each also has a GENEA-only
//!   mate whose junction-facing end lies 60 to 313 bp before the junction, so the alignment-derived
//!   estimates of gene A's breakpoint scatter.
//! - J2, weaker: GENEA sense 1200 | GENEB sense 1300, 10 molecules, split reads only (five
//!   aligned on each gene, enough for a VAF), which agree exactly.
//!
//! And GENED (+, chr4) :: GENEE (+, chr1) at one junction, 8 molecules: a pair with one passing
//! junction. The reads are written twice: aligned as a split-read aligner writes them, and with
//! every alignment removed.

#[allow(dead_code)]
mod common;

use std::path::{Path, PathBuf};
use tempfile::TempDir;

/// Pseudo-random bases (xorshift). Seeds must be distinct ODD numbers.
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

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            o => *o,
        })
        .collect()
}

const CHROM_LEN: usize = 12_000;
/// GENEA, GENEB and GENED start here (0-based) on their chromosomes; GENEE at `GENE2_START`.
const GENE_START: usize = 2_000;
const GENE2_START: usize = 7_000;
/// Per junction: (5' gene's chromosome index and start, sense offset of its last base + 1; 3'
/// gene's chromosome index and start, sense offset of its first base; molecules, UMI suffix,
/// 5'-gene-only mates?). J1 and J2 join GENEA to GENEB; the third, a pair with one junction,
/// joins GENED to GENEE.
type Junction = (
    usize,
    usize,
    usize,
    usize,
    usize,
    usize,
    usize,
    &'static str,
    bool,
);
const JUNCTIONS: [Junction; 3] = [
    (0, GENE_START, 1_500, 1, GENE_START, 1_000, 12, "+CCA", true),
    (
        0, GENE_START, 1_200, 1, GENE_START, 1_300, 10, "+GGA", false,
    ),
    (
        3,
        GENE_START,
        1_500,
        0,
        GENE2_START,
        1_000,
        8,
        "+TTA",
        false,
    ),
];
const UMIS: [&str; 12] = [
    "AACGTT", "CAGTCA", "GTACGA", "TTCAGC", "ACGGAT", "CGTTAG", "GATCCA", "TGAGTC", "AGCTTG",
    "CTGAAC", "GCATGT", "TCCGAA",
];

struct Rec {
    name: String,
    seq: Vec<u8>,
    first: bool,
    /// (chrom index, 0-based pos, CIGAR) when aligned.
    aln: (usize, usize, Vec<rust_htslib::bam::record::Cigar>),
    reverse: bool,
    /// The mate's (chrom index, 0-based pos) when the read is paired.
    mate: Option<(usize, usize)>,
    mate_reverse: bool,
    umi: String,
}

struct Fixture {
    index: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
    fasta: PathBuf,
    aligned: PathBuf,
    stripped: PathBuf,
    /// Per junction, (GENEA's last base, GENEB's first base), 1-based.
    walls: Vec<(i64, i64)>,
}

fn build(dir: &Path) -> Fixture {
    use rust_htslib::bam::record::Cigar;
    let chroms: Vec<(String, Vec<u8>)> = (1..=4)
        .map(|i| (format!("chr{i}"), gen_seq(301 + 2 * i as u64, CHROM_LEN)))
        .collect();
    // Two genes per chromosome; a mix of strands so the index is not one strand only.
    let genes = [
        ("GENEA", 0usize, 2_000usize, 5_000usize, '+'),
        ("GENEE", 0, 7_000, 10_000, '+'),
        ("GENEB", 1, 2_000, 5_000, '+'),
        ("GENEF", 1, 7_000, 10_000, '-'),
        ("GENEC", 2, 2_000, 5_000, '-'),
        ("GENEG", 2, 7_000, 10_000, '-'),
        ("GENED", 3, 2_000, 5_000, '+'),
        ("GENEH", 3, 7_000, 10_000, '-'),
    ];
    let mut recs: Vec<Rec> = Vec::new();
    let mut walls = Vec::new();
    for (jn, &(c5, s5, i5, c3, s3, j3, nmol, suffix, mates)) in JUNCTIONS.iter().enumerate() {
        let sense_a = &chroms[c5].1[s5..s5 + 3_000];
        let sense_b = &chroms[c3].1[s3..s3 + 3_000];
        walls.push(((s5 + i5) as i64, (s3 + j3 + 1) as i64));
        for m in 0..nmol {
            // Split reads only: both sides aligned in at least two reads.
            let gl = if mates {
                40 + 7 * m
            } else {
                [40, 55, 60, 90, 95, 105, 70, 100, 65, 110][m]
            };
            let fl = 150 - gl;
            let seq = [&sense_a[i5 - gl..i5], &sense_b[j3..j3 + fl]].concat();
            let (chrom, pos, cig) = if gl >= fl {
                (
                    c5,
                    s5 + i5 - gl,
                    vec![Cigar::Match(gl as u32), Cigar::SoftClip(fl as u32)],
                )
            } else {
                (
                    c3,
                    s3 + j3,
                    vec![Cigar::SoftClip(gl as u32), Cigar::Match(fl as u32)],
                )
            };
            let umi = format!("{}{suffix}", UMIS[m]);
            let name = format!("j{}m{m}", jn + 1);
            if mates {
                // The mate's junction-facing end lies this far before the junction.
                let mend = s5 + i5 - (60 + 23 * m);
                let mseq = chroms[c5].1[mend - 150..mend].to_vec();
                recs.push(Rec {
                    name: name.clone(),
                    seq,
                    first: true,
                    aln: (chrom, pos, cig),
                    reverse: false,
                    mate: Some((c5, mend - 150)),
                    mate_reverse: true,
                    umi: umi.clone(),
                });
                recs.push(Rec {
                    name,
                    seq: mseq,
                    first: false,
                    aln: (c5, mend - 150, vec![Cigar::Match(150)]),
                    reverse: true,
                    mate: Some((chrom, pos)),
                    mate_reverse: false,
                    umi,
                });
            } else {
                recs.push(Rec {
                    name,
                    seq,
                    first: true,
                    aln: (chrom, pos, cig),
                    reverse: false,
                    mate: None,
                    mate_reverse: false,
                    umi,
                });
            }
        }
    }

    let fasta = dir.join("ref.fa");
    {
        let mut body = String::new();
        let mut fai = String::new();
        let mut offset = 0usize;
        for (name, seq) in &chroms {
            let hdr = format!(">{name}\n");
            offset += hdr.len();
            body.push_str(&hdr);
            for chunk in seq.chunks(60) {
                body.push_str(std::str::from_utf8(chunk).unwrap());
                body.push('\n');
            }
            fai.push_str(&format!("{name}\t{}\t{offset}\t60\t61\n", seq.len()));
            offset += seq.len() + seq.len().div_ceil(60);
        }
        std::fs::write(&fasta, body).unwrap();
        std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
    }
    let gtf = dir.join("genes.gtf");
    let mut g = String::new();
    for (name, c, s, e, st) in genes {
        g.push_str(&format!(
            "{}\tt\tgene\t{}\t{e}\t.\t{st}\t.\tgene_name \"{name}\";\n",
            chroms[c].0,
            s + 1
        ));
    }
    std::fs::write(&gtf, g).unwrap();

    let write_bam = |path: &Path, aligned: bool| {
        use rust_htslib::bam::{self, record::Aux, record::CigarString};
        let mut header = bam::Header::new();
        for (name, seq) in &chroms {
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", name);
            sq.push_tag(b"LN", seq.len() as i64);
            header.push_record(&sq);
        }
        let mut out = Vec::new();
        for r in &recs {
            let mut rec = bam::Record::new();
            let qual = vec![35u8; r.seq.len()];
            let mut flags: u16 = 0;
            if r.mate.is_some() {
                flags |= 0x1 | if r.first { 0x40 } else { 0x80 };
            }
            if aligned {
                let (c, pos, cig) = &r.aln;
                rec.set(
                    r.name.as_bytes(),
                    Some(&CigarString(cig.clone())),
                    &r.seq,
                    &qual,
                );
                rec.set_tid(*c as i32);
                rec.set_pos(*pos as i64);
                rec.set_mapq(60);
                if r.reverse {
                    flags |= 0x10;
                }
                if r.mate_reverse {
                    flags |= 0x20;
                }
                match r.mate {
                    Some((mc, mp)) => {
                        rec.set_mtid(mc as i32);
                        rec.set_mpos(mp as i64);
                    }
                    None => {
                        rec.set_mtid(-1);
                        rec.set_mpos(-1);
                    }
                }
            } else {
                // Unaligned: the bases as sequenced.
                let seq = if r.reverse {
                    revcomp(&r.seq)
                } else {
                    r.seq.clone()
                };
                rec.set(r.name.as_bytes(), None, &seq, &qual);
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                flags |= 0x4;
                if r.mate.is_some() {
                    flags |= 0x8;
                }
            }
            rec.set_flags(flags);
            rec.push_aux(b"RX", Aux::String(&r.umi)).unwrap();
            out.push(rec);
        }
        out.sort_by_key(|r| {
            (
                if r.tid() < 0 { i32::MAX } else { r.tid() },
                r.pos(),
                r.qname().to_vec(),
                r.flags(),
            )
        });
        {
            let mut w = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
            for r in &out {
                w.write(r).unwrap();
            }
        }
        bam::index::build(path, None, bam::index::Type::Bai, 1).unwrap();
    };
    let aligned = dir.join("aligned.bam");
    let stripped = dir.join("stripped.bam");
    write_bam(&aligned, true);
    write_bam(&stripped, false);

    let index = dir.join("idx.duckdb");
    common::assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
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
        index.to_str().unwrap(),
    ]);
    let filter = dir.join("ref.duckdb");
    common::assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    let positions = dir.join("ref.positions.duckdb");
    common::assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        positions.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);
    Fixture {
        index,
        filter,
        positions,
        fasta,
        aligned,
        stripped,
        walls,
    }
}

/// Run `fusions` (defaults) on one copy of the reads into `out`.
fn run(fx: &Fixture, bam: &Path, out: &Path, extra: &[&str]) {
    std::fs::create_dir_all(out).unwrap();
    let p = |n: &str| out.join(n).to_str().unwrap().to_string();
    let args: Vec<String> = [
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        fx.positions.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--sample-id",
        "S1",
    ]
    .iter()
    .map(|s| s.to_string())
    .chain([
        "--output".into(),
        p("c.parquet"),
        "--tsv-output".into(),
        p("c.tsv"),
        "--fusion-junction-calls".into(),
        p("c.junctions.tsv"),
        "--breakpoints-output".into(),
        p("c.breakpoints.tsv"),
        "--fusion-html-report".into(),
        p("c.html"),
        "--vcf-output".into(),
        p("c.vcf"),
    ])
    .chain(extra.iter().map(|s| s.to_string()))
    .collect();
    common::assert_kintsugi_success(&args.iter().map(String::as_str).collect::<Vec<_>>());
}

type Row = std::collections::HashMap<String, String>;

/// A TSV's rows, each a column-name -> value map.
fn tsv(path: &Path) -> Vec<Row> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let header: Vec<String> = lines
        .next()
        .unwrap()
        .split('\t')
        .map(str::to_string)
        .collect();
    lines
        .map(|l| {
            header
                .iter()
                .cloned()
                .zip(l.split('\t').map(str::to_string))
                .collect()
        })
        .collect()
}

fn report_json(html: &Path) -> serde_json::Value {
    let text = std::fs::read_to_string(html).unwrap();
    let s = text.find("const REPORT = ").expect("embedded report") + "const REPORT = ".len();
    let e = s + text[s..].find(";</script>").unwrap();
    serde_json::from_str(&text[s..e]).unwrap()
}

fn is(a: &str, b: &str, g1: &str, g2: &str) -> bool {
    (a, b) == (g1, g2) || (a, b) == (g2, g1)
}

/// The VCF's EVENT of each junction record, by its `KS_ISOFORM`, for the pair `KS_GENES` (canonical
/// order, so either of `genes`).
fn vcf_events(path: &Path, genes: &[&str]) -> std::collections::BTreeMap<String, String> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut out = std::collections::BTreeMap::new();
    for l in text.lines().filter(|l| !l.starts_with('#')) {
        let info = l.split('\t').nth(7).unwrap();
        let get = |k: &str| {
            info.split(';')
                .find_map(|kv| kv.strip_prefix(&format!("{k}=")))
                .map(str::to_string)
        };
        if get("KS_TYPE").as_deref() == Some("junction")
            && get("KS_GENES").is_some_and(|g| genes.contains(&g.as_str()))
        {
            out.insert(get("KS_ISOFORM").unwrap(), get("EVENT").unwrap());
        }
    }
    out
}

/// What one run lists for a pair.
#[derive(Debug)]
struct Seen {
    /// The junction TSV's passing rows, strongest (most spanning fragments) first:
    /// (isoform, contig_idx, breakpoint_a, breakpoint_b).
    passing: Vec<(String, String, String, String)>,
    /// The breakpoints TSV's rows, in file order: (isoform, contig_idx, breakpoint_a,
    /// breakpoint_b).
    bp_rows: Vec<(String, String, String, String)>,
    /// The call card's junctions, in card order: (event, isoform, contig_idx, bp_a, bp_b,
    /// representative).
    card: Vec<(Option<String>, u64, u64, i64, i64, bool)>,
    /// The report's modal block, per junction: (isoform, gene_a's brk, gene_b's brk).
    modal: Vec<(Option<u64>, Option<i64>, Option<i64>)>,
    /// The calls TSV's `n_pass_junctions`.
    n_pass: String,
    /// The VCF's EVENT per junction isoform.
    events: std::collections::BTreeMap<String, String>,
}

fn seen(out: &Path, g1: &str, g2: &str) -> Seen {
    let n = |r: &Row| -> u64 { r["n_spanning"].parse().unwrap() };
    let mut passing: Vec<Row> = tsv(&out.join("c.junctions.tsv"))
        .into_iter()
        .filter(|r| is(&r["gene_a"], &r["gene_b"], g1, g2) && r["junction_pass"] == "true")
        .collect();
    passing.sort_by_key(|r| std::cmp::Reverse(n(r)));
    let four = |r: &Row| {
        let c = |k: &str| {
            r.get(k)
                .unwrap_or_else(|| panic!("no `{k}` column: {r:?}"))
                .clone()
        };
        (
            c("isoform"),
            c("contig_idx"),
            c("breakpoint_a"),
            c("breakpoint_b"),
        )
    };
    let bp_rows: Vec<_> = tsv(&out.join("c.breakpoints.tsv"))
        .iter()
        .filter(|r| is(&r["gene_a"], &r["gene_b"], g1, g2))
        .map(four)
        .collect();
    let calls: Vec<Row> = tsv(&out.join("c.tsv"))
        .into_iter()
        .filter(|r| is(&r["gene_a"], &r["gene_b"], g1, g2))
        .collect();
    assert_eq!(calls.len(), 1, "one calls TSV row for {g1}::{g2}");
    let r = report_json(&out.join("c.html"));
    let pair = |c: &&serde_json::Value| {
        is(
            c["gene_a"].as_str().unwrap(),
            c["gene_b"].as_str().unwrap(),
            g1,
            g2,
        )
    };
    let rec = r["calls_of_record"]
        .as_array()
        .unwrap()
        .iter()
        .find(pair)
        .unwrap_or_else(|| panic!("{g1}::{g2} is a call of record"));
    let card = rec["pair_junctions"]
        .as_array()
        .unwrap_or_else(|| panic!("the card lists its junctions: {rec}"))
        .iter()
        .map(|j| {
            (
                j["event"].as_str().map(str::to_string),
                j["isoform"].as_u64().unwrap(),
                j["contig_idx"].as_u64().unwrap(),
                j["bp_a"].as_i64().unwrap(),
                j["bp_b"].as_i64().unwrap(),
                j["representative"].as_bool().unwrap_or(false),
            )
        })
        .collect();
    let call = r["calls"].as_array().unwrap().iter().find(pair).unwrap();
    let modal = call["bp_junctions"]
        .as_array()
        .map(|v| {
            v.iter()
                .map(|j| {
                    (
                        j["isoform"].as_u64(),
                        j["bp"][g1]["brk"].as_i64(),
                        j["bp"][g2]["brk"].as_i64(),
                    )
                })
                .collect()
        })
        .unwrap_or_default();
    Seen {
        passing: passing.iter().map(four).collect(),
        bp_rows,
        card,
        modal,
        n_pass: calls[0]["n_pass_junctions"].clone(),
        events: vcf_events(
            &out.join("c.vcf"),
            &[&format!("{g1}::{g2}"), &format!("{g2}::{g1}")],
        ),
    }
}

/// Every passing junction of a pair is on the call card and in the breakpoints TSV, in one order
/// (the representative, the strongest, first), labelled with the VCF's events; the calls TSV
/// counts them; and the listing does not read the alignment. A pair with one passing junction is
/// listed alone, unmarked.
#[test]
fn every_passing_junction_is_on_the_card_and_in_the_breakpoints_tsv() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let (a_out, s_out) = (dir.path().join("aligned"), dir.path().join("stripped"));
    run(&fx, &fx.aligned, &a_out, &[]);
    run(&fx, &fx.stripped, &s_out, &[]);

    for (tag, out) in [("aligned", &a_out), ("stripped", &s_out)] {
        let v = seen(out, "GENEA", "GENEB");
        let (j1, j2) = (fx.walls[0], fx.walls[1]);
        // The fixture: two passing junctions, J1 the stronger.
        assert_eq!(v.passing.len(), 2, "{tag}: {v:?}");
        let walls = |r: &(String, String, String, String)| (r.2.clone(), r.3.clone());
        let w = |p: (i64, i64)| (p.0.to_string(), p.1.to_string());
        assert_eq!(walls(&v.passing[0]), w(j1), "{tag}: J1 is the stronger");
        assert_eq!(walls(&v.passing[1]), w(j2), "{tag}");
        // The card lists both, strongest first, the first marked as the floor's, each with its
        // own walls and labelled with its VCF event.
        let card: Vec<_> = v
            .card
            .iter()
            .map(|c| (c.1.to_string(), c.2.to_string(), c.3, c.4, c.5))
            .collect();
        assert_eq!(
            card,
            vec![
                (
                    v.passing[0].0.clone(),
                    v.passing[0].1.clone(),
                    j1.0,
                    j1.1,
                    true
                ),
                (
                    v.passing[1].0.clone(),
                    v.passing[1].1.clone(),
                    j2.0,
                    j2.1,
                    false
                ),
            ],
            "{tag}: the card's junctions"
        );
        for c in &v.card {
            assert_eq!(
                c.0.as_ref(),
                v.events.get(&c.1.to_string()),
                "{tag}: the card labels isoform {} with its VCF event",
                c.1
            );
            assert!(
                c.0.is_some(),
                "{tag}: every listed junction has a VCF event"
            );
        }
        // The breakpoints TSV: one row per passing junction, in the card's order.
        let keys = |rows: &[(String, String, String, String)]| -> Vec<(String, String)> {
            rows.iter().map(|r| (r.0.clone(), r.1.clone())).collect()
        };
        assert_eq!(
            keys(&v.bp_rows),
            keys(&v.passing),
            "{tag}: breakpoints TSV rows"
        );
        // Each row's modal estimates are its own junction's: where there is one, it sits nearer
        // its junction's wall than the other junction's. The report's modal block is the TSV's.
        let near = |x: i64, own: i64, other: i64| (x - own).abs() < (x - other).abs();
        for (row, (own, other)) in v.bp_rows.iter().zip([(j1, j2), (j2, j1)]) {
            if let Ok(x) = row.2.parse::<i64>() {
                assert!(near(x, own.0, other.0), "{tag}: {row:?} breakpoint_a");
            }
            if let Ok(x) = row.3.parse::<i64>() {
                assert!(near(x, own.1, other.1), "{tag}: {row:?} breakpoint_b");
            }
        }
        let tsv_modal: Vec<_> = v
            .bp_rows
            .iter()
            .map(|r| {
                (
                    r.0.parse::<u64>().ok(),
                    r.2.parse::<i64>().ok(),
                    r.3.parse::<i64>().ok(),
                )
            })
            .collect();
        assert_eq!(
            v.modal, tsv_modal,
            "{tag}: the modal block is the TSV's rows"
        );
        if tag == "aligned" {
            assert!(
                v.bp_rows.iter().all(|r| r.2 != "NA" && r.3 != "NA"),
                "the aligned copy has estimates on both sides of both junctions: {:?}",
                v.bp_rows
            );
        } else {
            // The stripped copy has no alignment, so no breakpoint estimate: NA on both sides of
            // both junctions, which is what makes the nearness checks above vacuous here (audit 7
            // C7-110), so it is asserted rather than assumed.
            assert!(
                v.bp_rows.iter().all(|r| r.2 == "NA" && r.3 == "NA"),
                "the stripped copy has no estimates: {:?}",
                v.bp_rows
            );
        }
        assert_eq!(v.n_pass, "2", "{tag}: n_pass_junctions");

        // A pair with one passing junction: one card junction, unmarked, labelled; one row.
        let one = seen(out, "GENED", "GENEE");
        assert_eq!(one.passing.len(), 1, "{tag}: {one:?}");
        assert_eq!(one.card.len(), 1, "{tag}");
        // Its walls are the junction TSV's (here a base of chance microhomology at the join
        // puts GENEE's wall one base before the fixture's join point, as the wall rule says).
        assert_eq!(
            (one.card[0].3.to_string(), one.card[0].4.to_string()),
            (one.passing[0].2.clone(), one.passing[0].3.clone()),
            "{tag}: the single junction's walls"
        );
        assert_eq!(one.passing[0].2, fx.walls[2].0.to_string(), "{tag}");
        assert!(
            one.card[0].5,
            "{tag}: the one junction is the representative"
        );
        assert_eq!(
            one.card[0].0.as_ref(),
            one.events.get(&one.card[0].1.to_string())
        );
        assert_eq!(keys(&one.bp_rows), keys(&one.passing), "{tag}");
        assert_eq!(one.n_pass, "1", "{tag}");
    }
    // The listing does not read the alignment.
    let (a, s) = (
        seen(&a_out, "GENEA", "GENEB"),
        seen(&s_out, "GENEA", "GENEB"),
    );
    let ids = |v: &Seen| -> Vec<(String, String)> {
        v.bp_rows
            .iter()
            .map(|r| (r.0.clone(), r.1.clone()))
            .collect()
    };
    let cards = |v: &Seen| -> Vec<(u64, u64)> { v.card.iter().map(|c| (c.1, c.2)).collect() };
    assert_eq!(
        ids(&a),
        ids(&s),
        "the breakpoints TSV's junctions moved without alignments"
    );
    assert_eq!(
        cards(&a),
        cards(&s),
        "the card's junctions moved without alignments"
    );
}

/// With `--fusion-vaf-output`, each passing junction has its own VAF, anchored at its own
/// breakpoints: the VAF TSV has one row per measured junction, named by `isoform`/`contig_idx`
/// in the breakpoints TSV's order, the calls TSV's `vaf` is the representative's (the first), and
/// each junction's own VCF records carry their own junction's `KS_VAF`.
#[test]
fn each_passing_junction_has_its_own_vaf() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let out = dir.path().join("vaf");
    let vaf = out.join("c.vaf.tsv");
    run(
        &fx,
        &fx.aligned,
        &out,
        &["--fusion-vaf-output", vaf.to_str().unwrap()],
    );
    let rows: Vec<Row> = tsv(&vaf)
        .into_iter()
        .filter(|r| is(&r["gene_a"], &r["gene_b"], "GENEA", "GENEB"))
        .collect();
    let bp: Vec<(String, String)> = tsv(&out.join("c.breakpoints.tsv"))
        .iter()
        .filter(|r| is(&r["gene_a"], &r["gene_b"], "GENEA", "GENEB"))
        .map(|r| (r["isoform"].clone(), r["contig_idx"].clone()))
        .collect();
    let keys: Vec<(String, String)> = rows
        .iter()
        .map(|r| (r["isoform"].clone(), r["contig_idx"].clone()))
        .collect();
    assert_eq!(
        keys, bp,
        "one VAF row per passing junction, in the breakpoints TSV's order"
    );
    // The calls TSV's vaf is the representative's (rounded to five places in both).
    let call: Vec<Row> = tsv(&out.join("c.tsv"))
        .into_iter()
        .filter(|r| is(&r["gene_a"], &r["gene_b"], "GENEA", "GENEB"))
        .collect();
    assert_eq!(
        call[0]["vaf"], rows[0]["vaf"],
        "the call's VAF is its representative's"
    );
    // Each junction's VCF records carry their own junction's VAF.
    let text = std::fs::read_to_string(out.join("c.vcf")).unwrap();
    let mut by_isoform: std::collections::BTreeMap<String, std::collections::BTreeSet<String>> =
        Default::default();
    for l in text.lines().filter(|l| !l.starts_with('#')) {
        let info = l.split('\t').nth(7).unwrap();
        let get = |k: &str| {
            info.split(';')
                .find_map(|kv| kv.strip_prefix(&format!("{k}=")))
                .map(str::to_string)
        };
        let genes = get("KS_GENES").unwrap_or_default();
        if get("KS_TYPE").as_deref() == Some("junction")
            && (genes == "GENEA::GENEB" || genes == "GENEB::GENEA")
        {
            by_isoform
                .entry(get("KS_ISOFORM").unwrap())
                .or_default()
                .insert(get("KS_VAF").unwrap_or_else(|| "absent".into()));
        }
    }
    for r in &rows {
        let want: f64 = r["vaf"].parse().unwrap();
        let got = by_isoform
            .get(&r["isoform"])
            .unwrap_or_else(|| panic!("no VCF records for isoform {}", r["isoform"]));
        assert_eq!(got.len(), 1, "one VAF per junction's records: {got:?}");
        let got: f64 = got.iter().next().unwrap().parse().unwrap();
        assert!(
            (got - want).abs() < 1e-4,
            "isoform {}: VCF KS_VAF {got} vs VAF TSV {want}",
            r["isoform"]
        );
    }
}

/// VAF is written on a call's records only (audit 6, C6-026; Mark's decision). With the support
/// floor out of reach every junction is rejected (`lowfrag`), yet the VAF pass still measures
/// each pair's representative junction (the VAF TSV has its row, with a VAF): its VCF records,
/// written as judged candidates, carry no `KS_VAF`/`KS_VAF_CI`, and their `VF`/`AF` sample
/// values are `.`.
#[test]
fn a_rejected_junction_the_vaf_pass_measured_carries_no_vaf_in_the_vcf() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let out = dir.path().join("floor");
    let vaf = out.join("c.vaf.tsv");
    run(
        &fx,
        &fx.aligned,
        &out,
        &[
            "--fusion-vaf-output",
            vaf.to_str().unwrap(),
            "--min-contig-molecules",
            "1000",
        ],
    );
    // The fixture's shape: a measured VAF on a junction of a pair that is no call.
    let measured: Vec<Row> = tsv(&vaf)
        .into_iter()
        .filter(|r| r["vaf"].parse::<f64>().is_ok())
        .collect();
    assert!(
        !measured.is_empty(),
        "the VAF pass measured a rejected junction"
    );
    let text = std::fs::read_to_string(out.join("c.vcf")).unwrap();
    let header = text
        .lines()
        .find(|l| l.starts_with("#CHROM"))
        .unwrap()
        .to_string();
    assert!(header.contains("FORMAT"), "{header}");
    let junction: Vec<Vec<&str>> = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|f| f[7].contains("KS_TYPE=junction;"))
        .collect();
    assert!(
        !junction.is_empty(),
        "rejected junctions are written:\n{text}"
    );
    for f in &junction {
        assert_ne!(f[6], "PASS", "no junction is a call here: {f:?}");
        assert!(
            !f[7].contains("KS_VAF"),
            "a rejected junction carries no VAF: {f:?}"
        );
        let keys: Vec<&str> = f[8].split(':').collect();
        let vals: Vec<&str> = f[9].split(':').collect();
        for (k, v) in keys.iter().zip(&vals) {
            if *k == "VF" || *k == "AF" {
                assert_eq!(*v, ".", "{k} on a rejected junction: {f:?}");
            }
        }
        assert!(keys.contains(&"VF"), "VAF was requested: {f:?}");
    }
    for r in &measured {
        let (a, b) = (r["gene_a"].as_str(), r["gene_b"].as_str());
        assert!(
            junction.iter().any(|f| {
                f[7].contains(&format!("KS_GENES={a}::{b};"))
                    || f[7].contains(&format!("KS_GENES={b}::{a};"))
            }),
            "the measured junction of {a}::{b} is in the VCF:\n{text}"
        );
    }
}
