//! One representative junction per call, in every view (D1-D3).
//!
//! A PASS call's representative junction is chosen once, from one own-verdict source, and every
//! view names that junction: the call card, the breakpoints TSV, the VAF anchor, and the VCF's
//! call record (`FILTER=junction_span` when no junction of the call clears the spanning gate).
//! It used to be two rules: the VCF took the first junction whose own verdict passes, the other
//! views the strongest that orients the pair, so a call none of whose junctions cleared the gate
//! could name one junction on its card and another in its VCF record.
//!
//! The eligible junctions are the PASS junctions not oriented AGAINST the pair: one with no order
//! of its own (its contig reads one gene in sense and the other antisense) competes beside the
//! ones that orient the pair (D3), and the reciprocal never sets the breakpoints.
//!
//! Synthetic fixture, GENEA (+, chr1) :: GENEB (+, chr2), single-end 150-base split reads, each
//! molecule its own RX tag.

#[allow(dead_code)]
mod common;

use std::collections::BTreeMap;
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
/// GENEA (chr1) and GENEB (chr2) start here (0-based), forward strand, 3 kb each.
const GENE_START: usize = 2_000;

/// One junction: GENEA sense up to offset `a` (its last base), then GENEB from offset `b`: read
/// in sense from `b` (its first base) up, or, `antisense`, read antisense from `b` (its first
/// base) down. `molecules` molecules, each read `copies` times (same bases, same RX tag, distinct
/// read names), GENEA's share of each read taken from `gl`.
struct Jx {
    a: usize,
    b: usize,
    antisense: bool,
    molecules: usize,
    copies: usize,
    suffix: &'static str,
}

/// GENEA's share of each molecule's read (bases before the join), molecule by molecule.
const GL: [usize; 10] = [40, 55, 60, 90, 95, 105, 70, 100, 65, 110];
const UMIS: [&str; 10] = [
    "AACGTT", "CAGTCA", "GTACGA", "TTCAGC", "ACGGAT", "CGTTAG", "GATCCA", "TGAGTC", "AGCTTG",
    "CTGAAC",
];

struct Fixture {
    index: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
    fasta: PathBuf,
    bam: PathBuf,
}

/// Write the genome, annotation, reads (`aligned`: as a split-read aligner writes them, else
/// unaligned) and the three indexes into `dir`.
fn build(dir: &Path, junctions: &[Jx], aligned: bool) -> Fixture {
    use rust_htslib::bam::{self, record::Aux, record::Cigar, record::CigarString};
    let chroms: Vec<(String, Vec<u8>)> = (1..=2)
        .map(|i| (format!("chr{i}"), gen_seq(501 + 2 * i as u64, CHROM_LEN)))
        .collect();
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
    let genes = [
        ("GENEA", 0usize, 2_000usize, 5_000usize, '+'),
        ("GENEC", 0, 7_000, 10_000, '-'),
        ("GENEB", 1, 2_000, 5_000, '+'),
        ("GENED", 1, 7_000, 10_000, '-'),
    ];
    let mut g = String::new();
    for (name, c, s, e, st) in genes {
        g.push_str(&format!(
            "{}\tt\tgene\t{}\t{e}\t.\t{st}\t.\tgene_name \"{name}\";\n",
            chroms[c].0,
            s + 1
        ));
    }
    std::fs::write(&gtf, g).unwrap();

    let sense_a = &chroms[0].1[GENE_START..GENE_START + 3_000];
    let sense_b = &chroms[1].1[GENE_START..GENE_START + 3_000];
    let mut header = bam::Header::new();
    for (name, seq) in &chroms {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", name);
        sq.push_tag(b"LN", seq.len() as i64);
        header.push_record(&sq);
    }
    let mut out = Vec::new();
    for (jn, j) in junctions.iter().enumerate() {
        for m in 0..j.molecules {
            let gl = GL[m];
            let fl = 150 - gl;
            let b_part = if j.antisense {
                revcomp(&sense_b[j.b + 1 - fl..=j.b])
            } else {
                sense_b[j.b..j.b + fl].to_vec()
            };
            let seq = [&sense_a[j.a + 1 - gl..=j.a], &b_part[..]].concat();
            let umi = format!("{}{}", UMIS[m], j.suffix);
            for c in 0..j.copies {
                let mut rec = bam::Record::new();
                let name = format!("j{}m{m}c{c}", jn + 1);
                let qual = vec![35u8; seq.len()];
                if aligned {
                    assert!(
                        !j.antisense,
                        "aligned reads are written for sense joins only"
                    );
                    let (tid, pos, cig) = if gl >= fl {
                        (
                            0,
                            GENE_START + j.a + 1 - gl,
                            vec![Cigar::Match(gl as u32), Cigar::SoftClip(fl as u32)],
                        )
                    } else {
                        (
                            1,
                            GENE_START + j.b,
                            vec![Cigar::SoftClip(gl as u32), Cigar::Match(fl as u32)],
                        )
                    };
                    rec.set(name.as_bytes(), Some(&CigarString(cig)), &seq, &qual);
                    rec.set_tid(tid);
                    rec.set_pos(pos as i64);
                    rec.set_mapq(60);
                    rec.set_mtid(-1);
                    rec.set_mpos(-1);
                    rec.set_flags(0);
                } else {
                    rec.set(name.as_bytes(), None, &seq, &qual);
                    rec.set_tid(-1);
                    rec.set_pos(-1);
                    rec.set_mtid(-1);
                    rec.set_mpos(-1);
                    rec.set_flags(0x4);
                }
                rec.push_aux(b"RX", Aux::String(&umi)).unwrap();
                out.push(rec);
            }
        }
    }
    out.sort_by_key(|r| {
        (
            if r.tid() < 0 { i32::MAX } else { r.tid() },
            r.pos(),
            r.qname().to_vec(),
        )
    });
    let bam_path = dir.join("reads.bam");
    {
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for r in &out {
            w.write(r).unwrap();
        }
    }
    bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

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
        bam: bam_path,
    }
}

/// Run `fusions` (defaults plus `extra`) into `out`.
fn run(fx: &Fixture, out: &Path, extra: &[&str]) {
    std::fs::create_dir_all(out).unwrap();
    let p = |n: &str| out.join(n).to_str().unwrap().to_string();
    let mut args: Vec<String> = [
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        fx.bam.to_str().unwrap(),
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
        "--breakends",
        "false",
        "--breakend-names",
        "false",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    for (flag, name) in [
        ("--output", "c.parquet"),
        ("--tsv-output", "c.tsv"),
        ("--fusion-junction-calls", "c.junctions.tsv"),
        ("--breakpoints-output", "c.breakpoints.tsv"),
        ("--fusion-html-report", "c.html"),
        ("--vcf-output", "c.vcf"),
    ] {
        args.push(flag.into());
        args.push(p(name));
    }
    args.extend(extra.iter().map(|s| s.to_string()));
    common::assert_kintsugi_success(&args.iter().map(String::as_str).collect::<Vec<_>>());
}

type Row = std::collections::HashMap<String, String>;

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

fn ab(r: &Row) -> bool {
    let (a, b) = (r["gene_a"].as_str(), r["gene_b"].as_str());
    (a, b) == ("GENEA", "GENEB") || (a, b) == ("GENEB", "GENEA")
}

fn report_json(html: &Path) -> serde_json::Value {
    let text = std::fs::read_to_string(html).unwrap();
    let s = text.find("const REPORT = ").expect("embedded report") + "const REPORT = ".len();
    let e = s + text[s..].find(";</script>").unwrap();
    serde_json::from_str(&text[s..e]).unwrap()
}

/// The GENEA::GENEB call of record on the card.
fn card(out: &Path) -> serde_json::Value {
    let r = report_json(&out.join("c.html"));
    r["calls_of_record"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| {
            let (a, b) = (c["gene_a"].as_str().unwrap(), c["gene_b"].as_str().unwrap());
            (a, b) == ("GENEA", "GENEB") || (a, b) == ("GENEB", "GENEA")
        })
        .expect("GENEA::GENEB is a call of record")
        .clone()
}

/// One VCF data line: CHROM, POS, ID, FILTER and the INFO map.
#[derive(Debug)]
struct VcfRec {
    chrom: String,
    pos: i64,
    filter: String,
    info: BTreeMap<String, String>,
}

/// The GENEA::GENEB junction records.
fn vcf_junction_records(path: &Path) -> Vec<VcfRec> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let info = f[7]
                .split(';')
                .map(|kv| match kv.split_once('=') {
                    Some((k, v)) => (k.to_string(), v.to_string()),
                    None => (kv.to_string(), String::new()),
                })
                .collect();
            VcfRec {
                chrom: f[0].into(),
                pos: f[1].parse().unwrap(),
                filter: f[6].into(),
                info,
            }
        })
        .filter(|r| {
            r.info.get("KS_TYPE").map(String::as_str) == Some("junction")
                && r.info
                    .get("KS_GENES")
                    .is_some_and(|g| g == "GENEA::GENEB" || g == "GENEB::GENEA")
        })
        .collect()
}

/// D1. A PASS call none of whose junctions clears the spanning gate, with two junctions whose
/// own verdicts pass: X, first in junction order (12 spanning fragments, 4 molecules each read
/// three times), and Y, the stronger by independent molecules (10 spanning fragments, 10
/// molecules, five split reads aligned on each gene, enough for a VAF). The representative is Y, and every view names Y: the call card, the breakpoints
/// TSV, the VAF anchor (the VAF TSV and the calls TSV's `vaf`), and the VCF's call record
/// (`FILTER=junction_span`), which carries Y's `KS_VAF`. X is written as a junction that failed
/// the gate. At f7d38ea the VCF's call record was X (the first own-PASS junction), while the card,
/// the breakpoints TSV and the VAF named Y, and the call record carried no VAF.
#[test]
fn a_gate_failed_call_is_written_through_the_junction_its_card_names() {
    let dir = TempDir::new().unwrap();
    let fx = build(
        dir.path(),
        &[
            Jx {
                a: 1_499,
                b: 1_000,
                antisense: false,
                molecules: 4,
                copies: 3,
                suffix: "+CCA",
            },
            Jx {
                a: 1_199,
                b: 1_300,
                antisense: false,
                molecules: 10,
                copies: 1,
                suffix: "+GGA",
            },
        ],
        true,
    );
    let out = dir.path().join("run");
    let vaf = out.join("c.vaf.tsv");
    run(
        &fx,
        &out,
        &[
            "--min-junction-spanning-molecules",
            "13",
            "--fusion-vaf-output",
            vaf.to_str().unwrap(),
        ],
    );

    // The fixture's shape: two junctions, both own-PASS, neither past the gate, X first.
    let jrows: Vec<Row> = tsv(&out.join("c.junctions.tsv"))
        .into_iter()
        .filter(ab)
        .collect();
    assert_eq!(jrows.len(), 2, "{jrows:?}");
    for r in &jrows {
        assert_eq!(r["junction_filter"], "PASS", "{r:?}");
        assert_eq!(r["junction_pass"], "false", "{r:?}");
    }
    assert_eq!(
        (
            jrows[0]["n_spanning"].as_str(),
            jrows[1]["n_spanning"].as_str()
        ),
        ("12", "10"),
        "X (12 fragments) is first in junction order: {jrows:?}"
    );
    let y_iso = jrows[1]["isoform"].clone();
    let x_iso = jrows[0]["isoform"].clone();
    let calls: Vec<Row> = tsv(&out.join("c.tsv")).into_iter().filter(ab).collect();
    assert_eq!(calls.len(), 1);
    assert_eq!(
        calls[0]["filter"], "PASS",
        "the call passes: {:?}",
        calls[0]
    );

    // The card: Y alone, the representative.
    let c = card(&out);
    let pjs = c["pair_junctions"].as_array().expect("the card lists Y");
    assert_eq!(pjs.len(), 1, "{pjs:?}");
    assert_eq!(pjs[0]["isoform"].to_string(), y_iso, "the card names Y");
    assert_eq!(pjs[0]["representative"], true);
    // The breakpoints TSV: one row, Y.
    let bp: Vec<Row> = tsv(&out.join("c.breakpoints.tsv"))
        .into_iter()
        .filter(ab)
        .collect();
    assert_eq!(bp.len(), 1, "{bp:?}");
    assert_eq!(bp[0]["isoform"], y_iso, "the breakpoints TSV names Y");
    // The VAF anchor: Y, and the calls TSV's vaf is Y's.
    let vrows: Vec<Row> = tsv(&vaf).into_iter().filter(ab).collect();
    assert_eq!(vrows.len(), 1, "{vrows:?}");
    assert_eq!(vrows[0]["isoform"], y_iso, "the VAF is measured at Y");
    let y_vaf: f64 = vrows[0]["vaf"]
        .parse()
        .unwrap_or_else(|_| panic!("Y's VAF was measured: {:?}", vrows[0]));
    assert_eq!(calls[0]["vaf"], vrows[0]["vaf"]);

    // The VCF: the call record (junction_span) is Y, labelled with the card's event, and carries
    // Y's VAF; X is written as a junction that failed the gate.
    let recs = vcf_junction_records(&out.join("c.vcf"));
    let span: Vec<&VcfRec> = recs
        .iter()
        .filter(|r| r.filter == "junction_span")
        .collect();
    assert!(!span.is_empty(), "the call has a VCF call record: {recs:?}");
    for r in &span {
        assert_eq!(
            r.info["KS_ISOFORM"], y_iso,
            "the VCF writes the call through Y: {r:?}"
        );
        assert_eq!(
            Some(&r.info["EVENT"]),
            pjs[0]["event"].as_str().map(str::to_string).as_ref(),
            "the card labels Y with its VCF event: {r:?}"
        );
        let got: f64 = r
            .info
            .get("KS_VAF")
            .unwrap_or_else(|| panic!("the call record carries KS_VAF: {r:?}"))
            .parse()
            .unwrap();
        assert!((got - y_vaf).abs() < 1e-4, "{got} vs {y_vaf}");
    }
    let x: Vec<&VcfRec> = recs
        .iter()
        .filter(|r| r.info["KS_ISOFORM"] == x_iso)
        .collect();
    assert!(!x.is_empty(), "X is written: {recs:?}");
    for r in &x {
        assert_eq!(r.filter, "junction_spanning", "{r:?}");
        assert!(!r.info.contains_key("KS_VAF"), "{r:?}");
    }
}

/// D3. A junction with no 5'->3' order of its own competes beside the ones that orient the pair.
/// U reads GENEA in sense then GENEB antisense (no order of its own) and clears the spanning gate
/// (10 molecules); O reads both genes in sense (GENEA 5') and its own verdict passes, but it does
/// not clear the gate (6 molecules under a floor of 9). U represents the call: the card lists U
/// alone (it was O, below the floor, with U behind it), with each gene on its own chromosome and
/// wall, as the junction TSV and the VCF's PASS records place them; nothing swaps the genes of an
/// unoriented row.
#[test]
fn an_unoriented_gated_junction_represents_the_call_with_its_own_genes() {
    let dir = TempDir::new().unwrap();
    // U: GENEA up to 1399, then GENEB antisense from 2299 down. O: GENEA up to 1099, GENEB sense
    // from 1600.
    let fx = build(
        dir.path(),
        &[
            Jx {
                a: 1_399,
                b: 2_299,
                antisense: true,
                molecules: 10,
                copies: 1,
                suffix: "+CCA",
            },
            Jx {
                a: 1_099,
                b: 1_600,
                antisense: false,
                molecules: 6,
                copies: 1,
                suffix: "+GGA",
            },
        ],
        false,
    );
    let out = dir.path().join("run");
    run(&fx, &out, &["--min-junction-spanning-molecules", "9"]);

    let jrows: Vec<Row> = tsv(&out.join("c.junctions.tsv"))
        .into_iter()
        .filter(ab)
        .collect();
    assert_eq!(jrows.len(), 2, "{jrows:?}");
    let u = jrows
        .iter()
        .find(|r| r["n_spanning"] == "10")
        .unwrap_or_else(|| panic!("U: {jrows:?}"));
    let o = jrows
        .iter()
        .find(|r| r["n_spanning"] == "6")
        .unwrap_or_else(|| panic!("O: {jrows:?}"));
    // The fixture's shape: U unoriented and gated; O oriented, own-PASS, below the floor.
    assert_eq!(u["contig_strand"], ".", "U has no order of its own: {u:?}");
    assert_eq!(u["junction_pass"], "true", "{u:?}");
    assert_ne!(o["contig_strand"], ".", "O orients the pair: {o:?}");
    assert_eq!(o["junction_filter"], "PASS", "{o:?}");
    assert_eq!(o["junction_pass"], "false", "{o:?}");
    let calls: Vec<Row> = tsv(&out.join("c.tsv")).into_iter().filter(ab).collect();
    assert_eq!(calls[0]["partner_order"], "5to3", "O orients the pair");
    assert_eq!(calls[0]["gene_a"], "GENEA");

    // Where each gene's wall is: GENEA on chr1, GENEB on chr2, 1-based.
    let wall_a = (GENE_START + 1_399 + 1) as i64;
    let wall_b = (GENE_START + 2_299 + 1) as i64;
    let near = |x: i64, w: i64| (x - w).abs() <= 3;
    // The junction TSV's own row for U.
    let (ga, gb) = (u["gene_a"].as_str(), u["gene_b"].as_str());
    let (ba, bb): (i64, i64) = (
        u["breakpoint_a"].parse().unwrap(),
        u["breakpoint_b"].parse().unwrap(),
    );
    let tsv_wall = |gene: &str| if gene == ga { ba } else { bb };
    assert!(near(tsv_wall("GENEA"), wall_a), "{u:?}");
    assert!(near(tsv_wall("GENEB"), wall_b), "{u:?}");
    assert!(gb == "GENEA" || gb == "GENEB");

    // The card: U alone, the representative, past the gate; each gene on its own chromosome and
    // at its own wall.
    let c = card(&out);
    let pjs = c["pair_junctions"].as_array().expect("the card lists U");
    assert_eq!(pjs.len(), 1, "the card lists U alone: {pjs:?}");
    let j = &pjs[0];
    assert_eq!(
        j["isoform"].to_string(),
        u["isoform"],
        "the card names U: {j}"
    );
    assert_eq!(j["representative"], true);
    assert_eq!(j["junction_pass"], true, "U clears the gate: {j}");
    assert_eq!(c["pair_junction"]["junction_pass"], true);
    for (g, ch, bp) in [("gene_a", "chrom_a", "bp_a"), ("gene_b", "chrom_b", "bp_b")] {
        let gene = j[g].as_str().unwrap();
        let (want_chrom, want_wall) = match gene {
            "GENEA" => ("chr1", wall_a),
            "GENEB" => ("chr2", wall_b),
            o => panic!("unexpected gene {o}"),
        };
        assert_eq!(j[ch], want_chrom, "{gene} is on {want_chrom}: {j}");
        assert!(
            near(j[bp].as_i64().unwrap(), want_wall),
            "{gene}'s wall on the card: {j}"
        );
        assert_eq!(
            j[bp].as_i64().unwrap(),
            tsv_wall(gene),
            "the TSV's wall: {j}"
        );
    }
    assert_ne!(j["gene_a"], j["gene_b"]);

    // The VCF: U's PASS records place GENEA on chr1 at its wall and GENEB on chr2 at its wall,
    // under the card's event.
    let recs = vcf_junction_records(&out.join("c.vcf"));
    let pass: Vec<&VcfRec> = recs.iter().filter(|r| r.filter == "PASS").collect();
    assert_eq!(pass.len(), 2, "U's BND pair: {recs:?}");
    for r in &pass {
        assert_eq!(r.info["KS_ISOFORM"], u["isoform"], "{r:?}");
        assert_eq!(
            Some(&r.info["EVENT"]),
            j["event"].as_str().map(str::to_string).as_ref(),
            "{r:?}"
        );
        match r.info["KS_GENE"].as_str() {
            "GENEA" => assert!(r.chrom == "chr1" && near(r.pos, wall_a), "{r:?}"),
            "GENEB" => assert!(r.chrom == "chr2" && near(r.pos, wall_b), "{r:?}"),
            o => panic!("unexpected KS_GENE {o}: {r:?}"),
        }
    }
    let o_recs: Vec<&VcfRec> = recs
        .iter()
        .filter(|r| r.info["KS_ISOFORM"] == o["isoform"])
        .collect();
    assert!(
        o_recs.iter().all(|r| r.filter == "junction_spanning"),
        "{o_recs:?}"
    );
}
