//! A junction contig one of whose genes' runs is not placed (audit 7, D4-1), end to end at the
//! recommended index recipe and the binary's defaults.
//!
//! GENEA chr1:[2000,5000) `+`; GENEB chr2:[2000,5000), on `-` (the join is then GENEB
//! ANTISENSE: head to head, no strand reads both genes in sense, no 5'->3' order exists) or on
//! `+` (a plain sense A::B); chr3 carries no gene. The fusion DNA is GENEA's `+` strand up to
//! sense offset 1500 joined to GENEB's genomic `+` strand from offset 1000 rightward. Five
//! molecules, distinct tags and starts: R1 crosses the junction with 60..80 bases of GENEA and
//! 90 of GENEB (written as a split-read aligner writes it: primary on GENEA, GENEB soft-clipped),
//! R2 lies in GENEB 300+ bases away on the reverse strand.
//!
//! In a `depleted` genome an exact copy of GENEB's first 87 junction-flank bases sits on chr3,
//! the three bases after it (and the one before) changed. The recommended index drops every GENEB
//! k-mer the copy holds (two genome copies) and the one straddling it by a base (a Hamming-1
//! neighbour), so the contig's 90-base GENEB side carries 2 indexed k-mers: GENEB's run is not
//! placed and its wall is NA. The reference still spells those 90 bases once in GENEB's window,
//! so the shortarm reference-window rescue clears the arm, and the contig passed on support
//! alone, with gene A's sense alone naming a 5'->3' order.
//!
//! The decision (option 3): an unplaced run names nothing (`partner_order=index`,
//! `contig_strand=.`), and the rescue's window placement is a locality prior, disclosed, never
//! used for walls or order: the contig fails `wall_na`, flagged `rescue_would_pass`.

#[allow(dead_code)]
mod common;

use std::collections::HashMap;
use std::path::Path;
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

/// The next base in `ACGT` order: a substitution that is never the base itself.
fn next_base(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// Both genes start here on their chromosome, 3000 bases.
const G0: usize = 2000;
/// GENEA's last base before the junction, sense offset (exclusive end of its part).
const X: usize = 1500;
/// GENEB's first base after the junction, offset into its genomic `+` strand.
const Y: usize = 1000;
/// The planted copy of GENEB's junction flank, and the contig's GENEB side.
const D: usize = 87;
const LB: usize = 90;
/// The `clean_second` junction: GENEA up to sense offset 2300, GENEB from 2000, both unique.
const X2: usize = 2300;
const Y2: usize = 2000;
const UMIS2: [&str; 5] = [
    "GATCA+TGCAT",
    "TCGAT+AGCTA",
    "CTAGC+GACTG",
    "AGTCG+CTGAC",
    "GCATG+TACGT",
];
const UMIS: [&str; 5] = [
    "AACGT+CCATG",
    "CAGTA+GGTCA",
    "GTACC+TTGAC",
    "TTCAG+ACGTA",
    "ACGGT+CGTAC",
];

#[derive(Clone, Copy, Debug)]
struct Fixture {
    /// GENEB's junction flank has a copy on chr3: its run is not placed.
    depleted: bool,
    /// GENEB is annotated on `-`: the join is antisense (head to head).
    antisense: bool,
    /// GENEB is the index's first gene and the stored contig reads GENEB first: the unplaced
    /// run is the FIRST gene's (`(None, Some(b))`). Genes are numbered by chromosome NAME
    /// (`build_fusion_index`, audit 7 C7-062), so GENEB's chromosome is named chr1 and GENEA's
    /// chr2 (it reordered the FASTA, which numbered genes before C7-062 and has not since).
    /// The reads' GENEB ends are then ragged too (90, 90, 85, 80, 75 bases), since the stored
    /// contig's start positions are where they end in GENEB, and five reads ending on one base
    /// fail `samestart` (two still reach 90, so the contig's GENEB side is the same 90 bases).
    mirror: bool,
    /// A second junction of the same pair, away from the planted copy: both runs placed, both
    /// walls read, a PASS junction beside the `wall_na` one.
    clean_second: bool,
}

/// What a run at the defaults wrote.
struct Out {
    junctions: Vec<HashMap<String, String>>,
    calls: Vec<HashMap<String, String>>,
    /// The junction contigs' FASTA header fields.
    contigs: Vec<HashMap<String, String>>,
    /// Every contig as written: (header fields, sequence).
    written: Vec<(HashMap<String, String>, Vec<u8>)>,
    /// The novel k-mers TSV's rows.
    novel: Vec<HashMap<String, String>>,
    /// The molecules TSV's rows.
    molecules: Vec<HashMap<String, String>>,
    /// The HTML report's embedded data (`REPORT`).
    report: serde_json::Value,
    /// `kintsugi genotype` of the same BAM from this run's novel and junction TSVs: its rows.
    genotype: Vec<HashMap<String, String>>,
    /// Every read's bases as built, by `<qname>/<mate>`.
    reads: HashMap<String, Vec<u8>>,
    /// The two genes' sense sequences as the fixture built them (GENEA, GENEB `+`).
    a_sense: Vec<u8>,
    b_plus: Vec<u8>,
    /// The VCF's records, split on tabs.
    vcf: Vec<Vec<String>>,
    /// The whole VCF, header included.
    vcf_text: String,
    /// The breakpoints TSV's rows: a pair's representative junction first.
    breakpoints: Vec<HashMap<String, String>>,
    qc: serde_json::Value,
}

fn read_tsv(path: &Path) -> Vec<HashMap<String, String>> {
    let tsv = std::fs::read_to_string(path).unwrap();
    let mut lines = tsv.lines();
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

/// A row's column, `<absent>` when the file has no such column (so an assertion shows the row).
fn col<'a>(row: &'a HashMap<String, String>, k: &str) -> &'a str {
    row.get(k).map_or("<absent>", String::as_str)
}

fn genome(depleted: bool) -> Vec<(String, Vec<u8>)> {
    let c1 = gen_seq(1101, 12_000);
    let c2 = gen_seq(1103, 12_000);
    let mut c3 = gen_seq(1105, 12_000);
    if depleted {
        let flank = &c2[G0 + Y..G0 + Y + D];
        c3[5000..5000 + D].copy_from_slice(flank);
        // Only the Hamming-1 straddler of the copy's last k-mer is dropped: the bases past the
        // copy (and the one before it) differ from GENEB's.
        for i in 0..3 {
            c3[5000 + D + i] = next_base(c2[G0 + Y + D + i]);
        }
        c3[4999] = next_base(c2[G0 + Y - 1]);
    }
    vec![
        ("chr1".to_string(), c1),
        ("chr2".to_string(), c2),
        ("chr3".to_string(), c3),
    ]
}

/// Write the fixture, build the index recipe and the reference sidecars, run
/// `kintsugi fusions` at its defaults, read every output back.
fn run(fx: Fixture) -> Out {
    use rust_htslib::bam::{self, record::Aux, record::Cigar, record::CigarString};
    let tmp = TempDir::new().unwrap();
    let dir = tmp.path();
    let p = |f: &str| dir.join(f).to_str().unwrap().to_string();
    let mut chroms = genome(fx.depleted);
    let (a_sense, b_plus) = (
        chroms[0].1[G0..G0 + 3000].to_vec(),
        chroms[1].1[G0..G0 + 3000].to_vec(),
    );
    // GENEA's and GENEB's chromosome names: swapped by `mirror`, so GENEB numbers first.
    let (ca, cb) = if fx.mirror {
        ("chr2", "chr1")
    } else {
        ("chr1", "chr2")
    };
    if fx.mirror {
        chroms[0].0 = ca.to_string();
        chroms[1].0 = cb.to_string();
        chroms.swap(0, 1);
    }
    let tid = |name: &str| chroms.iter().position(|(n, _)| n == name).unwrap() as i32;

    let mut body = String::new();
    let mut fai = String::new();
    let mut offset = 0usize;
    for (name, seq) in &chroms {
        let hdr = format!(">{name}\n");
        offset += hdr.len();
        body.push_str(&hdr);
        body.push_str(std::str::from_utf8(seq).unwrap());
        body.push('\n');
        fai.push_str(&format!(
            "{name}\t{}\t{offset}\t{}\t{}\n",
            seq.len(),
            seq.len(),
            seq.len() + 1
        ));
        offset += seq.len() + 1;
    }
    std::fs::write(p("ref.fa"), body).unwrap();
    std::fs::write(p("ref.fa.fai"), fai).unwrap();
    let b_strand = if fx.antisense { '-' } else { '+' };
    std::fs::write(
        p("genes.gtf"),
        format!(
            "{ca}\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"GENEA\";\n\
             {cb}\tt\tgene\t{}\t{}\t.\t{b_strand}\t.\tgene_name \"GENEB\";\n",
            G0 + 1,
            G0 + 3000,
            G0 + 1,
            G0 + 3000
        ),
    )
    .unwrap();

    let mut header = bam::Header::new();
    for (name, seq) in &chroms {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", name);
        sq.push_tag(b"LN", seq.len() as i64);
        header.push_record(&sq);
    }
    let mut rg = bam::header::HeaderRecord::new(b"RG");
    rg.push_tag(b"ID", "rg1");
    rg.push_tag(b"SM", "SAMPLE01");
    header.push_record(&rg);
    let mut recs = Vec::new();
    // The junction at (X, Y); with `clean_second`, a second junction of the pair at (X2, Y2),
    // away from the planted copy, read by five more molecules with their own tags.
    let mut sets = vec![(X, Y, "m", &UMIS)];
    if fx.clean_second {
        sets.push((X2, Y2, "n", &UMIS2));
    }
    let mut reads: HashMap<String, Vec<u8>> = HashMap::new();
    for (x, y, name, umis) in sets {
        for (i, g) in [60usize, 65, 70, 75, 80].into_iter().enumerate() {
            let lb = if fx.mirror {
                [LB, LB, 85, 80, 75][i]
            } else {
                LB
            };
            let r1 = [&a_sense[x - g..x], &b_plus[y..y + lb]].concat();
            let lo = y + 300 + 7 * i;
            let r2 = b_plus[lo..lo + 150].to_vec();
            reads.insert(format!("{name}{i}/1"), r1.clone());
            reads.insert(format!("{name}{i}/2"), r2.clone());
            let (t1, p1) = (tid(ca), (G0 + x - g) as i64);
            let (t2, p2) = (tid(cb), (G0 + lo) as i64);
            for (mate, seq, (t, pos), (mt, mpos)) in
                [(1, &r1, (t1, p1), (t2, p2)), (2, &r2, (t2, p2), (t1, p1))]
            {
                let cig = if mate == 1 {
                    vec![Cigar::Match(g as u32), Cigar::SoftClip(lb as u32)]
                } else {
                    vec![Cigar::Match(150)]
                };
                let mut rec = bam::Record::new();
                rec.set(
                    format!("{name}{i}").as_bytes(),
                    Some(&CigarString(cig)),
                    seq,
                    &vec![40u8; seq.len()],
                );
                rec.set_tid(t);
                rec.set_pos(pos);
                rec.set_mapq(60);
                rec.set_mtid(mt);
                rec.set_mpos(mpos);
                // R1 forward with its mate reversed; R2 reversed.
                rec.set_flags(if mate == 1 {
                    0x1 | 0x40 | 0x20
                } else {
                    0x1 | 0x80 | 0x10
                });
                rec.push_aux(b"RX", Aux::String(umis[i])).unwrap();
                rec.push_aux(b"RG", Aux::String("rg1")).unwrap();
                recs.push(rec);
            }
        }
    }
    recs.sort_by_key(|r| (r.tid(), r.pos(), r.qname().to_vec()));
    {
        let mut w = bam::Writer::from_path(p("r.bam"), &header, bam::Format::Bam).unwrap();
        for r in &recs {
            w.write(r).unwrap();
        }
    }
    bam::index::build(p("r.bam"), None, bam::index::Type::Bai, 1).unwrap();

    // The index recipe (docs/CONFIGURATION.md): genome-unique k-mers only.
    common::assert_kintsugi_success(&[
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
    common::assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        &p("ref.fa"),
        "--output",
        &p("ref.kmers"),
        "--bits-per-kmer",
        "16",
    ]);
    common::assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        &p("ref.fa"),
        "--output",
        &p("ref.positions.duckdb"),
        "--sample-mod",
        "1",
    ]);
    // `kintsugi fusions` as it ships: no pinned fixture flag.
    common::assert_kintsugi_success(&[
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        &p("r.bam"),
        "--index",
        &p("idx.duckdb"),
        "--reference-kmers",
        &p("ref.kmers"),
        "--reference-positions",
        &p("ref.positions.duckdb"),
        "--reference",
        &p("ref.fa"),
        "--sample-id",
        "SAMPLE01",
        "--output",
        &p("calls.parquet"),
        "--tsv-output",
        &p("calls.tsv"),
        "--vcf-output",
        &p("calls.vcf"),
        "--fusion-junction-calls",
        &p("junctions.tsv"),
        "--fusion-contigs-output",
        &p("contigs.fa"),
        "--fusion-qc-output",
        &p("qc.json"),
        "--breakpoints-output",
        &p("breakpoints.tsv"),
        "--fusion-novel-kmers-output",
        &p("novel.tsv"),
        "--fusion-molecules-output",
        &p("molecules.tsv"),
        "--fusion-html-report",
        &p("report.html"),
        "--threads",
        "1",
    ]);
    // A depleted fixture has no PASS junction to genotype; its run refuses, and has no rows.
    let _ = common::run_kintsugi(&[
        "genotype",
        "--sample-id",
        "S1",
        "--novel",
        &p("novel.tsv"),
        "--junctions",
        &p("junctions.tsv"),
        "--bam",
        &p("r.bam"),
        "--output",
        &p("genotype.tsv"),
    ]);
    let genotype = {
        let text = std::fs::read_to_string(p("genotype.tsv")).unwrap_or_default();
        let mut lines = text.lines().filter(|l| !l.starts_with('#'));
        let h: Vec<String> = lines
            .next()
            .unwrap_or_default()
            .split('\t')
            .map(str::to_string)
            .collect();
        lines
            .map(|l| {
                h.iter()
                    .cloned()
                    .zip(l.split('\t').map(str::to_string))
                    .collect()
            })
            .collect()
    };
    let fa = std::fs::read_to_string(p("contigs.fa")).unwrap();
    let mut written: Vec<(HashMap<String, String>, Vec<u8>)> = Vec::new();
    for l in fa.lines() {
        if l.starts_with('>') {
            let h = l
                .split_whitespace()
                .filter_map(|kv| kv.split_once('='))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect();
            written.push((h, Vec::new()));
        } else if let Some(last) = written.last_mut() {
            last.1.extend_from_slice(l.trim().as_bytes());
        }
    }
    let contigs = std::fs::read_to_string(p("contigs.fa"))
        .unwrap()
        .lines()
        .filter(|l| l.starts_with('>'))
        .map(|l| {
            l.split_whitespace()
                .filter_map(|kv| kv.split_once('='))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect::<HashMap<String, String>>()
        })
        .filter(|h| h.get("junction").is_some_and(|j| j != "none"))
        .collect();
    let vcf_text = std::fs::read_to_string(p("calls.vcf")).unwrap();
    let vcf = vcf_text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect();
    Out {
        junctions: read_tsv(Path::new(&p("junctions.tsv"))),
        calls: read_tsv(Path::new(&p("calls.tsv"))),
        contigs,
        written,
        novel: read_tsv(Path::new(&p("novel.tsv"))),
        molecules: read_tsv(Path::new(&p("molecules.tsv"))),
        genotype,
        report: {
            let text = std::fs::read_to_string(p("report.html")).unwrap();
            let s =
                text.find("const REPORT = ").expect("embedded report") + "const REPORT = ".len();
            let e = s + text[s..].find("};").unwrap() + 1;
            serde_json::from_str(&text[s..e]).unwrap()
        },
        reads,
        a_sense,
        b_plus,
        vcf,
        vcf_text,
        breakpoints: read_tsv(Path::new(&p("breakpoints.tsv"))),
        qc: serde_json::from_str(&std::fs::read_to_string(p("qc.json")).unwrap()).unwrap(),
    }
}

/// The junction contig with an unplaced run: it does not pass (`wall_na`), it names no 5'->3'
/// order anywhere, it is flagged as one the v0.1.26 rescue passed, and qc.json counts it.
fn assert_unplaced_names_nothing(o: &Out, what: &str) {
    assert_eq!(o.junctions.len(), 1, "{what}: {:#?}", o.junctions);
    let j = &o.junctions[0];
    let walls = (j["breakpoint_a"].as_str(), j["breakpoint_b"].as_str());
    assert!(
        walls.0 == "NA" || walls.1 == "NA",
        "{what}: the fixture leaves a run unplaced: {j:?}"
    );
    assert_eq!(
        (
            j["junction_filter"].as_str(),
            j["junction_pass"].as_str(),
            col(j, "rescue_would_pass"),
            j["contig_strand"].as_str(),
        ),
        ("wall_na", "false", "1", "."),
        "{what}: {j:?}"
    );
    // The rescue's measurement stays disclosed on the contig.
    let c = o
        .contigs
        .iter()
        .find(|h| h["contig"] == j["contig_idx"])
        .unwrap_or_else(|| panic!("{what}: contig {} in the FASTA", j["contig_idx"]));
    assert_eq!(c["contig_filter"], "wall_na", "{what}: {c:?}");
    assert!(
        c["run_ref_a"] != "NA" || c["run_ref_b"] != "NA",
        "{what}: the reference-window runs are disclosed: {c:?}"
    );
    assert_eq!(o.calls.len(), 1, "{what}: {:#?}", o.calls);
    let call = &o.calls[0];
    assert_eq!(
        (
            call["filter"].as_str(),
            call["filter_reason"].as_str(),
            call["partner_order"].as_str(),
        ),
        ("lowfrag", "wall_na", "index"),
        "{what}: {call:?}"
    );
    assert!(
        o.vcf.iter().all(|r| r[6] != "PASS"),
        "{what}: no PASS VCF record: {:?}",
        o.vcf
    );
    assert_eq!(o.qc["n_junctions_wall_na"], serde_json::json!(1), "{what}");
    assert_eq!(
        o.qc["n_junctions_rescue_would_pass"],
        serde_json::json!(1),
        "{what}"
    );
}

/// Audit 7 D4-1 test (a): the finding. An antisense (head-to-head) junction whose partner arm
/// is index-depleted was a PASS `5to3` sense fusion in the calls parquet/TSV, `contig_strand=+`,
/// while the VCF of the same run said `GENEB::GENEA(inv)`.
#[test]
fn an_antisense_junction_with_an_unplaced_partner_names_no_order_and_does_not_pass() {
    let o = run(Fixture {
        depleted: true,
        antisense: true,
        mirror: false,
        clean_second: false,
    });
    assert_unplaced_names_nothing(&o, "antisense, partner unplaced");
    // Any record the VCF writes for it reads the inversion its anatomy carries.
    for r in &o.vcf {
        if let Some(chain) = r[7].split(';').find_map(|kv| kv.strip_prefix("KS_CHAIN=")) {
            assert!(chain.contains("(inv)"), "KS_CHAIN {chain}: {r:?}");
        }
    }
}

/// Audit 7 D4-1 test (b): the sense mirror. The order `5to3` was right there only by chance; one
/// run's sense never names it.
#[test]
fn a_sense_junction_with_an_unplaced_partner_names_no_order_either() {
    let o = run(Fixture {
        depleted: true,
        antisense: false,
        mirror: false,
        clean_second: false,
    });
    assert_unplaced_names_nothing(&o, "sense, partner unplaced");
}

/// Audit 7 D4-1 test (d): the `(None, Some(b))` mirror. The unplaced run is the stored contig's
/// FIRST gene's (GENEB, first in the index), the placed one its second's.
#[test]
fn an_unplaced_first_gene_names_no_order() {
    for antisense in [true, false] {
        let o = run(Fixture {
            depleted: true,
            antisense,
            mirror: true,
            clean_second: false,
        });
        assert_unplaced_names_nothing(&o, &format!("mirror, antisense {antisense}"));
    }
}

/// The `wall_na` VCF record (Mark, 2026-10-13): a `wall_na` junction is written, so the VCF
/// stays a complete account of what was assessed, as ONE VCF 4.2 single breakend from the wall
/// it has, the partner's position unresolved, `FILTER=wall_na`, flagged
/// `KS_RESCUE_WOULD_PASS` (it cleared `shortarm` only through the rescue). Here the known wall is
/// GENEA's (`+`, sense up to the junction: it keeps its left, `ALT` `t.`), the junction TSV's
/// `breakpoint_a`, or `breakpoint_b` in the mirror (GENEA second in the index). It is the run's
/// only record.
#[test]
fn a_wall_na_junction_is_one_single_breakend_from_its_known_wall() {
    let chr1 = &genome(true)[0].1;
    for (antisense, mirror) in [(true, false), (false, false), (true, true), (false, true)] {
        let what = format!("antisense {antisense}, mirror {mirror}");
        // GENEA's chromosome is named chr2 under `mirror` (its sequence is the same).
        let a_chrom = if mirror { "chr2" } else { "chr1" };
        let o = run(Fixture {
            depleted: true,
            antisense,
            mirror,
            clean_second: false,
        });
        assert_eq!(o.junctions.len(), 1, "{what}: {:#?}", o.junctions);
        let j = &o.junctions[0];
        let r = common::assert_one_wall_single_breakend(
            &o.vcf_text,
            "J1",
            &j["breakpoint_a"],
            &j["breakpoint_b"],
            "wall_na",
            true,
        );
        assert_eq!(o.vcf.len(), 1, "{what}: the only record:\n{}", o.vcf_text);
        let pos: usize = r[1].parse().unwrap();
        assert_eq!(
            (r[0].as_str(), r[3].as_bytes()[0]),
            (a_chrom, chr1[pos - 1]),
            "{what}: GENEA's wall, REF from the reference: {r:?}"
        );
        assert_eq!(r[4], format!("{}.", r[3]), "{what}: GENEA keeps its left");
        let gene = r[7].split(';').find_map(|kv| kv.strip_prefix("KS_GENE="));
        assert_eq!(gene, Some("GENEA"), "{what}: {r:?}");
    }
}

/// The representative invariant (Mark, 2026-10-13): a PASS call's representative junction is
/// never `wall_na`. `wall_na` fails the junction's own contig verdict, and the representative is
/// chosen among the pair's own-PASS junctions whenever it has one (`breakpoint_junctions`), which
/// a PASS call always does; `representative_junction`'s caller and the VCF writer
/// `debug_assert!` it. Here a pair holds the `wall_na` junction above and a second, clean junction
/// that passes: the representative (the breakpoints TSV's first row) is the PASS one, the call
/// passes with its VCF call record (a PASS BND pair, that junction's event), the `wall_na`
/// junction is its single breakend beside it, and qc.json counts no PASS call without a record.
#[test]
fn a_pass_calls_representative_is_never_its_wall_na_junction() {
    for antisense in [false, true] {
        let what = format!("antisense {antisense}");
        let o = run(Fixture {
            depleted: true,
            antisense,
            mirror: false,
            clean_second: true,
        });
        assert_eq!(o.junctions.len(), 2, "{what}: {:#?}", o.junctions);
        let filters: Vec<&str> = o
            .junctions
            .iter()
            .map(|j| j["junction_filter"].as_str())
            .collect();
        let (wn, pass) = match filters[..] {
            ["wall_na", "PASS"] => (0, 1),
            ["PASS", "wall_na"] => (1, 0),
            _ => panic!(
                "{what}: one wall_na and one PASS junction: {:#?}",
                o.junctions
            ),
        };
        let (w, p) = (&o.junctions[wn], &o.junctions[pass]);
        assert_eq!(col(p, "junction_pass"), "true", "{what}: {p:?}");
        // The representative: the breakpoints TSV's first row names the PASS junction.
        let rep = o
            .breakpoints
            .first()
            .unwrap_or_else(|| panic!("{what}: a breakpoints row"));
        assert_eq!(
            (col(rep, "isoform"), col(rep, "contig_idx")),
            (col(p, "isoform"), col(p, "contig_idx")),
            "{what}: the representative is the PASS junction: {rep:?} {:#?}",
            o.junctions
        );
        assert_eq!(o.calls.len(), 1, "{what}: {:#?}", o.calls);
        assert_eq!(o.calls[0]["filter"], "PASS", "{what}: {:?}", o.calls[0]);
        // The call's record: a PASS BND pair, the PASS junction's event (`J<n>`, n its row).
        let pass_event = format!("EVENT=J{};", pass + 1);
        let pass_recs: Vec<&Vec<String>> = o.vcf.iter().filter(|r| r[6] == "PASS").collect();
        assert_eq!(pass_recs.len(), 2, "{what}:\n{}", o.vcf_text);
        assert!(
            pass_recs
                .iter()
                .all(|r| r[7].contains(&pass_event) && r[7].contains("MATEID=")),
            "{what}:\n{}",
            o.vcf_text
        );
        common::assert_one_wall_single_breakend(
            &o.vcf_text,
            &format!("J{}", wn + 1),
            &w["breakpoint_a"],
            &w["breakpoint_b"],
            "wall_na",
            col(w, "rescue_would_pass") == "1",
        );
        assert_eq!(
            o.qc.get("n_pass_calls_without_vcf_record"),
            None,
            "{what}: {}",
            o.qc
        );
    }
}

/// The controls: the same reads with GENEB's flank unique. Both runs placed, both walls read;
/// the antisense join passes in gene-index order (`.`), the sense join as `5to3` (`+`), and
/// nothing is flagged.
#[test]
fn with_both_runs_placed_the_junction_passes_and_reads_its_order() {
    for (antisense, order, strand) in [(true, "index", "."), (false, "5to3", "+")] {
        let o = run(Fixture {
            depleted: false,
            antisense,
            mirror: false,
            clean_second: false,
        });
        assert_eq!(o.junctions.len(), 1, "{:#?}", o.junctions);
        let j = &o.junctions[0];
        assert_eq!(
            (
                j["junction_filter"].as_str(),
                col(j, "rescue_would_pass"),
                j["contig_strand"].as_str(),
            ),
            ("PASS", "0", strand),
            "antisense {antisense}: {j:?}"
        );
        assert!(
            j["breakpoint_a"] != "NA" && j["breakpoint_b"] != "NA",
            "{j:?}"
        );
        assert_eq!(
            (
                o.calls[0]["filter"].as_str(),
                o.calls[0]["partner_order"].as_str()
            ),
            ("PASS", order),
            "antisense {antisense}: {:?}",
            o.calls[0]
        );
        assert_eq!(o.qc["n_junctions_wall_na"], serde_json::json!(0));
        assert_eq!(o.qc["n_junctions_rescue_would_pass"], serde_json::json!(0));
    }
}

/// Audit 7 D4-1 test (c), output consistency over every fixture here: `contig_strand` names an
/// order (`+`/`-`) only on a row with both breakpoints placed, and a `5to3` call never stands
/// beside a PASS junction whose anatomy reads an inversion.
#[test]
fn contig_strand_names_an_order_only_with_both_breakpoints() {
    for depleted in [true, false] {
        for antisense in [true, false] {
            for mirror in [false, true] {
                if mirror && !depleted {
                    continue;
                }
                let fx = Fixture {
                    depleted,
                    antisense,
                    mirror,
                    clean_second: false,
                };
                let o = run(fx);
                for j in &o.junctions {
                    if matches!(j["contig_strand"].as_str(), "+" | "-") {
                        assert!(
                            j["breakpoint_a"] != "NA" && j["breakpoint_b"] != "NA",
                            "{fx:?}: an order from one run: {j:?}"
                        );
                    }
                }
                let inverted_pass = o.junctions.iter().any(|j| {
                    j["junction_filter"] == "PASS" && j["anatomy_chain"].contains("(inv)")
                });
                for c in &o.calls {
                    assert!(
                        !(c["partner_order"] == "5to3" && inverted_pass),
                        "{fx:?}: 5to3 beside an inverted PASS junction: {c:?} {:#?}",
                        o.junctions
                    );
                }
            }
        }
    }
}

/// Audit 7 C7-062 (Mark: the principled fix): a junction contig is WRITTEN 5'->3', the 5' gene on
/// the left reading in sense, and every contig position in every output indexes that written
/// contig. A plain sense GENEA::GENEB fusion, stored in pair-key order: GENEA first (`mirror`
/// off: already 5'->3') and GENEB first (`mirror` on: GENEB is the index's first gene, so the
/// stored contig reads both genes antisense and is written reverse-complemented). Either way:
/// - the FASTA says `orientation=5to3`, `five_prime_gene=GENEA`, and its sequence is GENEA's
///   sense bases up to the junction boundary (`junction=`) and GENEB's after it;
/// - the junction TSV's `junction_offset` and `junction_interval` equal the FASTA's, its
///   `contig_strand` is `+`, and its own `orientation`/`five_prime_gene` agree;
/// - every novel k-mer run's `seq` is the written contig at its `offset`.
#[test]
fn a_junction_contig_is_written_5_to_3_and_every_position_indexes_it() {
    // What each run wrote for its junction contig, to compare across the stored orders.
    let mut seen: Vec<(Vec<u8>, String, String, String, String)> = Vec::new();
    for mirror in [false, true] {
        let o = run(Fixture {
            depleted: false,
            antisense: false,
            mirror,
            clean_second: false,
        });
        let jx: Vec<&(HashMap<String, String>, Vec<u8>)> = o
            .written
            .iter()
            .filter(|(h, _)| h.get("role").map(String::as_str) == Some("junction"))
            .collect();
        assert_eq!(jx.len(), 1, "mirror {mirror}: one junction contig");
        let (h, seq) = jx[0];
        assert_eq!(
            (
                h.get("orientation").map(String::as_str),
                h.get("five_prime_gene").map(String::as_str)
            ),
            (Some("5to3"), Some("GENEA")),
            "mirror {mirror}: {h:?}"
        );
        let j: usize = h["junction"].parse().unwrap();
        seen.push((
            seq.clone(),
            h["junction"].clone(),
            h["junction_interval"].clone(),
            o.junctions[0]["junction_offset"].clone(),
            o.junctions[0]["junction_interval"].clone(),
        ));
        // GENEA's sense bases end at the boundary, GENEB's begin there (up to microhomology,
        // which the boundary puts on GENEA's side): the last 20 bases before it are GENEA's
        // sense sequence ending at X, the 20 after it GENEB's from Y on.
        let left = &seq[j - 20..j];
        let right = &seq[j..j + 20];
        assert!(
            o.a_sense[..X].ends_with(left),
            "mirror {mirror}: the left of the boundary is GENEA sense: {}",
            String::from_utf8_lossy(left)
        );
        assert!(
            o.b_plus[Y - 10..Y + 60].windows(20).any(|w| w == right),
            "mirror {mirror}: the right of the boundary is GENEB sense: {}",
            String::from_utf8_lossy(right)
        );
        let row = &o.junctions[0];
        assert_eq!(
            (
                row["junction_offset"].as_str(),
                row["junction_interval"].as_str(),
                row["contig_strand"].as_str(),
                col(row, "orientation"),
                col(row, "five_prime_gene"),
            ),
            (
                h["junction"].as_str(),
                h["junction_interval"].as_str(),
                "+",
                "5to3",
                "GENEA"
            ),
            "mirror {mirror}: {row:?}"
        );
        let ci = h["contig"].as_str();
        let runs: Vec<&HashMap<String, String>> =
            o.novel.iter().filter(|r| r["contig"] == ci).collect();
        assert!(
            !runs.is_empty(),
            "mirror {mirror}: the junction's novel run"
        );
        // Every placed read sits on the written contig at its `off`: the read or its reverse
        // complement spells the contig there (over the part that lies on the contig), and its
        // extent [ext_lo, ext_hi) is where those bases lie.
        let mut n_checked = 0;
        for m in o.molecules.iter().filter(|m| m["contig"] == ci) {
            if m["placed"] != "1" {
                continue;
            }
            let r = &o.reads[&format!("{}/{}", m["qname"], m["mate"])];
            let off: i64 = m["off"].parse().unwrap();
            let (lo, hi): (i64, i64) = (m["ext_lo"].parse().unwrap(), m["ext_hi"].parse().unwrap());
            assert_eq!(
                (lo, hi),
                (off, off + r.len() as i64),
                "mirror {mirror}: {m:?}"
            );
            let rc: Vec<u8> = r
                .iter()
                .rev()
                .map(|b| match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    _ => b'A',
                })
                .collect();
            let fits = |q: &[u8]| {
                let on: Vec<(usize, usize)> = (0..q.len())
                    .filter_map(|i| {
                        let p = off + i as i64;
                        (p >= 0 && (p as usize) < seq.len()).then_some((i, p as usize))
                    })
                    .collect();
                on.len() >= 30 && on.iter().all(|&(i, p)| q[i] == seq[p])
            };
            assert!(
                fits(r) || fits(&rc),
                "mirror {mirror}: read {}/{} at off {off} does not spell the written contig",
                m["qname"],
                m["mate"]
            );
            n_checked += 1;
        }
        assert!(n_checked >= 5, "mirror {mirror}: {n_checked} placed reads");
        // The report draws the same written contig: its sequence and junction are the FASTA's,
        // its junction span is the interval's interior, and every drawn mate's aligned bases
        // sit on the written sequence at its start (a gap `-` is a deleted contig base).
        let pile = o.report["align"]
            .as_object()
            .unwrap()
            .values()
            .flat_map(|v| v.as_array().unwrap())
            .find(|p| {
                p["contig_idx"].as_u64() == Some(ci.parse().unwrap()) && p["role"] == "junction"
            })
            .unwrap_or_else(|| panic!("mirror {mirror}: no report pileup for contig {ci}"));
        assert_eq!(
            pile["seq"].as_str().unwrap().as_bytes(),
            seq.as_slice(),
            "mirror {mirror}: the report's contig is the FASTA's"
        );
        assert_eq!(pile["junction"].as_u64(), Some(j as u64), "mirror {mirror}");
        let (lo, hi) = h["junction_interval"].split_once('-').unwrap();
        let (lo, hi): (u64, u64) = (lo.parse().unwrap(), hi.parse().unwrap());
        assert_eq!(
            (
                pile["jx_span"]["from"].as_u64(),
                pile["jx_span"]["to"].as_u64()
            ),
            (Some(lo + 1), Some(hi)),
            "mirror {mirror}"
        );
        let mut n_mates = 0;
        for f in pile["frags"].as_array().unwrap() {
            for m in f["mates"].as_array().unwrap() {
                let start = m["start"].as_i64().unwrap();
                for (i, b) in m["aln"].as_str().unwrap().bytes().enumerate() {
                    let p = start + i as i64;
                    if b == b'-' || p < 0 || p as usize >= seq.len() {
                        continue;
                    }
                    assert_eq!(
                        b.to_ascii_uppercase(),
                        seq[p as usize],
                        "mirror {mirror}: mate at {start}, column {p}"
                    );
                }
                n_mates += 1;
            }
        }
        assert!(n_mates >= 5, "mirror {mirror}: {n_mates} drawn mates");
        // The VCF's KS_CONTIG is the written contig too.
        let ks: Vec<&str> = o
            .vcf
            .iter()
            .flat_map(|r| r[7].split(';'))
            .filter_map(|kv| kv.strip_prefix("KS_CONTIG="))
            .collect();
        assert!(!ks.is_empty(), "mirror {mirror}: a KS_CONTIG");
        for c in ks {
            assert_eq!(c.as_bytes(), seq.as_slice(), "mirror {mirror}: KS_CONTIG");
        }
        for r in runs {
            let off: usize = r["offset"].parse().unwrap();
            let s = r["seq"].as_bytes();
            assert_eq!(
                &seq[off..off + s.len()],
                s,
                "mirror {mirror}: novel run at {off}"
            );
        }
    }
    // The same fusion, stored GENEA-first and GENEB-first, is written identically.
    assert_eq!(
        seen[0], seen[1],
        "the written contig and its junction do not depend on the stored order"
    );
}

/// Audit 7 C7-062 step 6: `kintsugi genotype` gives the same result from the outputs of the same
/// fusion stored GENEA-first and GENEB-first (written identically, 5'->3'): the signature is cut
/// by the junction interval from the written contig either way.
#[test]
fn genotype_does_not_depend_on_the_stored_order() {
    let rows: Vec<Vec<HashMap<String, String>>> = [false, true]
        .into_iter()
        .map(|mirror| {
            run(Fixture {
                depleted: false,
                antisense: false,
                mirror,
                clean_second: false,
            })
            .genotype
        })
        .collect();
    assert_eq!(rows[0].len(), 1, "{:?}", rows[0]);
    assert_eq!(rows[0][0]["verdict"], "detected");
    assert_eq!(rows[0], rows[1]);
}
