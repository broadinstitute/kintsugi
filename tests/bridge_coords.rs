//! A bridged fusion's coordinates in every output: each arm's gene-side end is the gene base
//! next to its junction, and the bridge span is the bracketed segment's length.
//!
//! Same synthetic genome and reads as tests/call_rows.rs (copied, not shared), extended to
//! expose the geometry the fixture was built from, so expected values are derived, not
//! hard-coded. The assertions encode the values the documentation defines:
//!
//! - vcf.rs `End::pos`: "1-based; the last retained base on this side". A gene-left arm
//!   (junction_side = right) keeps the gene's LEFT, so its gene end is the LAST gene base.
//! - docs/OUTPUTS.md `gene_wall_pos`: "the gene-side breakpoint (1-based)"; named rows spell
//!   it out: "the last gene base (1-based)".
//! - docs/OUTPUTS.md / docs/VCF_OUTPUT.md `bridge_span` / `KS_BRIDGE_SPAN`: "bracketed
//!   segment length in bases" / "bracketed insertion length".
//!
//! Nothing in this file is specimen data: the genome is xorshift noise.

#[allow(dead_code)]
mod common;

use common::assert_fusions_success;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use tempfile::TempDir;

// ---- fixture (verbatim from tests/call_rows.rs unless noted) -----------------------------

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

fn sub(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'G' => b'T',
        b'T' => b'C',
        _ => b'A',
    }
}

const GENE_LEN: usize = 3_000;
const GAP: usize = 4_000;
/// Repeat-derived tails (Y, Z) and the bridging segment S.
const SEG: usize = 140;
const S_LEN: usize = 600;
const S_AT: usize = 5_000; // chr2 offset of S
const Y_OFF: usize = 1_500; // Y inside GENED
const Z_OFF: usize = 1_200; // Z inside GENEA

struct Fixture {
    index: PathBuf,
    fasta: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
    bam: PathBuf,
}

/// The coordinates the fixture was built from (exposed for these tests).
struct Geometry {
    /// chr1 as written to ref.fa (0-based indexing).
    chr1: Vec<u8>,
    /// chr2 as written to ref.fa; S is `chr2[S_AT..S_AT + S_LEN]`.
    chr2: Vec<u8>,
    /// 0-based start of each gene on chr1: GENEA, GENEB, GENEC, GENED.
    starts: Vec<usize>,
    /// GENEA offset at which S begins in arm-A reads: GENEA[..a] ++ S[..].
    a: usize,
    /// GENEB offset at which the gene resumes in arm-B reads: S[..] ++ GENEB[b..].
    b: usize,
    /// GENEC offset at which Y begins in the named-path reads.
    c1: usize,
}

impl Geometry {
    /// 1-based position of the last GENEA base before S (the gene-left arm's wall).
    fn last_genea_base(&self) -> i64 {
        (self.starts[0] + self.a) as i64
    }
    /// 1-based position of the first GENEB base after S (the gene-right arm's wall).
    fn first_geneb_base(&self) -> i64 {
        (self.starts[1] + self.b + 1) as i64
    }
    /// 1-based position of the last GENEC base before Y (the named breakend's wall).
    fn last_genec_base(&self) -> i64 {
        (self.starts[2] + self.c1) as i64
    }
    /// The reference base at a 1-based chr1 position, as the VCF REF column spells it.
    fn chr1_base(&self, pos1: i64) -> char {
        self.chr1[(pos1 - 1) as usize].to_ascii_uppercase() as char
    }
}

/// 1-based inclusive ends of S on chr2.
const S_START1: i64 = S_AT as i64 + 1;
const S_END1: i64 = (S_AT + S_LEN) as i64;

/// First offset in `range` at which `gene[a..]` and `foreign` differ on their first 6 bases, so
/// the sequence-defined wall is exact.
fn wall_after(gene: &[u8], foreign: &[u8], range: std::ops::Range<usize>) -> usize {
    range
        .clone()
        .find(|&a| (0..6).all(|i| gene[a + i] != foreign[i]))
        .unwrap()
}

/// Last offset in `range` at which the bases before `gene[b]` and the end of `foreign` differ.
fn wall_before(gene: &[u8], foreign: &[u8], range: std::ops::Range<usize>) -> usize {
    let n = foreign.len();
    range
        .clone()
        .find(|&b| (1..=6).all(|i| gene[b - i] != foreign[n - i]))
        .unwrap()
}

fn build(dir: &Path) -> (Fixture, Geometry) {
    let genes: Vec<Vec<u8>> = [201u64, 203, 205, 207]
        .iter()
        .map(|&s| gen_seq(s, GENE_LEN))
        .collect();
    let mut chr1 = gen_seq(209, 200);
    let mut starts = Vec::new();
    for (i, g) in genes.iter().enumerate() {
        starts.push(chr1.len());
        chr1.extend_from_slice(g);
        chr1.extend(gen_seq(211 + 2 * i as u64, GAP));
    }
    let (ga, gb, gc, gd) = (&genes[0], &genes[1], &genes[2], &genes[3]);
    let y = gd[Y_OFF..Y_OFF + SEG].to_vec();
    let z = ga[Z_OFF..Z_OFF + SEG].to_vec();
    let mut chr2 = gen_seq(223, 20_000);
    let s_seg = chr2[S_AT..S_AT + S_LEN].to_vec();
    // Four-mismatch copies of Y and Z: no indexed k-mer survives in either, and each tail still
    // holds at margin 3.
    for (at, seg) in [(12_000usize, &y), (15_000, &z)] {
        let mut copy = seg.clone();
        for p in [20usize, 45, 70, 95] {
            copy[p] = sub(copy[p]);
        }
        chr2[at..at + SEG].copy_from_slice(&copy);
    }

    let fasta = dir.join("ref.fa");
    {
        let mut body = String::new();
        let mut fai = String::new();
        let mut offset = 0usize;
        for (name, seq) in [("chr1", &chr1), ("chr2", &chr2)] {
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
    for (i, name) in ["GENEA", "GENEB", "GENEC", "GENED"].iter().enumerate() {
        g.push_str(&format!(
            "chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"{name}\";\n",
            starts[i] + 1,
            starts[i] + GENE_LEN
        ));
    }
    std::fs::write(&gtf, g).unwrap();

    struct Read {
        name: String,
        umi: String,
        fwd: Vec<u8>,
        reverse: bool,
        /// (0-based position, gene-first?, gene bases) for an aligned arm read.
        aln: Option<(usize, bool, usize)>,
    }
    let umis = ["AAC", "CAG", "GTA", "TTC", "ACG", "CGT", "GAT", "TGA"];
    let mut reads: Vec<Read> = Vec::new();
    let mut push = |tag: &str, i: usize, fwd: Vec<u8>, aln: Option<(usize, bool, usize)>| {
        reads.push(Read {
            name: format!("{tag}{i}"),
            umi: format!("{}+CCA", umis[i % 8]),
            fwd,
            reverse: i % 2 == 1,
            aln,
        });
    };
    // Bridged: arm A = GENEA then S's head; arm B = S's tail then GENEB.
    let a = wall_after(ga, &s_seg, 1_000..1_100);
    let b = wall_before(gb, &s_seg, 1_500..1_600);
    for i in 0..8usize {
        let gl = 40 + 5 * i;
        let fl = 150 - gl;
        push(
            "ba",
            i,
            [&ga[a - gl..a], &s_seg[..fl]].concat(),
            Some((starts[0] + a - gl, true, gl)),
        );
        push(
            "bb",
            i,
            [&s_seg[S_LEN - fl..], &gb[b..b + gl]].concat(),
            Some((starts[1] + b, false, gl)),
        );
    }
    // Named: GENEC then Y.
    let c1 = wall_after(gc, &y, 1_000..1_100);
    for i in 0..8usize {
        let gl = 40 + 5 * i;
        push("ny", i, [&gc[c1 - gl..c1], &y[..150 - gl]].concat(), None);
    }
    // Pair + named: GENEC then Z; as many molecules again read on past Z into GENEA.
    let c2 = wall_after(gc, &z, 2_000..2_100);
    for i in 0..8usize {
        let gl = 40 + 5 * i;
        push("nz", i, [&gc[c2 - gl..c2], &z[..150 - gl]].concat(), None);
    }
    for i in 0..8usize {
        let gl = 30 + 3 * i;
        let past = &ga[Z_OFF + SEG..Z_OFF + SEG + 60];
        push("pz", i, [&gc[c2 - gl..c2], &z[..], past].concat(), None);
    }

    let bam = dir.join("r.bam");
    {
        use rust_htslib::bam;
        use rust_htslib::bam::record::{Aux, Cigar, CigarString};
        let mut header = bam::Header::new();
        for (name, len) in [("chr1", chr1.len()), ("chr2", chr2.len())] {
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", name);
            sq.push_tag(b"LN", len as i64);
            header.push_record(&sq);
        }
        let mut recs = Vec::new();
        for r in &reads {
            let mut rec = bam::Record::new();
            let qual = vec![35u8; r.fwd.len()];
            match r.aln {
                Some((pos, gene_first, gl)) => {
                    let fl = (r.fwd.len() - gl) as u32;
                    let cig = if gene_first {
                        vec![Cigar::Match(gl as u32), Cigar::SoftClip(fl)]
                    } else {
                        vec![Cigar::SoftClip(fl), Cigar::Match(gl as u32)]
                    };
                    rec.set(r.name.as_bytes(), Some(&CigarString(cig)), &r.fwd, &qual);
                    rec.set_tid(0);
                    rec.set_pos(pos as i64);
                    rec.set_mapq(60);
                    rec.set_flags(if r.reverse { 0x10 } else { 0 });
                }
                None => {
                    let seq = if r.reverse {
                        revcomp(&r.fwd)
                    } else {
                        r.fwd.clone()
                    };
                    rec.set(r.name.as_bytes(), None, &seq, &qual);
                    rec.set_tid(-1);
                    rec.set_pos(-1);
                    rec.set_flags(0x4);
                }
            }
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.push_aux(b"RX", Aux::String(&r.umi)).unwrap();
            recs.push(rec);
        }
        recs.sort_by_key(|r| {
            (
                if r.tid() < 0 { i32::MAX } else { r.tid() },
                r.pos(),
                r.qname().to_vec(),
            )
        });
        {
            let mut w = bam::Writer::from_path(&bam, &header, bam::Format::Bam).unwrap();
            for r in &recs {
                w.write(r).unwrap();
            }
        }
        bam::index::build(&bam, None, bam::index::Type::Bai, 1).unwrap();
    }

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
    (
        Fixture {
            index,
            fasta,
            filter,
            positions,
            bam,
        },
        Geometry {
            chr1,
            chr2,
            starts,
            a,
            b,
            c1,
        },
    )
}

/// Inputs only; outputs are appended per run.
fn inputs(fx: &Fixture, parquet: &Path) -> Vec<String> {
    [
        "--bam",
        fx.bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        parquet.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        fx.positions.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
    ]
    .iter()
    .map(|s| s.to_string())
    .collect()
}

fn run(args: &[String]) {
    assert_fusions_success(&args.iter().map(String::as_str).collect::<Vec<_>>());
}

/// The value of `col` in the parquet row for the unordered gene pair `(g1, g2)`; asserts there
/// is exactly one such row.
fn parquet_cell(path: &Path, g1: &str, g2: &str, col: &str) -> String {
    let conn = duckdb::Connection::open_in_memory().unwrap();
    let q = format!(
        "SELECT CAST({col} AS VARCHAR) FROM read_parquet('{}') \
         WHERE (gene_a = '{g1}' AND gene_b = '{g2}') OR (gene_a = '{g2}' AND gene_b = '{g1}')",
        path.display()
    );
    let mut stmt = conn.prepare(&q).unwrap();
    let vals: Vec<Option<String>> = stmt
        .query_map([], |r| r.get(0))
        .unwrap()
        .map(|r| r.unwrap())
        .collect();
    assert_eq!(vals.len(), 1, "exactly one parquet row for {g1}::{g2}");
    vals[0].clone().unwrap_or_else(|| "NA".into())
}

/// Calls-TSV rows for the unordered gene pair.
fn calls_rows<'a>(tsv: &'a str, g1: &str, g2: &str) -> Vec<&'a str> {
    tsv.lines()
        .skip(1)
        .filter(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[1] == g1 && f[2] == g2) || (f[1] == g2 && f[2] == g1)
        })
        .collect()
}

/// A named column of a TSV row, by the TSV's own header.
fn tsv_col<'a>(tsv: &'a str, row: &'a str, name: &str) -> &'a str {
    let i = tsv
        .lines()
        .next()
        .unwrap()
        .split('\t')
        .position(|h| h == name)
        .unwrap_or_else(|| panic!("no column {name}"));
    row.split('\t').nth(i).unwrap()
}

/// The rows of a TSV whose named columns all take the given values.
fn tsv_where<'a>(tsv: &'a str, want: &[(&str, &str)]) -> Vec<&'a str> {
    tsv.lines()
        .skip(1)
        .filter(|row| want.iter().all(|(c, v)| tsv_col(tsv, row, c) == *v))
        .collect()
}

fn report_json(html: &Path) -> serde_json::Value {
    let text = std::fs::read_to_string(html).unwrap();
    let s = text.find("const REPORT = ").expect("embedded report") + "const REPORT = ".len();
    let e = s + text[s..].find("};").unwrap() + 1;
    serde_json::from_str(&text[s..e]).unwrap()
}

/// One VCF data line, by column.
struct VcfRec {
    chrom: String,
    pos: i64,
    ref_base: String,
    alt: String,
    info: String,
}

fn vcf_rec(vcf: &str, id: &str) -> VcfRec {
    let hits: Vec<&str> = vcf
        .lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(2) == Some(id))
        .collect();
    assert_eq!(hits.len(), 1, "exactly one VCF record {id}:\n{vcf}");
    let f: Vec<&str> = hits[0].split('\t').collect();
    VcfRec {
        chrom: f[0].to_string(),
        pos: f[1].parse().unwrap(),
        ref_base: f[3].to_string(),
        alt: f[4].to_string(),
        info: f[7].to_string(),
    }
}

/// One fixture, one run with every output the finding names, shared by the tests below.
struct Run {
    _dir: TempDir,
    geo: Geometry,
    pq: PathBuf,
    calls_tsv: String,
    be_tsv: String,
    vcf: String,
    report: serde_json::Value,
}

fn the_run() -> &'static Run {
    static RUN: OnceLock<Run> = OnceLock::new();
    RUN.get_or_init(|| {
        let dir = TempDir::new().unwrap();
        let (fx, geo) = build(dir.path());
        let pq = dir.path().join("o.parquet");
        let calls = dir.path().join("o.calls.tsv");
        let be = dir.path().join("o.breakends.tsv");
        let vcf = dir.path().join("o.vcf");
        let html = dir.path().join("o.html");
        let mut args = inputs(&fx, &pq);
        args.extend([
            "--tsv-output".into(),
            calls.to_str().unwrap().into(),
            "--fusion-breakends-output".into(),
            be.to_str().unwrap().into(),
            "--vcf-output".into(),
            vcf.to_str().unwrap().into(),
            "--fusion-html-report".into(),
            html.to_str().unwrap().into(),
        ]);
        run(&args);
        // The bridged call is there at all (call_rows.rs covers this; here it is a precondition).
        assert_eq!(parquet_cell(&pq, "GENEA", "GENEB", "call_class"), "bridged");
        assert_eq!(parquet_cell(&pq, "GENEA", "GENEB", "bridge_ids"), "BR1");
        let r = Run {
            geo,
            pq,
            calls_tsv: std::fs::read_to_string(&calls).unwrap(),
            be_tsv: std::fs::read_to_string(&be).unwrap(),
            vcf: std::fs::read_to_string(&vcf).unwrap(),
            report: report_json(&html),
            _dir: dir,
        };
        // Diagnostic dump (`--nocapture`): every value the assertions below read, so one
        // failing assertion does not hide the others.
        eprintln!(
            "[bridge coords] geometry: a={} b={} c1={} last GENEA base chr1:{} first GENEB base chr1:{} \
             last GENEC base chr1:{} S=chr2:{S_START1}-{S_END1} ({S_LEN} bp)",
            r.geo.a,
            r.geo.b,
            r.geo.c1,
            r.geo.last_genea_base(),
            r.geo.first_geneb_base(),
            r.geo.last_genec_base()
        );
        eprintln!(
            "[bridge coords] parquet bridge_span={}",
            parquet_cell(&r.pq, "GENEA", "GENEB", "bridge_span")
        );
        for row in calls_rows(&r.calls_tsv, "GENEA", "GENEB") {
            eprintln!(
                "[bridge coords] calls TSV bridge_span={}",
                tsv_col(&r.calls_tsv, row, "bridge_span")
            );
        }
        for row in r.be_tsv.lines().skip(1) {
            let bid = tsv_col(&r.be_tsv, row, "bridge_id");
            let id = tsv_col(&r.be_tsv, row, "id");
            if bid == "BR1" || id == "BR1" {
                eprintln!(
                    "[bridge coords] breakends TSV {} {} gene={} wall={}:{} side={} foreign={}:{} {} span={}",
                    tsv_col(&r.be_tsv, row, "row_type"),
                    id,
                    tsv_col(&r.be_tsv, row, "gene"),
                    tsv_col(&r.be_tsv, row, "gene_wall_chrom"),
                    tsv_col(&r.be_tsv, row, "gene_wall_pos"),
                    tsv_col(&r.be_tsv, row, "junction_side"),
                    tsv_col(&r.be_tsv, row, "foreign_chrom"),
                    tsv_col(&r.be_tsv, row, "foreign_boundary"),
                    tsv_col(&r.be_tsv, row, "foreign_extends"),
                    tsv_col(&r.be_tsv, row, "bridge_span"),
                );
            }
        }
        for l in r.vcf.lines().filter(|l| !l.starts_with('#')) {
            let f: Vec<&str> = l.split('\t').collect();
            if f[2].starts_with("BR1:") || f[2].starts_with("NB") {
                let ks = f[7]
                    .split(';')
                    .find(|kv| kv.starts_with("KS_BRIDGE_SPAN="))
                    .unwrap_or("");
                eprintln!(
                    "[bridge coords] VCF {}\t{}\t{}\t{}\t{}\t{ks}",
                    f[0], f[1], f[2], f[3], f[4]
                );
            }
        }
        eprintln!("[bridge coords] report bridges[0]={}", r.report["bridges"][0]);
        r
    })
}

// ---- the gene-left arm's gene-side coordinate ---------------------------------------

/// Breakends TSV `gene_wall_pos` and the report's bridge walls: the gene-left arm (GENEA,
/// junction_side = right) names the LAST GENEA base; the gene-right arm (GENEB,
/// junction_side = left) names the FIRST GENEB base. Both are the junction-adjacent gene base.
#[test]
fn breakends_tsv_and_report_wall_is_the_junction_adjacent_gene_base() {
    let r = the_run();
    let g = &r.geo;
    let last_a = g.last_genea_base();
    let first_b = g.first_geneb_base();
    eprintln!(
        "geometry: a={} b={} last GENEA base chr1:{last_a} first GENEB base chr1:{first_b}",
        g.a, g.b
    );

    let arm_a = tsv_where(
        &r.be_tsv,
        &[
            ("row_type", "breakend"),
            ("gene", "GENEA"),
            ("bridge_id", "BR1"),
        ],
    );
    assert_eq!(arm_a.len(), 1, "one GENEA arm of BR1:\n{}", r.be_tsv);
    assert_eq!(tsv_col(&r.be_tsv, arm_a[0], "junction_side"), "right");
    assert_eq!(tsv_col(&r.be_tsv, arm_a[0], "gene_wall_chrom"), "chr1");
    assert_eq!(
        tsv_col(&r.be_tsv, arm_a[0], "gene_wall_pos"),
        last_a.to_string(),
        "gene-left arm gene_wall_pos must be the last GENEA base (1-based), \
         not the first base after it\n{}",
        arm_a[0]
    );

    let arm_b = tsv_where(
        &r.be_tsv,
        &[
            ("row_type", "breakend"),
            ("gene", "GENEB"),
            ("bridge_id", "BR1"),
        ],
    );
    assert_eq!(arm_b.len(), 1, "one GENEB arm of BR1:\n{}", r.be_tsv);
    assert_eq!(tsv_col(&r.be_tsv, arm_b[0], "junction_side"), "left");
    assert_eq!(tsv_col(&r.be_tsv, arm_b[0], "gene_wall_chrom"), "chr1");
    assert_eq!(
        tsv_col(&r.be_tsv, arm_b[0], "gene_wall_pos"),
        first_b.to_string(),
        "control: gene-right arm gene_wall_pos is the first GENEB base (1-based)\n{}",
        arm_b[0]
    );

    let br = &r.report["bridges"][0];
    assert_eq!(br["id"], "BR1", "{br}");
    assert_eq!(
        br["wall_a"],
        format!("chr1:{last_a}"),
        "report wall_a is the last GENEA base\n{br}"
    );
    assert_eq!(
        br["wall_b"],
        format!("chr1:{first_b}"),
        "control: report wall_b is the first GENEB base\n{br}"
    );
}

/// VCF `BR1:A0` (the GENEA end, retained left): POS is the last GENEA base and REF is the
/// reference base there; its mate `BR1:A1` is the first base of S. `BR1:B0` / `BR1:B1` (the
/// GENEB end, retained right, and the last base of S) are the control. The named breakend's
/// gene end (`NB<n>:0`) is the last GENEC base and must be unaffected by any fix to the arms.
#[test]
fn vcf_bridge_arm_gene_end_pos_and_ref_are_the_junction_adjacent_gene_base() {
    let r = the_run();
    let g = &r.geo;
    let last_a = g.last_genea_base();
    let first_b = g.first_geneb_base();

    // Arm A: GENEA keeps its left, joined to S read rightward from chr2:S_START1.
    let a0 = vcf_rec(&r.vcf, "BR1:A0");
    assert_eq!(a0.chrom, "chr1");
    assert_eq!(
        a0.pos, last_a,
        "BR1:A0 POS must be the last GENEA base (1-based); got {} (REF {}, ALT {})",
        a0.pos, a0.ref_base, a0.alt
    );
    let ref_a = g.chr1_base(last_a).to_string();
    assert_eq!(
        a0.ref_base, ref_a,
        "BR1:A0 REF must be the reference base at the last GENEA base"
    );
    assert_eq!(a0.alt, format!("{ref_a}[chr2:{S_START1}["));
    let a1 = vcf_rec(&r.vcf, "BR1:A1");
    assert_eq!((a1.chrom.as_str(), a1.pos), ("chr2", S_START1));
    assert_eq!(a1.alt, format!("]chr1:{last_a}]{}", a1.ref_base));

    // Arm B (control): GENEB keeps its right, joined to S read leftward from chr2:S_END1.
    let b0 = vcf_rec(&r.vcf, "BR1:B0");
    assert_eq!(b0.chrom, "chr1");
    assert_eq!(
        b0.pos, first_b,
        "control: BR1:B0 POS is the first GENEB base (1-based)"
    );
    let ref_b = g.chr1_base(first_b).to_string();
    assert_eq!(b0.ref_base, ref_b);
    assert_eq!(b0.alt, format!("]chr2:{S_END1}]{ref_b}"));
    let b1 = vcf_rec(&r.vcf, "BR1:B1");
    assert_eq!((b1.chrom.as_str(), b1.pos), ("chr2", S_END1));
    assert_eq!(b1.alt, format!("{}[chr1:{first_b}[", b1.ref_base));

    // Named path (control): NB<n>:0 sits at the sequence-defined wall, the last GENEC base.
    let nb = parquet_cell(&r.pq, "GENEC", "GENED", "named_id");
    assert!(nb.starts_with("NB"), "named id: {nb}");
    let n0 = vcf_rec(&r.vcf, &format!("{nb}:0"));
    let last_c = g.last_genec_base();
    assert_eq!(n0.chrom, "chr1");
    assert_eq!(
        n0.pos, last_c,
        "control: {nb}:0 POS is the last GENEC base (1-based); c1={}",
        g.c1
    );
    assert_eq!(n0.ref_base, g.chr1_base(last_c).to_string());
}

// ---- bridge_span ---------------------------------------------------------------------

/// `bridge_span` (parquet, calls TSV, breakends TSV bridged row), `KS_BRIDGE_SPAN` (all four
/// BR1 VCF records) and the report's `span` are the bracketed segment's length in bases: S is
/// chr2:S_START1..=S_END1, 600 bp. The bridge's start/end themselves are the control.
#[test]
fn bridge_span_is_the_bracketed_segment_length() {
    let r = the_run();
    let want = S_LEN.to_string();

    assert_eq!(
        parquet_cell(&r.pq, "GENEA", "GENEB", "bridge_span"),
        want,
        "parquet bridge_span is the segment length"
    );

    let rows = calls_rows(&r.calls_tsv, "GENEA", "GENEB");
    assert_eq!(
        rows.len(),
        1,
        "one calls-TSV row for the bridge:\n{}",
        r.calls_tsv
    );
    assert_eq!(
        tsv_col(&r.calls_tsv, rows[0], "bridge_span"),
        want,
        "calls TSV bridge_span is the segment length"
    );

    let br = tsv_where(&r.be_tsv, &[("row_type", "bridged"), ("id", "BR1")]);
    assert_eq!(br.len(), 1, "one bridged row:\n{}", r.be_tsv);
    // Control: the bracketed segment's start (the bridged row's foreign_boundary column).
    assert_eq!(
        tsv_col(&r.be_tsv, br[0], "foreign_boundary"),
        S_START1.to_string(),
        "control: bridged row carries the segment start"
    );
    assert_eq!(
        tsv_col(&r.be_tsv, br[0], "bridge_span"),
        want,
        "breakends TSV bridge_span is the segment length\n{}",
        br[0]
    );

    for id in ["BR1:A0", "BR1:A1", "BR1:B0", "BR1:B1"] {
        let rec = vcf_rec(&r.vcf, id);
        let ks = rec
            .info
            .split(';')
            .find_map(|kv| kv.strip_prefix("KS_BRIDGE_SPAN="))
            .unwrap_or_else(|| panic!("{id} has KS_BRIDGE_SPAN: {}", rec.info));
        assert_eq!(ks, want, "{id} KS_BRIDGE_SPAN is the segment length");
    }

    let rb = &r.report["bridges"][0];
    assert_eq!(rb["id"], "BR1", "{rb}");
    assert_eq!(rb["bridge_chrom"], "chr2", "{rb}");
    assert_eq!(
        rb["bridge_start"], S_START1,
        "control: report bridge_start\n{rb}"
    );
    assert_eq!(rb["bridge_end"], S_END1, "control: report bridge_end\n{rb}");
    assert_eq!(
        rb["span"], S_LEN as i64,
        "report span is the segment length\n{rb}"
    );
}

// ---- arm consensus (`arm_seq` and friends) ----------------------------------------------

/// The fixture run once more with the evidence BAM written, then a `--breakends` re-run over
/// that evidence BAM: (geometry, breakends TSV of the BAM run, of the evidence-BAM re-run).
fn arm_runs() -> &'static (TempDir, Geometry, String, String) {
    static RUNS: OnceLock<(TempDir, Geometry, String, String)> = OnceLock::new();
    RUNS.get_or_init(|| {
        let dir = TempDir::new().unwrap();
        let (fx, geo) = build(dir.path());
        let ev = dir.path().join("ev.bam");
        let tsv = |tag: &str, bam: &Path| -> String {
            let be = dir.path().join(format!("{tag}.breakends.tsv"));
            let fx2 = Fixture {
                bam: bam.to_path_buf(),
                index: fx.index.clone(),
                fasta: fx.fasta.clone(),
                filter: fx.filter.clone(),
                positions: fx.positions.clone(),
            };
            let mut args = inputs(&fx2, &dir.path().join(format!("{tag}.parquet")));
            args.extend([
                "--fusion-breakends-output".into(),
                be.to_str().unwrap().into(),
            ]);
            if tag == "bam" {
                args.extend(["--reads-output".into(), ev.to_str().unwrap().into()]);
            }
            run(&args);
            std::fs::read_to_string(&be).unwrap()
        };
        let from_bam = tsv("bam", &fx.bam);
        let from_ev = tsv("ev", &ev);
        (dir, geo, from_bam, from_ev)
    })
}

/// Each bridge arm's `arm_seq` is its gene side and its foreign side, each as far as two
/// molecules reach, spelled on the gene's forward strand: the gene-left arm (GENEA, eight
/// molecules with 40..75 gene bases and 110..75 foreign bases) is GENEA's last 70 bases then
/// S's first 105; the gene-right arm (GENEB) is S's last 105 then GENEB's first 70. `arm_wall`
/// names the gene base at `gene_wall_pos`, and `arm_junction` is `straddle_junction` carried
/// over: the same bases, bracketing the wall.
#[test]
fn breakends_tsv_arm_seq_is_the_gene_and_foreign_consensus_of_each_arm() {
    let (_, g, tsv, _) = arm_runs();
    assert!(
        tsv.lines()
            .next()
            .unwrap()
            .ends_with("\tstraddle_junction\tuntemplated_len\tarm_seq\tarm_wall\tarm_junction\tarm_voting_umis\tstraddle_source\tn_wall_molecules\tn_cluster_molecules"),
        "the arm columns are appended after straddle_junction and untemplated_len, then \
         straddle_source and the wall-share guard's molecule counts (audit 8 G1-4)"
    );
    let ga = &g.chr1[g.starts[0]..g.starts[0] + GENE_LEN];
    let gb = &g.chr1[g.starts[1]..g.starts[1] + GENE_LEN];
    let s = &g.chr2[S_AT..S_AT + S_LEN];
    let want_a = [&ga[g.a - 70..g.a], &s[..105]].concat();
    let want_b = [&s[S_LEN - 105..], &gb[g.b..g.b + 70]].concat();
    for (gene, want, wall, side) in [
        ("GENEA", want_a, 69usize, "right"),
        ("GENEB", want_b, 105, "left"),
    ] {
        let rows = tsv_where(
            tsv,
            &[
                ("row_type", "breakend"),
                ("gene", gene),
                ("bridge_id", "BR1"),
            ],
        );
        assert_eq!(rows.len(), 1, "one {gene} arm of BR1:\n{tsv}");
        let row = rows[0];
        let col = |c: &str| tsv_col(tsv, row, c);
        assert_eq!(col("junction_side"), side);
        assert_eq!(
            col("arm_seq"),
            String::from_utf8(want.clone()).unwrap(),
            "{gene} arm_seq\n{row}"
        );
        assert_eq!(col("arm_wall"), wall.to_string(), "{gene} arm_wall\n{row}");
        assert_eq!(
            col("arm_voting_umis"),
            "8",
            "{gene}: one vote per molecule\n{row}"
        );
        // The arm's base at arm_wall is the reference base at gene_wall_pos.
        let pos: usize = col("gene_wall_pos").parse().unwrap();
        assert_eq!(
            col("arm_seq").as_bytes()[wall],
            g.chr1[pos - 1].to_ascii_uppercase(),
            "{gene}: arm_wall is the gene base at gene_wall_pos"
        );
        // arm_junction: straddle_junction's bases, bracketing the wall.
        let iv = |c: &str| -> (usize, usize) {
            let (lo, hi) = col(c)
                .split_once('-')
                .unwrap_or_else(|| panic!("{c}: {row}"));
            (lo.parse().unwrap(), hi.parse().unwrap())
        };
        let (alo, ahi) = iv("arm_junction");
        let (slo, shi) = iv("straddle_junction");
        assert_eq!(
            &col("arm_seq")[alo..=ahi],
            &col("straddle_seq")[slo..=shi],
            "{gene}: arm_junction and straddle_junction name the same bases\n{row}"
        );
        let gene_side = if side == "right" { wall } else { wall - 1 };
        assert!(
            alo <= gene_side && gene_side < ahi,
            "{gene}: arm_junction {alo}-{ahi} must cross the wall after/before base {wall}"
        );
    }
    // Bridged rows carry no arm columns: their arms are the breakend rows.
    let br = tsv_where(tsv, &[("row_type", "bridged"), ("id", "BR1")]);
    for c in ["arm_seq", "arm_wall", "arm_junction", "arm_voting_umis"] {
        assert_eq!(tsv_col(tsv, br[0], c), "NA", "bridged row {c}");
    }
}

/// Self-sufficiency: the evidence BAM (`--reads-output`) carries every read the arm columns
/// are built from, so a `--breakends` re-run over it reproduces the breakends TSV — arm
/// columns included — exactly.
#[test]
fn a_breakends_rerun_over_the_evidence_bam_reproduces_the_arm_columns() {
    let (_, _, from_bam, from_ev) = arm_runs();
    let arms = tsv_where(from_bam, &[("row_type", "breakend"), ("bridge_id", "BR1")]);
    assert_eq!(arms.len(), 2, "both arms of BR1:\n{from_bam}");
    for row in arms {
        assert_ne!(tsv_col(from_bam, row, "arm_seq"), "NA", "{row}");
    }
    assert_eq!(
        from_ev, from_bam,
        "a re-run over the evidence BAM must reproduce the breakends TSV"
    );
}
