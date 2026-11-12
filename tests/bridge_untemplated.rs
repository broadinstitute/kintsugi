//! C6-007: a bridged arm's foreign boundary is the segment's own first (or last) base, whatever
//! lies between the gene wall and it.
//!
//! The bridged geometry of tests/call_rows.rs and tests/bridge_coords.rs (GENEA -> S -> GENEB,
//! S = chr2:5001-5600, every arm read crossing one junction), ported from the audit's
//! `make_ins_fixture.py`, with the junction made harder in one way per case:
//!
//! - `INS` untemplated bases between the gene wall and S, in every read of one arm. Each base
//!   differs from the gene's continuation AND from the reference base the segment's diagonal
//!   puts there, so neither reference explains it.
//! - a one-base deletion in S four bases past the GENEA junction (a shape real data can take:
//!   the reads' foreign part matches the reference with one edit near the junction).
//! - the same on the other strand: insertions at the S|GENEB junction (the GENEB arm's foreign
//!   consensus reads the reference reverse), and S inserted inverted (the GENEA arm's does).
//!
//! In every case S still occupies chr2:5001-5600. The arms' foreign boundaries must be S's
//! first and last bases, the bridge span 600, in the breakends TSV, the calls TSV and the VCF
//! (BR records' POS and their mates' brackets), and the untemplated bases are disclosed on the
//! arm (`untemplated_len`, `KS_UNTEMPLATED`). The gene walls are unaffected. Before C6-007 the
//! boundary was the placed diagonal's image of the consensus's first base, so it moved by the
//! number of bases between the wall and the first placed k-mer that the reference does not
//! spell: 5 untemplated bases gave 4996 and a span of 605.
//!
//! Nothing in this file is specimen data: the genome is xorshift noise.

#[allow(dead_code)]
mod common;

use common::assert_fusions_success;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use tempfile::TempDir;

/// Pseudo-random bases (xorshift), as tests/call_rows.rs. Seeds must be distinct ODD numbers.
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
const SEG: usize = 140;
const S_LEN: usize = 600;
const S_AT: usize = 5_000; // chr2 offset of S
const Y_OFF: usize = 1_500;
/// 1-based inclusive ends of S on chr2.
const S_START1: i64 = S_AT as i64 + 1;
const S_END1: i64 = (S_AT + S_LEN) as i64;

/// The genome and its three artifacts, built once: every case below differs only in its reads.
struct Reference {
    _dir: TempDir,
    fasta: PathBuf,
    index: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
    chr1: Vec<u8>,
    chr2: Vec<u8>,
    genes: Vec<Vec<u8>>,
    starts: Vec<usize>,
}

fn reference() -> &'static Reference {
    static REF: OnceLock<Reference> = OnceLock::new();
    REF.get_or_init(|| {
        let dir = TempDir::new().unwrap();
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
        // chr2 as the audit fixture built it: noise, with a four-mismatch copy of a GENED piece.
        let mut chr2 = gen_seq(223, 20_000);
        let mut copy = genes[3][Y_OFF..Y_OFF + SEG].to_vec();
        for p in [20usize, 45, 70, 95] {
            copy[p] = sub(copy[p]);
        }
        chr2[12_000..12_000 + SEG].copy_from_slice(&copy);

        let fasta = dir.path().join("ref.fa");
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
            std::fs::write(dir.path().join("ref.fa.fai"), fai).unwrap();
        }
        let gtf = dir.path().join("genes.gtf");
        let mut g = String::new();
        for (i, name) in ["GENEA", "GENEB", "GENEC", "GENED"].iter().enumerate() {
            g.push_str(&format!(
                "chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"{name}\";\n",
                starts[i] + 1,
                starts[i] + GENE_LEN
            ));
        }
        std::fs::write(&gtf, g).unwrap();
        let index = dir.path().join("idx.duckdb");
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
        let filter = dir.path().join("ref.duckdb");
        common::assert_kintsugi_success(&[
            "build-reference-kmers",
            "--fasta",
            fasta.to_str().unwrap(),
            "--output",
            filter.to_str().unwrap(),
            "--bits-per-kmer",
            "16",
        ]);
        let positions = dir.path().join("ref.positions.duckdb");
        common::assert_kintsugi_success(&[
            "build-reference-positions",
            "--fasta",
            fasta.to_str().unwrap(),
            "--output",
            positions.to_str().unwrap(),
            "--sample-mod",
            "1",
        ]);
        Reference {
            _dir: dir,
            fasta,
            index,
            filter,
            positions,
            chr1,
            chr2,
            genes,
            starts,
        }
    })
}

/// One junction variant.
#[derive(Clone, Copy, Debug)]
struct Case {
    /// Untemplated bases at the GENEA|S junction, in every GENEA-arm read.
    ins_a: usize,
    /// Untemplated bases at the S|GENEB junction, in every GENEB-arm read.
    ins_b: usize,
    /// One base of S deleted four bases past the GENEA junction (S's 5th base as read).
    del_a: bool,
    /// S inserted reverse-complemented: the GENEA arm reads chr2 leftward from 5600.
    inverted: bool,
}

const DEL_AT: usize = 4;

/// First offset in `range` at which `gene[a..]` and `foreign` differ on their first 6 bases.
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

/// Bases explained by neither reference: each differs from the gene's continuation and from the
/// base the segment's own reference puts there (the audit fixture's rule).
fn untemplated(gene_cont: &[u8], seg_flank: &[u8]) -> Vec<u8> {
    gene_cont
        .iter()
        .zip(seg_flank)
        .map(|(&g, &f)| {
            *b"ACGT"
                .iter()
                .find(|&&b| b != g && b != f)
                .expect("a third base")
        })
        .collect()
}

/// What one case's run wrote, and the walls it was built with.
struct Out {
    _dir: TempDir,
    last_a: i64,
    first_b: i64,
    /// The arms' expected `arm_seq` on the gene's forward strand, as two molecules reach (the
    /// reads carry 40..75 gene bases and 110..75 bases past the wall): GENEA's last 70 bases, the
    /// untemplated bases, then the segment; the segment, the untemplated bases, then GENEB's
    /// first 70.
    arm_a: String,
    arm_b: String,
    /// The untemplated bases planted in each arm's reads, on the genome's forward strand as the
    /// reads carry them (GENEA, then `ins_a`, then S; S, then `ins_b`, then GENEB).
    ins_a: Vec<u8>,
    ins_b: Vec<u8>,
    be_tsv: String,
    calls_tsv: String,
    vcf: String,
}

fn run_case(case: Case) -> Out {
    let r = reference();
    let (ga, gb) = (&r.genes[0], &r.genes[1]);
    let s_seg = &r.chr2[S_AT..S_AT + S_LEN];
    // S as it lies between the genes in the derivative, as read from GENEA toward GENEB, and
    // the reference bases that continue it outward on its own strand (what its diagonal puts
    // where the untemplated bases sit).
    let (mut fwd_s, before_s, after_s) = if case.inverted {
        (
            revcomp(s_seg),
            revcomp(&r.chr2[S_AT + S_LEN..S_AT + S_LEN + 20]),
            revcomp(&r.chr2[S_AT - 20..S_AT]),
        )
    } else {
        (
            s_seg.to_vec(),
            r.chr2[S_AT - 20..S_AT].to_vec(),
            r.chr2[S_AT + S_LEN..S_AT + S_LEN + 20].to_vec(),
        )
    };
    if case.del_a {
        fwd_s.remove(DEL_AT);
    }
    let a = wall_after(ga, &fwd_s, 1_000..1_100);
    let b = wall_before(gb, &fwd_s, 1_500..1_600);
    let ins_a = untemplated(&ga[a..a + case.ins_a], &before_s[20 - case.ins_a..]);
    let ins_b = untemplated(&gb[b - case.ins_b..b], &after_s[..case.ins_b]);

    struct Read {
        name: String,
        umi: String,
        fwd: Vec<u8>,
        reverse: bool,
        /// (0-based position, gene-first?, gene bases).
        aln: (usize, bool, usize),
    }
    let umis = ["AAC", "CAG", "GTA", "TTC", "ACG", "CGT", "GAT", "TGA"];
    let mut reads: Vec<Read> = Vec::new();
    for i in 0..8usize {
        let gl = 40 + 5 * i;
        let fl = 150 - gl;
        let read = |tag: &str, fwd: Vec<u8>, aln| Read {
            name: format!("{tag}{i}"),
            umi: format!("{}+CCA", umis[i % 8]),
            fwd,
            reverse: i % 2 == 1,
            aln,
        };
        reads.push(read(
            "ba",
            [&ga[a - gl..a], &ins_a[..], &fwd_s[..fl - ins_a.len()]].concat(),
            (r.starts[0] + a - gl, true, gl),
        ));
        let n = fwd_s.len();
        reads.push(read(
            "bb",
            [&fwd_s[n - (fl - ins_b.len())..], &ins_b[..], &gb[b..b + gl]].concat(),
            (r.starts[1] + b, false, gl),
        ));
    }

    let dir = TempDir::new().unwrap();
    let bam = dir.path().join("r.bam");
    {
        use rust_htslib::bam;
        use rust_htslib::bam::record::{Aux, Cigar, CigarString};
        let mut header = bam::Header::new();
        for (name, len) in [("chr1", r.chr1.len()), ("chr2", r.chr2.len())] {
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", name);
            sq.push_tag(b"LN", len as i64);
            header.push_record(&sq);
        }
        let mut recs = Vec::new();
        for rd in &reads {
            let mut rec = bam::Record::new();
            let qual = vec![35u8; rd.fwd.len()];
            let (pos, gene_first, gl) = rd.aln;
            let fl = (rd.fwd.len() - gl) as u32;
            let cig = if gene_first {
                vec![Cigar::Match(gl as u32), Cigar::SoftClip(fl)]
            } else {
                vec![Cigar::SoftClip(fl), Cigar::Match(gl as u32)]
            };
            rec.set(rd.name.as_bytes(), Some(&CigarString(cig)), &rd.fwd, &qual);
            rec.set_tid(0);
            rec.set_pos(pos as i64);
            rec.set_mapq(60);
            rec.set_flags(if rd.reverse { 0x10 } else { 0 });
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.push_aux(b"RX", Aux::String(&rd.umi)).unwrap();
            recs.push(rec);
        }
        recs.sort_by_key(|r| (r.tid(), r.pos(), r.qname().to_vec()));
        {
            let mut w = bam::Writer::from_path(&bam, &header, bam::Format::Bam).unwrap();
            for r in &recs {
                w.write(r).unwrap();
            }
        }
        bam::index::build(&bam, None, bam::index::Type::Bai, 1).unwrap();
    }

    let p = |name: &str| dir.path().join(name);
    let (pq, calls, be, vcf) = (p("o.parquet"), p("o.tsv"), p("o.breakends.tsv"), p("o.vcf"));
    let s = |x: &Path| x.to_str().unwrap().to_string();
    let args: Vec<String> = vec![
        "--bam".into(),
        s(&bam),
        "--index".into(),
        s(&r.index),
        "--sample-id".into(),
        "S1".into(),
        "--output".into(),
        s(&pq),
        "--min-supporting-fragments".into(),
        "1".into(),
        "--reference-kmers".into(),
        s(&r.filter),
        "--reference-positions".into(),
        s(&r.positions),
        "--reference".into(),
        s(&r.fasta),
        "--tsv-output".into(),
        s(&calls),
        "--fusion-breakends-output".into(),
        s(&be),
        "--vcf-output".into(),
        s(&vcf),
    ];
    {
        // The cases share one index, and a run holds a lock on it: one run at a time.
        static RUNS: std::sync::Mutex<()> = std::sync::Mutex::new(());
        let _one = RUNS.lock().unwrap_or_else(|e| e.into_inner());
        assert_fusions_success(&args.iter().map(String::as_str).collect::<Vec<_>>());
    }
    let n = fwd_s.len();
    let arm_a = [&ga[a - 70..a], &ins_a[..], &fwd_s[..105 - ins_a.len()]].concat();
    let arm_b = [
        &fwd_s[n - (105 - ins_b.len())..],
        &ins_b[..],
        &gb[b..b + 70],
    ]
    .concat();
    let out = Out {
        last_a: (r.starts[0] + a) as i64,
        first_b: (r.starts[1] + b + 1) as i64,
        arm_a: String::from_utf8(arm_a).unwrap(),
        arm_b: String::from_utf8(arm_b).unwrap(),
        ins_a: ins_a.clone(),
        ins_b: ins_b.clone(),
        be_tsv: std::fs::read_to_string(&be).unwrap(),
        calls_tsv: std::fs::read_to_string(&calls).unwrap(),
        vcf: std::fs::read_to_string(&vcf).unwrap(),
        _dir: dir,
    };
    // Diagnostic dump (`--nocapture`).
    eprintln!(
        "[{case:?}] walls chr1:{} / chr1:{}",
        out.last_a, out.first_b
    );
    for row in out.be_tsv.lines().skip(1) {
        if tsv_col(&out.be_tsv, row, "bridge_id") == "BR1" {
            eprintln!(
                "[{case:?}] {} {} {} wall {}:{} foreign {}:{} {} span {} untemplated {}",
                tsv_col(&out.be_tsv, row, "row_type"),
                tsv_col(&out.be_tsv, row, "id"),
                tsv_col(&out.be_tsv, row, "gene"),
                tsv_col(&out.be_tsv, row, "gene_wall_chrom"),
                tsv_col(&out.be_tsv, row, "gene_wall_pos"),
                tsv_col(&out.be_tsv, row, "foreign_chrom"),
                tsv_col(&out.be_tsv, row, "foreign_boundary"),
                tsv_col(&out.be_tsv, row, "foreign_extends"),
                tsv_col(&out.be_tsv, row, "bridge_span"),
                tsv_col_opt(&out.be_tsv, row, "untemplated_len").unwrap_or("<no column>"),
            );
        }
    }
    for l in out.vcf.lines().filter(|l| l.contains("\tBR1:")) {
        let f: Vec<&str> = l.split('\t').collect();
        eprintln!(
            "[{case:?}] VCF {} {} {} {} {} {}",
            f[0], f[1], f[2], f[3], f[4], f[7]
        );
    }
    out
}

fn tsv_col_opt<'a>(tsv: &'a str, row: &'a str, name: &str) -> Option<&'a str> {
    let i = tsv
        .lines()
        .next()
        .unwrap()
        .split('\t')
        .position(|h| h == name)?;
    row.split('\t').nth(i)
}

/// A named column of a TSV row, by the TSV's own header.
fn tsv_col<'a>(tsv: &'a str, row: &'a str, name: &str) -> &'a str {
    tsv_col_opt(tsv, row, name).unwrap_or_else(|| panic!("no column {name}"))
}

/// The rows of a TSV whose named columns all take the given values.
fn tsv_where<'a>(tsv: &'a str, want: &[(&str, &str)]) -> Vec<&'a str> {
    tsv.lines()
        .skip(1)
        .filter(|row| want.iter().all(|(c, v)| tsv_col(tsv, row, c) == *v))
        .collect()
}

/// One VCF data line by ID: (chrom, pos, ref, alt, info).
fn vcf_rec<'a>(vcf: &'a str, id: &str) -> (&'a str, i64, &'a str, &'a str, &'a str) {
    let hits: Vec<&str> = vcf
        .lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(2) == Some(id))
        .collect();
    assert_eq!(hits.len(), 1, "exactly one VCF record {id}:\n{vcf}");
    let f: Vec<&str> = hits[0].split('\t').collect();
    (f[0], f[1].parse().unwrap(), f[3], f[4], f[7])
}

/// The bases a BND `ALT` inserts between its own base and its mate (C6-009): `tINS[p[`,
/// `tINS]p]`, `]p]INSt`, `[p[INSt`.
fn alt_inserted(alt: &str, ref_base: &str) -> String {
    if alt.starts_with(['[', ']']) {
        let close = alt[1..].find(['[', ']']).unwrap() + 2;
        alt[close..alt.len() - ref_base.len()].to_string()
    } else {
        let rest = &alt[ref_base.len()..];
        rest[..rest.find(['[', ']']).unwrap()].to_string()
    }
}

fn info<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    info.split(';')
        .find_map(|kv| kv.strip_prefix(key)?.strip_prefix('='))
}

/// Every assertion the finding names, for one case.
fn check(case: Case) {
    let o = run_case(case);
    let r = reference();
    // S's first base is the GENEA arm's boundary when S is read forward, its last when inverted.
    let (bound_a, ext_a, bound_b, ext_b) = if case.inverted {
        (S_END1, "left", S_START1, "right")
    } else {
        (S_START1, "right", S_END1, "left")
    };
    let arm = |gene: &str| -> &str {
        let rows = tsv_where(
            &o.be_tsv,
            &[
                ("row_type", "breakend"),
                ("gene", gene),
                ("bridge_id", "BR1"),
            ],
        );
        assert_eq!(
            rows.len(),
            1,
            "{case:?}: one {gene} arm of BR1:\n{}",
            o.be_tsv
        );
        rows[0]
    };
    let (row_a, row_b) = (arm("GENEA"), arm("GENEB"));

    // The arms' foreign boundaries: S's own first and last bases.
    assert_eq!(
        (
            tsv_col(&o.be_tsv, row_a, "foreign_boundary"),
            tsv_col(&o.be_tsv, row_a, "foreign_extends")
        ),
        (bound_a.to_string().as_str(), ext_a),
        "{case:?}: the GENEA arm's foreign boundary is S's first base past the wall\n{row_a}"
    );
    assert_eq!(
        (
            tsv_col(&o.be_tsv, row_b, "foreign_boundary"),
            tsv_col(&o.be_tsv, row_b, "foreign_extends")
        ),
        (bound_b.to_string().as_str(), ext_b),
        "{case:?}: the GENEB arm's foreign boundary is S's base next to its wall\n{row_b}"
    );
    // The bridge: S's interval and length, in the breakends TSV and the calls TSV.
    let br = tsv_where(&o.be_tsv, &[("row_type", "bridged"), ("id", "BR1")]);
    assert_eq!(br.len(), 1, "{case:?}: one bridged row:\n{}", o.be_tsv);
    assert_eq!(
        tsv_col(&o.be_tsv, br[0], "foreign_boundary"),
        S_START1.to_string(),
        "{case:?}: the bridged row's segment start"
    );
    let want_span = S_LEN.to_string();
    assert_eq!(
        tsv_col(&o.be_tsv, br[0], "bridge_span"),
        want_span,
        "{case:?}: breakends TSV bridge_span is S's length"
    );
    let calls: Vec<&str> = o
        .calls_tsv
        .lines()
        .skip(1)
        .filter(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            f[1] == "GENEA" && f[2] == "GENEB"
        })
        .collect();
    assert_eq!(
        calls.len(),
        1,
        "{case:?}: one calls-TSV row:\n{}",
        o.calls_tsv
    );
    assert_eq!(
        tsv_col(&o.calls_tsv, calls[0], "bridge_span"),
        want_span,
        "{case:?}: calls TSV bridge_span is S's length"
    );

    // The VCF: each arm's foreign end at S's boundary base, REF the reference base there, and
    // the gene end's ALT bracket pointing at it (MATE and ALT agree with the new POS).
    for (tag, bound, wall) in [("A", bound_a, o.last_a), ("B", bound_b, o.first_b)] {
        let (c1, p1, ref1, alt1, info1) = vcf_rec(&o.vcf, &format!("BR1:{tag}1"));
        assert_eq!(
            (c1, p1),
            ("chr2", bound),
            "{case:?}: BR1:{tag}1 POS is S's boundary base"
        );
        assert_eq!(
            ref1,
            (r.chr2[(bound - 1) as usize] as char).to_string(),
            "{case:?}: BR1:{tag}1 REF is the reference base at its POS"
        );
        assert!(
            alt1.contains(&format!("chr1:{wall}")),
            "{case:?}: BR1:{tag}1 ALT joins the gene wall chr1:{wall}: {alt1}"
        );
        let (c0, p0, _, alt0, info0) = vcf_rec(&o.vcf, &format!("BR1:{tag}0"));
        assert_eq!((c0, p0), ("chr1", wall), "{case:?}: BR1:{tag}0 is the wall");
        assert!(
            alt0.contains(&format!("chr2:{bound}")),
            "{case:?}: BR1:{tag}0 ALT points at the segment boundary chr2:{bound}: {alt0}"
        );
        for i in [info0, info1] {
            assert_eq!(
                info(i, "KS_BRIDGE_SPAN"),
                Some(want_span.as_str()),
                "{case:?}: BR1:{tag} KS_BRIDGE_SPAN"
            );
        }
    }

    // The gene walls never moved (control).
    assert_eq!(
        tsv_col(&o.be_tsv, row_a, "gene_wall_pos"),
        o.last_a.to_string(),
        "{case:?}: GENEA wall is the last GENEA base"
    );
    assert_eq!(
        tsv_col(&o.be_tsv, row_b, "gene_wall_pos"),
        o.first_b.to_string(),
        "{case:?}: GENEB wall is the first GENEB base"
    );

    // The untemplated bases are disclosed on each arm: the breakends TSV's `untemplated_len`
    // (the named TSV's column, same meaning) and `KS_UNTEMPLATED` on the arm's two VCF records.
    // A deletion is not untemplated: the reads' bases are all the segment's, one edit away.
    for (tag, row, n) in [("A", row_a, case.ins_a), ("B", row_b, case.ins_b)] {
        assert_eq!(
            tsv_col(&o.be_tsv, row, "untemplated_len"),
            n.to_string(),
            "{case:?}: arm {tag} untemplated_len\n{row}"
        );
        for end in ["0", "1"] {
            let (_, _, _, _, i) = vcf_rec(&o.vcf, &format!("BR1:{tag}{end}"));
            assert_eq!(
                info(i, "KS_UNTEMPLATED"),
                Some(n.to_string().as_str()),
                "{case:?}: BR1:{tag}{end} KS_UNTEMPLATED"
            );
        }
    }

    // C6-009, same rule everywhere: both records of each arm write those bases into `ALT`, each
    // on its own forward strand. The genes read forward in the reads, so the gene end (`:X0`)
    // reads them as the reads carry them; the segment end (`:X1`) too, unless S is inserted
    // inverted, where it reads them reverse-complemented.
    for (tag, ins) in [("A", &o.ins_a), ("B", &o.ins_b)] {
        let as_read = String::from_utf8(ins.clone()).unwrap();
        let flipped = String::from_utf8(revcomp(ins)).unwrap();
        for (end, want) in [
            ("0", &as_read),
            ("1", if case.inverted { &flipped } else { &as_read }),
        ] {
            let (_, _, rf, alt, _) = vcf_rec(&o.vcf, &format!("BR1:{tag}{end}"));
            assert_eq!(
                &alt_inserted(alt, rf),
                want,
                "{case:?}: BR1:{tag}{end} ALT {alt}"
            );
        }
    }

    // The arm consensus is anchored at the gene wall alone, so C6-007's measured boundary does
    // not touch it: `arm_seq` carries the untemplated bases between the gene side and the
    // segment, as the reads do; `arm_wall` is the gene base at `gene_wall_pos` whatever lies past
    // it; and `arm_junction`, when written, names `straddle_junction`'s bases and spans the
    // untemplated bases (neither reference spells them).
    for (tag, row, want, wall, n, right) in [
        ("A", row_a, &o.arm_a, 69usize, case.ins_a, true),
        ("B", row_b, &o.arm_b, 105, case.ins_b, false),
    ] {
        let col = |c: &str| tsv_col(&o.be_tsv, row, c);
        assert_eq!(
            col("arm_seq"),
            want.as_str(),
            "{case:?}: arm {tag} arm_seq\n{row}"
        );
        assert_eq!(
            col("arm_wall"),
            wall.to_string(),
            "{case:?}: arm {tag} arm_wall\n{row}"
        );
        assert_eq!(
            col("arm_voting_umis"),
            "8",
            "{case:?}: arm {tag} votes\n{row}"
        );
        if col("arm_junction") != "NA" {
            let iv = |c: &str| -> (usize, usize) {
                let (lo, hi) = col(c).split_once('-').unwrap();
                (lo.parse().unwrap(), hi.parse().unwrap())
            };
            let (alo, ahi) = iv("arm_junction");
            let (slo, shi) = iv("straddle_junction");
            assert_eq!(
                &col("arm_seq")[alo..=ahi],
                &col("straddle_seq")[slo..=shi],
                "{case:?}: arm {tag} arm_junction names straddle_junction's bases\n{row}"
            );
            // The gene base at the wall and the segment's first base past the untemplated ones.
            let (gene_side, seg_side) = if right {
                (wall, wall + 1 + n)
            } else {
                (wall, wall - 1 - n)
            };
            assert!(
                alo <= gene_side.min(seg_side) && gene_side.max(seg_side) <= ahi,
                "{case:?}: arm {tag} arm_junction {alo}-{ahi} spans the wall and the {n} \
                 untemplated bases\n{row}"
            );
        }
    }
}

const BASE: Case = Case {
    ins_a: 0,
    ins_b: 0,
    del_a: false,
    inverted: false,
};

/// Control: the geometry tests/bridge_coords.rs pins.
#[test]
fn a_direct_join_places_the_segment_at_its_own_bases() {
    check(BASE);
}

#[test]
fn one_untemplated_base_does_not_move_the_segment() {
    check(Case { ins_a: 1, ..BASE });
}

#[test]
fn five_untemplated_bases_do_not_move_the_segment() {
    check(Case { ins_a: 5, ..BASE });
}

#[test]
fn twelve_untemplated_bases_do_not_move_the_segment() {
    check(Case { ins_a: 12, ..BASE });
}

/// The real-line shape: the foreign part is the reference with a one-base deletion four bases
/// past the junction. The boundary is S's first base and nothing is untemplated.
#[test]
fn a_deletion_near_the_junction_does_not_move_the_segment() {
    check(Case {
        del_a: true,
        ..BASE
    });
}

/// Reverse strand: the GENEB arm's foreign consensus reads chr2 leftward from 5600.
#[test]
fn untemplated_bases_on_a_reverse_strand_arm_do_not_move_the_segment() {
    check(Case { ins_b: 5, ..BASE });
}

/// Both arms at once, as the audit's (3, 3) case.
#[test]
fn untemplated_bases_on_both_arms_do_not_move_the_segment() {
    check(Case {
        ins_a: 3,
        ins_b: 3,
        ..BASE
    });
}

/// S inverted: the GENEA arm reads chr2 leftward from 5600, with untemplated bases before it.
#[test]
fn untemplated_bases_before_an_inverted_segment_do_not_move_it() {
    check(Case {
        ins_a: 5,
        inverted: true,
        ..BASE
    });
}

/// S inverted, with the deletion: the reverse-strand walk crosses it as the forward one does.
#[test]
fn a_deletion_in_an_inverted_segment_does_not_move_it() {
    check(Case {
        del_a: true,
        inverted: true,
        ..BASE
    });
}
