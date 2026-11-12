//! One sequencing error near a junction does not split a read off its breakend (audit 7
//! C7-014).
//!
//! Breakend reads group by shared windows of novel straddle k-mers. For a junction into
//! reference sequence the only novel k-mers are the ones crossing it, and an error within the
//! first bases past the wall changes every one that covers it, so the read shares no window
//! with its siblings and becomes a group of its own, below the floor. At the chaining floor the
//! arm then loses a molecule and the bridge is gone. Groups at one gene wall whose straddles
//! overlap are one junction (B3b); the overlap now tolerates one mismatch, the expected error of
//! one read, and no more.
//!
//! The bridged geometry of tests/bridge_untemplated.rs (GENEA -> S -> GENEB, S = chr2:5001-5600):
//! four GENEA-arm molecules (the chaining floor, `--bridge-min-arm-molecules` 4), eight GENEB-arm
//! ones. Nothing in this file is specimen data: the genome is xorshift noise.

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

/// Runs the bridge with four GENEA-arm molecules, `errors` = (read, offset into S) substitutions
/// planted in those reads, and returns the breakends TSV.
fn run(errors: &[(usize, usize)]) -> String {
    let edits: Vec<(usize, usize, Option<u8>)> =
        errors.iter().map(|&(r, off)| (r, off, None)).collect();
    run_full(&edits).0
}

/// [`run_arm`] with the fixture's four GENEA-arm molecules, one read each.
fn run_full(edits: &[(usize, usize, Option<u8>)]) -> (String, String) {
    run_arm(edits, 4, &[])
}

/// [`run`] with each edit's base chosen (`None`: `sub` of the reference base), `n_a` GENEA-arm
/// molecules, and `copies` = (molecule, extra reads): unflagged PCR duplicates of that molecule
/// (same bases, start and tag, distinct names). Returns the breakends TSV and the VCF.
fn run_arm(
    edits: &[(usize, usize, Option<u8>)],
    n_a: usize,
    copies: &[(usize, usize)],
) -> (String, String) {
    let r = reference();
    let (ga, gb) = (&r.genes[0], &r.genes[1]);
    let s_seg = r.chr2[S_AT..S_AT + S_LEN].to_vec();
    let a = wall_after(ga, &s_seg, 1_000..1_100);
    let b = wall_before(gb, &s_seg, 1_500..1_600);
    let umis = ["AAC", "CAG", "GTA", "TTC", "ACG", "CGT", "GAT", "TGA"];
    // (name, umi, bases as the reference reads them, reverse?, (0-based pos, gene first?, gene bases))
    type Rd = (String, String, Vec<u8>, bool, (usize, bool, usize));
    let mut reads: Vec<Rd> = Vec::new();
    for (i, umi) in umis.iter().enumerate().take(n_a) {
        let gl = 40 + 5 * i;
        let fl = 150 - gl;
        let mut s = s_seg[..fl].to_vec();
        for &(ri, off, base) in edits {
            if ri == i {
                s[off] = base.unwrap_or_else(|| sub(s_seg[off]));
            }
        }
        let extra = copies
            .iter()
            .filter(|&&(m, _)| m == i)
            .map(|&(_, n)| n)
            .sum::<usize>();
        for copy in 0..=extra {
            reads.push((
                if copy == 0 {
                    format!("ba{i}")
                } else {
                    format!("ba{i}dup{copy}")
                },
                format!("{umi}+CCA"),
                [&ga[a - gl..a], &s[..]].concat(),
                i % 2 == 1,
                (r.starts[0] + a - gl, true, gl),
            ));
        }
    }
    for (i, umi) in umis.iter().enumerate() {
        let gl = 40 + 5 * i;
        let fl = 150 - gl;
        reads.push((
            format!("bb{i}"),
            format!("{umi}+CCA"),
            [&s_seg[S_LEN - fl..], &gb[b..b + gl]].concat(),
            i % 2 == 1,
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
        for (name, umi, fwd, reverse, (pos, gene_first, gl)) in &reads {
            let mut rec = bam::Record::new();
            let qual = vec![35u8; fwd.len()];
            let fl = (fwd.len() - gl) as u32;
            let cig = if *gene_first {
                vec![Cigar::Match(*gl as u32), Cigar::SoftClip(fl)]
            } else {
                vec![Cigar::SoftClip(fl), Cigar::Match(*gl as u32)]
            };
            rec.set(name.as_bytes(), Some(&CigarString(cig)), fwd, &qual);
            rec.set_tid(0);
            rec.set_pos(*pos as i64);
            rec.set_mapq(60);
            rec.set_flags(if *reverse { 0x10 } else { 0 });
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.push_aux(b"RX", Aux::String(umi)).unwrap();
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
    let (pq, be, vcf) = (p("o.parquet"), p("o.breakends.tsv"), p("o.vcf"));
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
        "--fusion-breakends-output".into(),
        s(&be),
        "--vcf-output".into(),
        s(&vcf),
    ];
    {
        static RUNS: std::sync::Mutex<()> = std::sync::Mutex::new(());
        let _one = RUNS.lock().unwrap_or_else(|e| e.into_inner());
        assert_fusions_success(&args.iter().map(String::as_str).collect::<Vec<_>>());
    }
    (
        std::fs::read_to_string(&be).unwrap(),
        std::fs::read_to_string(&vcf).unwrap(),
    )
}

/// The GENEA arm's breakend rows: (n_molecules, bridge_id).
fn genea_arms(tsv: &str) -> Vec<(String, String)> {
    tsv_where(tsv, &[("row_type", "breakend"), ("gene", "GENEA")])
        .iter()
        .map(|row| {
            (
                tsv_col(tsv, row, "n_molecules").to_string(),
                tsv_col(tsv, row, "bridge_id").to_string(),
            )
        })
        .collect()
}

/// The control: four clean molecules on the GENEA arm chain the bridge.
#[test]
fn four_clean_molecules_chain_the_bridge() {
    let be = run(&[]);
    assert_eq!(genea_arms(&be), vec![("4".into(), "BR1".into())], "{be}");
}

/// One error in the first partner base of one read: the read stays in its breakend, the arm keeps
/// four molecules and the bridge stands.
#[test]
fn one_early_error_does_not_split_a_read_off_its_breakend() {
    for off in [0usize, 3, 7] {
        let be = run(&[(0, off)]);
        assert_eq!(
            genea_arms(&be),
            vec![("4".into(), "BR1".into())],
            "error at S offset {off}:\n{be}"
        );
    }
}

/// Two errors in one read are not one read's expected error: that read is not merged back, the
/// arm has three molecules, under the chaining floor, and no bridge is claimed.
#[test]
fn two_errors_in_one_read_are_not_tolerated() {
    let be = run(&[(0, 0), (0, 3)]);
    let arms = genea_arms(&be);
    assert!(
        arms.iter().all(|(n, br)| n != "4" && br != "BR1"),
        "{arms:?}\n{be}"
    );
}

/// Audit 8 G1-1 (Mark: B). The GENEA arm's molecules share a variant at S offset 12 (so they pile
/// up together without needing S offset 0), and disagree at S offset 0, the arm's first foreign
/// base. The consensus can call no base there (no strict majority of molecules). An `N` is no
/// observation: it is never written as untemplated sequence or into a VCF `ALT`. The reference
/// settles it when the base it predicts there is one of the most-voted ones (the segment starts
/// at chr2:5001, nothing untemplated); when no voted base is the reference's, the boundary is
/// still the segment's first base and the arm's foreign record says the break may lie one base
/// further (`CIPOS`).
///
/// Returns (the GENEA arm's `kmer_boundary`, its `untemplated_len`, the foreign record of the
/// GENEA arm in the VCF (POS, ALT, INFO), and every bridge `ALT`).
fn index0_split(at0: [Option<u8>; 4]) -> (String, String, (String, String, String), Vec<String>) {
    let r = reference();
    let s0 = r.chr2[S_AT];
    let mut edits: Vec<(usize, usize, Option<u8>)> = (0..4).map(|i| (i, 12, None)).collect();
    for (i, b) in at0.iter().enumerate() {
        if let Some(b) = b {
            assert_ne!(
                *b, s0,
                "an edit at S offset 0 must differ from the reference"
            );
            edits.push((i, 0, Some(*b)));
        }
    }
    let (tsv, vcf) = run_full(&edits);
    let rows = tsv_where(
        &tsv,
        &[
            ("row_type", "breakend"),
            ("gene", "GENEA"),
            ("bridge_id", "BR1"),
        ],
    );
    assert_eq!(rows.len(), 1, "one GENEA arm in BR1:\n{tsv}");
    let row = rows[0];
    let recs: Vec<Vec<&str>> = vcf
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|f| f[2].starts_with("BR1:"))
        .collect();
    let foreign = recs
        .iter()
        .find(|f| {
            f[0] == "chr2"
                && f[1]
                    .parse::<usize>()
                    .is_ok_and(|p| p.abs_diff(S_AT + 1) <= 2)
        })
        .unwrap_or_else(|| panic!("the GENEA arm's foreign record:\n{vcf}"));
    (
        tsv_col(&tsv, row, "kmer_boundary").to_string(),
        tsv_col(&tsv, row, "untemplated_len").to_string(),
        (
            foreign[1].to_string(),
            foreign[4].to_string(),
            foreign[7].to_string(),
        ),
        recs.iter().map(|f| f[4].to_string()).collect(),
    )
}

#[test]
fn an_undecided_first_foreign_base_is_settled_by_the_reference_or_disclosed() {
    let s0 = reference().chr2[S_AT];
    let (x, y) = (sub(s0), sub(sub(s0)));
    let seg = (S_AT + 1).to_string();
    let info_has = |info: &str, kv: &str| info.split(';').any(|f| f == kv);
    // Settled by the reference: 2 reference : 2 x, and 2 reference : 1 x : 1 y, and the 3:1
    // control.
    for (what, at0) in [
        ("2:2 with the reference", [Some(x), Some(x), None, None]),
        (
            "2:1:1 plurality of the reference",
            [None, None, Some(x), Some(y)],
        ),
        ("3:1 control", [Some(x), None, None, None]),
    ] {
        let (b, u, (pos, alt, info), alts) = index0_split(at0);
        assert_eq!((b.as_str(), u.as_str()), (seg.as_str(), "0"), "{what}");
        assert_eq!(pos, seg, "{what}");
        assert!(info_has(&info, "KS_UNTEMPLATED=0"), "{what}: {info}");
        assert!(!info.contains("CIPOS"), "{what}: {info}");
        assert!(
            alts.iter().all(|a| !a.contains('N')),
            "{what}: {alts:?} ({alt})"
        );
    }
    // No voted base is the reference's (2 x : 2 y): the segment's first base, nothing written as
    // untemplated, and the record says the break may lie one base further along S.
    let (b, u, (pos, _, info), alts) = index0_split([Some(x), Some(x), Some(y), Some(y)]);
    assert_eq!(
        (b.as_str(), u.as_str(), pos.as_str()),
        (seg.as_str(), "0", seg.as_str())
    );
    assert!(info_has(&info, "KS_UNTEMPLATED=0"), "{info}");
    assert!(info_has(&info, "CIPOS=0,1"), "{info}");
    assert!(alts.iter().all(|a| !a.contains('N')), "{alts:?}");
}

/// Audit 8 ACC-5 (Mark: A): four correct GENEA-arm molecules and a fifth carrying a substitution
/// at S offset 0, present as six reads (five unflagged PCR duplicates): the arm is placed at the
/// segment's first base and the bridge is called; its signature straddle carries the true base.
/// v0.1.27 called this bridge; v0.1.28 lost it, because the erroneous read's copies outscored
/// every correct read and became the consensus's representative, and no correct read aligned to
/// it.
#[test]
fn an_erroneous_molecules_copies_do_not_lose_the_bridge() {
    let r = reference();
    let s0 = r.chr2[S_AT];
    let (tsv, vcf) = run_arm(&[(4, 0, None)], 5, &[(4, 5)]);
    let rows = tsv_where(
        &tsv,
        &[
            ("row_type", "breakend"),
            ("gene", "GENEA"),
            ("bridge_id", "BR1"),
        ],
    );
    assert_eq!(rows.len(), 1, "the GENEA arm chains BR1:\n{tsv}");
    let row = rows[0];
    assert_eq!(tsv_col(&tsv, row, "kmer_boundary"), (S_AT + 1).to_string());
    assert_eq!(tsv_col(&tsv, row, "untemplated_len"), "0");
    assert_eq!(tsv_col(&tsv, row, "n_molecules"), "5");
    // The signature: the straddle's first base past its gene wall is S's first base.
    let straddle = tsv_col(&tsv, row, "straddle_seq").as_bytes().to_vec();
    let w: usize = tsv_col(&tsv, row, "straddle_junction")
        .split(['-', ','])
        .next_back()
        .and_then(|x| x.parse().ok())
        .unwrap_or_else(|| panic!("straddle_junction: {tsv}"));
    assert_eq!(
        straddle[w] as char,
        s0 as char,
        "straddle {}",
        String::from_utf8_lossy(&straddle)
    );
    assert!(
        vcf.lines()
            .any(|l| l.contains("\tBR1:") && l.contains("\tPASS\t")),
        "the bridge is in the VCF:\n{vcf}"
    );
}
