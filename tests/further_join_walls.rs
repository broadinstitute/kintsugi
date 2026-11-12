//! A complex contig's further join is placed by the two-reference wall walk (audit 6 DEC-7 (c),
//! NF-1, the C6-002 residual).
//!
//! GENEA (chr1) and GENEB (chr2), both forward from genome offset 2000. One derivative carries
//! GENEA up to sense offset 1500, 60 bases of GENEB from sense offset 1000, then GENEA again from
//! 2100 (600 bases on, so the contig reads `GENEA::GENEB::GENEA` and is not the reciprocal
//! shape): a complex contig with two joins. Every molecule carries a substitution 5 bases before
//! EACH join (on GENEA before the A->B join, on GENEB before the B->A' join).
//!
//! An `X | Y | X` contig is also emitted as its reciprocal twin (audit 7 C7-008), so each of its
//! two joins is a junction's own boundary. A further boundary remains on a contig of four or more
//! blocks: the second fixture ends the derivative with 60 bases of GENEA from 2100 and then GENEB
//! again from sense offset 1800 (`GENEA::GENEB::GENEA::GENEB`, three joins, a substitution 5 bases
//! before each), whose junction is one join and whose other two are further boundaries.
//!
//! A substitution ends the last exact anatomy seed there, so the further boundary used to be
//! written from the seed-bounded segment end: `POS` 6 bases short of the join, with no `CIPOS`,
//! and the 6 bases (the gene's own sequence with the variant) written into both `ALT`s as
//! inserted bases; the own boundary was already written from its walls (C6-002). Every boundary
//! is now placed by the same wall walk: `POS` is each gene's true last base, nothing is inserted,
//! no `CIPOS` for the crossed base, on both joins.
//!
//! Synthetic: two 12 kb chromosomes, 40 single-end 150-base unaligned reads tiling the derivative, half of them reverse-complemented, each its own UMI; defaults with the breakend
//! passes off.

#[allow(dead_code)]
mod common;

use common::assert_kintsugi_success;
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

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

/// A base other than `b`.
fn other(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// Both genes start at genome offset 2000 on the forward strand.
const GENE_START: usize = 2000;
/// GENEA's own-junction cut (sense offset), GENEB's first base, GENEB's piece length, and where
/// GENEA resumes (sense offset).
const I: usize = 1500;
const J: usize = 1000;
const B_LEN: usize = 60;
const A2: usize = 2100;
/// The four-block fixture: GENEA's second piece length, and where GENEB resumes (sense offset).
const A2_LEN: usize = 150;
const B2: usize = 1800;
/// The substitutions, as offsets into each gene's piece: 5 bases of the gene follow each before
/// its join.
const SNV_A: usize = 300 - 6;
const SNV_B: usize = B_LEN - 6;
const SNV_A2: usize = A2_LEN - 6;

/// What the derivative carries at GENEB's join to A' (the second join): a substitution 5 bases
/// before it, or, with no substitution there, `n` untemplated bases that equal GENEB's own bases 4
/// further on (a deletion of 4 on a shifted diagonal explains them), or these untemplated bases.
#[derive(Clone, Copy, Debug)]
enum Join2 {
    Snv,
    Shift(usize),
    Untemplated(&'static [u8]),
}

/// Writes the genome, the annotation and the reads into `dir`: the `A::B::A'` derivative, or with
/// `four_blocks` the `A::B::A'::B'` one, carrying `join2` at GENEB's join to A'.
fn write_fixture_with(dir: &Path, four_blocks: bool, join2: Join2) {
    use rust_htslib::bam;
    let mut chroms: Vec<Vec<u8>> = (1..=2).map(|i| gen_seq(1201 + 2 * i, 12_000)).collect();
    // Both joins clean: no base either side shares with the other by chance.
    let (ga, gb) = (GENE_START, GENE_START);
    chroms[1][gb + J - 1] = other(chroms[0][ga + I - 1]);
    chroms[1][gb + J] = other(chroms[0][ga + I]);
    chroms[0][ga + A2 - 1] = other(chroms[1][gb + J + B_LEN - 1]);
    chroms[1][gb + J + B_LEN] = other(chroms[0][ga + A2]);
    if four_blocks {
        chroms[1][gb + B2 - 1] = other(chroms[0][ga + A2 + A2_LEN - 1]);
        chroms[0][ga + A2 + A2_LEN] = other(chroms[1][gb + B2]);
    }
    if let Join2::Shift(n) = join2 {
        // A branch point (GENEB's next base is not the first untemplated one), and the shifted
        // diagonal stops at A' (A''s first base is not GENEB's next on it).
        let pick = |avoid: &[u8]| *b"ACGT".iter().find(|b| !avoid.contains(b)).unwrap();
        let (e, s) = (gb + J + B_LEN, ga + A2);
        chroms[1][e] = pick(&[chroms[1][e + 4], chroms[0][s], chroms[1][e + 1]]);
        chroms[0][s] = pick(&[chroms[1][e + 4 + n], chroms[1][e], chroms[0][s + 1]]);
    }
    let mut fa = String::new();
    let mut fai = String::new();
    let mut offset = 0usize;
    for (i, c) in chroms.iter().enumerate() {
        let header = format!(">chr{}\n", i + 1);
        offset += header.len();
        fa.push_str(&header);
        fa.push_str(std::str::from_utf8(c).unwrap());
        fa.push('\n');
        fai.push_str(&format!(
            "chr{}\t{}\t{}\t{}\t{}\n",
            i + 1,
            c.len(),
            offset,
            c.len(),
            c.len() + 1
        ));
        offset += c.len() + 1;
    }
    std::fs::write(dir.join("ref.fa"), fa).unwrap();
    std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
    std::fs::write(
        dir.join("genes.gtf"),
        "chr1\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr2\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let a = &chroms[0][GENE_START..GENE_START + 3000];
    let b = &chroms[1][GENE_START..GENE_START + 3000];
    let mut a_piece = a[I - 300..I].to_vec();
    a_piece[SNV_A] = other(a_piece[SNV_A]);
    let mut b_piece = b[J..J + B_LEN].to_vec();
    match join2 {
        Join2::Snv => b_piece[SNV_B] = other(b_piece[SNV_B]),
        Join2::Shift(n) => b_piece.extend_from_slice(&b[J + B_LEN + 4..J + B_LEN + 4 + n]),
        Join2::Untemplated(bases) => b_piece.extend_from_slice(bases),
    }
    let der = if four_blocks {
        let mut a2_piece = a[A2..A2 + A2_LEN].to_vec();
        a2_piece[SNV_A2] = other(a2_piece[SNV_A2]);
        [&a_piece[..], &b_piece[..], &a2_piece[..], &b[B2..B2 + 300]].concat()
    } else {
        [&a_piece[..], &b_piece[..], &a[A2..A2 + 300]].concat()
    };

    let mut header = bam::Header::new();
    for (i, c) in chroms.iter().enumerate() {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", format!("chr{}", i + 1));
        sq.push_tag(b"LN", c.len() as i64);
        header.push_record(&sq);
    }
    let mut w = bam::Writer::from_path(dir.join("reads.bam"), &header, bam::Format::Bam).unwrap();
    // 40 reads per 660 bases of derivative.
    let n = 40 * der.len() / 660;
    for m in 0..n {
        let s = ((der.len() - 150) * m) / (n - 1);
        let r = &der[s..s + 150];
        let seq = if m % 2 == 1 { rc(r) } else { r.to_vec() };
        let half = |v: usize| -> String {
            (0..5)
                .map(|i| b"ACGT"[(v >> (2 * i)) & 3] as char)
                .collect()
        };
        let umi = format!("{}+{}", half(m + 1), half((m + 1) * 7));
        let mut rec = bam::record::Record::new();
        rec.set(
            format!("m{m}").as_bytes(),
            None,
            &seq,
            &vec![40u8; seq.len()],
        );
        rec.set_tid(-1);
        rec.set_pos(-1);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(4);
        rec.push_aux(b"RX", bam::record::Aux::String(&umi)).unwrap();
        w.write(&rec).unwrap();
    }
}

/// Runs the caller under its defaults (`--reference`, `--reference-kmers`; breakend
/// passes off). Returns the junction TSV rows and the VCF.
fn run(four_blocks: bool) -> (Vec<HashMap<String, String>>, String) {
    run_with(four_blocks, Join2::Snv)
}

/// [`run`] with the second join's content.
fn run_with(four_blocks: bool, join2: Join2) -> (Vec<HashMap<String, String>>, String) {
    let tmp = TempDir::new().unwrap();
    let dir = tmp.path();
    write_fixture_with(dir, four_blocks, join2);
    let p = |f: &str| dir.join(f).to_str().unwrap().to_string();
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        &p("genes.gtf"),
        "--fasta",
        &p("ref.fa"),
        "--min-gene-kmers",
        "1",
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
    let (bam, idx, fa, refk) = (
        p("reads.bam"),
        p("idx.duckdb"),
        p("ref.fa"),
        p("ref.duckdb"),
    );
    let (out, jx, vcf) = (p("calls.parquet"), p("junctions.tsv"), p("calls.vcf"));
    assert_kintsugi_success(&[
        "fusions",
        "--bam",
        &bam,
        "--index",
        &idx,
        "--reference",
        &fa,
        "--reference-kmers",
        &refk,
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        "--sample-id",
        "SAMPLE01",
        "--output",
        &out,
        "--fusion-junction-calls",
        &jx,
        "--vcf-output",
        &vcf,
    ]);
    let tsv = std::fs::read_to_string(&jx).unwrap();
    let mut lines = tsv.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let rows = lines
        .map(|l| {
            hdr.iter()
                .zip(l.split('\t'))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect()
        })
        .collect();
    (rows, std::fs::read_to_string(&vcf).unwrap())
}

/// One VCF data line's fields.
struct Rec {
    chrom: String,
    pos: i64,
    id: String,
    alt: String,
    filter: String,
    info: HashMap<String, String>,
}

fn records(vcf: &str) -> Vec<Rec> {
    vcf.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Rec {
                chrom: f[0].to_string(),
                pos: f[1].parse().unwrap(),
                id: f[2].to_string(),
                alt: f[4].to_string(),
                filter: f[6].to_string(),
                info: f[7]
                    .split(';')
                    .map(|kv| match kv.split_once('=') {
                        Some((k, v)) => (k.to_string(), v.to_string()),
                        None => (kv.to_string(), String::new()),
                    })
                    .collect(),
            }
        })
        .collect()
}

/// The `ALT` of a breakend record joining its own base straight to its mate, nothing inserted:
/// one base, then the bracketed mate (`t[p[`, `t]p]`), or the bracketed mate, then one base.
fn alt_inserts_nothing(alt: &str) -> bool {
    let first_bracket = alt.find(['[', ']']).unwrap_or(alt.len());
    let last_bracket = alt.rfind(['[', ']']).unwrap_or(0);
    first_bracket == 1 || (first_bracket == 0 && last_bracket == alt.len() - 2)
}

/// Every junction BND pair in `recs`, by event: its two records' (chr1, chr2) positions. Asserts
/// each pair is two records, one per chromosome.
fn junction_pairs<'a>(recs: &'a [Rec], ctx: &str) -> Vec<((i64, i64), Vec<&'a Rec>)> {
    let mut by_stem: HashMap<&str, Vec<&Rec>> = HashMap::new();
    for r in recs
        .iter()
        .filter(|r| r.info.get("KS_TYPE").map(String::as_str) == Some("junction"))
    {
        let (stem, _) = r.id.rsplit_once(':').expect("ID <event>:<0|1>");
        by_stem.entry(stem).or_default().push(r);
    }
    let mut out: Vec<((i64, i64), Vec<&Rec>)> = by_stem
        .into_iter()
        .map(|(stem, pair)| {
            assert_eq!(pair.len(), 2, "{stem}: {ctx}");
            let at = |c: &str| pair.iter().find(|r| r.chrom == c).map(|r| r.pos);
            ((at("chr1").unwrap(), at("chr2").unwrap()), pair)
        })
        .collect();
    out.sort_by_key(|(ends, _)| *ends);
    out
}

/// Each join written once, at its true walls, as a PASS pair with nothing inserted and no `CIPOS`.
fn assert_joins_written_at_their_walls(vcf: &str, joins: &[(i64, i64)], ctx: &str) {
    let recs = records(vcf);
    let pairs = junction_pairs(&recs, ctx);
    let seen: Vec<(i64, i64)> = pairs.iter().map(|(ends, _)| *ends).collect();
    let mut want = joins.to_vec();
    want.sort();
    assert_eq!(seen, want, "each join written once, at its walls: {ctx}");
    for r in pairs.iter().flat_map(|(_, pair)| pair) {
        assert_eq!(r.filter, "PASS", "{ctx}");
        assert!(
            !r.info.contains_key("CIPOS"),
            "no CIPOS for a crossed variant: {ctx}"
        );
        assert!(
            alt_inserts_nothing(&r.alt),
            "ALT carries no inserted bases, got {}: {ctx}",
            r.alt
        );
    }
}

/// The joins, 1-based (chr1, chr2): GENEA's last base and GENEB's first; GENEB's last base and
/// A''s first; with four blocks, A''s last base and B''s first.
fn true_joins(four_blocks: bool) -> Vec<(i64, i64)> {
    let mut joins = vec![
        ((GENE_START + I) as i64, (GENE_START + J + 1) as i64),
        (
            (GENE_START + A2 + 1) as i64,
            (GENE_START + J + B_LEN) as i64,
        ),
    ];
    if four_blocks {
        joins.push((
            (GENE_START + A2 + A2_LEN) as i64,
            (GENE_START + B2 + 1) as i64,
        ));
    }
    joins
}

#[test]
fn a_variant_before_a_complex_contigs_further_join_is_crossed() {
    let (rows, vcf) = run(false);
    let ctx = format!("{rows:#?}\n{vcf}");
    // The shape under test: each join's junction is the complex A::B::A' contig, once as
    // assembled and once as its reciprocal twin (C7-008).
    let aba: Vec<&HashMap<String, String>> = rows
        .iter()
        .filter(|r| r["anatomy_chain"] == "GENEA::GENEB::GENEA")
        .collect();
    assert_eq!(
        aba.len(),
        2,
        "the fixture no longer assembles A::B::A': {ctx}"
    );
    for row in aba {
        assert_eq!(row["anatomy"], "complex", "{ctx}");
        assert_eq!(row["junction_pass"], "true", "{ctx}");
        assert!(
            !row["anatomy_detail"].contains("insertion:"),
            "no insertion read from a variant: {ctx}"
        );
    }
    assert_joins_written_at_their_walls(&vcf, &true_joins(false), &ctx);
}

#[test]
fn a_variant_before_a_four_block_contigs_further_joins_is_crossed() {
    let (rows, vcf) = run(true);
    let ctx = format!("{rows:#?}\n{vcf}");
    // The shape under test: the call's representative is the four-block contig, not twinned, so
    // two of its three joins are further boundaries of its one junction.
    assert_eq!(rows.len(), 1, "one junction: {ctx}");
    let row = rows
        .iter()
        .find(|r| {
            let chain = r["anatomy_chain"].as_str();
            chain == "GENEA::GENEB::GENEA::GENEB" || chain == "GENEB::GENEA::GENEB::GENEA"
        })
        .unwrap_or_else(|| panic!("the fixture no longer assembles four blocks: {ctx}"));
    assert_eq!(row["anatomy"], "complex", "{ctx}");
    assert_eq!(row["junction_pass"], "true", "{ctx}");
    assert!(
        !row["anatomy_detail"].contains("insertion:"),
        "no insertion read from a variant: {ctx}"
    );
    assert_joins_written_at_their_walls(&vcf, &true_joins(true), &ctx);
}

/// The record pair at GENEB's join to A' (chr2 end, chr1 end) in the four-block derivative.
fn join2_pair<'a>(recs: &'a [Rec], chr1: i64, ctx: &str) -> (&'a Rec, &'a Rec) {
    let pairs = junction_pairs(recs, ctx);
    let (_, pair) = pairs
        .iter()
        .find(|((c1, _), _)| *c1 == chr1)
        .unwrap_or_else(|| panic!("no join at chr1:{chr1}: {ctx}"));
    let at = |c: &str| *pair.iter().find(|r| r.chrom == c).unwrap();
    (at("chr2"), at("chr1"))
}

/// F3-2 at a further join (audit 7 fix review; `kmer_wall` module doc, step 5). GENEB's join to
/// A' carries 5 untemplated bases that equal GENEB's own bases 4 further on (`fj_shift`). With the
/// look-ahead ending at A', the diagonal shifted by -4 explains them, the walk takes the shift
/// and claims them for GENEB (+2.56 nats), so GENEB's `POS` is 9 bases past the true join and
/// `ALT` carries no inserted bases, as before (the walk's reading is written). The reading
/// without the shift ends at the true join and is within 1/100: GENEB's record now carries
/// `CIPOS=-9,0`, reaching it, and A''s `CIPOS=-5,0`, the 5 bases that reading leaves to neither
/// gene. Before: no `CIPOS` at either. The other joins are untouched (their substitutions are
/// no branch point).
#[test]
fn an_untemplated_insertion_on_a_shifted_diagonal_keeps_the_true_join_in_cipos() {
    let (rows, vcf) = run_with(true, Join2::Shift(5));
    let ctx = format!("{rows:#?}\n{vcf}");
    let recs = records(&vcf);
    let a2 = (GENE_START + A2 + 1) as i64;
    let (b_end, a_start) = join2_pair(&recs, a2, &ctx);
    assert_eq!(b_end.pos, (GENE_START + J + B_LEN + 9) as i64, "{ctx}");
    assert_eq!(
        (
            b_end.info.get("CIPOS").map(String::as_str),
            a_start.info.get("CIPOS").map(String::as_str)
        ),
        (Some("-9,0"), Some("-5,0")),
        "{ctx}"
    );
    assert!(alt_inserts_nothing(&b_end.alt), "{}: {ctx}", b_end.alt);
    for (ends, pair) in junction_pairs(&recs, &ctx) {
        if ends.0 != a2 {
            for r in pair {
                assert!(!r.info.contains_key("CIPOS"), "{ends:?}: {ctx}");
            }
        }
    }
}

/// The control (`fj_rand`): 5 untemplated bases at the same join that no diagonal of either
/// gene explains (none matches 3 of them). Exact positions at both walls, the 5 bases in `ALT`,
/// `CIPOS` over them, as before.
#[test]
fn a_random_untemplated_insertion_at_a_further_join_is_unchanged() {
    let (rows, vcf) = run_with(true, Join2::Untemplated(b"GCACG"));
    let ctx = format!("{rows:#?}\n{vcf}");
    let recs = records(&vcf);
    let a2 = (GENE_START + A2 + 1) as i64;
    let (b_end, a_start) = join2_pair(&recs, a2, &ctx);
    assert_eq!(b_end.pos, (GENE_START + J + B_LEN) as i64, "{ctx}");
    assert_eq!(
        (
            b_end.info.get("CIPOS").map(String::as_str),
            a_start.info.get("CIPOS").map(String::as_str)
        ),
        (Some("0,5"), Some("-5,0")),
        "{ctx}"
    );
    assert!(b_end.alt.contains("GCACG"), "{}: {ctx}", b_end.alt);
}
