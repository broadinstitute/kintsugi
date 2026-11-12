//! A merged junction is represented by a contig that places both walls (audit 6 SPAN-2, audit 7
//! D1-1).
//!
//! When the repool splits a gene pair's pool, one junction can be assembled as two contigs, and
//! junction merging puts them in one cluster. The cluster's representative supplies the call's
//! walls, `junction_interval`, `contig_idx` and the verdict it is judged on. It used to be the
//! LONGEST member whatever its walls, so a longer contig that does not place gene A's wall
//! represented a junction a complete contig had placed: the call was judged on the wall-less
//! contig (`shortarm`), `breakpoint_a` printed NA and the VCF had no record. The representative
//! is now chosen among the cluster's complete contigs when it has any, and among those by the
//! independent molecules each carries (SPAN-2 refinement): two complete contigs of one junction
//! are judged on the one the evidence rests on, not the longer.
//!
//! Synthetic fixture: GENEA (+, chr1) :: GENEB (+, chr2), one junction (GENEA's last base 3500,
//! GENEB's first 3001, 1-based), and an off-panel chromosome chr3.
//! - P1: 5 molecules, R1 crossing the junction with 40-60 bases of GENEA, R2 inside GENEB. They
//!   assemble a 160-bp contig that places both walls.
//! - P2: 2 molecules of a second allele carrying the SAME join with only 24 bases of GENEA before
//!   it, 30 of GENEB after it, then chr3 sequence. Too many mismatches against P1's contig, the
//!   repool rebuilds them as a junction contig of their own, which holds 2 GENEA k-mers (too few
//!   to place gene A's wall). In `long`, R2 starts 20 bases into the fragment, so that contig is
//!   170 bp, longer than P1's; in `short`, R2 reads the same 150 bases as R1, so it is not.
//! - P2 with 60 bases of GENEA instead of 24 (`long` only): its contig places both walls, the
//!   same as P1's, and is still the longer (170 bp), on 2 molecules against P1's 5.
//!
//! Reads are written aligned as an aligner would write them; the caller reads no alignment for
//! these outputs.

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

const CHROM_LEN: usize = 12_000;
const GENE_START: usize = 2_000;
/// GENEA's sense offset of the first base after its part; GENEB's of its first included base.
const X: usize = 1_500;
const Y: usize = 1_000;
const UMIS: [&str; 7] = [
    "AACGT+CCATG",
    "CAGTA+GGTCA",
    "GTACC+TTGAC",
    "TTCAG+ACGTA",
    "ACGGT+CGTAC",
    "CGTTA+GATCC",
    "GATCA+TGACG",
];

/// One read as stored: its bases, (chrom index, 0-based pos, CIGAR), whether it lies on the
/// reverse strand, and its mate's placement and strand.
struct Rec {
    name: String,
    seq: Vec<u8>,
    first: bool,
    aln: (usize, usize, String),
    reverse: bool,
    mate: (usize, usize),
    mate_reverse: bool,
    umi: &'static str,
}

/// A pair: R1 forward, R2 (stored as the reference reads it) on the reverse strand.
fn pair(
    recs: &mut Vec<Rec>,
    name: &str,
    umi: &'static str,
    r1: (Vec<u8>, (usize, usize, String)),
    r2: (Vec<u8>, (usize, usize, String)),
) {
    let (m1, m2) = ((r1.1 .0, r1.1 .1), (r2.1 .0, r2.1 .1));
    recs.push(Rec {
        name: name.into(),
        seq: r1.0,
        first: true,
        aln: r1.1,
        reverse: false,
        mate: m2,
        mate_reverse: true,
        umi,
    });
    recs.push(Rec {
        name: name.into(),
        seq: r2.0,
        first: false,
        aln: r2.1,
        reverse: true,
        mate: m1,
        mate_reverse: false,
        umi,
    });
}

struct Fixture {
    _dir: TempDir,
    index: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
    fasta: PathBuf,
    bam: PathBuf,
    out: PathBuf,
}

/// The fixture with `p2_a` bases of GENEA in P2's fragment, and P2's R2 starting 20 bases into
/// it (`long`) or reading R1's bases (`!long`).
fn build(p2_a: usize, long: bool) -> Fixture {
    let dir = TempDir::new().unwrap();
    let d = dir.path();
    let chroms: Vec<(String, Vec<u8>)> = (1..=3)
        .map(|i| (format!("chr{i}"), gen_seq(901 + 2 * i as u64, CHROM_LEN)))
        .collect();
    let a = &chroms[0].1[GENE_START..GENE_START + 3_000];
    let b = &chroms[1].1[GENE_START..GENE_START + 3_000];
    let c = &chroms[2].1[5_000..5_400];
    let mut recs = Vec::new();
    for (m, g) in [40usize, 45, 50, 55, 60].into_iter().enumerate() {
        let fl = 150 - g;
        let r1 = [&a[X - g..X], &b[Y..Y + fl]].concat();
        let r2 = b[Y + 200..Y + 350].to_vec();
        pair(
            &mut recs,
            &format!("p1m{m}"),
            UMIS[m],
            (r1, (1, GENE_START + Y, format!("{g}S{fl}M"))),
            (r2, (1, GENE_START + Y + 200, "150M".into())),
        );
    }
    for m in 0..2 {
        // 170 bases: GENEA's last `p2_a`, GENEB's first 30, then chr3; R1 reads the first 150.
        let c_len = 170 - p2_a - 30;
        let f = [&a[X - p2_a..X], &b[Y..Y + 30], &c[..c_len]].concat();
        let aln1 = (2, 5_000, format!("{}S{}M", p2_a + 30, 150 - p2_a - 30));
        let r2 = if long {
            (
                f[20..170].to_vec(),
                (2, 5_000, format!("{}S{c_len}M", p2_a + 30 - 20)),
            )
        } else {
            (f[..150].to_vec(), aln1.clone())
        };
        pair(
            &mut recs,
            &format!("p2m{m}"),
            UMIS[5 + m],
            (f[..150].to_vec(), aln1),
            r2,
        );
    }

    let fasta = d.join("ref.fa");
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
        std::fs::write(d.join("ref.fa.fai"), fai).unwrap();
    }
    let gtf = d.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr2\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();

    let bam = d.join("r.bam");
    {
        use rust_htslib::bam::{self, record::Aux, record::CigarString};
        let mut header = bam::Header::new();
        for (name, seq) in &chroms {
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", name);
            sq.push_tag(b"LN", seq.len() as i64);
            header.push_record(&sq);
        }
        let mut out: Vec<bam::Record> = recs
            .iter()
            .map(|r| {
                let mut rec = bam::Record::new();
                let cig = CigarString::try_from(r.aln.2.as_bytes()).unwrap();
                rec.set(
                    r.name.as_bytes(),
                    Some(&cig),
                    &r.seq,
                    &vec![40u8; r.seq.len()],
                );
                rec.set_tid(r.aln.0 as i32);
                rec.set_pos(r.aln.1 as i64);
                rec.set_mapq(60);
                rec.set_mtid(r.mate.0 as i32);
                rec.set_mpos(r.mate.1 as i64);
                let mut flags: u16 = 0x1 | if r.first { 0x40 } else { 0x80 };
                if r.reverse {
                    flags |= 0x10;
                }
                if r.mate_reverse {
                    flags |= 0x20;
                }
                rec.set_flags(flags);
                rec.push_aux(b"RX", Aux::String(r.umi)).unwrap();
                rec
            })
            .collect();
        out.sort_by_key(|r| (r.tid(), r.pos(), r.qname().to_vec(), r.flags()));
        {
            let mut w = bam::Writer::from_path(&bam, &header, bam::Format::Bam).unwrap();
            for r in &out {
                w.write(r).unwrap();
            }
        }
        bam::index::build(&bam, None, bam::index::Type::Bai, 1).unwrap();
    }

    let s = |p: &Path| p.to_str().unwrap().to_string();
    let index = d.join("idx.duckdb");
    common::assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        &s(&gtf),
        "--fasta",
        &s(&fasta),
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
        &s(&index),
    ]);
    let filter = d.join("ref.duckdb");
    common::assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        &s(&fasta),
        "--output",
        &s(&filter),
        "--bits-per-kmer",
        "16",
    ]);
    let positions = d.join("ref.positions.duckdb");
    common::assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        &s(&fasta),
        "--output",
        &s(&positions),
        "--sample-mod",
        "1",
    ]);
    let out = d.join("out");
    std::fs::create_dir_all(&out).unwrap();
    Fixture {
        index,
        filter,
        positions,
        fasta,
        bam,
        out,
        _dir: dir,
    }
}

/// Run `fusions` under the binary's own defaults.
fn run(fx: &Fixture) {
    let p = |n: &str| fx.out.join(n).to_str().unwrap().to_string();
    let s = |p: &Path| p.to_str().unwrap().to_string();
    let args = [
        "fusions".to_string(),
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints".to_string(),
        "false".to_string(),
        "--bam".into(),
        s(&fx.bam),
        "--index".into(),
        s(&fx.index),
        "--reference-kmers".into(),
        s(&fx.filter),
        "--reference-positions".into(),
        s(&fx.positions),
        "--reference".into(),
        s(&fx.fasta),
        "--sample-id".into(),
        "S1".into(),
        "--output".into(),
        p("c.parquet"),
        "--tsv-output".into(),
        p("c.tsv"),
        "--vcf-output".into(),
        p("c.vcf"),
        "--fusion-junction-calls".into(),
        p("c.junctions.tsv"),
        "--fusion-contigs-output".into(),
        p("c.contigs.fa"),
    ];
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

/// The junction contigs' lengths, from the contigs FASTA headers.
fn junction_contig_lens(path: &Path) -> Vec<usize> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with('>') && l.contains(" role=junction "))
        .map(|l| {
            l.split(' ')
                .find_map(|f| f.strip_prefix("len="))
                .unwrap()
                .parse()
                .unwrap()
        })
        .collect()
}

/// The VCF's body records: (CHROM, POS, FILTER).
fn vcf_records(path: &Path) -> Vec<(String, String, String)> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].into(), f[1].into(), f[6].into())
        })
        .collect()
}

/// Every shape: the call PASSes on P1's contig (160 bp, both walls, 5 molecules) and the VCF
/// writes the join.
fn check(p2_a: usize, long: bool) {
    let fx = build(p2_a, long);
    run(&fx);
    let calls = tsv(&fx.out.join("c.tsv"));
    assert_eq!(calls.len(), 1, "{calls:?}");
    assert_eq!(calls[0]["filter"], "PASS", "{:?}", calls[0]);
    let rows = tsv(&fx.out.join("c.junctions.tsv"));
    assert_eq!(rows.len(), 1, "one junction: {rows:?}");
    let r = &rows[0];
    // The two alleles' contigs are one junction: the shape this test is about.
    assert_eq!(r["n_contigs_merged"], "2", "{r:?}");
    let lens = junction_contig_lens(&fx.out.join("c.contigs.fa"));
    assert_eq!(lens.len(), 2, "two junction contigs: {lens:?}");
    let rep_len: usize = r["contig_len"].parse().unwrap();
    assert_eq!(rep_len, 160, "P1's contig represents: {lens:?}, {r:?}");
    assert_eq!(
        lens.iter().any(|&l| l > rep_len),
        long,
        "a longer junction contig than the representative exactly when P2's is: {lens:?}, {r:?}"
    );
    assert_eq!(
        (r["breakpoint_a"].as_str(), r["breakpoint_b"].as_str()),
        ("3500", "3001"),
        "{r:?}"
    );
    assert_ne!(r["junction_interval"], "NA", "{r:?}");
    assert_eq!(r["junction_filter"], "PASS", "{r:?}");
    assert_eq!(r["junction_pass"], "true", "{r:?}");
    let recs = vcf_records(&fx.out.join("c.vcf"));
    assert_eq!(
        recs,
        [
            ("chr1".into(), "3500".into(), "PASS".into()),
            ("chr2".into(), "3001".into(), "PASS".into())
        ],
        "both breakends of the join, PASS"
    );
}

/// The wall-less contig is the LONGER one: it used to represent the junction (`shortarm`,
/// `breakpoint_a` NA, no VCF record).
#[test]
fn a_longer_wall_less_contig_does_not_represent_the_junction() {
    check(24, true);
}

/// Control: the same alleles with the wall-less contig shorter always called this junction.
#[test]
fn a_shorter_wall_less_contig_never_did() {
    check(24, false);
}

/// Both contigs complete, the same walls; the longer (170 bp) rests on 2 molecules, the shorter
/// (P1's, 160 bp) on 5. The longest complete contig used to represent the junction, so the call
/// was judged on 2 molecules (`lowfrag`) though the junction's other contig carries 5. The
/// representative is the complete contig with the most independent molecules (SPAN-2
/// refinement; audit 7's `v3_complete`).
#[test]
fn a_longer_complete_contig_on_fewer_molecules_does_not_represent_the_junction() {
    check(60, true);
}

/// One contig's header field, the junction contig of length `len`, from the contigs FASTA.
fn header_field(path: &Path, len: usize, key: &str) -> String {
    let want = format!("len={len}");
    let head = std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .find(|l| {
            l.starts_with('>') && l.contains(" role=junction ") && l.split(' ').any(|f| f == want)
        })
        .unwrap_or_else(|| panic!("no junction contig of length {len}"))
        .to_string();
    head.split(' ')
        .find_map(|f| f.strip_prefix(&format!("{key}=")).map(str::to_string))
        .unwrap_or_else(|| panic!("{key} missing in {head}"))
}

/// Audit 7 C7-013: the calls TSV's read-vs-contig agreement (`contig_mm_*`) describes the call's
/// representative junction's contig, the one every other view describes, not the longest
/// junction contig (`representative_contig()`, a third rule). Here the longer complete contig
/// (170 bp, 2 molecules) is not the representative (P1's, 160 bp, 5 molecules), and the two
/// contigs' agreement differs, so the columns can only match one of them.
#[test]
fn the_calls_tsv_describes_the_representative_junctions_contig() {
    let fx = build(60, true);
    run(&fx);
    let fa = fx.out.join("c.contigs.fa");
    let rep = header_field(&fa, 160, "mm_reads");
    let longer = header_field(&fa, 170, "mm_reads");
    assert_ne!(rep, longer, "the fixture must tell the two contigs apart");
    let calls = tsv(&fx.out.join("c.tsv"));
    assert_eq!(calls[0]["contig_mm_reads"], rep, "{:?}", calls[0]);
    assert_eq!(
        calls[0]["contig_mm_rate"],
        header_field(&fa, 160, "mm_rate"),
        "{:?}",
        calls[0]
    );
}
