//! A mate pair whose reads lie on either side of a junction counts toward `n_spanning` only as
//! the two ends of one molecule (audit 7, D1-2).
//!
//! A fragment spans a junction when its reads' matched footprints, unioned, cover the junction
//! interval. A pair whose R1 lies wholly in gene A and R2 wholly in gene B spans by that union
//! though no read of it carries junction sequence, and it was counted whatever its mates'
//! strands: two reads on the same strand are not the two ends of one fragment. Such a pair now
//! counts only when its mates read opposite strands, face each other, and imply an insert within
//! `--junction-straddle-max-insert`; the junction TSV discloses how many of `n_spanning` are
//! straddling pairs (`n_straddling`).
//!
//! Synthetic fixture: GENEA (+, chr1) :: GENEB (+, chr2), one junction (GENEA's last base 3500,
//! GENEB's first 3001, 1-based).
//! - 2 molecules whose R1 crosses the junction (R2 inside GENEB): alone, under the support
//!   floor.
//! - 3 pairs whose R1 lies in GENEA ending 5-11 bases before the junction and R2 in GENEB
//!   starting as far after it, no read carrying a junction k-mer: as sequenced, R1 forward and
//!   R2 reverse (`proper`), or both forward (`!proper`).
//!
//! Reads are written aligned as an aligner would write them; the caller reads no alignment for
//! these outputs.

#[allow(dead_code)]
mod common;

use std::path::{Path, PathBuf};
use tempfile::TempDir;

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

/// The fixture, the straddling pairs' mates on opposite strands (`proper`) or on the same.
fn build(proper: bool) -> Fixture {
    let dir = TempDir::new().unwrap();
    let d = dir.path();
    let chroms: Vec<(String, Vec<u8>)> = (1..=3)
        .map(|i| (format!("chr{i}"), gen_seq(901 + 2 * i as u64, CHROM_LEN)))
        .collect();
    let a = &chroms[0].1[GENE_START..GENE_START + 3_000];
    let b = &chroms[1].1[GENE_START..GENE_START + 3_000];
    let mut recs = Vec::new();
    for (m, g) in [50usize, 60].into_iter().enumerate() {
        let fl = 150 - g;
        let r1 = [&a[X - g..X], &b[Y..Y + fl]].concat();
        let r2 = b[Y + 200..Y + 350].to_vec();
        pair(
            &mut recs,
            &format!("c{m}"),
            UMIS[m],
            (r1, (1, GENE_START + Y, format!("{g}S{fl}M"))),
            (r2, (1, GENE_START + Y + 200, "150M".into())),
        );
    }
    for m in 0..3 {
        let d = 5 + 3 * m;
        let r1 = a[X - 150 - d..X - d].to_vec();
        // Stored as the reference reads it on the reverse strand: sequenced, it is R2's reverse
        // complement (`proper`); stored reverse complemented, it was sequenced as GENEB reads.
        let r2 = if proper {
            b[Y + d..Y + d + 150].to_vec()
        } else {
            revcomp(&b[Y + d..Y + d + 150])
        };
        pair(
            &mut recs,
            &format!("s{m}"),
            UMIS[2 + m],
            (r1, (0, GENE_START + X - 150 - d, "150M".into())),
            (r2, (1, GENE_START + Y + d, "150M".into())),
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

/// The calls TSV row and the junction TSV row of the one gene pair.
fn rows(proper: bool) -> (Row, Row) {
    let fx = build(proper);
    run(&fx);
    let calls = tsv(&fx.out.join("c.tsv"));
    assert_eq!(calls.len(), 1, "{calls:?}");
    let rows = tsv(&fx.out.join("c.junctions.tsv"));
    assert_eq!(rows.len(), 1, "one junction: {rows:?}");
    (calls[0].clone(), rows[0].clone())
}

/// Opposite strands, facing each other, a short insert: the three pairs are three molecules'
/// two ends, counted, and disclosed as straddling.
#[test]
fn straddling_pairs_of_one_molecule_count_and_are_disclosed() {
    let (call, r) = rows(true);
    assert_eq!(r["n_spanning"], "5", "{r:?}");
    assert_eq!(
        r.get("n_straddling").map(String::as_str),
        Some("3"),
        "{r:?}"
    );
    assert_eq!(r["junction_pass"], "true", "{r:?}");
    assert_eq!(call["filter"], "PASS", "{call:?}");
}

/// Both mates on one strand: not one molecule's two ends, so not spanning molecules. Only the
/// two junction-crossing molecules count, under the support floor (`lowfrag`); they used to
/// count with the three pairs, five, and PASS.
#[test]
fn same_strand_pairs_do_not_span() {
    let (call, r) = rows(false);
    assert_eq!(r["n_spanning"], "2", "{r:?}");
    assert_eq!(
        r.get("n_straddling").map(String::as_str),
        Some("0"),
        "{r:?}"
    );
    assert_eq!(call["filter"], "lowfrag", "{call:?}");
}
