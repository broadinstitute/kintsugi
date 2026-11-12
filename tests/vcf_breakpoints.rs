//! The VCF's junction coordinates are the junction TSV's (audit 6, C6-002 and C6-003).
//!
//! A junction's breakpoints are measured once: each gene's wall on the junction contig
//! (`breakpoint_a`/`breakpoint_b`, the change-point walk along the gene k-mers' diagonal). The VCF
//! writes the same junction as a `BND` pair, so its two `POS` must be those walls (one of them
//! moved across exact microhomology, which `HOMLEN`/`CIPOS` then declare), whatever the contig
//! carries near the junction and wherever else in the genome its sequence also occurs.
//!
//! - **A variant near the junction** (C6-002). A base the contig carries that differs from the
//!   reference a few bases from the junction ends every exact 23-mer seed there, so the anatomy's
//!   segment stops short of the junction; the wall walk crosses it. Four fusions, one per strand
//!   combination of the 5' and 3' genes, in both gene-index orders, with a substitution 5 or 10
//!   bases from the junction on either side, with and without exact microhomology.
//! - **A repeated arm** (C6-003). The 3' gene's arm is repeated three times 66-96 kb upstream of
//!   the gene, inside its anatomy window: four equally good placements of the same contig stretch.
//!   The index k-mers place the wall in the gene; the anatomy must place the arm there too, not at
//!   the lowest-coordinate copy, and call the two-gene join `simple`.

#[allow(dead_code)]
mod common;

use common::assert_fusions_success;
use std::collections::HashMap;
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

fn comp(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    }
}

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| comp(b)).collect()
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

#[derive(Clone, Copy)]
struct Gene {
    name: &'static str,
    chrom: usize,
    start: usize,
    end: usize,
    plus: bool,
}

/// A synthetic genome: chromosomes `chr1..`, genes on them.
struct Genome {
    chroms: Vec<Vec<u8>>,
    genes: Vec<Gene>,
}

impl Genome {
    fn gene(&self, name: &str) -> Gene {
        *self.genes.iter().find(|g| g.name == name).unwrap()
    }

    /// Genome 0-based coordinate of the gene's sense offset `i`.
    fn genome(&self, g: Gene, i: usize) -> usize {
        if g.plus {
            g.start + i
        } else {
            g.end - 1 - i
        }
    }

    /// The gene's base at sense offset `i`, in sense.
    fn sense_base(&self, g: Gene, i: usize) -> u8 {
        let b = self.chroms[g.chrom][self.genome(g, i)];
        if g.plus {
            b
        } else {
            comp(b)
        }
    }

    fn set_sense_base(&mut self, g: Gene, i: usize, b: u8) {
        let at = self.genome(g, i);
        self.chroms[g.chrom][at] = if g.plus { b } else { comp(b) };
    }

    fn sense(&self, g: Gene, from: usize, to: usize) -> Vec<u8> {
        (from..to).map(|i| self.sense_base(g, i)).collect()
    }

    fn write(&self, dir: &Path) -> (PathBuf, PathBuf) {
        let fa = dir.join("ref.fa");
        let mut body = String::new();
        let mut fai = String::new();
        let mut offset = 0usize;
        for (i, c) in self.chroms.iter().enumerate() {
            let header = format!(">chr{}\n", i + 1);
            offset += header.len();
            body.push_str(&header);
            body.push_str(std::str::from_utf8(c).unwrap());
            body.push('\n');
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
        std::fs::write(&fa, body).unwrap();
        std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
        let gtf = dir.join("genes.gtf");
        let lines: String = self
            .genes
            .iter()
            .map(|g| {
                format!(
                    "chr{}\tt\tgene\t{}\t{}\t.\t{}\t.\tgene_name \"{}\";\n",
                    g.chrom + 1,
                    g.start + 1,
                    g.end,
                    if g.plus { '+' } else { '-' },
                    g.name
                )
            })
            .collect();
        std::fs::write(&gtf, lines).unwrap();
        (fa, gtf)
    }
}

/// One fusion: the 5' gene up to (not including) sense offset `i5`, then the 3' gene from sense
/// offset `j3`.
struct Fusion {
    five: &'static str,
    i5: usize,
    three: &'static str,
    j3: usize,
    /// The 3' part reads the 3' gene ANTISENSE from sense offset `j3` down (an inversion when
    /// both genes are on one chromosome and strand): its first base is the complement of sense
    /// offset `j3`.
    anti3: bool,
}

/// Where the fusion reads differ from the reference: a substitution `d` bases from the junction,
/// on the 5' part (`five`: its `d`-th base before the junction, 1 = its last) or the 3' part (its
/// `d`-th base, 1 = its first).
#[derive(Clone, Copy, Debug)]
struct Snv {
    five: bool,
    d: usize,
}

/// Write the BAM: ten molecules per fusion, unmapped single reads of 150 bases whose 5' parts run
/// 40..103 bases, so their k-mers tile the junction and every junction k-mer is covered twice.
fn write_reads(dir: &Path, g: &Genome, fusions: &[Fusion], snv: Option<Snv>) -> PathBuf {
    write_reads_inserted(dir, g, fusions, snv, &[])
}

/// [`write_reads`] with `inserted[i]` written between fusion `i`'s 5' and 3' parts (none when
/// `inserted` has no entry for it).
fn write_reads_inserted(
    dir: &Path,
    g: &Genome,
    fusions: &[Fusion],
    snv: Option<Snv>,
    inserted: &[Vec<u8>],
) -> PathBuf {
    use rust_htslib::bam;
    let mut header = bam::Header::new();
    for (i, c) in g.chroms.iter().enumerate() {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", format!("chr{}", i + 1));
        sq.push_tag(b"LN", c.len() as i64);
        header.push_record(&sq);
    }
    let path = dir.join("reads.bam");
    let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
    for (fi, f) in fusions.iter().enumerate() {
        let (g5, g3) = (g.gene(f.five), g.gene(f.three));
        for m in 0..10 {
            let gl = 40 + 7 * m;
            let mut p5 = g.sense(g5, f.i5 - gl, f.i5);
            let mut p3 = if f.anti3 {
                rc(&g.sense(g3, f.j3 + 1 - (150 - gl), f.j3 + 1))
            } else {
                g.sense(g3, f.j3, f.j3 + 150 - gl)
            };
            match snv {
                Some(Snv { five: true, d }) => {
                    let at = p5.len() - d;
                    p5[at] = other(p5[at]);
                }
                Some(Snv { five: false, d }) => p3[d - 1] = other(p3[d - 1]),
                None => {}
            }
            let ins = inserted.get(fi).cloned().unwrap_or_default();
            let seq = [p5, ins, p3].concat();
            let qual = vec![30u8; seq.len()];
            let mut rec = bam::record::Record::new();
            rec.set(format!("f{fi}m{m}").as_bytes(), None, &seq, &qual);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(4); // unmapped: k-mer matching is alignment-independent
            w.write(&rec).unwrap();
        }
    }
    path
}

/// Exact microhomology of `h` bases at each fusion, and none past it: the 5' gene's reference
/// continues with the 3' part's first `h` bases and then differs, and the 3' gene's reference
/// before its part differs from the 5' part's last base. With `h = 0` the bases either side of
/// the junction disagree with the other gene's continuation, so no chance microhomology widens it.
fn set_homology(g: &mut Genome, fusions: &[Fusion], h: usize) {
    for f in fusions {
        let (g5, g3) = (g.gene(f.five), g.gene(f.three));
        for x in 0..h {
            let b = g.sense_base(g3, f.j3 + x);
            g.set_sense_base(g5, f.i5 + x, b);
        }
        let b = other(g.sense_base(g3, f.j3 + h));
        g.set_sense_base(g5, f.i5 + h, b);
        let b = other(g.sense_base(g5, f.i5 - 1));
        g.set_sense_base(g3, f.j3 - 1, b);
    }
}

fn build_index(dir: &Path, fa: &Path, gtf: &Path) -> PathBuf {
    let index = dir.join("idx.duckdb");
    common::assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fa.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--output",
        index.to_str().unwrap(),
    ]);
    index
}

/// Run the caller with `--reference`; return (junction TSV rows, VCF data records).
fn run(
    dir: &Path,
    index: &Path,
    bam: &Path,
    fa: &Path,
) -> (Vec<HashMap<String, String>>, Vec<Vcf>) {
    let vcf = dir.join("calls.vcf");
    let jx = dir.join("junctions.tsv");
    assert_fusions_success(&[
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.join("calls.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference",
        fa.to_str().unwrap(),
        "--vcf-output",
        vcf.to_str().unwrap(),
        "--fusion-junction-calls",
        jx.to_str().unwrap(),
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
    let text = std::fs::read_to_string(&vcf).unwrap();
    let recs = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(Vcf::parse)
        .collect();
    (rows, recs)
}

/// One VCF data record.
#[derive(Debug)]
struct Vcf {
    chrom: String,
    pos: i64,
    ref_base: String,
    alt: String,
    info: HashMap<String, String>,
}

impl Vcf {
    fn parse(l: &str) -> Vcf {
        let f: Vec<&str> = l.split('\t').collect();
        Vcf {
            chrom: f[0].into(),
            pos: f[1].parse().unwrap(),
            ref_base: f[3].into(),
            alt: f[4].into(),
            info: f[7]
                .split(';')
                .map(|kv| match kv.split_once('=') {
                    Some((k, v)) => (k.to_string(), v.to_string()),
                    None => (kv.to_string(), String::new()),
                })
                .collect(),
        }
    }

    /// The bases `ALT` inserts between `POS` and its mate (C6-009): between the reference base
    /// and the bracket on a record that keeps its left, between the bracket and the reference
    /// base on one that keeps its right.
    fn inserted(&self) -> String {
        if self.keeps_left() {
            let rest = &self.alt[self.ref_base.len()..];
            rest[..rest.find(['[', ']']).unwrap()].to_string()
        } else {
            let close = self.alt[1..].find(['[', ']']).unwrap() + 2;
            self.alt[close..self.alt.len() - self.ref_base.len()].to_string()
        }
    }

    /// The record keeps the sequence left of `POS` (`t[p[`, `t]p]`), else its right.
    fn keeps_left(&self) -> bool {
        self.alt.starts_with(&self.ref_base)
    }

    fn homlen(&self) -> i64 {
        self.info.get("HOMLEN").map_or(0, |h| h.parse().unwrap())
    }
}

/// A junction TSV row, column -> value.
type Row = HashMap<String, String>;

/// The junction TSV row of the junction between `g5` and `g3` (either column order) and its two
/// walls, keyed by gene.
fn walls_of<'a>(rows: &'a [Row], g5: &str, g3: &str) -> (&'a Row, HashMap<String, (String, i64)>) {
    let row = rows
        .iter()
        .find(|r| {
            (r["gene_a"] == g5 && r["gene_b"] == g3) || (r["gene_a"] == g3 && r["gene_b"] == g5)
        })
        .unwrap_or_else(|| panic!("no junction row for {g5}::{g3}: {rows:?}"));
    assert_eq!(row["junction_pass"], "true", "{row:?}");
    let wall = |s: &str| {
        (
            row[&format!("chrom_{s}")].clone(),
            row[&format!("breakpoint_{s}")]
                .parse::<i64>()
                .unwrap_or_else(|_| panic!("no wall: {row:?}")),
        )
    };
    let walls = HashMap::from([
        (row["gene_a"].clone(), wall("a")),
        (row["gene_b"].clone(), wall("b")),
    ]);
    (row, walls)
}

/// The VCF's two junction records for `gene` (exactly one) and its mate.
fn junction_record<'a>(recs: &'a [Vcf], gene: &str) -> &'a Vcf {
    let mine: Vec<&Vcf> = recs
        .iter()
        .filter(|r| r.info.get("KS_TYPE").map(String::as_str) == Some("junction"))
        .filter(|r| r.info["KS_GENE"] == gene)
        .collect();
    assert_eq!(mine.len(), 1, "one junction record at {gene}: {recs:#?}");
    mine[0]
}

/// The genome of the four direct fusions: four 12 kb chromosomes, two genes on each, all four
/// strand combinations of (5' gene, 3' gene) and the 5' gene the lower gene index (`swap` false:
/// GENEA, GENEC, GENEE, GENEG on chr1/chr3) or the higher (`swap` true: the same strand
/// combinations from chr2/chr4).
fn direct_four(swap: bool) -> (Genome, Vec<Fusion>) {
    let chroms: Vec<Vec<u8>> = (0..4).map(|i| gen_seq(301 + 2 * i, 12_000)).collect();
    let gene = |name, chrom, start, plus| Gene {
        name,
        chrom,
        start,
        end: start + 3000,
        plus,
    };
    let genes = vec![
        gene("GENEA", 0, 2000, true),
        gene("GENEE", 0, 7000, true),
        gene("GENEB", 1, 2000, true),
        gene("GENEF", 1, 7000, false),
        gene("GENEC", 2, 2000, false),
        gene("GENEG", 2, 7000, false),
        gene("GENED", 3, 2000, true),
        gene("GENEH", 3, 7000, false),
    ];
    let f = |five, three| Fusion {
        five,
        i5: 1500,
        three,
        j3: 1000,
        anti3: false,
    };
    let fusions = if swap {
        vec![
            f("GENEB", "GENEA"), // + / +
            f("GENED", "GENEC"), // + / -
            f("GENEF", "GENEE"), // - / +
            f("GENEH", "GENEG"), // - / -
        ]
    } else {
        vec![
            f("GENEA", "GENEB"), // + / +
            f("GENEC", "GENED"), // - / +
            f("GENEE", "GENEF"), // + / -
            f("GENEG", "GENEH"), // - / -
        ]
    };
    (Genome { chroms, genes }, fusions)
}

/// C6-002. Each junction's two VCF records sit at the junction TSV's walls: exactly when there is
/// no microhomology, within `HOMLEN` (declared by `CIPOS` on both, and equal to the TSV's
/// `homology_len`) when there is. The walls themselves are the truth here (a substitution 5 or more
/// bases from the junction is crossed by the wall walk), and each record keeps the side its gene's
/// strand and role say it keeps. Exercised over all four strand combinations, both gene-index
/// orders, a substitution on either side of the junction, and 0 or 2 bases of microhomology.
#[test]
fn vcf_junction_pos_is_the_junction_tsv_wall_with_a_variant_near_the_junction() {
    let cases = [
        (None, 0),
        (Some(Snv { five: true, d: 5 }), 0),
        (Some(Snv { five: true, d: 10 }), 0),
        (Some(Snv { five: false, d: 10 }), 0),
        (Some(Snv { five: true, d: 10 }), 2),
        (Some(Snv { five: false, d: 10 }), 2),
    ];
    for swap in [false, true] {
        for (snv, h) in cases {
            let dir = TempDir::new().unwrap();
            let (mut g, fusions) = direct_four(swap);
            set_homology(&mut g, &fusions, h);
            let (fa, gtf) = g.write(dir.path());
            let index = build_index(dir.path(), &fa, &gtf);
            let bam = write_reads(dir.path(), &g, &fusions, snv);
            let (rows, recs) = run(dir.path(), &index, &bam, &fa);
            let case = format!("swap={swap} snv={snv:?} h={h}");
            for f in &fusions {
                let (g5, g3) = (g.gene(f.five), g.gene(f.three));
                let (row, walls) = walls_of(&rows, f.five, f.three);
                // The truth: the 5' gene's last base (past the microhomology, which both genes
                // spell) and the 3' gene's first, 1-based.
                let truth5 = (
                    format!("chr{}", g5.chrom + 1),
                    g.genome(g5, f.i5 - 1 + h) as i64 + 1,
                );
                let truth3 = (
                    format!("chr{}", g3.chrom + 1),
                    g.genome(g3, f.j3) as i64 + 1,
                );
                assert_eq!(walls[f.five], truth5, "{case}: {row:?}");
                assert_eq!(walls[f.three], truth3, "{case}: {row:?}");
                assert_eq!(row["homology_len"], h.to_string(), "{case}: {row:?}");
                let (r5, r3) = (
                    junction_record(&recs, f.five),
                    junction_record(&recs, f.three),
                );
                assert_eq!(r5.info["EVENT"], r3.info["EVENT"], "{case}");
                for (r, gene, wall) in [(r5, f.five, &truth5), (r3, f.three, &truth3)] {
                    assert_eq!(r.chrom, wall.0, "{case} {gene}: {r:?}");
                    assert!(
                        (r.pos - wall.1).abs() <= r.homlen(),
                        "{case} {gene}: VCF POS {} vs junction TSV wall {} (HOMLEN {}): {r:?}\n{row:?}",
                        r.pos,
                        wall.1,
                        r.homlen()
                    );
                    assert_eq!(r.homlen(), h as i64, "{case} {gene}: {r:?}");
                    assert_eq!(r.info.contains_key("CIPOS"), h > 0, "{case} {gene}: {r:?}");
                }
                // The mates name each other's POS.
                assert!(
                    r5.alt.contains(&format!("{}:{}", r3.chrom, r3.pos)),
                    "{case}: {r5:?}"
                );
                assert!(
                    r3.alt.contains(&format!("{}:{}", r5.chrom, r5.pos)),
                    "{case}: {r3:?}"
                );
                // The 5' gene keeps its upstream side (left on '+', right on '-'), the 3' gene its
                // downstream side.
                assert_eq!(r5.keeps_left(), g5.plus, "{case} {}: {r5:?}", f.five);
                assert_eq!(r3.keeps_left(), !g3.plus, "{case} {}: {r3:?}", f.three);
            }
        }
    }
}

/// C6-003. GENEB's 3' arm (600 bases around the junction) is repeated three times 66-96 kb
/// upstream of the gene, inside its 250 kb anatomy window, so four placements of the contig's
/// GENEB stretch are equally good. The index k-mers place its wall in the gene; the anatomy places
/// the arm there too, so the join reads `simple` (no `off_transcript`), the VCF `POS` is the wall,
/// and nothing is disclosed as ambiguous: the wall decided.
#[test]
fn a_repeated_arm_is_placed_at_the_index_wall_not_the_lowest_copy() {
    let dir = TempDir::new().unwrap();
    let chroms = vec![gen_seq(401, 12_000), gen_seq(403, 200_000)];
    let genes = vec![
        Gene {
            name: "GENEA",
            chrom: 0,
            start: 2000,
            end: 5000,
            plus: true,
        },
        Gene {
            name: "GENEB",
            chrom: 1,
            start: 160_000,
            end: 163_000,
            plus: true,
        },
    ];
    let fusions = [Fusion {
        five: "GENEA",
        i5: 1500,
        three: "GENEB",
        j3: 1000,
        anti3: false,
    }];
    let mut g = Genome { chroms, genes };
    set_homology(&mut g, &fusions, 0);
    // The arm: GENEB's genome 160,800..161,400 (the contig's GENEB part starts at 161,000).
    let arm = g.chroms[1][160_800..161_400].to_vec();
    for at in [65_000usize, 80_000, 95_000] {
        g.chroms[1][at..at + arm.len()].copy_from_slice(&arm);
    }
    let (fa, gtf) = g.write(dir.path());
    let index = build_index(dir.path(), &fa, &gtf);
    let bam = write_reads(dir.path(), &g, &fusions, None);
    let (rows, recs) = run(dir.path(), &index, &bam, &fa);
    let (row, walls) = walls_of(&rows, "GENEA", "GENEB");
    assert_eq!(walls["GENEB"], ("chr2".to_string(), 161_001), "{row:?}");
    assert_eq!(walls["GENEA"], ("chr1".to_string(), 3500), "{row:?}");
    assert_eq!(row["anatomy"], "simple", "{row:?}");
    assert!(
        !row["anatomy_detail"].contains("off_transcript")
            && !row["anatomy_detail"].contains("from tx"),
        "{row:?}"
    );
    assert!(
        row["anatomy_detail"].contains("chr2:161001-"),
        "the arm is placed at the gene: {row:?}"
    );
    assert!(
        !row["anatomy_detail"].contains("placement_ambiguous"),
        "the wall decided: {row:?}"
    );
    for (gene, wall) in [("GENEA", 3500), ("GENEB", 161_001)] {
        let r = junction_record(&recs, gene);
        assert_eq!(r.pos, wall, "{gene}: {r:?}");
        assert_eq!(r.info["KS_ANATOMY"], "simple", "{r:?}");
        assert!(!r.info.contains_key("KS_PLACEMENT_AMBIGUOUS"), "{r:?}");
    }
}

/// C6-002 on an inversion: two `+` genes on one chromosome, GENEA's 5' part joined to GENEB read
/// antisense (a direction change along the chromosome, `inversion` in the anatomy), with a
/// substitution 10 bases before the junction on GENEA. Both records keep their left (`t]p]`, each
/// the other's mate), at the junction TSV's walls: GENEA's last base, and GENEB's first base past
/// the junction on the reverse strand, its HIGHER coordinate.
#[test]
fn an_inversion_junction_is_written_at_its_walls() {
    let dir = TempDir::new().unwrap();
    let genes = vec![
        Gene {
            name: "GENEA",
            chrom: 0,
            start: 2000,
            end: 5000,
            plus: true,
        },
        Gene {
            name: "GENEB",
            chrom: 0,
            start: 7000,
            end: 10_000,
            plus: true,
        },
    ];
    let mut g = Genome {
        chroms: vec![gen_seq(501, 12_000)],
        genes,
    };
    let fusions = [Fusion {
        five: "GENEA",
        i5: 1500,
        three: "GENEB",
        j3: 1000,
        anti3: true,
    }];
    // No chance microhomology: GENEA's next base is not the 3' part's first, and the base past
    // GENEB's part in its reading direction (sense offset j3 + 1, read complemented) is not
    // GENEA's last.
    let (ga, gb) = (g.gene("GENEA"), g.gene("GENEB"));
    let first3 = comp(g.sense_base(gb, 1000));
    g.set_sense_base(ga, 1500, other(first3));
    let last5 = g.sense_base(ga, 1499);
    g.set_sense_base(gb, 1001, comp(other(last5)));
    let (fa, gtf) = g.write(dir.path());
    let index = build_index(dir.path(), &fa, &gtf);
    let bam = write_reads(dir.path(), &g, &fusions, Some(Snv { five: true, d: 10 }));
    let (rows, recs) = run(dir.path(), &index, &bam, &fa);
    let (row, walls) = walls_of(&rows, "GENEA", "GENEB");
    assert_eq!(walls["GENEA"], ("chr1".to_string(), 3500), "{row:?}");
    assert_eq!(walls["GENEB"], ("chr1".to_string(), 8001), "{row:?}");
    assert!(row["anatomy_detail"].contains("inversion"), "{row:?}");
    let (ra, rb) = (
        junction_record(&recs, "GENEA"),
        junction_record(&recs, "GENEB"),
    );
    assert_eq!((ra.pos, rb.pos), (3500, 8001), "{ra:?}\n{rb:?}");
    assert!(ra.keeps_left() && rb.keeps_left(), "{ra:?}\n{rb:?}");
    assert_eq!(ra.alt, format!("{}]chr1:8001]", ra.ref_base));
    assert_eq!(rb.alt, format!("{}]chr1:3500]", rb.ref_base));
    assert!(!ra.info.contains_key("CIPOS") && !rb.info.contains_key("CIPOS"));
}

/// C6-009. Seven bases neither gene spells between the 5' and the 3' part of every read: the
/// walls stay at each gene's last spelled base, `CIPOS` spans the seven, and both records' `ALT`
/// carry them, each on its own forward strand (as read on a '+' gene, reverse-complemented on a
/// '-' one). All four strand combinations, both gene-index orders.
#[test]
fn inserted_bases_at_the_junction_are_written_into_both_alts() {
    const N: usize = 7;
    for swap in [false, true] {
        let dir = TempDir::new().unwrap();
        let (g, fusions) = direct_four(swap);
        // Bases neither gene spells: on the junction's own diagonal none matches the 5' gene's
        // continuation or the 3' gene's bases before its part, and on no diagonal the walls'
        // indel shifts reach (8 bases) do three run in a row against either gene, so neither
        // wall can read them as its gene's sequence across an indel (a walk needs four matches
        // past a mismatch). The first pseudo-random candidate that qualifies.
        let inserted: Vec<Vec<u8>> = fusions
            .iter()
            .map(|f| {
                let (g5, g3) = (g.gene(f.five), g.gene(f.three));
                let refs = |d: i64| -> [Vec<u8>; 2] {
                    let at = |i: usize| (i as i64 + d) as usize;
                    [
                        (0..N).map(|x| g.sense_base(g5, at(f.i5 + x))).collect(),
                        (0..N).map(|x| g.sense_base(g3, at(f.j3 - N + x))).collect(),
                    ]
                };
                let longest_run = |ins: &[u8], r: &[u8]| {
                    let (mut best, mut cur) = (0, 0);
                    for (a, b) in ins.iter().zip(r) {
                        cur = if a == b { cur + 1 } else { 0 };
                        best = best.max(cur);
                    }
                    best
                };
                let ok = |ins: &[u8]| {
                    refs(0)
                        .iter()
                        .all(|r| ins.iter().zip(r).all(|(a, b)| a != b))
                        && (-8..=8).all(|d| refs(d).iter().all(|r| longest_run(ins, r) < 3))
                };
                (0..100_000)
                    .map(|seed| gen_seq(9001 + 2 * seed, N))
                    .find(|ins| ok(ins))
                    .expect("an insertion neither gene spells")
            })
            .collect();
        let (fa, gtf) = g.write(dir.path());
        let index = build_index(dir.path(), &fa, &gtf);
        let bam = write_reads_inserted(dir.path(), &g, &fusions, None, &inserted);
        let (rows, recs) = run(dir.path(), &index, &bam, &fa);
        for (f, ins) in fusions.iter().zip(&inserted) {
            let case = format!("swap={swap} {}::{}", f.five, f.three);
            let (g5, g3) = (g.gene(f.five), g.gene(f.three));
            let (row, _) = walls_of(&rows, f.five, f.three);
            assert_eq!(row["junction_pass"], "true", "{case}: {row:?}");
            let (r5, r3) = (
                junction_record(&recs, f.five),
                junction_record(&recs, f.three),
            );
            assert_eq!(
                r5.pos,
                g.genome(g5, f.i5 - 1) as i64 + 1,
                "{case}: {r5:?}\n{row:?}"
            );
            assert_eq!(
                r3.pos,
                g.genome(g3, f.j3) as i64 + 1,
                "{case}: {r3:?}\n{row:?}"
            );
            for (r, plus) in [(r5, g5.plus), (r3, g3.plus)] {
                let want = if plus { ins.clone() } else { rc(ins) };
                assert_eq!(
                    r.inserted(),
                    String::from_utf8(want).unwrap(),
                    "{case}: {r:?}"
                );
                let cipos = if r.keeps_left() {
                    format!("0,{N}")
                } else {
                    format!("-{N},0")
                };
                assert_eq!(r.info.get("CIPOS"), Some(&cipos), "{case}: {r:?}");
            }
        }
    }
}
