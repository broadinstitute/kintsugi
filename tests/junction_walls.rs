//! A junction's walls next to a variant (audit 6, C6-005).
//!
//! The junction TSV's `breakpoint_a`/`breakpoint_b` are each gene's wall on the junction contig:
//! where its reference stops spelling the contig, read base by base along the gene k-mers'
//! diagonal. Four direct fusions, one per strand combination of the 5' and 3' genes, each read
//! by ten molecules (half of them stored reverse-complemented), with no chance microhomology at
//! any junction.
//!
//! - **A 1-bp deletion 8 bases from the junction**, on the 5' part or the 3' part. The gene
//!   continues past it on a diagonal shifted by one base and the partner's reference explains
//!   everything after the junction: both walls are the true junction and the interval is clean.
//!   The wall walk used to ask the shifted diagonal to explain 80% of the next 20 bases, partner
//!   sequence included, and stopped at the deletion (the 5' wall 8 bases short).
//! - **A substitution 3 bases before the junction.** One mismatch is outweighed only by four
//!   matches after it, and a variant there spells the same contig as three untemplated bases, so
//!   the bases from it to the junction are spelled by neither reference as the model reads them:
//!   the 5' wall stays at the last base before the substitution, the 3' wall is the true one, and
//!   `junction_interval` spans the stretch (the true junction inside it). The VCF writes the
//!   junction's two records at the walls and gives both a `CIPOS` spanning the stretch, so each
//!   record's interval holds the true junction (audit 6, C6-005 with C6-002).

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

/// A base other than `orig` and `avoid`.
fn sub(orig: u8, avoid: u8) -> u8 {
    *b"ACGT".iter().find(|&&b| b != orig && b != avoid).unwrap()
}

#[derive(Clone, Copy)]
struct Gene {
    name: &'static str,
    chrom: usize,
    start: usize,
    end: usize,
    plus: bool,
}

/// Four chromosomes, two genes on each, one per strand combination of a direct fusion.
struct Genome {
    chroms: Vec<Vec<u8>>,
    genes: Vec<Gene>,
}

impl Genome {
    fn new() -> Genome {
        let g = |name, chrom, start, plus| Gene {
            name,
            chrom,
            start,
            end: start + 3000,
            plus,
        };
        Genome {
            chroms: (0..4)
                .map(|i| gen_seq(301 + 2 * i as u64, 12_000))
                .collect(),
            genes: vec![
                g("GENEA", 0, 2000, true),
                g("GENEE", 0, 7000, true),
                g("GENEB", 1, 2000, true),
                g("GENEF", 1, 7000, false),
                g("GENEC", 2, 2000, false),
                g("GENEG", 2, 7000, false),
                g("GENED", 3, 2000, true),
                g("GENEH", 3, 7000, false),
            ],
        }
    }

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

/// The 5' gene up to (not including) sense offset 1500, then the 3' gene from sense offset 1000.
const FUSIONS: [(&str, &str); 4] = [
    ("GENEA", "GENEB"), // + / +
    ("GENEC", "GENED"), // - / +
    ("GENEE", "GENEF"), // + / -
    ("GENEG", "GENEH"), // - / -
];
const I5: usize = 1500;
const J3: usize = 1000;

/// What the fusion reads carry near the junction: a substitution of the 5' part's `d`-th base
/// before the junction, or a deletion of it, or a deletion of the 3' part's `d`-th base; or `n`
/// untemplated bases at the junction that equal the 5' gene's own bases 4 further on.
#[derive(Clone, Copy, Debug)]
enum Variant {
    Snv5(usize),
    Del5(usize),
    Del3(usize),
    Shift5(usize),
}

/// No chance microhomology at any junction (the 5' gene's next base differs from the 3' part's
/// first, the 3' gene's previous base from the 5' part's last), and no homopolymer next to the
/// bases the variants touch, so each variant sits exactly where it is placed.
fn prepare(g: &mut Genome) {
    for (five, three) in FUSIONS {
        let (g5, g3) = (g.gene(five), g.gene(three));
        for i in I5 - 20..I5 {
            if g.sense_base(g5, i) == g.sense_base(g5, i - 1) {
                let b = sub(g.sense_base(g5, i), g.sense_base(g5, i + 1));
                g.set_sense_base(g5, i, b);
            }
        }
        for j in J3 + 1..J3 + 20 {
            if g.sense_base(g3, j) == g.sense_base(g3, j - 1) {
                let b = sub(g.sense_base(g3, j), g.sense_base(g3, j + 1));
                g.set_sense_base(g3, j, b);
            }
        }
        let b = sub(g.sense_base(g3, J3), g.sense_base(g5, I5));
        g.set_sense_base(g5, I5, b);
        let b = sub(g.sense_base(g5, I5 - 1), g.sense_base(g3, J3 - 1));
        g.set_sense_base(g3, J3 - 1, b);
    }
}

/// Ten molecules per fusion: unmapped single reads of the 5' part (40..103 bases) then the 3'
/// part, 150 bases before the variant; odd molecules stored reverse-complemented.
fn write_reads(dir: &Path, g: &Genome, v: Variant) -> PathBuf {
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
    for (fi, (five, three)) in FUSIONS.iter().enumerate() {
        let (g5, g3) = (g.gene(five), g.gene(three));
        for m in 0..10 {
            let gl = 40 + 7 * m;
            let mut p5 = g.sense(g5, I5 - gl, I5);
            let mut p3 = g.sense(g3, J3, J3 + 150 - gl);
            match v {
                Variant::Snv5(d) => {
                    let at = p5.len() - d;
                    // Differs from the 3' gene's base there too, so neither explains it.
                    p5[at] = sub(p5[at], g.sense_base(g3, J3 - d));
                }
                Variant::Del5(d) => {
                    p5.remove(p5.len() - d);
                }
                Variant::Del3(d) => {
                    p3.remove(d - 1);
                }
                Variant::Shift5(n) => {
                    p5.extend(g.sense(g5, I5 + 4, I5 + 4 + n));
                }
            }
            let fwd = [p5, p3].concat();
            let seq = if m % 2 == 1 { rc(&fwd) } else { fwd };
            let qual = vec![30u8; seq.len()];
            let mut rec = bam::record::Record::new();
            rec.set(format!("f{fi}m{m}").as_bytes(), None, &seq, &qual);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(4);
            w.write(&rec).unwrap();
        }
    }
    path
}

/// A base none of `avoid`.
fn pick(avoid: &[u8]) -> u8 {
    *b"ACGT".iter().find(|b| !avoid.contains(b)).unwrap()
}

/// Build the index, run the caller with `--reference`, return the junction TSV rows and the VCF.
fn run(v: Variant) -> (Genome, Vec<HashMap<String, String>>, String) {
    let tmp = TempDir::new().unwrap();
    let dir = tmp.path();
    let mut g = Genome::new();
    prepare(&mut g);
    if let Variant::Shift5(n) = v {
        // The shift is a branch point (the 5' gene's next base is not the first untemplated
        // one), and the shifted diagonal stops at the junction (the 3' part's first base is not
        // the 5' gene's next on it): no chance microhomology moves either wall.
        for (five, three) in FUSIONS {
            let (g5, g3) = (g.gene(five), g.gene(three));
            let b = pick(&[
                g.sense_base(g5, I5 + 4),
                g.sense_base(g3, J3),
                g.sense_base(g5, I5 + 1),
            ]);
            g.set_sense_base(g5, I5, b);
            let b = pick(&[
                g.sense_base(g5, I5 + 4 + n),
                g.sense_base(g5, I5),
                g.sense_base(g3, J3 + 1),
            ]);
            g.set_sense_base(g3, J3, b);
        }
    }
    let (fa, gtf) = g.write(dir);
    let bam = write_reads(dir, &g, v);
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
        "--fusion-junction-calls",
        jx.to_str().unwrap(),
        "--vcf-output",
        dir.join("calls.vcf").to_str().unwrap(),
    ]);
    let vcf = std::fs::read_to_string(dir.join("calls.vcf")).unwrap();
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
    (g, rows, vcf)
}

/// The junction (`KS_TYPE=junction`) VCF record at gene `gene`: (POS, ALT, INFO by key).
fn vcf_junction_record(vcf: &str, gene: &str) -> (i64, String, HashMap<String, String>) {
    let recs: Vec<(i64, String, HashMap<String, String>)> = vcf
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
                .collect::<HashMap<_, _>>();
            (f[1].parse().unwrap(), f[4].to_string(), info)
        })
        .filter(|(_, _, i)| {
            i.get("KS_TYPE").map(String::as_str) == Some("junction")
                && i.get("KS_GENE").map(String::as_str) == Some(gene)
        })
        .collect();
    assert_eq!(recs.len(), 1, "one junction record at {gene}:\n{vcf}");
    recs.into_iter().next().unwrap()
}

/// The fusion's one junction row, and its walls keyed by gene (1-based).
fn walls(
    rows: &[HashMap<String, String>],
    five: &str,
    three: &str,
) -> (HashMap<String, String>, HashMap<String, i64>) {
    let mine: Vec<&HashMap<String, String>> = rows
        .iter()
        .filter(|r| {
            (r["gene_a"] == five && r["gene_b"] == three)
                || (r["gene_a"] == three && r["gene_b"] == five)
        })
        .collect();
    assert_eq!(mine.len(), 1, "one junction for {five}::{three}: {rows:#?}");
    let row = mine[0].clone();
    assert_eq!(row["junction_pass"], "true", "{row:?}");
    let wall = |s: &str| {
        row[&format!("breakpoint_{s}")]
            .parse::<i64>()
            .unwrap_or_else(|_| panic!("no wall: {row:?}"))
    };
    let w = HashMap::from([
        (row["gene_a"].clone(), wall("a")),
        (row["gene_b"].clone(), wall("b")),
    ]);
    (row, w)
}

/// The true walls (1-based): the 5' part's last base and the 3' part's first.
fn truth(g: &Genome, five: &str, three: &str) -> (i64, i64) {
    (
        g.genome(g.gene(five), I5 - 1) as i64 + 1,
        g.genome(g.gene(three), J3) as i64 + 1,
    )
}

/// `junction_interval` as (lo, hi).
fn interval(row: &HashMap<String, String>) -> (i64, i64) {
    let (lo, hi) = row["junction_interval"]
        .split_once('-')
        .unwrap_or_else(|| panic!("no interval: {row:?}"));
    (lo.parse().unwrap(), hi.parse().unwrap())
}

#[test]
fn a_one_base_deletion_eight_bases_from_the_junction_leaves_the_walls_true() {
    for v in [Variant::Del5(8), Variant::Del3(8)] {
        let (g, rows, vcf) = run(v);
        for (five, three) in FUSIONS {
            let (row, w) = walls(&rows, five, three);
            let (t5, t3) = truth(&g, five, three);
            assert_eq!(
                (w[five], w[three]),
                (t5, t3),
                "{v:?} {five}::{three}: junction TSV walls against the truth: {row:?}"
            );
            let (lo, hi) = interval(&row);
            assert_eq!(
                hi - lo,
                1,
                "{v:?} {five}::{three}: a clean junction: {row:?}"
            );
            // Seven gene bases carry the shift: the reading without it is 5.32 nats below the
            // walk's, outside 1/100, so no record's interval reaches it (indel readings). (A
            // reading on another diagonal can still be admitted by chance: GENEF's first bases
            // repeat with period 4, so "GENEF from 4 bases on, after 3 inserted" lies within
            // 1/100 of the deletion reading and its record carries a 4-base `CIPOS`.)
            let ci = |gene: &str| {
                let c = cipos(&vcf_junction_record(&vcf, gene).2).unwrap_or((0, 0));
                on_reference(&g, gene, c)
            };
            match v {
                Variant::Del5(_) => assert!(ci(five).0 > -8, "{v:?} {five}: {:?}", ci(five)),
                _ => assert!(ci(three).1 < 8, "{v:?} {three}: {:?}", ci(three)),
            }
        }
    }
}

#[test]
fn a_substitution_three_bases_before_the_junction_is_an_interval_not_a_moved_point() {
    let d = 3i64;
    let (g, rows, vcf) = run(Variant::Snv5(d as usize));
    for (five, three) in FUSIONS {
        let (row, w) = walls(&rows, five, three);
        let (t5, t3) = truth(&g, five, three);
        // The 5' wall is its gene's last base before the substitution: `d` bases short of the
        // junction, toward the 5' gene's own sequence (lower on a `+` gene, higher on a `-`).
        let toward_gene = if g.gene(five).plus { -d } else { d };
        assert_eq!(
            (w[five], w[three]),
            (t5 + toward_gene, t3),
            "{five}::{three}: {row:?}"
        );
        // The stretch neither reference spells is inside the interval with one base beyond
        // each wall: d bases, so the interval is d + 1 wide, and no microhomology is claimed.
        let (lo, hi) = interval(&row);
        assert_eq!(hi - lo, d + 1, "{five}::{three}: {row:?}");
        assert_eq!(row["homology_len"], "0", "{five}::{three}: {row:?}");

        // The VCF: both records at the walls, each with a CIPOS spanning the d bases, pointing
        // from its wall into the stretch (so its interval holds the true junction); no HOMLEN,
        // nothing being shared; ALT names the mate at its wall, as without the CIPOS.
        for (gene, wall, truth) in [(five, w[five], t5), (three, w[three], t3)] {
            let (pos, alt, info) = vcf_junction_record(&vcf, gene);
            assert_eq!(
                pos, wall,
                "{gene}: VCF POS is the junction TSV wall: {info:?}"
            );
            let (lo, hi) = info
                .get("CIPOS")
                .and_then(|c| c.split_once(','))
                .map(|(a, b)| (a.parse::<i64>().unwrap(), b.parse::<i64>().unwrap()))
                .unwrap_or_else(|| panic!("{gene}: no CIPOS: {info:?}"));
            assert_eq!(hi - lo, d, "{gene}: CIPOS spans the {d} bases: {info:?}");
            assert!(
                lo <= 0 && 0 <= hi && pos + lo <= truth && truth <= pos + hi,
                "{gene}: POS {pos} CIPOS {lo},{hi} holds the true junction {truth}"
            );
            assert!(!info.contains_key("HOMLEN"), "{gene}: {info:?}");
            let mate = if gene == five { w[three] } else { w[five] };
            assert!(
                alt.contains(&format!(":{mate}")),
                "{gene}: ALT {alt} names the mate at its wall {mate}"
            );
        }
    }
}

/// `CIPOS` as (lo, hi), or `None`.
fn cipos(info: &HashMap<String, String>) -> Option<(i64, i64)> {
    info.get("CIPOS")
        .and_then(|c| c.split_once(','))
        .map(|(a, b)| (a.parse().unwrap(), b.parse().unwrap()))
}

/// A gene's interval of sense offsets as reference coordinates around its wall.
fn on_reference(g: &Genome, gene: &str, (lo, hi): (i64, i64)) -> (i64, i64) {
    if g.gene(gene).plus {
        (lo, hi)
    } else {
        (-hi, -lo)
    }
}

/// The indel readings in the VCF (`kmer_wall` module doc, step 5; audit 7 C7-105's near
/// regime). A 1-bp deletion with four gene bases between it and the junction, on the 5' part
/// (`Del5(5)`) or the 3' part (`Del3(5)`). The wall walk takes the shift (four matches outweigh
/// its one mismatch, +1.19 nats) and both walls are the true junction, as before; the reading
/// without the shift, the gene ending at the deletion and four bases neither gene spells, is
/// within 1/100 of it. Each record keeps `POS` at its wall (the walk's reading, C6-005) and now
/// carries a `CIPOS` holding the other reading: the gene with the deletion reaches 5 bases back
/// into its own sequence (the deleted base and the four after it), its partner 4 bases into the
/// bases that reading leaves to neither. Before: no `CIPOS`.
#[test]
fn a_one_base_deletion_five_bases_from_the_junction_keeps_both_readings() {
    for v in [Variant::Del5(5), Variant::Del3(5)] {
        let (g, rows, vcf) = run(v);
        for (five, three) in FUSIONS {
            let (row, w) = walls(&rows, five, three);
            let (t5, t3) = truth(&g, five, three);
            assert_eq!(
                (w[five], w[three]),
                (t5, t3),
                "{v:?} {five}::{three}: {row:?}"
            );
            // Sense offsets from each wall: the 5' gene's sequence lies below its wall, the 3'
            // gene's above.
            let (s5, s3) = match v {
                Variant::Del5(_) => ((-5, 0), (-4, 0)),
                _ => ((0, 4), (0, 5)),
            };
            for (gene, wall, sense) in [(five, t5, s5), (three, t3, s3)] {
                let (pos, alt, info) = vcf_junction_record(&vcf, gene);
                assert_eq!(pos, wall, "{v:?} {gene}: POS is the wall: {info:?}");
                assert_eq!(
                    cipos(&info),
                    Some(on_reference(&g, gene, sense)),
                    "{v:?} {gene}: {info:?}"
                );
                assert!(!info.contains_key("HOMLEN"), "{v:?} {gene}: {info:?}");
                let mate = if gene == five { t3 } else { t5 };
                assert!(alt.contains(&format!(":{mate}")), "{v:?} {gene}: {alt}");
            }
        }
    }
}

/// F3-2 at a junction's own boundary (audit 7 fix review; `kmer_wall` module doc, step 5). Five
/// untemplated bases between the 5' part and the 3' part that equal the 5' gene's own bases 4
/// further on: with the look-ahead ending at the partner, the diagonal shifted by -4 explains
/// them, the walk takes the shift and claims them (+2.56 nats), and the 5' wall is 9 reference
/// bases past the true join, as before (C6-005: the walk's reading is written). The reading
/// without the shift ends at the true join and is within 1/100: the 5' record's `CIPOS` now
/// reaches back 9 bases to it, and the 3' record's 5 bases into the stretch that reading leaves
/// to neither gene. Before: no `CIPOS` at either.
#[test]
fn an_untemplated_insertion_read_as_a_deletion_keeps_the_true_join_in_cipos() {
    let (g, rows, vcf) = run(Variant::Shift5(5));
    for (five, three) in FUSIONS {
        let (row, w) = walls(&rows, five, three);
        let (t5, t3) = truth(&g, five, three);
        let past = if g.gene(five).plus { 9 } else { -9 };
        assert_eq!(
            (w[five], w[three]),
            (t5 + past, t3),
            "{five}::{three}: the walk's reading: {row:?}"
        );
        for (gene, wall, sense) in [(five, t5 + past, (-9, 0)), (three, t3, (-5, 0))] {
            let (pos, _, info) = vcf_junction_record(&vcf, gene);
            assert_eq!(pos, wall, "{gene}: {info:?}");
            assert_eq!(
                cipos(&info),
                Some(on_reference(&g, gene, sense)),
                "{gene}: {info:?}"
            );
        }
    }
}
