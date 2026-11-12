//! Named breakends (`--breakend-names`) end to end, on a synthetic genome.
//!
//! One panel gene (GENEA) carries two junctions into repeat-derived stretches of two other panel
//! genes. Neither stretch has an indexed k-mer (each has a near copy elsewhere, so every k-mer is
//! a duplicate or one mismatch from one), so no read carries two genes and the pair path is blind
//! to both. What names them is the tail: it matches its partner exactly and is unique
//! genome-wide at a margin that the planted copies fix.
//!
//! - GENEA -> X (in GENEB): X's copy differs at 2 positions, so the tail holds at margin 2 only
//!   (thin margin).
//! - GENEA -> Y (in GENEC): Y's copy differs at 4 positions, so the tail holds at margin 3.

#[allow(dead_code)]
mod common;

use common::assert_fusions_success;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

/// Pseudo-random bases (xorshift). Seeds must be distinct ODD numbers: `seed | 1` makes an even
/// seed and its successor the same sequence.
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

struct Fixture {
    index: PathBuf,
    fasta: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
    chr1_len: usize,
    chr2_len: usize,
    reads: Vec<Read>,
    /// GENEA's offset of the X junction: its last gene base is GENEA[a1 - 1].
    a1: usize,
}

struct Read {
    name: String,
    umi: String,
    /// Gene then foreign, on the reference's forward strand.
    fwd: Vec<u8>,
    /// Sequenced from the reverse strand (the bases as sequenced are revcomp(fwd)).
    reverse: bool,
    gene_start: usize,
    gene_len: usize,
}

const X_OFF: usize = 1_000; // X starts at GENEB offset 1000
const Y_OFF: usize = 1_500; // Y starts at GENEC offset 1500
const SEG: usize = 140;

/// How the GENEA -> X junction is written into its reads (the GENEA -> Y junction never
/// changes).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Variant {
    /// X follows the wall directly.
    Plain,
    /// Three untemplated bases between the wall and X; and a third junction, GENEA -> Z, into
    /// a sequence with two exact copies outside the panel (unplaceable).
    Untemplated3,
    /// X with its base 5 substituted in every read (inside the tail's first 23 bases); and the
    /// GENEA -> Z junction.
    Mismatch5,
    /// X's first 60 bases rewritten (in the reference) to be GENEA's own continuation past the
    /// wall at 85% identity (every 7th base differs, the first among them): the junction drifts
    /// under a one-sided wall model.
    Homology85,
    /// X's first 4 bases rewritten (in the reference) to be GENEA's continuation: exact 4-base
    /// microhomology at the junction.
    Microhomology4,
    /// C6-012: X's first 60 bases rewritten (in the reference) to be GENEA's own continuation
    /// past the wall with substitutions clustered at `subs` (`CLUSTERED_SUBS`: the first 10 bases are
    /// exact microhomology). The one-sided wall follows each read's own end through the
    /// homology: a read that passes it walls at homology position 59; one whose last base is
    /// homology position 37 walls at 29, one ending at 47 at 39 (each with exactly 8 bases past
    /// its wall, so each is a candidate). `full` X reads pass the homology; one X read ends at
    /// each homology position in `short`. The Y junction is as in `Plain`.
    HomologyClustered {
        full: usize,
        short: &'static [usize],
        subs: &'static [usize],
        /// The chr2 copy of X's substitutions (else 30 and 80); `gextra[i]` shortens short read
        /// `i`'s gene part by that many bases (its extent differs from a same-end read's).
        copy_subs: &'static [usize],
        gextra: &'static [usize],
    },
    /// The mirror image: the reads carry the END of X and then GENEA from the wall on (the
    /// foreign sequence precedes the wall on the reference, `junction_side` left, the tail on
    /// X's reverse strand), with X's last 4 bases rewritten to be the 4 bases preceding the
    /// wall in GENEA.
    LeftMicrohomology4,
    /// The GENEA -> Z junction only (X and Y as in `Plain`), with every Z read carrying exactly
    /// this many Z bases: the cluster's tail is that long.
    ShortZ(usize),
    /// As `Plain`, with every X read carrying exactly this many X bases: X's tail, placeable,
    /// is that long.
    ShortX(usize),
    /// As `Plain`, with only four X molecules, one of whose reads carries one sequencing error
    /// at X's first base: every junction-crossing k-mer covers that base, so the erring read
    /// shares no novel k-mer with the other three, and only the wall merge can join them.
    OneReadError,
}

/// `OneReadError`: the X read carrying the error.
const ERROR_READ: usize = 2;

const UNTEMPLATED: usize = 3;
/// Homology positions where `HomologyClustered`'s X differs from GENEA's continuation.
const CLUSTERED_SUBS: [usize; 5] = [10, 30, 34, 40, 44];

fn build(dir: &Path) -> Fixture {
    build_variant(dir, Variant::Plain)
}

fn build_variant(dir: &Path, variant: Variant) -> Fixture {
    let gene_a = gen_seq(101, 3_000);
    let mut gene_b = gen_seq(103, 3_000);
    let gene_c = gen_seq(105, 3_000);
    // The GENEA -> X wall: chosen so X's first bases differ from GENEA's own continuation.
    let a1 = if variant == Variant::LeftMicrohomology4 {
        // Gene from GENEA[a1] on, X's end before it: X's last bases differ from GENEA's
        // preceding ones (beyond the 4 rewritten below).
        (1_000..1_100)
            .find(|&a| (0..6).all(|i| gene_a[a - 1 - i] != gene_b[X_OFF + SEG - 1 - i]))
            .unwrap()
    } else {
        (1_000..1_100)
            .find(|&a| (0..6).all(|i| gene_a[a + i] != gene_b[X_OFF + i]))
            .unwrap()
    };
    if variant == Variant::LeftMicrohomology4 {
        for j in 0..4 {
            gene_b[X_OFF + SEG - 4 + j] = gene_a[a1 - 4 + j];
        }
        // The base after X differs from GENEA's first base past the wall.
        if gene_b[X_OFF + SEG] == gene_a[a1] {
            gene_b[X_OFF + SEG] = sub(gene_b[X_OFF + SEG]);
        }
    }
    let homology = match variant {
        Variant::Homology85 | Variant::HomologyClustered { .. } => 60,
        Variant::Microhomology4 => 4,
        _ => 0,
    };
    if homology > 0 {
        for j in 0..homology {
            let g = gene_a[a1 + j];
            let differs = match variant {
                Variant::Homology85 => j % 7 == 0,
                Variant::HomologyClustered { subs, .. } => subs.contains(&j),
                _ => false,
            };
            gene_b[X_OFF + j] = if differs { sub(g) } else { g };
        }
        // The base before X differs from GENEA's last base, so the homology is exactly the
        // stretch written above.
        if gene_b[X_OFF - 1] == gene_a[a1 - 1] {
            gene_b[X_OFF - 1] = sub(gene_b[X_OFF - 1]);
        }
    }
    let chr1 = [
        gen_seq(107, 200),
        gene_a.clone(), // chr1:201-3200
        gen_seq(109, 4_000),
        gene_b.clone(), // chr1:7201-10200
        gen_seq(111, 4_000),
        gene_c.clone(), // chr1:14201-17200
        gen_seq(113, 200),
    ]
    .concat();
    let x = gene_b[X_OFF..X_OFF + SEG].to_vec();
    let y = gene_c[Y_OFF..Y_OFF + SEG].to_vec();
    let mut x_copy = x.clone();
    // Two differences inside the stretch the reads name (X's start, or its end when the reads
    // carry X's end): margin 2 only.
    let x_diffs: Vec<usize> = match variant {
        Variant::LeftMicrohomology4 => vec![60, 110],
        Variant::HomologyClustered { copy_subs, .. } if !copy_subs.is_empty() => copy_subs.to_vec(),
        _ => vec![30, 80],
    };
    for p in x_diffs {
        x_copy[p] = sub(x_copy[p]);
    }
    let mut y_copy = y.clone();
    for p in [20usize, 45, 70, 95] {
        y_copy[p] = sub(y_copy[p]);
    }
    let mut chr2 = gen_seq(115, 20_000);
    chr2[5_000..5_000 + SEG].copy_from_slice(&x_copy);
    // The Y copy.
    chr2[12_000..12_000 + SEG].copy_from_slice(&y_copy);
    // Z: two exact copies outside every panel gene, so none of its k-mers is genome-unique and
    // none occurs in a panel body: a tail from Z cannot be placed.
    let z = gen_seq(117, SEG);
    if matches!(
        variant,
        Variant::Untemplated3 | Variant::Mismatch5 | Variant::ShortZ(_)
    ) {
        chr2[15_000..15_000 + SEG].copy_from_slice(&z);
        chr2[17_500..17_500 + SEG].copy_from_slice(&z);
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
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t201\t3200\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t7201\t10200\t.\t+\t.\tgene_name \"GENEB\";\n\
         chr1\tt\tgene\t14201\t17200\t.\t+\t.\tgene_name \"GENEC\";\n",
    )
    .unwrap();

    // Junctions: GENEA[..a1] + X, GENEA[..a2] + Y; first foreign bases differ from GENEA's own
    // continuation so the walls are exact.
    let a2 = (2_000..2_100)
        .find(|&a| (0..6).all(|i| gene_a[a + i] != y[i]))
        .unwrap();
    // The X junction's foreign part as the reads carry it.
    let x_reads: Vec<u8> = match variant {
        Variant::Plain
        | Variant::Homology85
        | Variant::HomologyClustered { .. }
        | Variant::Microhomology4
        | Variant::LeftMicrohomology4
        | Variant::ShortZ(_)
        | Variant::ShortX(_)
        | Variant::OneReadError => x.clone(),
        Variant::Untemplated3 => {
            // Bases that are neither GENEA's continuation nor what precedes X in GENEB.
            let ins: Vec<u8> = (0..UNTEMPLATED)
                .map(|i| {
                    *b"ACGT"
                        .iter()
                        .find(|&&b| b != gene_a[a1 + i] && b != gene_b[X_OFF - UNTEMPLATED + i])
                        .unwrap()
                })
                .collect();
            [&ins[..], &x[..]].concat()
        }
        Variant::Mismatch5 => {
            let mut m = x.clone();
            m[5] = sub(m[5]);
            m
        }
    };
    let a3 = (2_500..2_600)
        .find(|&a| (0..6).all(|i| gene_a[a + i] != z[i]))
        .unwrap();
    let mut junctions: Vec<(&str, usize, &Vec<u8>)> = vec![("x", a1, &x_reads), ("y", a2, &y)];
    if matches!(
        variant,
        Variant::Untemplated3 | Variant::Mismatch5 | Variant::ShortZ(_)
    ) {
        junctions.push(("z", a3, &z));
    }
    let mut reads = Vec::new();
    for (tag, a, seg) in junctions {
        // (gene bases, foreign bases) per read: 150-base reads, eight of them, unless the
        // variant shapes this junction's reads itself.
        let shapes: Vec<(usize, usize)> = match variant {
            Variant::HomologyClustered {
                full,
                short,
                gextra,
                ..
            } if tag == "x" => (0..full)
                .map(|i| (40 + 5 * i, 110 - 5 * i))
                .chain(short.iter().enumerate().map(|(n, &e)| {
                    let ge = gextra.get(n).copied().unwrap_or(0);
                    (150 - (e + 1) - ge, e + 1)
                }))
                .collect(),
            Variant::OneReadError if tag == "x" => {
                (0..4usize).map(|i| (40 + 5 * i, 110 - 5 * i)).collect()
            }
            _ => (0..8usize)
                .map(|i| {
                    let g = 40 + 5 * i;
                    match variant {
                        Variant::ShortZ(len) if tag == "z" => (g, len),
                        Variant::ShortX(len) if tag == "x" => (g, len),
                        _ => (g, 150 - g),
                    }
                })
                .collect(),
        };
        assert!(shapes.len() <= 8, "eight UMIs");
        for (i, (g, f)) in shapes.into_iter().enumerate() {
            reads.push(Read {
                name: format!("{tag}{i}"),
                umi: format!(
                    "{}+{}",
                    ["AAC", "CAG", "GTA", "TTC", "ACG", "CGT", "GAT", "TGA"][i],
                    "CCA"
                ),
                fwd: if tag == "x" && variant == Variant::LeftMicrohomology4 {
                    [&seg[SEG - f..], &gene_a[a..a + g]].concat()
                } else if tag == "x" && variant == Variant::OneReadError && i == ERROR_READ {
                    // A base that is neither X's first nor GENEA's own continuation, so the wall
                    // stays at the junction.
                    let e = *b"ACGT"
                        .iter()
                        .find(|&&b| b != seg[0] && b != gene_a[a])
                        .unwrap();
                    [&gene_a[a - g..a], &[e][..], &seg[1..f]].concat()
                } else {
                    [&gene_a[a - g..a], &seg[..f]].concat()
                },
                reverse: i % 2 == 1,
                gene_start: 200 + a - g,
                gene_len: g,
            });
        }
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
    Fixture {
        index,
        fasta,
        filter,
        positions,
        chr1_len: chr1.len(),
        chr2_len: chr2.len(),
        reads,
        a1,
    }
}

#[derive(Clone, Copy, Debug)]
enum Alignment {
    /// Unmapped, bases as sequenced (a FASTQ import).
    Unmapped,
    /// As a split-read aligner writes them: primary on GENEA with the foreign part soft-clipped,
    /// stored on the reference's forward strand, an SA tag to the partner, MAPQ 60, and a
    /// hard-clipped supplementary.
    Honest,
    /// Aligned wrongly on purpose: full-length matches at unrelated places, MAPQ 0, SA tags and
    /// mates pointing elsewhere, the stored strand chosen by a coin (with the flag set to match),
    /// and bogus supplementaries.
    Adversarial,
}

fn write_bam(fx: &Fixture, path: &Path, how: Alignment) {
    use rust_htslib::bam;
    use rust_htslib::bam::record::{Aux, Cigar, CigarString};
    let mut header = bam::Header::new();
    for (name, len) in [("chr1", fx.chr1_len), ("chr2", fx.chr2_len)] {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", name);
        sq.push_tag(b"LN", len as i64);
        header.push_record(&sq);
    }
    let mut recs: Vec<bam::Record> = Vec::new();
    for (n, r) in fx.reads.iter().enumerate() {
        let as_sequenced = if r.reverse {
            revcomp(&r.fwd)
        } else {
            r.fwd.clone()
        };
        let qual = vec![35u8; r.fwd.len()];
        let mut rec = bam::Record::new();
        match how {
            Alignment::Unmapped => {
                rec.set(r.name.as_bytes(), None, &as_sequenced, &qual);
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                rec.set_flags(0x4);
            }
            Alignment::Honest => {
                let (g, f) = (r.gene_len as u32, (r.fwd.len() - r.gene_len) as u32);
                rec.set(
                    r.name.as_bytes(),
                    Some(&CigarString(vec![Cigar::Match(g), Cigar::SoftClip(f)])),
                    &r.fwd,
                    &qual,
                );
                rec.set_tid(0);
                rec.set_pos(r.gene_start as i64);
                rec.set_mapq(60);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                rec.set_flags(if r.reverse { 0x10 } else { 0 });
                rec.push_aux(b"SA", Aux::String(&format!("chr1,8201,+,{g}S{f}M,60,0;")))
                    .unwrap();
                let mut sup = bam::Record::new();
                let tail = r.fwd[r.gene_len..].to_vec();
                sup.set(
                    r.name.as_bytes(),
                    Some(&CigarString(vec![Cigar::HardClip(g), Cigar::Match(f)])),
                    &tail,
                    &vec![35u8; tail.len()],
                );
                sup.set_tid(0);
                sup.set_pos(8_200);
                sup.set_mapq(60);
                sup.set_mtid(-1);
                sup.set_mpos(-1);
                sup.set_flags(0x800 | if r.reverse { 0x10 } else { 0 });
                sup.push_aux(b"RX", Aux::String(&r.umi)).unwrap();
                recs.push(sup);
            }
            Alignment::Adversarial => {
                let flip = n % 3 == 0;
                let stored = if flip {
                    revcomp(&as_sequenced)
                } else {
                    as_sequenced.clone()
                };
                let len = stored.len() as u32;
                rec.set(
                    r.name.as_bytes(),
                    Some(&CigarString(vec![Cigar::Match(len)])),
                    &stored,
                    &qual,
                );
                rec.set_tid(1);
                rec.set_pos(300 + 13 * n as i64);
                rec.set_mapq(0);
                rec.set_mtid(0);
                rec.set_mpos(900 + 7 * n as i64);
                rec.set_insert_size(4_321);
                rec.set_flags(0x1 | 0x40 | if flip { 0x10 } else { 0 });
                rec.push_aux(
                    b"SA",
                    Aux::String(&format!("chr2,{},-,40S110M,60,3;", 7_000 + n)),
                )
                .unwrap();
                rec.push_aux(b"MQ", Aux::I32(60)).unwrap();
                let mut sup = bam::Record::new();
                let tail = stored[stored.len() - 50..].to_vec();
                sup.set(
                    r.name.as_bytes(),
                    Some(&CigarString(vec![
                        Cigar::HardClip(len - 50),
                        Cigar::Match(50),
                    ])),
                    &tail,
                    &[35u8; 50],
                );
                sup.set_tid(0);
                sup.set_pos(3_000 + 11 * n as i64);
                sup.set_mapq(0);
                sup.set_flags(0x800 | 0x1 | 0x40);
                recs.push(sup);
            }
        }
        rec.push_aux(b"RX", Aux::String(&r.umi)).unwrap();
        recs.push(rec);
    }
    recs.sort_by_key(|r| {
        (
            if r.tid() < 0 { i32::MAX } else { r.tid() },
            r.pos(),
            r.qname().to_vec(),
            r.flags(),
        )
    });
    {
        let mut w = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
        for r in &recs {
            w.write(r).unwrap();
        }
    }
    if !matches!(how, Alignment::Unmapped) {
        bam::index::build(path, None, bam::index::Type::Bai, 1).unwrap();
    }
}

struct Out {
    named: String,
    calls: Vec<String>,
    vcf: Vec<String>,
}

fn run(fx: &Fixture, dir: &Path, bam: &Path, tag: &str, margin: &str) -> Out {
    run_env(fx, dir, bam, tag, margin, &[])
}

/// [`run`] with extra environment variables for the child process.
fn run_env(
    fx: &Fixture,
    dir: &Path,
    bam: &Path,
    tag: &str,
    margin: &str,
    env: &[(String, String)],
) -> Out {
    run_full(fx, dir, bam, tag, margin, env, &[])
}

/// [`run`] with extra environment variables and extra caller flags.
fn run_full(
    fx: &Fixture,
    dir: &Path,
    bam: &Path,
    tag: &str,
    margin: &str,
    env: &[(String, String)],
    extra: &[&str],
) -> Out {
    let named = dir.join(format!("{tag}.named.tsv"));
    let calls = dir.join(format!("{tag}.calls.tsv"));
    let vcf = dir.join(format!("{tag}.vcf"));
    let mut argv: Vec<String> = [
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        dir.join(format!("{tag}.parquet")).to_str().unwrap(),
        "--tsv-output",
        calls.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        fx.positions.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--breakend-names",
        "true",
        "--breakend-name-margin",
        margin,
        "--fusion-named-breakends-output",
        named.to_str().unwrap(),
        "--vcf-output",
        vcf.to_str().unwrap(),
        "--fusion-qc-output",
        dir.join(format!("{tag}.qc.json")).to_str().unwrap(),
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    argv.extend(extra.iter().map(|s| s.to_string()));
    let args = common::fusions_args(&argv.iter().map(String::as_str).collect::<Vec<_>>());
    let out = common::run_kintsugi_env(&args.iter().map(String::as_str).collect::<Vec<_>>(), env);
    assert!(
        out.status.success(),
        "kintsugi fusions ({tag}) failed ({})\nstderr: {}",
        out.status,
        String::from_utf8_lossy(&out.stderr)
    );
    Out {
        named: std::fs::read_to_string(&named).unwrap(),
        calls: std::fs::read_to_string(&calls)
            .unwrap()
            .lines()
            .filter(|l| l.contains("\tnamed_breakend\t"))
            .map(str::to_string)
            .collect(),
        vcf: std::fs::read_to_string(&vcf)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(str::to_string)
            .collect(),
    }
}

fn col<'a>(tsv: &'a str, row: &'a str, name: &str) -> &'a str {
    let header = tsv.lines().next().unwrap();
    let i = header
        .split('\t')
        .position(|h| h == name)
        .unwrap_or_else(|| panic!("no column {name}"));
    row.split('\t').nth(i).unwrap()
}

/// The naming path reads sequence only: the same reads written unmapped, aligned the way a
/// split-read aligner would, and aligned wrongly on purpose give identical named calls, and the
/// calls are the planted events with the margins the planted copies fix.
#[test]
fn named_calls_are_identical_whatever_the_alignment_says() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let mut outs = Vec::new();
    for how in [
        Alignment::Unmapped,
        Alignment::Honest,
        Alignment::Adversarial,
    ] {
        let tag = format!("{how:?}").to_lowercase();
        let bam = dir.path().join(format!("{tag}.bam"));
        write_bam(&fx, &bam, how);
        outs.push((tag.clone(), run(&fx, dir.path(), &bam, &tag, "2")));
    }
    let base = &outs[0].1;
    for (tag, o) in &outs[1..] {
        assert_eq!(o.named, base.named, "named TSV differs for {tag}");
        assert_eq!(o.calls, base.calls, "calls TSV named rows differ for {tag}");
        assert_eq!(o.vcf, base.vcf, "VCF records differ for {tag}");
    }

    // The calls themselves.
    let tsv = &base.named;
    let named: Vec<&str> = tsv
        .lines()
        .skip(1)
        .filter(|r| col(tsv, r, "verdict") == "named")
        .collect();
    assert_eq!(named.len(), 2, "two named breakends:\n{tsv}");
    let get = |partner: &str| {
        *named
            .iter()
            .find(|r| col(tsv, r, "partner") == partner)
            .unwrap_or_else(|| panic!("no {partner} call:\n{tsv}"))
    };
    let xb = get("GENEB");
    assert_eq!(col(tsv, xb, "gene"), "GENEA");
    assert_eq!(col(tsv, xb, "name_margin"), "2");
    assert_eq!(col(tsv, xb, "thin_margin"), "yes");
    assert_eq!(col(tsv, xb, "cert_m3"), "fail");
    assert_eq!(col(tsv, xb, "junction_side"), "right");
    assert_eq!(col(tsv, xb, "partner_chrom"), "chr1");
    assert_eq!(col(tsv, xb, "partner_pos"), (7_200 + X_OFF + 1).to_string());
    assert_eq!(col(tsv, xb, "partner_strand"), "+");
    assert_eq!(col(tsv, xb, "n_molecules"), "8");
    let yc = get("GENEC");
    assert_eq!(col(tsv, yc, "name_margin"), "3");
    assert_eq!(col(tsv, yc, "thin_margin"), "no");
    assert_eq!(
        col(tsv, yc, "partner_pos"),
        (14_200 + Y_OFF + 1).to_string()
    );
    // Both tails: the pileup to the second-longest foreign part (105 bases), all exact.
    for r in [xb, yc] {
        assert_eq!(col(tsv, r, "ell"), "105", "{r}");
    }

    // Main calls: the calls TSV carries the class, margin and flag.
    assert_eq!(base.calls.len(), 2, "{:?}", base.calls);
    let thin = base
        .calls
        .iter()
        .find(|l| l.contains("\tGENEB\t"))
        .expect("GENEA::GENEB call");
    assert!(
        thin.contains("\tnamed_breakend\t2\tyes\t8\t105\tnamed_breakend\t"),
        "{thin}"
    );
    let wide = base
        .calls
        .iter()
        .find(|l| l.contains("\tGENEC\t"))
        .expect("GENEA::GENEC call");
    assert!(
        wide.contains("\tnamed_breakend\t3\tno\t8\t105\tnamed_breakend\t"),
        "{wide}"
    );
    // And the VCF: two BND pairs, typed, with the thin flag on the margin-2 call only.
    assert_eq!(base.vcf.len(), 4, "{:?}", base.vcf);
    assert!(base
        .vcf
        .iter()
        .all(|l| l.contains("KS_TYPE=named_breakend")));
    let thin_recs = base
        .vcf
        .iter()
        .filter(|l| l.contains("KS_NAME_THIN"))
        .count();
    assert_eq!(thin_recs, 2);
    assert!(base
        .vcf
        .iter()
        .any(|l| l.contains("KS_GENES=GENEA::GENEB") && l.contains("KS_NAME_MARGIN=2")));
}

/// Audit 6 C6-029: the named-breakend pass reads the input again, and on a CRAM it must decode
/// with `--reference` as the main scan does. It used to open the input with no reference, so
/// htslib looked one up by itself (`REF_PATH` / `REF_CACHE`, the header's `UR:`, by default a
/// network service). Here the CRAM's own `UR:` names a deleted file and the lookup directories are
/// empty, so only the run's `--reference` can decode it: the named calls, the calls TSV's named
/// rows and the VCF records equal the BAM run's.
#[test]
fn a_cram_input_gives_the_bam_runs_named_calls_with_the_runs_own_reference() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let bam = dir.path().join("aligned.bam");
    write_bam(&fx, &bam, Alignment::Honest);
    let cram = dir.path().join("aligned.cram");
    common::bam_to_cram_with_an_unfindable_reference(&bam, &fx.fasta, &cram);
    let env = common::no_reference_lookup_env(dir.path());
    let from_bam = run_env(&fx, dir.path(), &bam, "bam", "2", &env);
    let from_cram = run_env(&fx, dir.path(), &cram, "cram", "2", &env);
    assert_eq!(from_cram.named, from_bam.named, "named TSV");
    assert_eq!(from_cram.calls, from_bam.calls, "calls TSV named rows");
    assert_eq!(from_cram.vcf, from_bam.vcf, "VCF records");
    let named = from_bam
        .named
        .lines()
        .skip(1)
        .filter(|r| col(&from_bam.named, r, "verdict") == "named")
        .count();
    assert_eq!(named, 2, "the planted named calls:\n{}", from_bam.named);
}

/// The HTML report shows named calls: they count in the PASS tile (split by call class, so a
/// sample whose only calls are named breakends never reads "0 PASS"), and each appears in the
/// named-breakends table with its margin, thin flag, molecules, tail, partner locus and wall.
#[test]
fn named_calls_appear_in_the_html_report_and_its_pass_count() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let bam = dir.path().join("u.bam");
    write_bam(&fx, &bam, Alignment::Unmapped);
    let html = dir.path().join("r.html");
    assert_fusions_success(&[
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        dir.path().join("r.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        fx.positions.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--breakend-names",
        "true",
        "--fusion-html-report",
        html.to_str().unwrap(),
    ]);
    let text = std::fs::read_to_string(&html).unwrap();
    let json_start =
        text.find("const REPORT = ").expect("embedded report") + "const REPORT = ".len();
    let json_end = json_start + text[json_start..].find("};").unwrap() + 1;
    let report: serde_json::Value = serde_json::from_str(&text[json_start..json_end]).unwrap();
    let meta = &report["meta"];
    // No pair call exists here; both calls are named breakends, and PASS says so.
    assert_eq!(meta["n_pass_pair"], 0, "{meta}");
    assert_eq!(meta["n_pass_named"], 2, "{meta}");
    assert_eq!(meta["n_pass"], 2, "{meta}");
    let named = report["named"].as_array().expect("named-breakends rows");
    assert_eq!(named.len(), 2);
    let thin = named
        .iter()
        .find(|n| n["partner"] == "GENEB")
        .expect("GENEA::GENEB row");
    assert_eq!(thin["gene"], "GENEA");
    assert_eq!(thin["margin"], 2);
    assert_eq!(thin["thin_margin"], true);
    assert_eq!(thin["n_molecules"], 8);
    assert_eq!(thin["tail_len"], 105);
    assert_eq!(
        thin["partner_locus"],
        format!("chr1:{}(+)", 7_200 + X_OFF + 1).as_str()
    );
    assert!(thin["wall"].as_str().unwrap().starts_with("chr1:"));
    let wide = named.iter().find(|n| n["partner"] == "GENEC").unwrap();
    assert_eq!(wide["margin"], 3);
    assert_eq!(wide["thin_margin"], false);
    // The section and the tile split are in the page itself.
    assert!(text.contains("id=\"namedCard\""));
    assert!(text.contains("THIN · m=2 only"));
    assert!(text.contains("named ${M.n_pass_named||0}"));
}

/// At margin 3 the thin name is not made; the margin-3 one still is.
#[test]
fn margin_three_drops_the_thin_name() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let bam = dir.path().join("u.bam");
    write_bam(&fx, &bam, Alignment::Unmapped);
    let o = run(&fx, dir.path(), &bam, "m3", "3");
    assert_eq!(o.calls.len(), 1, "{:?}", o.calls);
    assert!(o.calls[0].contains("\tGENEC\t"), "{:?}", o.calls);
    assert!(o.calls[0].contains("\tnamed_breakend\t3\tno\t8\t105\tnamed_breakend\t"));
    let tsv = &o.named;
    let x = tsv
        .lines()
        .skip(1)
        .find(|r| col(tsv, r, "partner") == "GENEB")
        .expect("the X tail is still evaluated");
    assert_eq!(col(tsv, x, "verdict"), "cert-fail");
    assert_eq!(col(tsv, x, "cert_m2"), "NA");

    // The VCF still carries the tail it did not name, as `NR<row>` (its data row in the
    // named-breakends TSV) with the TSV's verdict in FILTER, both records; the call stays PASS.
    let row = tsv.lines().skip(1).position(|r| r == x).unwrap() + 1;
    let id = format!("NR{row}");
    let nr: Vec<&String> = o
        .vcf
        .iter()
        .filter(|l| l.split('\t').nth(2).unwrap().starts_with(&format!("{id}:")))
        .collect();
    assert_eq!(nr.len(), 2, "{:?}", o.vcf);
    for l in &nr {
        let f: Vec<&str> = l.split('\t').collect();
        assert_eq!(f[6], "cert-fail", "{l}");
        assert!(f[7].contains("KS_TYPE=named_breakend"), "{l}");
        assert!(f[7].contains("KS_GENES=GENEA::GENEB"), "{l}");
        assert!(
            f[7].contains("KS_NAME_MARGIN=."),
            "never certified at 3: {l}"
        );
    }
    assert!(o
        .vcf
        .iter()
        .filter(|l| l.contains("KS_GENES=GENEA::GENEC"))
        .all(|l| l.split('\t').nth(6) == Some("PASS")));
    let header = std::fs::read_to_string(dir.path().join("m3.vcf")).unwrap();
    assert!(
        header.contains("##FILTER=<ID=cert-fail,Description=\"Named-breakend tail: it is not certified unique genome-wide at --breakend-name-margin (another nuclear primary-contig locus is fewer than that many edits from it, or its seeds occur too often to verify; a tail too short for the margin is short); in force: --breakend-name-margin 3\">"),
        "{header}"
    );
}

/// The named route reads the read-level floors the breakend route reads (docs audit A3-25):
/// `--min-anchor-kmers` (a read's anchor in its gene) and `--breakend-min-straddle-block` (its
/// novel straddle run, and the bases past its wall). It hard-coded 3 and 8, the defaults, so
/// setting either flag moved breakend chaining and left naming where it was. Raised past what
/// any read here carries, each leaves no named call; at the defaults nothing moves.
#[test]
fn the_named_route_reads_the_anchor_and_block_flags() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let bam = dir.path().join("u.bam");
    write_bam(&fx, &bam, Alignment::Unmapped);
    let base = run(&fx, dir.path(), &bam, "flags-base", "2");
    assert!(
        !base.calls.is_empty(),
        "the fixture names a partner at the defaults"
    );
    let at_defaults = run_full(
        &fx,
        dir.path(),
        &bam,
        "flags-dflt",
        "2",
        &[],
        &[
            "--min-anchor-kmers",
            "3",
            "--breakend-min-straddle-block",
            "8",
        ],
    );
    assert_eq!(
        at_defaults.calls, base.calls,
        "the defaults, stated, change nothing"
    );
    for (tag, flag) in [
        ("flags-anchor", "--min-anchor-kmers"),
        ("flags-block", "--breakend-min-straddle-block"),
    ] {
        let o = run_full(&fx, dir.path(), &bam, tag, "2", &[], &[flag, "200"]);
        assert!(
            o.calls.is_empty(),
            "{flag} 200 leaves no named call: {:?}",
            o.calls
        );
    }
}

/// Audit 7 C7-050: placed tails rejected before a row (a local event, inside the gene's own
/// body, or in no panel body) are counted in the QC JSON, not only logged. Present (0 here)
/// whenever naming runs.
#[test]
fn placed_tails_rejected_before_a_row_are_counted_in_qc() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let bam = dir.path().join("u.bam");
    write_bam(&fx, &bam, Alignment::Unmapped);
    run(&fx, dir.path(), &bam, "q", "2");
    for key in [
        "breakend_name_placed_local_or_own",
        "breakend_name_placed_not_panel",
    ] {
        assert_eq!(qc_count(dir.path(), "q", key), Some(0), "{key}");
    }
}

/// Audit 7 C7-051: the named TSV says how far the partner's first base lies outside the
/// partner gene's annotated body (`partner_dist_to_tx`: 0 inside, NA unplaced), so a partner
/// named through the 1 kb body padding is disclosed; the VCF declares `KS_NAME_OFF_TX` for it.
/// In this fixture the partners lie inside their genes.
#[test]
fn the_named_tsv_discloses_the_partners_distance_to_its_body() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let bam = dir.path().join("u.bam");
    write_bam(&fx, &bam, Alignment::Unmapped);
    let o = run(&fx, dir.path(), &bam, "d", "2");
    let tsv = &o.named;
    let named: Vec<&str> = tsv
        .lines()
        .skip(1)
        .filter(|r| col(tsv, r, "verdict") == "named")
        .collect();
    assert!(!named.is_empty(), "{tsv}");
    for r in named {
        assert_eq!(col(tsv, r, "partner_dist_to_tx"), "0", "{tsv}");
    }
    let header = std::fs::read_to_string(dir.path().join("d.vcf")).unwrap();
    assert!(header.contains("##INFO=<ID=KS_NAME_OFF_TX,"), "{header}");
    assert!(o.vcf.iter().all(|l| !l.contains("KS_NAME_OFF_TX=")));
}

/// Audit 7 C7-057: a tail too short for the margin in force (`12 x margin` bases: 36 at margin
/// 3) is reported `short`, never scanned, not `cert-fail`, whose FILTER says another locus lies
/// within that many edits. X's tail at 30 bases, placeable.
#[test]
fn a_tail_too_short_for_margin_three_is_short_not_cert_fail() {
    let dir = TempDir::new().unwrap();
    let fx = build_variant(dir.path(), Variant::ShortX(30));
    let bam = dir.path().join("u.bam");
    write_bam(&fx, &bam, Alignment::Unmapped);
    let o = run(&fx, dir.path(), &bam, "m3s", "3");
    let tsv = &o.named;
    let x = tsv
        .lines()
        .skip(1)
        .find(|r| col(tsv, r, "partner") == "GENEB")
        .unwrap_or_else(|| panic!("the X tail is placed:\n{tsv}"));
    assert_eq!(col(tsv, x, "verdict"), "short", "{tsv}");
    assert_eq!(col(tsv, x, "cert_m3"), "NA", "never scanned: {tsv}");
}

/// Named breakends take nothing from the breakend chainer: with chaining on, its TSV is the
/// same whether or not naming runs (no per-gene cap slot, no chaining slot, no verdict change).
#[test]
fn naming_leaves_the_breakend_chainer_untouched() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let bam = dir.path().join("u.bam");
    write_bam(&fx, &bam, Alignment::Unmapped);
    let mut tsvs = Vec::new();
    for names in ["false", "true"] {
        let be = dir.path().join(format!("be_{names}.tsv"));
        assert_fusions_success(&[
            "--bam",
            bam.to_str().unwrap(),
            "--index",
            fx.index.to_str().unwrap(),
            "--sample-id",
            "S1",
            "--output",
            dir.path()
                .join(format!("{names}.parquet"))
                .to_str()
                .unwrap(),
            "--min-supporting-fragments",
            "1",
            "--reference-kmers",
            fx.filter.to_str().unwrap(),
            "--reference-positions",
            fx.positions.to_str().unwrap(),
            "--reference",
            fx.fasta.to_str().unwrap(),
            "--breakend-min-molecules",
            "3",
            "--breakend-max-per-gene",
            "1",
            "--fusion-breakends-output",
            be.to_str().unwrap(),
            "--breakend-names",
            names,
        ]);
        tsvs.push(std::fs::read_to_string(&be).unwrap());
    }
    assert!(
        tsvs[0].lines().count() > 1,
        "the chainer saw the breakends:\n{}",
        tsvs[0]
    );
    assert_eq!(tsvs[0], tsvs[1]);
}

/// F-021: a few untemplated bases at the junction, or a mismatch inside the tail's first 23
/// bases, used to hide the event (the partner was sought from the tail's first k-mer only).
/// Placed by the modal diagonal of its k-mers, the tail still names its partner, with the
/// untemplated stretch disclosed; and a tail that cannot be placed at all is a disclosed
/// `unplaced` row, never silent.
/// The named route merges views of one junction with one sequencing error allowed, as the
/// breakend route does (docs audit A3-26): four molecules at one wall, one read with an error in
/// the bases their straddles share, are ONE group of four and named at the default
/// `--breakend-name-min-molecules` 4. With an exact overlap required, the erring read was a group
/// of its own, and a 3 + 1 split named nothing.
#[test]
fn a_sequencing_error_in_one_read_does_not_split_a_named_junction() {
    let dir = TempDir::new().unwrap();
    let fx = build_variant(dir.path(), Variant::OneReadError);
    let bam = dir.path().join("e.bam");
    write_bam(&fx, &bam, Alignment::Unmapped);
    let o = run(&fx, dir.path(), &bam, "e", "2");
    let tsv = &o.named;
    let x: Vec<&str> = tsv
        .lines()
        .skip(1)
        .filter(|r| col(tsv, r, "partner") == "GENEB")
        .collect();
    assert_eq!(x.len(), 1, "one GENEB group:\n{tsv}");
    assert_eq!(col(tsv, x[0], "verdict"), "named", "{tsv}");
    assert_eq!(col(tsv, x[0], "n_molecules"), "4", "{tsv}");
}

#[test]
fn an_untemplated_insertion_or_an_early_mismatch_still_names_the_partner() {
    for (variant, untemplated, tail_offset) in [
        (Variant::Untemplated3, UNTEMPLATED, 0usize),
        (Variant::Mismatch5, 0, 6),
    ] {
        let dir = TempDir::new().unwrap();
        let fx = build_variant(dir.path(), variant);
        let bam = dir.path().join("u.bam");
        write_bam(&fx, &bam, Alignment::Unmapped);
        let o = run(&fx, dir.path(), &bam, "v", "2");
        let tsv = &o.named;
        let x = tsv
            .lines()
            .skip(1)
            .find(|r| col(tsv, r, "partner") == "GENEB")
            .unwrap_or_else(|| panic!("{variant:?}: no GENEB row:\n{tsv}"));
        assert_eq!(col(tsv, x, "verdict"), "named", "{variant:?}:\n{tsv}");
        assert_eq!(col(tsv, x, "untemplated_len"), untemplated.to_string());
        assert_eq!(col(tsv, x, "tail_offset"), tail_offset.to_string());
        // The partner's first base is X's first base, whatever precedes it in the reads.
        assert_eq!(col(tsv, x, "partner_pos"), (7_200 + X_OFF + 1).to_string());
        assert_eq!(col(tsv, x, "partner_strand"), "+");
        assert_eq!(col(tsv, x, "name_margin"), "2");
        assert_eq!(col(tsv, x, "n_molecules"), "8");
        // The named tail is reference sequence at X: past the mismatch when there is one.
        let tail = col(tsv, x, "tail");
        let ell: usize = col(tsv, x, "ell").parse().unwrap();
        assert_eq!(tail.len(), ell);
        assert!(ell >= 90, "{variant:?}: {ell}");
        // In the calls TSV and the VCF as a named call.
        assert!(
            o.calls.iter().any(|l| l.contains("\tGENEB\t")),
            "{variant:?}: {:?}",
            o.calls
        );
        assert!(o.vcf.iter().any(|l| l.contains("KS_GENES=GENEA::GENEB")
            && l.contains(&format!("KS_NAME_UNTEMPLATED={untemplated}"))));
        // C6-009: both records' ALT carry the untemplated bases (gene keeps its left, the tail
        // runs '+' at X, so both read them as the reads do): `tINS[p[` and `]p]INSt`.
        let nb: Vec<Vec<&str>> = o
            .vcf
            .iter()
            .filter(|l| l.contains("KS_TYPE=named_breakend") && l.contains("KS_GENES=GENEA::GENEB"))
            .map(|l| l.split('\t').collect())
            .collect();
        assert_eq!(nb.len(), 2, "{variant:?}: {nb:?}");
        let gene_end = nb.iter().find(|f| f[7].contains("KS_GENE=GENEA")).unwrap();
        let partner_end = nb.iter().find(|f| f[7].contains("KS_GENE=GENEB")).unwrap();
        let (gr, ga) = (gene_end[3], gene_end[4]);
        let ins = &ga[gr.len()..ga.find('[').unwrap()];
        assert_eq!(ins.len(), untemplated, "{variant:?}: {gene_end:?}");
        let (pr, pa) = (partner_end[3], partner_end[4]);
        assert!(
            pa.starts_with(']') && pa.ends_with(&format!("{ins}{pr}")),
            "{variant:?}: {partner_end:?}"
        );
        if untemplated > 0 {
            // They are the bases the reads carry right after the gene's.
            assert!(
                fx.reads.iter().any(
                    |r| r.fwd.get(r.gene_len..r.gene_len + untemplated) == Some(ins.as_bytes())
                ),
                "{variant:?}: {ins}"
            );
        }
        // GENEA -> Z: disclosed, not dropped.
        let z: Vec<&str> = tsv
            .lines()
            .skip(1)
            .filter(|r| col(tsv, r, "verdict") == "unplaced")
            .collect();
        assert_eq!(z.len(), 1, "{variant:?}: one unplaced tail:\n{tsv}");
        assert_eq!(col(tsv, z[0], "gene"), "GENEA");
        assert_eq!(col(tsv, z[0], "partner"), "NA");
        assert_eq!(col(tsv, z[0], "partner_pos"), "NA");
        assert_eq!(col(tsv, z[0], "n_molecules"), "8");
        assert!(col(tsv, z[0], "tail").len() >= 90);
        // Y is untouched.
        assert!(tsv
            .lines()
            .any(|r| col(tsv, r, "partner") == "GENEC" && col(tsv, r, "verdict") == "named"));
    }
}

/// F-022: the wall is where the partner's reference explains the bases better than the gene's
/// continuation, both compared base by base. 60 partner bases 85% identical to GENEA's own
/// continuation used to carry a one-sided wall through the homology; the wall stays at the true
/// junction, with no interval (the first homologous base already differs). Exact 4-base
/// microhomology is a 4-base wall interval, the point at its gene-side end, in the named TSV and
/// as CIPOS on both VCF ends.
#[test]
fn the_wall_holds_at_the_junction_through_homology_and_spans_microhomology() {
    for (variant, mh) in [(Variant::Homology85, 0usize), (Variant::Microhomology4, 4)] {
        let dir = TempDir::new().unwrap();
        let fx = build_variant(dir.path(), variant);
        let bam = dir.path().join("u.bam");
        write_bam(&fx, &bam, Alignment::Unmapped);
        let o = run(&fx, dir.path(), &bam, "h", "2");
        let tsv = &o.named;
        let x = tsv
            .lines()
            .skip(1)
            .find(|r| col(tsv, r, "partner") == "GENEB")
            .unwrap_or_else(|| panic!("{variant:?}: no GENEB row:\n{tsv}"));
        assert_eq!(col(tsv, x, "verdict"), "named", "{variant:?}:\n{tsv}");
        // GENEA starts at chr1:201; its last base before the junction is chr1:200 + a1. The
        // homology goes to the gene: the point is the interval's gene-side end.
        let true_wall = 200 + fx.a1;
        assert_eq!(col(tsv, x, "wall_lo"), true_wall.to_string(), "{variant:?}");
        assert_eq!(col(tsv, x, "wall_hi"), (true_wall + mh).to_string());
        assert_eq!(col(tsv, x, "gene_wall_pos"), (true_wall + mh).to_string());
        assert_eq!(
            col(tsv, x, "partner_pos"),
            (7_200 + X_OFF + 1 + mh).to_string()
        );
        assert_eq!(col(tsv, x, "untemplated_len"), "0");
        assert_eq!(col(tsv, x, "n_molecules"), "8");
        assert_eq!(col(tsv, x, "name_margin"), "2");
        let recs: Vec<&String> = o
            .vcf
            .iter()
            .filter(|l| l.contains("KS_GENES=GENEA::GENEB"))
            .collect();
        assert_eq!(recs.len(), 2);
        for r in recs {
            if mh > 0 {
                assert!(r.contains(&format!("CIPOS=-{mh},0")), "{r}");
            } else {
                assert!(!r.contains("CIPOS"), "{r}");
            }
        }
    }
}

/// F-022 on a junction whose foreign sequence precedes the wall (the gene runs leftwards from
/// it, the tail on the partner's reverse strand): the 4-base microhomology interval and the
/// point at its gene end are mirrored, and so is CIPOS.
#[test]
fn a_left_junction_mirrors_the_wall_interval() {
    let dir = TempDir::new().unwrap();
    let fx = build_variant(dir.path(), Variant::LeftMicrohomology4);
    let bam = dir.path().join("u.bam");
    write_bam(&fx, &bam, Alignment::Unmapped);
    let o = run(&fx, dir.path(), &bam, "l", "2");
    let tsv = &o.named;
    let x = tsv
        .lines()
        .skip(1)
        .find(|r| col(tsv, r, "partner") == "GENEB")
        .unwrap_or_else(|| panic!("no GENEB row:\n{tsv}"));
    assert_eq!(col(tsv, x, "verdict"), "named", "{tsv}");
    assert_eq!(col(tsv, x, "junction_side"), "left");
    // GENEA's first base past the junction is chr1:201 + a1; the homology goes to the gene.
    let first_gene = 201 + fx.a1;
    assert_eq!(col(tsv, x, "wall_lo"), (first_gene - 4).to_string());
    assert_eq!(col(tsv, x, "wall_hi"), first_gene.to_string());
    assert_eq!(col(tsv, x, "gene_wall_pos"), (first_gene - 4).to_string());
    // The partner's first base: X's last base before the homology, read leftwards.
    assert_eq!(
        col(tsv, x, "partner_pos"),
        (7_200 + X_OFF + SEG - 4).to_string()
    );
    assert_eq!(col(tsv, x, "partner_strand"), "-");
    assert_eq!(col(tsv, x, "untemplated_len"), "0");
    let recs: Vec<&String> = o
        .vcf
        .iter()
        .filter(|l| l.contains("KS_GENES=GENEA::GENEB"))
        .collect();
    assert_eq!(recs.len(), 2);
    assert!(recs.iter().all(|r| r.contains("CIPOS=0,4")), "{recs:?}");
}

/// C6-012: a read that ends inside partner homology takes a one-sided wall short of the
/// cluster's modal one, yet it carries the named junction as fully as a read that passes the
/// homology. X's first 60 bases are GENEA's continuation with substitutions clustered at 10, 30,
/// 34, 40 and 44 (the first 10 bases exact microhomology): reads passing the homology wall
/// one-sidedly at homology position 59, the read ending at 37 at 29, the one ending at 47 at 39.
/// Neither short wall lies in the named wall interval (the 10-base microhomology); both lie in
/// the stretch the two-reference wall moved the junction across. Every such member is re-cut at
/// the named wall and junction-tested like the members at the modal wall: at the four-molecule
/// floor with two of the four ending inside the homology the call is made with 4 molecules, and
/// with eight molecules all eight are counted.
#[test]
fn reads_ending_inside_partner_homology_count_toward_the_named_junction() {
    for (full, want) in [(2usize, 4usize), (6, 8)] {
        let dir = TempDir::new().unwrap();
        let fx = build_variant(
            dir.path(),
            Variant::HomologyClustered {
                full,
                short: &[37, 47],
                subs: &CLUSTERED_SUBS,
                copy_subs: &[],
                gextra: &[],
            },
        );
        let bam = dir.path().join("u.bam");
        write_bam(&fx, &bam, Alignment::Unmapped);
        let o = run(&fx, dir.path(), &bam, "c", "2");
        let tsv = &o.named;
        let x = tsv
            .lines()
            .skip(1)
            .find(|r| col(tsv, r, "partner") == "GENEB")
            .unwrap_or_else(|| panic!("full={full}: no GENEB row:\n{tsv}"));
        let want = want.to_string();
        assert_eq!(
            col(tsv, x, "n_member_fragments"),
            want,
            "full={full}:\n{tsv}"
        );
        assert_eq!(col(tsv, x, "n_molecules"), want, "full={full}:\n{tsv}");
        assert_eq!(col(tsv, x, "verdict"), "named", "full={full}:\n{tsv}");
        assert_eq!(col(tsv, x, "n_carry_fragments"), want, "full={full}");
        assert_eq!(col(tsv, x, "n_at_wall"), want, "full={full}");
        // The geometry is the two-reference wall's, whoever is counted: the 10-base
        // microhomology, the point at its gene-side end, the partner from the first
        // substituted base.
        let true_wall = 200 + fx.a1;
        assert_eq!(col(tsv, x, "wall_lo"), true_wall.to_string());
        assert_eq!(col(tsv, x, "wall_hi"), (true_wall + 10).to_string());
        assert_eq!(col(tsv, x, "gene_wall_pos"), (true_wall + 10).to_string());
        assert_eq!(
            col(tsv, x, "partner_pos"),
            (7_200 + X_OFF + 1 + 10).to_string()
        );
        assert_eq!(col(tsv, x, "untemplated_len"), "0");
        assert_eq!(col(tsv, x, "name_margin"), "2");
        // A call of the deliverable: calls TSV (with its molecules) and both VCF ends.
        let call = o
            .calls
            .iter()
            .find(|l| l.contains("\tGENEB\t"))
            .unwrap_or_else(|| panic!("full={full}: no GENEA::GENEB call: {:?}", o.calls));
        assert!(
            call.contains(&format!("\tnamed_breakend\t2\tyes\t{want}\t")),
            "full={full}: {call}"
        );
        assert_eq!(
            o.vcf
                .iter()
                .filter(|l| l.contains("KS_GENES=GENEA::GENEB"))
                .count(),
            2,
            "full={full}: {:?}",
            o.vcf
        );
    }
}

/// The VCF header's provenance value for `key` (`##kintsugi_<key>=`).
fn provenance_value(dir: &Path, tag: &str, key: &str) -> String {
    let vcf = std::fs::read_to_string(dir.join(format!("{tag}.vcf"))).unwrap();
    let want = format!("##kintsugi_{key}=");
    vcf.lines()
        .find_map(|l| l.strip_prefix(want.as_str()))
        .unwrap_or_else(|| panic!("no {key} in the VCF header"))
        .to_string()
}

/// A per-sample count from the QC JSON (`null` reads `None`).
fn qc_count(dir: &Path, tag: &str, key: &str) -> Option<u64> {
    let qc: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join(format!("{tag}.qc.json"))).unwrap())
            .unwrap();
    let v = qc
        .get(key)
        .unwrap_or_else(|| panic!("no {key} in the QC JSON"));
    v.as_u64()
}

/// Every `##kintsugi_<key>=` provenance line of a run's VCF header, as `(key, value)`.
fn provenance_lines(dir: &Path, tag: &str) -> Vec<(String, String)> {
    std::fs::read_to_string(dir.join(format!("{tag}.vcf")))
        .unwrap()
        .lines()
        .filter_map(|l| l.strip_prefix("##kintsugi_"))
        .map(|l| {
            let (k, v) = l.split_once('=').unwrap();
            (k.to_string(), v.to_string())
        })
        .collect()
}

/// An `unplaced` row is written only for a tail that could hold the placement floor's k-mers
/// (k + 3 - 1 = 25 bases at k = 23): one base shorter is counted (log, QC JSON) and is a
/// `short_tail` row (*change after v0.1.27, fix review F5-4:* it had no row); at the floor, a
/// tail that cannot be placed is an `unplaced` row; the placeable tails are untouched either way.
#[test]
fn an_unplaced_row_needs_a_tail_that_can_hold_the_placement_floor() {
    const FLOOR: usize = 23 + 3 - 1;
    for (len, want_row) in [(FLOOR - 1, false), (FLOOR, true)] {
        let dir = TempDir::new().unwrap();
        let mut fx = build_variant(dir.path(), Variant::ShortZ(len));
        let bam = dir.path().join("u.bam");
        write_bam(&fx, &bam, Alignment::Unmapped);
        let o = run(&fx, dir.path(), &bam, "s", "2");
        let tsv = &o.named;
        let unplaced: Vec<&str> = tsv
            .lines()
            .skip(1)
            .filter(|r| col(tsv, r, "verdict") == "unplaced")
            .collect();
        assert_eq!(
            provenance_value(dir.path(), "s", "breakend_name_placement_floor"),
            FLOOR.to_string()
        );
        assert_eq!(
            qc_count(dir.path(), "s", "breakend_name_short_tails_below_k"),
            Some(0)
        );
        if want_row {
            assert_eq!(unplaced.len(), 1, "{len}:\n{tsv}");
            assert_eq!(col(tsv, unplaced[0], "tail").len(), FLOOR);
            assert_eq!(col(tsv, unplaced[0], "n_molecules"), "8");
            assert_eq!(
                qc_count(dir.path(), "s", "breakend_name_short_tails_below_floor"),
                Some(0)
            );
        } else {
            assert!(unplaced.is_empty(), "{len}:\n{tsv}");
            let short: Vec<&str> = tsv
                .lines()
                .skip(1)
                .filter(|r| col(tsv, r, "verdict") == "short_tail")
                .collect();
            assert_eq!(short.len(), 1, "{len}:\n{tsv}");
            assert_eq!(col(tsv, short[0], "tail").len(), FLOOR - 1);
            assert_eq!(col(tsv, short[0], "n_molecules"), "8");
            assert_eq!(col(tsv, short[0], "partner"), "NA");
            assert_eq!(
                qc_count(dir.path(), "s", "breakend_name_short_tails_below_floor"),
                Some(1)
            );
            // Provenance holds settings and inputs, never a per-sample count: the same run
            // without the short tail's reads counts no short tail (QC JSON) and writes the same
            // provenance, apart from the BAM path.
            fx.reads.retain(|r| !r.name.starts_with('z'));
            let other = dir.path().join("t");
            std::fs::create_dir(&other).unwrap();
            let bam_t = other.join("u.bam");
            write_bam(&fx, &bam_t, Alignment::Unmapped);
            run(&fx, &other, &bam_t, "t", "2");
            assert_eq!(
                qc_count(&other, "t", "breakend_name_short_tails_below_floor"),
                Some(0)
            );
            let without_bam = |p: Vec<(String, String)>| -> Vec<(String, String)> {
                p.into_iter().filter(|(k, _)| k != "input_bam").collect()
            };
            let (a, b) = (
                without_bam(provenance_lines(dir.path(), "s")),
                without_bam(provenance_lines(&other, "t")),
            );
            assert!(a.len() >= 50, "{a:?}");
            assert_eq!(a, b, "provenance differs between two samples run alike");
            for (k, _) in &a {
                assert!(
                    !k.contains("short_tails"),
                    "a per-sample count in provenance: {k}"
                );
            }
        }
        // The placeable tails: named exactly as without the short one.
        for (partner, margin) in [("GENEB", "2"), ("GENEC", "3")] {
            let r = tsv
                .lines()
                .skip(1)
                .find(|r| col(tsv, r, "partner") == partner)
                .unwrap_or_else(|| panic!("no {partner} row:\n{tsv}"));
            assert_eq!(col(tsv, r, "verdict"), "named");
            assert_eq!(col(tsv, r, "name_margin"), margin);
            assert_eq!(col(tsv, r, "ell"), "105");
            assert_eq!(col(tsv, r, "n_molecules"), "8");
        }
        assert_eq!(o.calls.len(), 2, "{:?}", o.calls);
    }
}

/// X-2: whether a read-name "UMI" is a sample barcode is decided ONCE, on RAW values, over the
/// whole sample — never by a counter on its own subset of records, on normalised values.
///
/// The failure: a cluster of 24 copies of ONE molecule, its UMI written in the read name in both
/// duplex strand orders. Normalised (halves sorted, so both strands agree) that is one value over
/// 20+ records, which the old per-counter guard took for a sample barcode: it dropped the tag, and
/// the copies, at different footprints, counted as independent molecules and met the
/// four-molecule floor. Raw, the two strand orders are two values — a UMI that varies, not a
/// barcode — so the tag stands and the cluster is one molecule, exactly as when the same UMI comes
/// in an `RX` tag. (Ported from the external audit's regression test.)
#[test]
fn a_name_umi_is_not_discarded_in_a_single_family_cluster() {
    use rust_htslib::bam::{self, Read as _};
    let dir = TempDir::new().unwrap();
    let mut fx = build(dir.path());
    fx.reads.retain(|r| r.name.starts_with('x'));
    for r in &mut fx.reads {
        r.umi = "AAC+CCA".into();
    }
    let original = dir.path().join("original.bam");
    write_bam(&fx, &original, Alignment::Unmapped);
    let mut reader = bam::Reader::from_path(&original).unwrap();
    let header = bam::Header::from_template(reader.header());
    let records: Vec<_> = reader.records().map(Result::unwrap).collect();
    for in_name in [false, true] {
        let path = dir
            .path()
            .join(if in_name { "names.bam" } else { "rx.bam" });
        {
            let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
            for (i, rec) in records.iter().cycle().take(24).enumerate() {
                let mut rec = rec.clone();
                // Both raw duplex orders occur, and denote the same physical UMI.
                let umi = if i % 2 == 0 { "AAC+CCA" } else { "CCA+AAC" };
                rec.set_qname(format!("copy{i}:{umi}").as_bytes());
                rec.remove_aux(b"RX").unwrap();
                if !in_name {
                    rec.push_aux(b"RX", bam::record::Aux::String(umi)).unwrap();
                }
                w.write(&rec).unwrap();
            }
        }
        let o = run(
            &fx,
            dir.path(),
            &path,
            if in_name { "names" } else { "rx" },
            "2",
        );
        assert!(
            o.calls.is_empty(),
            "in_name={in_name}: one UMI family must not meet the default four-molecule \
             named-breakend floor\n{}\n{:?}",
            o.named,
            o.calls
        );
    }
}

/// The fixture's reads as paired fragments, unmapped: read 1 is the junction read as sequenced,
/// read 2 its mate, GENEA upstream of it read as an FR mate reads it (GENEA k-mers only and no
/// novel run, so it is no candidate itself; only membership brings it into the evidence BAM).
/// With `stale`, every record also carries an earlier run's evidence tags.
fn write_paired_bam(fx: &Fixture, path: &Path, stale: bool) {
    use rust_htslib::bam;
    use rust_htslib::bam::record::Aux;
    let gene_a = gen_seq(101, 3_000);
    let mut header = bam::Header::new();
    for (name, len) in [("chr1", fx.chr1_len), ("chr2", fx.chr2_len)] {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", name);
        sq.push_tag(b"LN", len as i64);
        header.push_record(&sq);
    }
    let mut w = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
    for r in &fx.reads {
        let read1 = if r.reverse {
            revcomp(&r.fwd)
        } else {
            r.fwd.clone()
        };
        // The gene part starts at GENEA offset gene_start - 200; the mate ends 180 bases before.
        let s = r.gene_start - 200 - 300;
        let read2 = revcomp(&gene_a[s..s + 120]);
        for (seq, mate_flag) in [(read1, 0x40u16), (read2, 0x80)] {
            let mut rec = bam::Record::new();
            rec.set(r.name.as_bytes(), None, &seq, &vec![35u8; seq.len()]);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(0x1 | 0x4 | 0x8 | mate_flag);
            rec.push_aux(b"RX", Aux::String(&r.umi)).unwrap();
            if stale {
                for (t, v) in [
                    (b"BK", "BE9 GENEC"),
                    (b"XC", "C-only"),
                    (b"FX", "GENEB::GENEC"),
                    (b"FL", "BBBB...."),
                    (b"FM", "....AAAA"),
                ] {
                    rec.push_aux(t, Aux::String(v)).unwrap();
                }
            }
            w.write(&rec).unwrap();
        }
    }
}

/// `fusions` with naming on and chaining on or off, writing the evidence BAM, the named TSV
/// and the breakends TSV (when chaining) under `<tag>.*`; returns the evidence BAM's records,
/// (qname, flags) -> aux tags as `XX:value`.
fn run_evidence(
    fx: &Fixture,
    dir: &Path,
    bam: &Path,
    tag: &str,
    breakends: bool,
) -> std::collections::BTreeMap<(String, u16), Vec<String>> {
    use rust_htslib::bam::{self, record::Aux, Read as _};
    let p = |ext: &str| dir.join(format!("{tag}.{ext}"));
    let ev = p("evidence.bam");
    let mut args: Vec<String> = [
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        p("parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        fx.positions.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--breakend-names",
        "true",
        "--fusion-named-breakends-output",
        p("named.tsv").to_str().unwrap(),
        "--reads-output",
        ev.to_str().unwrap(),
        "--breakends",
        if breakends { "true" } else { "false" },
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    if breakends {
        args.extend([
            "--fusion-breakends-output".to_string(),
            p("breakends.tsv").to_str().unwrap().to_string(),
        ]);
    }
    assert_fusions_success(&args.iter().map(String::as_str).collect::<Vec<_>>());
    let mut out = std::collections::BTreeMap::new();
    for rec in bam::Reader::from_path(&ev).unwrap().records() {
        let rec = rec.unwrap();
        let mut tags: Vec<String> = rec
            .aux_iter()
            .map(|x| {
                let (t, v) = x.unwrap();
                let v = match v {
                    Aux::String(s) => s.to_string(),
                    other => format!("{other:?}"),
                };
                format!("{}:{v}", String::from_utf8_lossy(t))
            })
            .collect();
        tags.sort();
        out.insert(
            (
                String::from_utf8_lossy(rec.qname()).into_owned(),
                rec.flags(),
            ),
            tags,
        );
    }
    out
}

/// qname -> the `BK` value of each of its records (None for a record without one).
fn bk_of(
    recs: &std::collections::BTreeMap<(String, u16), Vec<String>>,
) -> std::collections::BTreeMap<String, Vec<Option<String>>> {
    let mut out: std::collections::BTreeMap<String, Vec<Option<String>>> = Default::default();
    for ((q, _), tags) in recs {
        out.entry(q.clone()).or_default().push(
            tags.iter()
                .find_map(|t| t.strip_prefix("BK:"))
                .map(str::to_string),
        );
    }
    out
}

/// The evidence BAM's `BK` for named-breakend members (docs/OUTPUTS.md, "Evidence BAM"):
///
/// - with chaining off, every member fragment of a named call carries `BK:Z:NB<n> GENEA` on
///   BOTH of its records (the junction read and its mate), one value per call;
/// - with chaining on, the same fragments are also members of written breakends, and the
///   written breakend wins: `BE<n> ...` on both records (precedence: written breakends, then
///   named ones);
/// - an input carrying an earlier run's `BK` (and `XC`/`FX`/`FL`/`FM`) on those members gives
///   exactly the records and tags of the clean input: the stale `BK` is replaced by this run's
///   membership and the other stale tags are gone (`RX` passes through).
#[test]
fn named_breakend_members_carry_their_bk_on_both_mates() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let (clean, stale) = (dir.path().join("clean.bam"), dir.path().join("stale.bam"));
    write_paired_bam(&fx, &clean, false);
    write_paired_bam(&fx, &stale, true);
    let fragments: Vec<&str> = fx.reads.iter().map(|r| r.name.as_str()).collect();

    // Chaining off: named membership alone.
    let named = run_evidence(&fx, dir.path(), &clean, "named", false);
    let named_tsv = std::fs::read_to_string(dir.path().join("named.named.tsv")).unwrap();
    let by_q = bk_of(&named);
    let mut call_of_junction: std::collections::BTreeMap<char, String> = Default::default();
    for q in &fragments {
        let bks = by_q
            .get(*q)
            .unwrap_or_else(|| panic!("{q} is in the evidence BAM: {named:#?}"));
        assert_eq!(bks.len(), 2, "both records of {q}: {bks:?}");
        let bk = bks[0]
            .clone()
            .unwrap_or_else(|| panic!("{q} is a named member: {bks:?}\n{named_tsv}"));
        assert_eq!(bks[1].as_ref(), Some(&bk), "{q}: both mates, one BK");
        assert!(bk.starts_with("NB") && bk.ends_with(" GENEA"), "{q}: {bk}");
        // One call per junction, two junctions, two calls.
        let j = q.chars().next().unwrap();
        let prev = call_of_junction.entry(j).or_insert_with(|| bk.clone());
        assert_eq!(
            *prev, bk,
            "every {j} fragment is a member of one named call"
        );
    }
    assert_eq!(
        call_of_junction
            .values()
            .collect::<std::collections::BTreeSet<_>>()
            .len(),
        2,
        "two named calls: {call_of_junction:?}\n{named_tsv}"
    );
    assert!(
        named.values().flatten().all(|t| !t.starts_with("BK:BE")),
        "no breakend written with chaining off"
    );

    // Chaining on: the same fragments are written-breakend members too, and BE wins.
    let both = run_evidence(&fx, dir.path(), &clean, "both", true);
    let be_tsv = std::fs::read_to_string(dir.path().join("both.breakends.tsv")).unwrap();
    let by_q = bk_of(&both);
    for q in &fragments {
        let bks = &by_q[*q];
        assert_eq!(bks.len(), 2, "both records of {q}: {bks:?}");
        let bk = bks[0].clone().unwrap_or_default();
        assert!(
            bk.starts_with("BE") && bks[1].as_ref() == Some(&bk),
            "{q} is a written-breakend member and a named member: the breakend's BK, on both \
             mates: {bks:?}\n{be_tsv}"
        );
    }

    // Stale input: identical to the clean run.
    let from_stale = run_evidence(&fx, dir.path(), &stale, "stale", false);
    assert!(
        named
            .values()
            .all(|t| t.iter().any(|v| v.starts_with("RX:"))),
        "RX passes through"
    );
    assert_eq!(
        from_stale, named,
        "an earlier run's BK on a named member is replaced, and its other tags are stripped"
    );
}

/// Audit 7 C7-006: a named cluster in which no two members share one exact wall (one read
/// passing the partner homology, three ending inside it at three walls: substitutions at 50 and
/// 54 as well put the read ending at 57 at its own wall, 49) has no stage-1 pileup at its modal
/// wall, and the cluster vanished: no row, no count, no reason. Its members are re-cut to the
/// wall nearest the gene and piled up there, so the cluster yields a tail, a row and its four
/// member fragments, all four molecules counted (its 28-base named stretch then fails the
/// certificate: X has a copy one substitution away within it). With two reads passing the
/// homology (two at one exact wall) the cluster is named as before.
#[test]
fn a_named_cluster_with_no_two_members_at_one_wall_keeps_its_row() {
    const SUBS: [usize; 7] = [10, 30, 34, 40, 44, 50, 54];
    for (full, frags) in [(1usize, 4usize), (2, 5)] {
        let dir = TempDir::new().unwrap();
        let fx = build_variant(
            dir.path(),
            Variant::HomologyClustered {
                full,
                short: &[37, 47, 57],
                subs: &SUBS,
                copy_subs: &[],
                gextra: &[],
            },
        );
        let bam = dir.path().join("u.bam");
        write_bam(&fx, &bam, Alignment::Unmapped);
        let o = run(&fx, dir.path(), &bam, "c", "2");
        let tsv = &o.named;
        let x = tsv
            .lines()
            .skip(1)
            .find(|r| col(tsv, r, "partner") == "GENEB")
            .unwrap_or_else(|| panic!("full={full}: no GENEB row:\n{tsv}"));
        assert_eq!(
            col(tsv, x, "n_member_fragments"),
            frags.to_string(),
            "full={full}:\n{tsv}"
        );
        // Every member carries the junction: the stage-2 span reaches the farthest wall the
        // re-cut seed was piled from.
        assert_eq!(
            col(tsv, x, "n_molecules"),
            frags.min(5).to_string(),
            "{tsv}"
        );
        if full == 2 {
            assert_eq!(col(tsv, x, "verdict"), "named", "{tsv}");
        }
    }
}

/// The homology-clustered fixture of the C7-006 fix review (F5-3, F5-4): substitutions at 10, 30,
/// 34, 40, 44, 50 and 54 of X's first 60 bases; the run's named TSV and VCF.
fn homology_case(
    full: usize,
    short: &'static [usize],
    copy_subs: &'static [usize],
    gextra: &'static [usize],
) -> (Fixture, Out, TempDir) {
    const SUBS: [usize; 7] = [10, 30, 34, 40, 44, 50, 54];
    let dir = TempDir::new().unwrap();
    let fx = build_variant(
        dir.path(),
        Variant::HomologyClustered {
            full,
            short,
            subs: &SUBS,
            copy_subs,
            gextra,
        },
    );
    let bam = dir.path().join("u.bam");
    write_bam(&fx, &bam, Alignment::Unmapped);
    let o = run(&fx, dir.path(), &bam, "c", "2");
    (fx, o, dir)
}

fn geneb_row(tsv: &str) -> &str {
    tsv.lines()
        .skip(1)
        .find(|r| col(tsv, r, "partner") == "GENEB")
        .unwrap_or_else(|| panic!("no GENEB row:\n{tsv}"))
}

/// F5-3: a re-cut seed's wall is refined by both references like a modal one. One read passes
/// the homology and three end inside it at three walls; stage 2's gene side comes from the members
/// re-cut at the seed wall (their bases before it are the reads' own, GENEB's base at 10
/// included), so the junction moves back to the 1200..1210 microhomology and the named stretch
/// runs from the partner's first base (48 bases), not from the seed wall (1230; 28 bases).
#[test]
fn a_recut_seeds_wall_is_refined_by_both_references() {
    let (fx, o, _dir) = homology_case(1, &[37, 47, 57], &[], &[]);
    let tsv = &o.named;
    let x = geneb_row(tsv);
    let true_wall = 200 + fx.a1;
    assert_eq!(col(tsv, x, "wall_lo"), true_wall.to_string(), "{tsv}");
    assert_eq!(
        col(tsv, x, "wall_hi"),
        (true_wall + 10).to_string(),
        "{tsv}"
    );
    assert_eq!(
        col(tsv, x, "gene_wall_pos"),
        (true_wall + 10).to_string(),
        "{tsv}"
    );
    assert_eq!(col(tsv, x, "ell"), "48", "{tsv}");
    assert_eq!(col(tsv, x, "n_molecules"), "4", "{tsv}");
}

/// F5-3's PASS form: the same reads, the chr2 copy of X two edits from the named stretch. The call
/// is named at the true junction, the microhomology disclosed (CIPOS), the partner from its first
/// base: never a PASS breakpoint 20 bases inside the partner homology.
#[test]
fn a_recut_seeds_named_call_is_at_the_junction_with_its_interval() {
    let (fx, o, _dir) = homology_case(1, &[37, 47, 57], &[32, 56, 80, 104], &[]);
    let true_wall = 200 + fx.a1;
    let rec = o
        .vcf
        .iter()
        .find(|l| {
            l.contains("KS_GENES=GENEA::GENEB")
                && l.starts_with("chr1\t")
                && l.contains("KS_GENE=GENEA")
        })
        .unwrap_or_else(|| panic!("no GENEA-end GENEA::GENEB record: {:?}", o.vcf));
    let f: Vec<&str> = rec.split('\t').collect();
    assert_eq!(f[1], (true_wall + 10).to_string(), "{rec}");
    assert!(
        f[4].contains(&format!("chr1:{}", 7_200 + X_OFF + 1 + 10)),
        "{rec}"
    );
    assert!(rec.contains("CIPOS=-10,0"), "{rec}");
}

/// With the copy of X far enough from the full named stretch, the re-cut seed's cluster is named
/// with its four molecules.
#[test]
fn a_recut_seeds_cluster_is_named_with_all_its_molecules() {
    let (_fx, o, _dir) = homology_case(1, &[37, 47, 57], &[15, 45, 80, 110], &[]);
    let tsv = &o.named;
    let x = geneb_row(tsv);
    assert_eq!(col(tsv, x, "verdict"), "named", "{tsv}");
    assert_eq!(col(tsv, x, "n_molecules"), "4", "{tsv}");
}

/// F5-4: two reads end at one homology position (one modal wall: a seed, but a walked tail under
/// k), one at another, one passes the homology. The modal seed's tail is too short to place, so
/// the re-cut seed is tried too; when that is too short as well (one molecule reaches past the
/// homology) the cluster is a `short_tail` row, never only a log counter (Mark, 2026-10-15).
#[test]
fn a_cluster_whose_modal_tail_is_too_short_tries_the_recut_seed_and_keeps_a_row() {
    let (_fx, o, _dir) = homology_case(1, &[37, 37, 47], &[], &[0, 5]);
    let tsv = &o.named;
    let row = tsv
        .lines()
        .skip(1)
        .find(|r| col(tsv, r, "gene") == "GENEA" && col(tsv, r, "verdict") == "short_tail")
        .unwrap_or_else(|| panic!("no GENEA short_tail row:\n{tsv}"));
    assert_eq!(col(tsv, row, "n_member_fragments"), "4", "{tsv}");
}

/// More evidence never removes a call (fix review, F5-3 note; Mark 2026-10-15: option A). Four
/// molecules (one past the homology, three ending inside it at three walls) are named at the
/// junction; a fifth ending at homology 37 shares the second read's wall, which becomes the modal
/// wall and seeds stage 1. The C6-012 wall span used to stop at that modal wall, leaving the
/// members walled beyond it (39, 49, 59) outside: 2 molecules, `lowsupport`. The span reaches the
/// farthest member wall on the seed's side for every seed, and the junction test decides each
/// record: all five count, and the call stands.
#[test]
fn another_molecule_never_removes_a_named_call() {
    let (fx, o4, _d4) = homology_case(1, &[37, 47, 57], &[32, 56, 80, 104], &[]);
    let x4 = geneb_row(&o4.named);
    assert_eq!(col(&o4.named, x4, "verdict"), "named", "{}", o4.named);
    let (_, o5, _d5) = homology_case(1, &[37, 37, 47, 57], &[32, 56, 80, 104], &[0, 5]);
    let tsv = &o5.named;
    let x5 = geneb_row(tsv);
    assert_eq!(col(tsv, x5, "verdict"), "named", "{tsv}");
    assert_eq!(col(tsv, x5, "n_molecules"), "5", "{tsv}");
    assert_eq!(
        col(tsv, x5, "gene_wall_pos"),
        (200 + fx.a1 + 10).to_string(),
        "{tsv}"
    );
}
