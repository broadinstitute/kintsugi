//! Audit 7 C7-005 (Mark: C, v0.1.29): the positions sidecar's stride can WITHHOLD a foreign-arm
//! placement, never move one.
//!
//! An arm places by its sampled genome-unique k-mers (three on one diagonal, 80% of those
//! seen), and the sidecar keeps one k-mer in `sample_mod`. So whether a short arm places depends
//! on which of its k-mers the stride kept: at stride 8 a 40-base arm can fall short of three hits
//! where stride 1 places it. That is a known limitation (docs/ALIGNMENT_FREE_BREAKENDS.md,
//! docs/CONFIGURATION.md), and the default stride is pinned (C7-005 a). What the stride must never do
//! is put an arm somewhere else: every sampled hit is a subset of stride 1's, and a placement
//! needs three of them on one diagonal. This file holds that on identical reads at strides 1, 4
//! and 8, for arms 40 to 80 bases long past the wall (the audit's range):
//!
//! - every arm placed at stride 4 or 8 sits where stride 1 places it: same chromosome, boundary,
//!   direction and untemplated bases;
//! - every bridged call at stride 4 or 8 is a bridged call at stride 1.
//!
//! The audit's stronger form, "the bridged call is identical at strides 1, 4 and 8", does not hold
//! while placement samples k-mers, and is not asserted: a short arm can lose its bridge at a
//! sparser stride. The runs' outcomes are printed (`--nocapture`) for the record.
//!
//! The bridged geometry of tests/bridge_untemplated.rs (GENEA -> S -> GENEB, S = chr2:5001-5600).
//! Nothing in this file is specimen data: the genome is xorshift noise.

#[allow(dead_code)]
mod common;

use common::assert_fusions_success;
use std::collections::BTreeSet;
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

const GENE_LEN: usize = 3_000;
const GAP: usize = 4_000;
const S_LEN: usize = 600;
const S_AT: usize = 5_000; // chr2 offset of S
const STRIDES: [u32; 3] = [1, 4, 8];
/// Foreign bases past the gene wall in every arm read.
const ARM_LENS: [usize; 5] = [40, 45, 50, 60, 80];

/// The genome, its index and filter, and one positions sidecar per stride, built once.
struct Reference {
    _dir: TempDir,
    fasta: PathBuf,
    index: PathBuf,
    filter: PathBuf,
    positions: Vec<(u32, PathBuf)>,
    chr1: Vec<u8>,
    chr2: Vec<u8>,
    genes: Vec<Vec<u8>>,
    starts: Vec<usize>,
}

fn reference() -> &'static Reference {
    static REF: OnceLock<Reference> = OnceLock::new();
    REF.get_or_init(|| {
        let dir = TempDir::new().unwrap();
        let genes: Vec<Vec<u8>> = [301u64, 303, 305, 307]
            .iter()
            .map(|&s| gen_seq(s, GENE_LEN))
            .collect();
        let mut chr1 = gen_seq(309, 200);
        let mut starts = Vec::new();
        for (i, g) in genes.iter().enumerate() {
            starts.push(chr1.len());
            chr1.extend_from_slice(g);
            chr1.extend(gen_seq(311 + 2 * i as u64, GAP));
        }
        let chr2 = gen_seq(323, 20_000);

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
        let positions = STRIDES
            .iter()
            .map(|&m| {
                let p = dir.path().join(format!("ref.positions.m{m}.duckdb"));
                common::assert_kintsugi_success(&[
                    "build-reference-positions",
                    "--fasta",
                    fasta.to_str().unwrap(),
                    "--output",
                    p.to_str().unwrap(),
                    "--sample-mod",
                    &m.to_string(),
                ]);
                (m, p)
            })
            .collect();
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

/// The reads of one bridge whose arms carry `arm_len` foreign bases past the wall: eight
/// molecules per arm, each its own tag and start (70..105 gene bases).
fn write_bam(dir: &Path, arm_len: usize) -> PathBuf {
    use rust_htslib::bam;
    use rust_htslib::bam::record::{Aux, Cigar, CigarString};
    let r = reference();
    let (ga, gb) = (&r.genes[0], &r.genes[1]);
    let s = &r.chr2[S_AT..S_AT + S_LEN];
    let a = wall_after(ga, s, 1_000..1_100);
    let b = wall_before(gb, s, 1_500..1_600);
    let umis = ["AAC", "CAG", "GTA", "TTC", "ACG", "CGT", "GAT", "TGA"];
    struct Read {
        name: String,
        umi: String,
        fwd: Vec<u8>,
        reverse: bool,
        /// (0-based position, gene-first?, gene bases).
        aln: (usize, bool, usize),
    }
    let mut reads: Vec<Read> = Vec::new();
    for (i, umi) in umis.iter().enumerate() {
        let gl = 70 + 5 * i;
        let tag = format!("{umi}+CCA");
        reads.push(Read {
            name: format!("ba{i}"),
            umi: tag.clone(),
            fwd: [&ga[a - gl..a], &s[..arm_len]].concat(),
            reverse: i % 2 == 1,
            aln: (r.starts[0] + a - gl, true, gl),
        });
        reads.push(Read {
            name: format!("bb{i}"),
            umi: tag,
            fwd: [&s[S_LEN - arm_len..], &gb[b..b + gl]].concat(),
            reverse: i % 2 == 0,
            aln: (r.starts[1] + b, false, gl),
        });
    }
    let bam = dir.join("r.bam");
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
    bam
}

/// An arm: (gene, gene wall position).
type Arm = (String, String);
/// Where it placed: (foreign chrom, boundary, extends, untemplated_len).
type Placement = (String, String, String, String);

/// What one run placed and bridged.
struct Run {
    placed: Vec<(Arm, Placement)>,
    /// Bridged PASS calls by gene pair.
    bridged: BTreeSet<(String, String)>,
}

fn col<'a>(header: &[&str], row: &[&'a str], name: &str) -> &'a str {
    let i = header
        .iter()
        .position(|h| *h == name)
        .unwrap_or_else(|| panic!("no column {name}"));
    row[i]
}

fn run(bam: &Path, positions: &Path, out: &Path) -> Run {
    let r = reference();
    let p = |name: &str| out.join(name);
    let (pq, calls, be) = (p("o.parquet"), p("o.tsv"), p("o.breakends.tsv"));
    let s = |x: &Path| x.to_str().unwrap().to_string();
    let args: Vec<String> = vec![
        "--bam".into(),
        s(bam),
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
        s(positions),
        "--reference".into(),
        s(&r.fasta),
        "--tsv-output".into(),
        s(&calls),
        "--fusion-breakends-output".into(),
        s(&be),
    ];
    {
        // The runs share one index, and a run holds a lock on it: one run at a time.
        static RUNS: std::sync::Mutex<()> = std::sync::Mutex::new(());
        let _one = RUNS.lock().unwrap_or_else(|e| e.into_inner());
        assert_fusions_success(&args.iter().map(String::as_str).collect::<Vec<_>>());
    }
    let be_tsv = std::fs::read_to_string(&be).unwrap();
    let mut lines = be_tsv.lines();
    let h: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let placed = lines
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|f| col(&h, f, "row_type") == "breakend" && col(&h, f, "foreign_chrom") != "NA")
        .map(|f| {
            (
                (
                    col(&h, &f, "gene").to_string(),
                    col(&h, &f, "gene_wall_pos").to_string(),
                ),
                (
                    col(&h, &f, "foreign_chrom").to_string(),
                    col(&h, &f, "foreign_boundary").to_string(),
                    col(&h, &f, "foreign_extends").to_string(),
                    col(&h, &f, "untemplated_len").to_string(),
                ),
            )
        })
        .collect();
    let calls_tsv = std::fs::read_to_string(&calls).unwrap();
    let mut lines = calls_tsv.lines();
    let h: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let bridged = lines
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|f| {
            col(&h, f, "filter") == "PASS"
                && col(&h, f, "call_classes")
                    .split(',')
                    .any(|c| c == "bridged")
        })
        .map(|f| {
            let (a, b) = (col(&h, &f, "gene_a"), col(&h, &f, "gene_b"));
            (a.min(b).to_string(), a.max(b).to_string())
        })
        .collect();
    Run { placed, bridged }
}

#[test]
fn the_stride_withholds_a_placement_and_never_moves_one() {
    let r = reference();
    for arm_len in ARM_LENS {
        let dir = TempDir::new().unwrap();
        let bam = write_bam(dir.path(), arm_len);
        let runs: Vec<(u32, Run)> = r
            .positions
            .iter()
            .map(|(m, p)| {
                let out = dir.path().join(format!("m{m}"));
                std::fs::create_dir_all(&out).unwrap();
                (*m, run(&bam, p, &out))
            })
            .collect();
        let (_, base) = &runs[0];
        // The fixture is a bridge: stride 1 keeps every unique k-mer, and places and chains it.
        assert!(
            !base.bridged.is_empty(),
            "arm {arm_len}: stride 1 must call the bridge"
        );
        for (m, run) in &runs {
            eprintln!(
                "arm {arm_len} stride {m}: {} placed arm(s), bridged {:?}",
                run.placed.len(),
                run.bridged
            );
            for (arm, at) in &run.placed {
                let at1 = base.placed.iter().find(|(a, _)| a == arm).map(|(_, x)| x);
                assert_eq!(
                    at1,
                    Some(at),
                    "arm {arm_len}, stride {m}: {arm:?} placed at {at:?}, stride 1 at {at1:?}"
                );
            }
            assert!(
                run.bridged.is_subset(&base.bridged),
                "arm {arm_len}, stride {m}: bridged {:?} beyond stride 1's {:?}",
                run.bridged,
                base.bridged
            );
        }
    }
}
