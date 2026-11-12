//! Breakend molecule counts read each fragment's WHOLE footprint (audit 6 RPT-5).
//!
//! A bridge arm's and a named breakend's independent molecules are min(distinct footprints,
//! distinct tags), and a footprint is where the fragment sits relative to the junction. Taken
//! from the junction-carrying read alone, fixed-length reads that start within the copy window
//! (`DUP_WINDOW`, 2 bp) share one footprint whatever their mates say, so distinct molecules —
//! distinct tags, mates ending at distinct places — collapse into one. The pair path's
//! `ContigEvidence` takes the union of every read of the fragment that places; these counts now
//! do the same.
//!
//! The fixture: a bridged fusion GENEA -> S -> GENEB (S on another contig) and a named breakend
//! GENEC -> Y (Y in GENED, with a near copy elsewhere so it has no indexed k-mer). Each junction
//! is carried by eight molecules with eight distinct tags whose junction reads start within
//! 2 bp of each other; their mates end 9 (bridge) or 5 (named) bases apart. Arm A's mates lie on
//! the foreign side (in S), arm B's on the gene side (in GENEB), the named breakend's in its
//! partner (Y). Every read is written unmapped: nothing here comes from an alignment.
//!
//! Nothing in this file is specimen data: the genome is xorshift noise.

#[allow(dead_code)]
mod common;

use common::assert_fusions_success;
use std::path::Path;
use std::sync::OnceLock;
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
/// The bridging segment S on chr2.
const S_LEN: usize = 600;
const S_AT: usize = 5_000;
/// The named partner stretch Y inside GENED, and where its near copy sits on chr2.
const SEG: usize = 140;
const Y_OFF: usize = 1_500;
const Y_COPY_AT: usize = 12_000;
/// Molecules per junction, each with its own tag.
const N_MOL: usize = 8;
const READ_LEN: usize = 150;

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

/// One fragment: both reads as sequenced, one tag.
struct Fragment {
    name: String,
    umi: String,
    reads: [Vec<u8>; 2],
}

/// The junction read's gene bases for molecule `i`: 60, 61 or 62 — three starts, all within the
/// 2-base copy window of each other.
fn gene_bases(i: usize) -> usize {
    60 + i % 3
}

struct Outputs {
    _dir: TempDir,
    breakends: String,
    named: String,
    calls: String,
}

fn col<'a>(tsv: &'a str, row: &'a str, name: &str) -> &'a str {
    let i = tsv
        .lines()
        .next()
        .unwrap()
        .split('\t')
        .position(|h| h == name)
        .unwrap_or_else(|| panic!("no column {name}"));
    row.split('\t').nth(i).unwrap()
}

fn rows_where<'a>(tsv: &'a str, want: &[(&str, &str)]) -> Vec<&'a str> {
    tsv.lines()
        .skip(1)
        .filter(|row| want.iter().all(|(c, v)| col(tsv, row, c) == *v))
        .collect()
}

fn the_run() -> &'static Outputs {
    static RUN: OnceLock<Outputs> = OnceLock::new();
    RUN.get_or_init(|| {
        let dir = TempDir::new().unwrap();
        let d = dir.path();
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
        let (ga, gb, gc, gd) = (&genes[0], &genes[1], &genes[2], &genes[3]);
        let mut chr2 = gen_seq(323, 20_000);
        let s_seg = chr2[S_AT..S_AT + S_LEN].to_vec();
        let y = gd[Y_OFF..Y_OFF + SEG].to_vec();
        // A four-mismatch copy of Y: no indexed k-mer survives in it, and its tail still holds
        // at margin 3.
        let mut y_copy = y.clone();
        for p in [20usize, 45, 70, 95] {
            y_copy[p] = sub(y_copy[p]);
        }
        chr2[Y_COPY_AT..Y_COPY_AT + SEG].copy_from_slice(&y_copy);

        let fasta = d.join("ref.fa");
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
            std::fs::write(d.join("ref.fa.fai"), fai).unwrap();
        }
        let gtf = d.join("genes.gtf");
        let mut g = String::new();
        for (i, name) in ["GENEA", "GENEB", "GENEC", "GENED"].iter().enumerate() {
            g.push_str(&format!(
                "chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"{name}\";\n",
                starts[i] + 1,
                starts[i] + GENE_LEN
            ));
        }
        std::fs::write(&gtf, g).unwrap();

        let umis = ["AAC", "CAG", "GTA", "TTC", "ACG", "CGT", "GAT", "TGA"];
        let mut frags: Vec<Fragment> = Vec::new();
        let mut push = |tag: &str, i: usize, r1: Vec<u8>, r2: Vec<u8>| {
            frags.push(Fragment {
                name: format!("{tag}{i}"),
                umi: format!("{}+{}", umis[i], umis[(i + 3) % 8]),
                reads: [r1, r2],
            });
        };
        let a = wall_after(ga, &s_seg, 1_000..1_100);
        let b = wall_before(gb, &s_seg, 1_500..1_600);
        let c = wall_after(gc, &y, 1_000..1_100);
        for i in 0..N_MOL {
            let gl = gene_bases(i);
            let fl = READ_LEN - gl;
            // Arm A: GENEA then S's head; the fragment ends in S, 9 bases further per molecule.
            let end = 170 + 9 * i;
            push(
                "ba",
                i,
                [&ga[a - gl..a], &s_seg[..fl]].concat(),
                revcomp(&s_seg[end - READ_LEN..end]),
            );
            // Arm B: S's tail then GENEB; the fragment ends in GENEB, 9 bases further per
            // molecule (the mate is read off the gene side).
            let end = b + 170 + 9 * i;
            push(
                "bb",
                i,
                [&s_seg[S_LEN - fl..], &gb[b..b + gl]].concat(),
                revcomp(&gb[end - READ_LEN..end]),
            );
            // Named: GENEC then Y; a 60-base mate ends in Y, 5 bases further per molecule.
            let end = 100 + 5 * i;
            push(
                "ny",
                i,
                [&gc[c - gl..c], &y[..fl]].concat(),
                revcomp(&y[end - 60..end]),
            );
        }

        let bam = d.join("r.bam");
        {
            use rust_htslib::bam;
            use rust_htslib::bam::record::Aux;
            let mut header = bam::Header::new();
            for (name, len) in [("chr1", chr1.len()), ("chr2", chr2.len())] {
                let mut sq = bam::header::HeaderRecord::new(b"SQ");
                sq.push_tag(b"SN", name);
                sq.push_tag(b"LN", len as i64);
                header.push_record(&sq);
            }
            let mut w = bam::Writer::from_path(&bam, &header, bam::Format::Bam).unwrap();
            for f in &frags {
                for (seq, mate_flag) in [(&f.reads[0], 0x40u16), (&f.reads[1], 0x80)] {
                    let mut rec = bam::Record::new();
                    rec.set(f.name.as_bytes(), None, seq, &vec![35u8; seq.len()]);
                    rec.set_tid(-1);
                    rec.set_pos(-1);
                    rec.set_mtid(-1);
                    rec.set_mpos(-1);
                    rec.set_flags(0x1 | 0x4 | 0x8 | mate_flag);
                    rec.push_aux(b"RX", Aux::String(&f.umi)).unwrap();
                    w.write(&rec).unwrap();
                }
            }
        }

        let index = d.join("idx.duckdb");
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
        let filter = d.join("ref.duckdb");
        common::assert_kintsugi_success(&[
            "build-reference-kmers",
            "--fasta",
            fasta.to_str().unwrap(),
            "--output",
            filter.to_str().unwrap(),
            "--bits-per-kmer",
            "16",
        ]);
        let positions = d.join("ref.positions.duckdb");
        common::assert_kintsugi_success(&[
            "build-reference-positions",
            "--fasta",
            fasta.to_str().unwrap(),
            "--output",
            positions.to_str().unwrap(),
            "--sample-mod",
            "1",
        ]);

        let p = |n: &str| d.join(n);
        let out = |path: &Path| path.to_str().unwrap().to_string();
        let args: Vec<String> = vec![
            "--bam".into(),
            out(&bam),
            "--index".into(),
            out(&index),
            "--sample-id".into(),
            "S1".into(),
            "--output".into(),
            out(&p("o.parquet")),
            "--min-supporting-fragments".into(),
            "1".into(),
            "--reference-kmers".into(),
            out(&filter),
            "--reference-positions".into(),
            out(&positions),
            "--reference".into(),
            out(&fasta),
            "--tsv-output".into(),
            out(&p("o.calls.tsv")),
            "--fusion-breakends-output".into(),
            out(&p("o.breakends.tsv")),
            "--fusion-named-breakends-output".into(),
            out(&p("o.named.tsv")),
        ];
        assert_fusions_success(&args.iter().map(String::as_str).collect::<Vec<_>>());
        let read = |n: &str| std::fs::read_to_string(p(n)).unwrap();
        let o = Outputs {
            breakends: read("o.breakends.tsv"),
            named: read("o.named.tsv"),
            calls: read("o.calls.tsv"),
            _dir: dir,
        };
        // Diagnostic dump (`--nocapture`), so one failing assertion does not hide the others.
        for row in o.breakends.lines().skip(1) {
            eprintln!(
                "[breakend molecules] breakends TSV {} {} gene={} n_fragments={} n_molecules={} verdict={} bridge={}",
                col(&o.breakends, row, "row_type"),
                col(&o.breakends, row, "id"),
                col(&o.breakends, row, "gene"),
                col(&o.breakends, row, "n_fragments"),
                col(&o.breakends, row, "n_molecules"),
                col(&o.breakends, row, "verdict"),
                col(&o.breakends, row, "bridge_id"),
            );
        }
        for row in o.named.lines().skip(1) {
            eprintln!(
                "[breakend molecules] named TSV gene={} partner={} verdict={} n_molecules={} n_footprints={} n_umis={}",
                col(&o.named, row, "gene"),
                col(&o.named, row, "partner"),
                col(&o.named, row, "verdict"),
                col(&o.named, row, "n_molecules"),
                col(&o.named, row, "n_footprints"),
                col(&o.named, row, "n_umis"),
            );
        }
        o
    })
}

/// Each bridge arm counts its eight molecules — whether the mates lie on the foreign side
/// (arm A) or the gene side (arm B) — and the bridged call reports eight.
#[test]
fn a_bridge_arms_molecules_are_counted_over_whole_fragments() {
    let o = the_run();
    for gene in ["GENEA", "GENEB"] {
        let rows = rows_where(&o.breakends, &[("row_type", "breakend"), ("gene", gene)]);
        assert_eq!(rows.len(), 1, "one {gene} arm in the breakends TSV");
        assert_eq!(
            col(&o.breakends, rows[0], "n_molecules"),
            N_MOL.to_string(),
            "{gene} arm: {N_MOL} tags, {N_MOL} distinct fragments"
        );
    }
    let bridged = rows_where(&o.calls, &[("call_class", "bridged")]);
    assert_eq!(bridged.len(), 1, "the GENEA::GENEB bridged call");
    assert_eq!(
        col(&o.calls, bridged[0], "bridge_molecules"),
        N_MOL.to_string()
    );
}

/// The named breakend counts its eight molecules by their mates in the partner, and is named.
#[test]
fn a_named_breakends_molecules_are_counted_over_whole_fragments() {
    let o = the_run();
    let rows = rows_where(&o.named, &[("gene", "GENEC")]);
    assert_eq!(rows.len(), 1, "one GENEC tail in the named TSV");
    assert_eq!(col(&o.named, rows[0], "partner"), "GENED");
    assert_eq!(col(&o.named, rows[0], "n_molecules"), N_MOL.to_string());
    assert_eq!(col(&o.named, rows[0], "verdict"), "named");
    let named = rows_where(&o.calls, &[("call_class", "named_breakend")]);
    assert_eq!(named.len(), 1, "the GENEC::GENED named call");
    assert_eq!(
        col(&o.calls, named[0], "named_molecules"),
        N_MOL.to_string()
    );
}
