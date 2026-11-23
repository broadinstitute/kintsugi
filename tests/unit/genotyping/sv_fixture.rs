//! A synthetic genome with one panel gene carrying planted structural events, for the
//! `experimental sv` tests: reference, gene annotation, fusion index, reads and (optionally) the
//! reference k-mer filter, built in-process.

use super::fixture::*;
use crate::cli::{Cli, Command, ExperimentalCommand, SvArgs};
use clap::Parser;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

/// Bases of chromosome before the gene, and the gene's length.
pub const LEAD: usize = 2_000;
pub const GENE_LEN: usize = 4_000;
const READ: usize = 150;
/// Where the junction lies in an event's 400-base alternate window.
const JUNCTION: usize = 200;

#[derive(Clone)]
pub enum Ev {
    /// Duplicate gene bases `[s, s + l)`.
    Dup { s: usize, l: usize },
    /// Delete gene bases `[s, s + l)`.
    Del { s: usize, l: usize },
    /// Insert `seq` before gene base `s`.
    Ins { s: usize, seq: &'static str },
    /// Replace gene bases `[s, s + l)` with `seq`.
    Delins {
        s: usize,
        l: usize,
        seq: &'static str,
    },
}

#[derive(Clone)]
pub struct Spec {
    pub name: &'static str,
    pub ev: Ev,
    pub molecules: usize,
    /// Molecules whose read has an error at the first base of the junction's second segment.
    pub errors: usize,
    /// Keep the junction free of chance microhomology (off for a planted repeat).
    pub tweak: bool,
}

pub fn spec(name: &'static str, ev: Ev) -> Spec {
    Spec {
        name,
        ev,
        molecules: 20,
        errors: 0,
        tweak: true,
    }
}

impl Ev {
    /// The event's 1-based genomic `(a1, b1, ins_seq, sv_len)` as the caller reports it: `a1` the
    /// first base of the second segment, `b1` the last base of the first, both on the reference
    /// forward strand.
    pub fn expect(&self) -> (i64, i64, String, i64) {
        let gp = |i: usize| (LEAD + i) as i64;
        match self {
            Ev::Dup { s, l } => (gp(*s) + 1, gp(*s + *l - 1) + 1, String::new(), *l as i64),
            Ev::Del { s, l } => (gp(*s + *l) + 1, gp(*s - 1) + 1, String::new(), *l as i64),
            Ev::Ins { s, seq } => (
                gp(*s) + 1,
                gp(*s - 1) + 1,
                seq.to_string(),
                seq.len() as i64,
            ),
            Ev::Delins { s, l, seq } => {
                (gp(*s + *l) + 1, gp(*s - 1) + 1, seq.to_string(), *l as i64)
            }
        }
    }
}

pub struct SvFx {
    pub dir: PathBuf,
    pub fasta: PathBuf,
    pub index: PathBuf,
    pub filter: Option<PathBuf>,
    pub bam: PathBuf,
    pub gene: Vec<u8>,
    /// Number of records in the BAM.
    pub n_records: usize,
}

/// A UCSC `ncbiRefSeq` line (13 columns used) for GENEA on chr1, offsets in gene coordinates.
pub fn refseq_line(
    name: &str,
    chrom: &str,
    strand: char,
    cds: (usize, usize),
    exons: &[(usize, usize)],
    gene: &str,
) -> String {
    let starts: String = exons.iter().map(|e| format!("{},", LEAD + e.0)).collect();
    let ends: String = exons.iter().map(|e| format!("{},", LEAD + e.1)).collect();
    let (tx0, tx1) = (exons[0].0, exons[exons.len() - 1].1);
    format!(
		"0\t{name}\t{chrom}\t{strand}\t{}\t{}\t{}\t{}\t{}\t{starts}\t{ends}\t0\t{gene}\tcmpl\tcmpl\t0,\n",
		LEAD + tx0,
		LEAD + tx1,
		LEAD + cds.0,
		LEAD + cds.1,
		exons.len()
	)
}

fn parse_args(v: &[String]) -> Cli {
    Cli::try_parse_from(v).unwrap()
}

fn strs(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| s.to_string()).collect()
}

/// Build the fixture. `ref_reads` adds wild-type reads (the allele fraction's denominator),
/// `filter` the reference k-mer filter, `extra` any further records.
pub fn build(
    dir: &Path,
    specs: &[Spec],
    ref_reads: bool,
    filter: bool,
    shape: impl FnOnce(&mut [u8]),
    extra: impl FnOnce(&[u8]) -> Vec<Rec>,
) -> SvFx {
    let mut g = pseudo(GENE_LEN, 401);
    shape(&mut g);
    // Keep each event's junction free of chance microhomology, so its coordinates are exact.
    for sp in specs.iter().filter(|sp| sp.tweak) {
        match &sp.ev {
            Ev::Dup { s, l } | Ev::Del { s, l } => {
                if g[*s] == g[*s + *l] {
                    g[*s + *l] = other(g[*s + *l]);
                }
                if g[*s - 1] == g[*s + *l - 1] {
                    g[*s + *l - 1] = other(g[*s + *l - 1]);
                }
            }
            Ev::Ins { s, seq } => {
                let b = seq.as_bytes();
                if g[*s] == b[0] {
                    g[*s] = other(g[*s]);
                }
                if g[*s - 1] == b[b.len() - 1] {
                    g[*s - 1] = other(g[*s - 1]);
                }
            }
            Ev::Delins { s, l, seq } => {
                let b = seq.as_bytes();
                for i in [*s, *s + *l] {
                    if g[i] == b[0] {
                        g[i] = other(g[i]);
                    }
                }
                for i in [*s - 1, *s + *l - 1] {
                    if g[i] == b[b.len() - 1] {
                        g[i] = other(g[i]);
                    }
                }
            }
        }
    }
    finish(dir, g, specs, ref_reads, filter, extra)
}

/// Like [`build`], for a gene sequence the caller has already shaped.
pub fn finish(
    dir: &Path,
    g: Vec<u8>,
    specs: &[Spec],
    ref_reads: bool,
    filter: bool,
    extra: impl FnOnce(&[u8]) -> Vec<Rec>,
) -> SvFx {
    let chr1: Vec<u8> = [pseudo(LEAD, 403), g.clone(), pseudo(3_000, 405)].concat();
    let fasta = write_fasta(dir, "ref.fa", &[("chr1", &chr1)]);
    let gtf = dir.join("genes.gtf");
    std::fs::write(
        &gtf,
        format!(
            "chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"GENEA\";\n",
            LEAD + 1,
            LEAD + GENE_LEN
        ),
    )
    .unwrap();

    let mut recs: Vec<Rec> = Vec::new();
    let mut n = 0usize;
    let mut push = |recs: &mut Vec<Rec>, name: String, seq: &[u8]| {
        n += 1;
        let s = if n.is_multiple_of(2) {
            revcomp(seq)
        } else {
            seq.to_vec()
        };
        recs.push(Rec {
            qname: name,
            seq: s,
            flags: 0x4,
            hard_clip: 0,
        });
    };
    for (ei, sp) in specs.iter().enumerate() {
        let alt: Vec<u8> = match &sp.ev {
            Ev::Dup { s, l } => [&g[s + l - JUNCTION..s + l], &g[*s..s + JUNCTION]].concat(),
            Ev::Del { s, l } => [&g[s - JUNCTION..*s], &g[s + l..s + l + JUNCTION]].concat(),
            Ev::Ins { s, seq } => {
                [&g[s - JUNCTION..*s], seq.as_bytes(), &g[*s..s + JUNCTION]].concat()
            }
            Ev::Delins { s, l, seq } => [
                &g[s - JUNCTION..*s],
                seq.as_bytes(),
                &g[s + l..s + l + JUNCTION],
            ]
            .concat(),
        };
        for m in 0..sp.molecules {
            let start = JUNCTION - 120 + (m * 90 / sp.molecules.max(1));
            let mut read = alt[start..start + READ].to_vec();
            if m < sp.errors {
                // the junction's second segment begins at read offset JUNCTION - start (+ any insert)
                let ins = match &sp.ev {
                    Ev::Ins { seq, .. } | Ev::Delins { seq, .. } => seq.len(),
                    _ => 0,
                };
                let j = JUNCTION - start + ins;
                read[j] = other(read[j]);
            }
            push(&mut recs, format!("e{ei}_m{m}"), &read);
        }
    }
    if ref_reads {
        for (i, off) in [300usize, 800, 1_300, 1_800, 2_200, 2_900]
            .iter()
            .enumerate()
        {
            for m in 0..80 {
                let start = off + (m * 5) % 250 + i;
                push(&mut recs, format!("r{i}_m{m}"), &g[start..start + READ]);
            }
        }
    }
    recs.extend(extra(&g));
    let n_records = recs.len();
    let bam = write_bam(dir, "reads.bam", &recs);

    let index = dir.join("idx.duckdb");
    build_index(&fasta, &gtf, &index, 23);
    let filter = filter.then(|| {
        let f = dir.join("ref.kmers.duckdb");
        let cli = parse_args(&strs(&[
            "kintsugi",
            "build-reference-kmers",
            "--fasta",
            fasta.to_str().unwrap(),
            "--output",
            f.to_str().unwrap(),
            "--bits-per-kmer",
            "16",
        ]));
        match cli.command {
            Command::BuildReferenceKmers(a) => crate::reference_kmers::build(&a).unwrap(),
            _ => unreachable!(),
        }
        f
    });
    SvFx {
        dir: dir.to_path_buf(),
        fasta,
        index,
        filter,
        bam,
        gene: g,
        n_records,
    }
}

pub fn build_index(fasta: &Path, gtf: &Path, out: &Path, k: u32) {
    let cli = parse_args(&strs(&[
        "kintsugi",
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
        "--kmer-size",
        &k.to_string(),
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--max-genome-copies",
        "1",
        "--output",
        out.to_str().unwrap(),
    ]));
    match cli.command {
        Command::BuildFusionIndex(a) => crate::build_fusion_index::build_fusion_index(&a).unwrap(),
        _ => unreachable!(),
    }
}

/// `experimental sv` arguments for the fixture, plus `extra`.
pub fn sv_args(fx: &SvFx, annot: &Path, out: &Path, extra: &[&str]) -> SvArgs {
    let mut v = strs(&[
        "kintsugi",
        "experimental",
        "sv",
        "--bam",
        fx.bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--gene-annotation",
        annot.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        out.to_str().unwrap(),
    ]);
    if let Some(f) = &fx.filter {
        v.extend(strs(&["--reference-kmers", f.to_str().unwrap()]));
    }
    v.extend(strs(extra));
    match Cli::try_parse_from(v).unwrap().command {
        Command::Experimental(ExperimentalCommand::Sv(a)) => a,
        _ => unreachable!(),
    }
}

pub type Row = HashMap<String, String>;

/// Rows of an events TSV, with the leading `#` line kept apart.
pub fn read_events(path: &Path) -> (String, Vec<Row>) {
    let (comments, rows) = read_tsv(path);
    (comments.into_iter().next().unwrap_or_default(), rows)
}

/// The row whose coordinates and inserted bases are `want`'s.
pub fn find<'a>(rows: &'a [Row], want: &(i64, i64, String, i64)) -> Option<&'a Row> {
    rows.iter().find(|r| {
        r["a1"] == want.0.to_string() && r["b1"] == want.1.to_string() && r["ins_seq"] == want.2
    })
}
