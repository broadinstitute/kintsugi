//! Transcript annotation of an event: one transcript per gene, exon numbers, coding bases,
//! frame, c. coordinates and effect.
//!
//! One transcript per gene: the NM_ on the gene's own chromosome with the most coding bases,
//! ties to the lower accession number. Coordinates are 1-based inclusive throughout. The strings
//! are those of W5's prototype (W5-compatible mode): `cdot` is not yet HGVS (no 3' rule) and
//! `frame` counts duplicated coding bases only, not inserted ones.

use std::collections::HashMap;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{Context, Result};

#[derive(Clone, Debug)]
struct Tx {
    name: String,
    minus: bool,
    cs: i64,
    ce: i64,
    exons: Vec<(i64, i64)>,
    key: (i64, i64),
}

/// What happened to the annotated segment.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Kind {
    Dup,
    Del,
    Ins,
    Complex,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct Annotation {
    pub tx: String,
    pub exons: String,
    pub region: String,
    pub coding_bp: i64,
    pub frame: String,
    pub cdot: String,
    pub effect: String,
}

pub(crate) struct Transcripts {
    by_gene: HashMap<String, Tx>,
}

impl Transcripts {
    /// Read a UCSC `ncbiRefSeq` table (gzipped or plain) for the given genes, each on its chromosome.
    pub(crate) fn load(path: &Path, gene_chrom: &HashMap<String, String>) -> Result<Self> {
        let f = std::fs::File::open(path)
            .with_context(|| format!("cannot open gene annotation {}", path.display()))?;
        let r: Box<dyn BufRead> = if path.extension().is_some_and(|e| e == "gz") {
            Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(f)))
        } else {
            Box::new(BufReader::new(f))
        };
        let mut by_gene: HashMap<String, Tx> = HashMap::new();
        for line in r.lines() {
            let line = line?;
            let c: Vec<&str> = line.split('\t').collect();
            if c.len() < 13 {
                continue;
            }
            let g = c[12];
            let Some(chrom) = gene_chrom.get(g) else {
                continue;
            };
            if !c[1].starts_with("NM_") || c[2] != chrom {
                continue;
            }
            let num = |s: &str| s.parse::<i64>().unwrap_or(0);
            let starts: Vec<i64> = c[9].trim_end_matches(',').split(',').map(num).collect();
            let ends: Vec<i64> = c[10].trim_end_matches(',').split(',').map(num).collect();
            let exons: Vec<(i64, i64)> =
                starts.iter().zip(&ends).map(|(s, e)| (s + 1, *e)).collect();
            let (cs, ce) = (num(c[6]) + 1, num(c[7]));
            let cod: i64 = exons
                .iter()
                .map(|&(s, e)| (e.min(ce) - s.max(cs) + 1).max(0))
                .sum();
            let acc = c[1][3..]
                .split('.')
                .next()
                .unwrap_or("0")
                .parse::<i64>()
                .unwrap_or(0);
            let key = (cod, -acc);
            if by_gene.get(g).is_none_or(|t| key > t.key) {
                by_gene.insert(
                    g.to_string(),
                    Tx {
                        name: c[1].to_string(),
                        minus: c[3] == "-",
                        cs,
                        ce,
                        exons,
                        key,
                    },
                );
            }
        }
        Ok(Transcripts { by_gene })
    }

    /// c. position (1-based, CDS) of genomic coding position `p`.
    fn cpos(t: &Tx, p: i64) -> Option<i64> {
        let mut n = 0;
        let order: Vec<(i64, i64)> = if t.minus {
            t.exons.iter().rev().copied().collect()
        } else {
            t.exons.clone()
        };
        for (s, e) in order {
            let (lo, hi) = (s.max(t.cs), e.min(t.ce));
            if lo > hi {
                continue;
            }
            if lo <= p && p <= hi {
                return Some(n + if t.minus { hi - p + 1 } else { p - lo + 1 });
            }
            n += hi - lo + 1;
        }
        None
    }

    /// Annotate an event. `kind` says what happened to the segment `a..=b` (1-based): it was
    /// duplicated, deleted, or (for an insertion) `a`, `b` are the two bases the insertion sits
    /// between. `ins_len` counts non-templated bases. `compat` keeps W5's duplication wording
    /// and frame (duplicated coding bases only).
    pub(crate) fn annotate(
        &self,
        gene: &str,
        kind: Kind,
        a: i64,
        b: i64,
        ins_len: i64,
        compat: bool,
    ) -> Annotation {
        let Some(t) = self.by_gene.get(gene) else {
            return Annotation {
                region: "no transcript".into(),
                ..Default::default()
            };
        };
        if kind == Kind::Ins {
            return Self::annotate_insertion(t, a, b, ins_len);
        }
        let n = t.exons.len();
        let num = |i: usize| if t.minus { n - i } else { i + 1 };
        let mut hit: Vec<usize> = t
            .exons
            .iter()
            .enumerate()
            .filter(|(_, &(s, e))| s <= b && e >= a)
            .map(|(i, _)| num(i))
            .collect();
        hit.sort_unstable();
        let (cs, ce) = (t.cs, t.ce);
        let coding: Vec<i64> = t
            .exons
            .iter()
            .flat_map(|&(s, e)| s.max(a).max(cs)..=e.min(b).min(ce))
            .collect();
        let stop = if t.minus { (cs, cs + 2) } else { (ce - 2, ce) };
        let start = if t.minus { (ce - 2, ce) } else { (cs, cs + 2) };
        let has_stop = a <= stop.0 && stop.1 <= b;
        let has_start = a <= start.0 && start.1 <= b;
        let exonic_bp: i64 = t
            .exons
            .iter()
            .map(|&(s, e)| (e.min(b) - s.max(a) + 1).max(0))
            .sum();
        let intronic_bp = (b - a + 1) - exonic_bp;
        let exons = match (hit.first(), hit.last()) {
            (Some(f), Some(l)) if hit.len() > 1 => format!("exon {f}-{l}"),
            (Some(f), _) => format!("exon {f}"),
            _ => "intron".into(),
        };
        let region = if hit.is_empty() {
            "intronic"
        } else if coding.is_empty() {
            "UTR"
        } else if intronic_bp == 0 && hit.len() == 1 {
            "exonic"
        } else {
            "exon+intron"
        };
        let mut cc: Vec<i64> = coding.iter().filter_map(|&p| Self::cpos(t, p)).collect();
        cc.sort_unstable();
        let span = |cc: &[i64]| (cc[0], cc[cc.len() - 1]);
        let nc = coding.len() as i64;
        // Net change of coding length: what decides the frame. W5 counted the duplicated coding
        // bases only; inserted bases change the frame too.
        let net = match (kind, compat) {
            (Kind::Dup, true) => nc,
            (Kind::Dup, false) => nc + if nc > 0 { ins_len } else { 0 },
            (Kind::Del, _) => nc,
            (Kind::Complex, _) => (nc - if nc > 0 { ins_len } else { 0 }).abs(),
            (Kind::Ins, _) => ins_len,
        };
        let frame_word = if net % 3 == 0 {
            "in-frame"
        } else {
            "frameshift"
        };
        let (verb, noun, op) = match kind {
            Kind::Dup => ("duplicates", "duplication", "dup"),
            Kind::Del => ("deletes", "deletion", "del"),
            _ => ("deletes", "deletion-insertion", "delins"),
        };
        let cdot = if !cc.is_empty() && region == "exonic" && !has_stop && !has_start {
            let (x, y) = span(&cc);
            format!("c.{x}_{y}{op}")
        } else if !cc.is_empty() {
            let (x, y) = span(&cc);
            format!("c.{x}_{y} (coding part)")
        } else {
            String::new()
        };
        let effect = if has_stop {
            match kind {
                Kind::Dup => "segment contains the stop codon: the first copy keeps the normal stop; protein unchanged, 3'UTR lengthened".to_string(),
                _ => "removes the stop codon".to_string(),
            }
        } else if has_start {
            match kind {
                Kind::Dup => "segment contains the start codon".to_string(),
                _ => "removes the start codon".to_string(),
            }
        } else if region == "exonic" {
            let p = if cc.is_empty() {
                String::new()
            } else {
                let (x, y) = span(&cc);
                format!(", p.~{}-{}", (x - 1) / 3 + 1, (y - 1) / 3 + 1)
            };
            format!("{frame_word} coding {noun}, {nc} bp{p}")
        } else if region == "exon+intron" && nc > 0 {
            format!(
                "{verb} {nc} coding bp with intronic sequence (splice-level effect; not predictable from DNA)"
            )
        } else {
            region.to_string()
        };
        Annotation {
            tx: t.name.clone(),
            exons,
            region: region.into(),
            coding_bp: nc,
            frame: if nc > 0 {
                frame_word.into()
            } else {
                String::new()
            },
            cdot,
            effect,
        }
    }

    /// An insertion between bases `b` and `a` (`a = b + 1`): exonic when both flanking bases lie
    /// in one exon, coding when both lie in the CDS.
    fn annotate_insertion(t: &Tx, b: i64, a: i64, ins_len: i64) -> Annotation {
        let n = t.exons.len();
        let num = |i: usize| if t.minus { n - i } else { i + 1 };
        let within = t.exons.iter().position(|&(s, e)| s <= b && a <= e);
        let coding = within.is_some() && t.cs <= b && a <= t.ce;
        let region = match (within, coding) {
            (None, _) => {
                if t.exons
                    .iter()
                    .any(|&(s, e)| (s <= b && b <= e) || (s <= a && a <= e))
                {
                    "exon+intron"
                } else {
                    "intronic"
                }
            }
            (Some(_), false) => "UTR",
            (Some(_), true) => "exonic",
        };
        let exons = match within {
            Some(i) => format!("exon {}", num(i)),
            None => "intron".into(),
        };
        let frame_word = if ins_len % 3 == 0 {
            "in-frame"
        } else {
            "frameshift"
        };
        let (cdot, effect, frame, coding_bp) = if coding {
            let (x, y) = (Self::cpos(t, b), Self::cpos(t, a));
            let cd = match (x, y) {
                (Some(x), Some(y)) => format!("c.{}_{}ins", x.min(y), x.max(y)),
                _ => String::new(),
            };
            let p = x
                .map(|x| format!(", p.~{}", (x - 1) / 3 + 1))
                .unwrap_or_default();
            (
                cd,
                format!("{frame_word} coding insertion, {ins_len} bp{p}"),
                frame_word.to_string(),
                ins_len,
            )
        } else {
            (String::new(), region.to_string(), String::new(), 0)
        };
        Annotation {
            tx: t.name.clone(),
            exons,
            region: region.into(),
            coding_bp,
            frame,
            cdot,
            effect,
        }
    }
}
