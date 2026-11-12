//! What the input held, as measured numbers, for qc.json (`census`, `gene_coverage`) and the run
//! record: how many records pass 1 read and why each was or was not a calling read, the calling
//! reads' modal length, the consensus family sizes, and per panel gene the calling reads, fragments
//! and raw fragments the index assigned to it.
//!
//! Kintsugi gives no adequacy verdict: these are measurements, and whoever runs it applies their
//! own thresholds (decision 5, 2026-11-04). No alignment is read: a read's gene is pass 1's k-mer
//! assignment (`pairs::assign_gene`), the same one calling uses, and the only flags read are the
//! ones that decide which records are calling reads (`read_policy`).
//!
//! Per gene the counts are reads, fragments and raw fragments, not molecules: Kintsugi's molecule
//! is a tag plus a contig-space footprint, pass 1 has no contig, and a tag alone is shared by many
//! of a gene's molecules (decision 5a, 2026-11-09). On UMI-consensus input a fragment is one
//! molecule; on non-consensus input that was not duplicate-marked, fragments overcount molecules.

use std::collections::{BTreeMap, HashMap};

use serde::Serialize;

use crate::read_policy::{ReadPolicy, ALIGNER_COPY, DUPLICATE};

/// QC-fail (0x200).
const QC_FAIL: u16 = 0x200;

/// Pass 1's per-task tallies, merged across scan tasks ([`ScanCensus::merge`]).
#[derive(Default, Debug)]
pub(crate) struct ScanCensus {
    calling_reads: u64,
    aligner_copy: u64,
    qc_fail: u64,
    duplicate: u64,
    /// Calling-read lengths (bases in `SEQ`) and how many reads had each.
    read_lengths: HashMap<usize, u64>,
    /// Family sizes of the source fragments (one per primary R1-or-unpaired record, the census
    /// `source_fragments` counts) and how many fragments had each.
    families: HashMap<u64, u64>,
    /// Calling reads pass 1 assigned to each gene (index gene number), under the read's winning
    /// gene only.
    gene_reads: HashMap<u32, u64>,
}

impl ScanCensus {
    /// One record pass 1 read: a calling read, or not one for the first reason it matches, in
    /// the order aligner copy (0x100 or 0x800), QC-fail (0x200), duplicate (0x400), so the four
    /// counts sum to the records read.
    pub(crate) fn note_record(&mut self, flags: u16, policy: ReadPolicy, seq_len: usize) {
        if policy.is_calling_read(flags) {
            self.calling_reads += 1;
            *self.read_lengths.entry(seq_len).or_default() += 1;
        } else if flags & ALIGNER_COPY != 0 {
            self.aligner_copy += 1;
        } else if flags & QC_FAIL != 0 {
            self.qc_fail += 1;
        } else {
            debug_assert!(flags & DUPLICATE != 0);
            self.duplicate += 1;
        }
    }

    /// One source fragment's family size (`scan::family_size`).
    pub(crate) fn note_family(&mut self, family: u64) {
        *self.families.entry(family).or_default() += 1;
    }

    /// One calling read the index assigned to `gene`.
    pub(crate) fn note_on_target(&mut self, gene: u32) {
        *self.gene_reads.entry(gene).or_default() += 1;
    }

    pub(crate) fn merge(&mut self, other: ScanCensus) {
        self.calling_reads += other.calling_reads;
        self.aligner_copy += other.aligner_copy;
        self.qc_fail += other.qc_fail;
        self.duplicate += other.duplicate;
        for (k, v) in other.read_lengths {
            *self.read_lengths.entry(k).or_default() += v;
        }
        for (k, v) in other.families {
            *self.families.entry(k).or_default() += v;
        }
        for (k, v) in other.gene_reads {
            *self.gene_reads.entry(k).or_default() += v;
        }
    }
}

/// Why records were not calling reads; each record in the first reason it matches.
#[derive(Serialize, Clone, Debug, PartialEq)]
pub(crate) struct NotCalling {
    aligner_copy: u64,
    qc_fail: u64,
    duplicate: u64,
}

/// The source fragments' consensus family sizes.
#[derive(Serialize, Clone, Debug, PartialEq)]
pub(crate) struct FamilySize {
    /// `source_raw_fragments / source_fragments`; null with no fragments.
    mean: Option<f64>,
    /// The median family size (the lower middle value for an even count); null with no fragments.
    median: Option<u64>,
    /// Fragments of family size 1. On input without family tags every fragment counts here.
    n_singletons: u64,
}

/// qc.json `census`.
#[derive(Serialize, Clone, Debug, PartialEq)]
pub(crate) struct Census {
    /// Every record pass 1 read.
    records: u64,
    /// Records that are calling reads under the run's read policy.
    calling_reads: u64,
    not_calling: NotCalling,
    /// Calling reads the index assigned to a panel gene.
    on_target_reads: u64,
    /// Primary R1-or-unpaired records, duplicates included.
    source_fragments: u64,
    /// The same, each weighted by its family size.
    source_raw_fragments: u64,
    /// The most common calling-read length; ties go to the shorter length. Null with no
    /// calling reads.
    modal_read_length: Option<usize>,
    umi_family_size: FamilySize,
    /// True when the input carries UMIs and duplicate-flagged records were skipped: UMI-consensus
    /// input that was duplicate-marked, which loses molecules to calling (the log warns).
    duplicate_flags_on_consensus: bool,
}

/// One panel gene's row of qc.json `gene_coverage`.
#[derive(Serialize, Clone, Debug, PartialEq)]
pub(crate) struct GeneCoverage {
    gene: String,
    /// Calling reads assigned to this gene, under each read's winning gene only.
    on_target_reads: u64,
    /// Distinct read names with at least one read assigned to this gene.
    on_target_fragments: u64,
    /// Those fragments, each weighted by its family size (the largest over its assigned reads),
    /// each read's family size capped at 65,535 (`scan::capped_family`).
    on_target_raw_fragments: u64,
}

/// The census and per-gene coverage, finished after pass 1.
#[derive(Serialize, Clone, Debug, PartialEq)]
pub(crate) struct Coverage {
    pub(crate) census: Census,
    pub(crate) gene_coverage: Vec<GeneCoverage>,
}

/// What the scan counted besides [`ScanCensus`], to finish the census.
pub(crate) struct ScanTotals {
    pub(crate) records: u64,
    pub(crate) on_target_reads: u64,
    pub(crate) source_fragments: u64,
    pub(crate) source_raw_fragments: u64,
    /// The input carries UMIs and duplicate-flagged records were skipped (`mod.rs`, the
    /// duplicate-marking warning's own condition).
    pub(crate) duplicate_flags_on_consensus: bool,
}

/// Finish the census after pass 1: the per-gene fragment counts come from the read-name map pass
/// 1 built (`hits` per read name, mates already reunited across scan tasks), and every gene in
/// the index gets a row, zeros included.
pub(crate) fn finish<'a>(
    census: &ScanCensus,
    totals: ScanTotals,
    hits: impl IntoIterator<Item = &'a Vec<super::ReadHit>>,
    gene_names: &[String],
) -> Coverage {
    let mut frags = vec![0u64; gene_names.len()];
    let mut raw = vec![0u64; gene_names.len()];
    let mut genes: BTreeMap<u32, u64> = BTreeMap::new();
    for reads in hits {
        genes.clear();
        for h in reads {
            let fam = genes.entry(h.gene_idx).or_insert(0);
            *fam = (*fam).max(h.family.max(1) as u64);
        }
        for (&g, &fam) in &genes {
            if let Some(f) = frags.get_mut(g as usize) {
                *f += 1;
                raw[g as usize] += fam;
            }
        }
    }
    let gene_coverage = gene_names
        .iter()
        .enumerate()
        .map(|(i, name)| GeneCoverage {
            gene: name.clone(),
            on_target_reads: census.gene_reads.get(&(i as u32)).copied().unwrap_or(0),
            on_target_fragments: frags[i],
            on_target_raw_fragments: raw[i],
        })
        .collect();
    let modal_read_length = census
        .read_lengths
        .iter()
        .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
        .map(|(&len, _)| len);
    let n_fragments: u64 = census.families.values().sum();
    let median = {
        let mut sizes: Vec<(&u64, &u64)> = census.families.iter().collect();
        sizes.sort();
        let target = n_fragments.div_ceil(2);
        let mut seen = 0;
        sizes.into_iter().find_map(|(&size, &n)| {
            seen += n;
            (seen >= target && n_fragments > 0).then_some(size)
        })
    };
    Coverage {
        census: Census {
            records: totals.records,
            calling_reads: census.calling_reads,
            not_calling: NotCalling {
                aligner_copy: census.aligner_copy,
                qc_fail: census.qc_fail,
                duplicate: census.duplicate,
            },
            on_target_reads: totals.on_target_reads,
            source_fragments: totals.source_fragments,
            source_raw_fragments: totals.source_raw_fragments,
            modal_read_length,
            umi_family_size: FamilySize {
                mean: (totals.source_fragments > 0)
                    .then(|| totals.source_raw_fragments as f64 / totals.source_fragments as f64),
                median,
                n_singletons: census.families.get(&1).copied().unwrap_or(0),
            },
            duplicate_flags_on_consensus: totals.duplicate_flags_on_consensus,
        },
        gene_coverage,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hit(gene: u32, family: u16) -> super::super::ReadHit {
        let mut h = super::super::ReadHit::for_kmer_hits(Vec::new());
        h.gene_idx = gene;
        h.family = family;
        h
    }

    /// Each record lands in exactly one class, in the first reason it matches, so the four
    /// counts sum to the records read; with `--keep-duplicate-flagged` a duplicate is a calling
    /// read.
    #[test]
    fn every_record_is_a_calling_read_or_has_one_reason_not_to_be() {
        let mut c = ScanCensus::default();
        let p = ReadPolicy::default();
        for flags in [0, 0x40, 0x100, 0x800 | 0x400, 0x200, 0x200 | 0x400, 0x400] {
            c.note_record(flags, p, 100);
        }
        assert_eq!(
            (c.calling_reads, c.aligner_copy, c.qc_fail, c.duplicate),
            (2, 2, 2, 1)
        );
        let mut k = ScanCensus::default();
        let keep = ReadPolicy {
            keep_duplicate_flagged: true,
        };
        k.note_record(0x400, keep, 100);
        assert_eq!((k.calling_reads, k.duplicate), (1, 0));
    }

    /// A fragment counts once per gene its reads were assigned to (a pair across two genes counts
    /// for both), weighted by its largest family size; every index gene has a row, zeros included.
    #[test]
    fn fragments_count_once_per_gene_and_every_gene_has_a_row() {
        let mut c = ScanCensus::default();
        for g in [0, 0, 1, 0] {
            c.note_on_target(g);
        }
        let reads = [
            vec![hit(0, 5), hit(1, 5)], // a pair across genes 0 and 1
            vec![hit(0, 1), hit(0, 3)], // both mates on gene 0
        ];
        let names = ["A".to_string(), "B".to_string(), "C".to_string()];
        let cov = finish(
            &c,
            ScanTotals {
                records: 4,
                on_target_reads: 4,
                source_fragments: 2,
                source_raw_fragments: 8,
                duplicate_flags_on_consensus: false,
            },
            reads.iter(),
            &names,
        );
        let row = |g: &str| {
            cov.gene_coverage
                .iter()
                .find(|r| r.gene == g)
                .unwrap()
                .clone()
        };
        assert_eq!(
            (
                row("A").on_target_reads,
                row("A").on_target_fragments,
                row("A").on_target_raw_fragments
            ),
            (3, 2, 8)
        );
        assert_eq!(
            (
                row("B").on_target_reads,
                row("B").on_target_fragments,
                row("B").on_target_raw_fragments
            ),
            (1, 1, 5)
        );
        assert_eq!(
            (
                row("C").on_target_reads,
                row("C").on_target_fragments,
                row("C").on_target_raw_fragments
            ),
            (0, 0, 0)
        );
    }

    /// A read's family size is stored capped at 65,535 (`u16::MAX`), so the per-gene raw fragment
    /// count weights a larger family as 65,535; sizes up to the cap are kept exactly.
    #[test]
    fn a_family_above_65535_is_stored_as_65535() {
        use super::super::scan::capped_family;
        assert_eq!(capped_family(1), 1);
        assert_eq!(capped_family(250), 250);
        assert_eq!(capped_family(65_535), 65_535);
        assert_eq!(capped_family(65_536), 65_535);
        assert_eq!(capped_family(10_000_000), 65_535);
        let mut c = ScanCensus::default();
        c.note_on_target(0);
        let reads = [vec![hit(0, capped_family(100_000))]];
        let cov = finish(
            &c,
            ScanTotals {
                records: 1,
                on_target_reads: 1,
                source_fragments: 1,
                source_raw_fragments: 100_000,
                duplicate_flags_on_consensus: false,
            },
            reads.iter(),
            &["A".to_string()],
        );
        assert_eq!(cov.gene_coverage[0].on_target_raw_fragments, 65_535);
        assert_eq!(
            cov.census.source_raw_fragments, 100_000,
            "the source census is not capped"
        );
    }

    /// Modal length breaks ties to the shorter length; the family median is the lower middle
    /// value; both are null on empty input.
    #[test]
    fn modal_length_and_family_median() {
        let mut c = ScanCensus::default();
        let p = ReadPolicy::default();
        for len in [150, 150, 100, 100, 90] {
            c.note_record(0, p, len);
        }
        for f in [1, 1, 3, 7] {
            c.note_family(f);
        }
        let totals = || ScanTotals {
            records: 5,
            on_target_reads: 0,
            source_fragments: 4,
            source_raw_fragments: 12,
            duplicate_flags_on_consensus: false,
        };
        let cov = finish(&c, totals(), std::iter::empty(), &[]);
        assert_eq!(cov.census.modal_read_length, Some(100));
        assert_eq!(cov.census.umi_family_size.median, Some(1));
        assert_eq!(cov.census.umi_family_size.n_singletons, 2);
        assert_eq!(cov.census.umi_family_size.mean, Some(3.0));
        let empty = finish(
            &ScanCensus::default(),
            ScanTotals {
                records: 0,
                on_target_reads: 0,
                source_fragments: 0,
                source_raw_fragments: 0,
                duplicate_flags_on_consensus: false,
            },
            std::iter::empty(),
            &[],
        );
        assert_eq!(empty.census.modal_read_length, None);
        assert_eq!(empty.census.umi_family_size.median, None);
        assert_eq!(empty.census.umi_family_size.mean, None);
    }
}
