//! The breakpoint layer: accumulating per-fusion spanning/single-gene read evidence during
//! the second BAM pass (`BreakpointAccumulator`, `seed_breakpoint_accumulators`,
//! `accumulate_breakpoint_record`) and reducing it to consensus breakpoint statistics
//! (`BreakpointStats`, `compute_breakpoint_stats`) that drive the breakpoints TSV, the junction
//! TSV's modal counts, the VAF estimator and the HTML report's pileup. No verdict reads them:
//! the `--max-breakpoint-std` / `--min-breakpoint-concentration` / `--min-breakpoint-distance`
//! filters they once fed were removed. The outputs it drives are specified in docs/OUTPUTS.md
//! ("Breakpoints TSV", "Junction calls TSV", "HTML report").

use std::collections::HashMap;

use rust_htslib::bam;

use crate::fusion_index::FusionIndex;
use crate::fusions::ReadHit;

// ─── Breakpoint accumulation types ───────────────────────────────────────────

#[derive(Clone)]
pub(crate) struct SpanningReadData {
    /// QNAME — the molecule identity of this record.
    ///
    /// Nothing in the reduction reads it any more: a record is routed to the contig it
    /// claims while the scan is still running, so by the time an accumulator is reduced,
    /// every read in it already belongs there. It is kept because it is the only thing
    /// that distinguishes a MOLECULE from a RECORD — both mates of a pair land here
    /// separately — and the per-contig `supporting_fragments` count needs that distinction.
    #[allow(dead_code)]
    name: String,
    chrom: String,
    /// This read's reference-coordinate vote for each side's breakpoint, already converted
    /// out of SEQ-offset space by [`read_offset_to_ref`] while the record's CIGAR was still
    /// in hand. `None` when the relevant k-mer block lies in a soft clip or insertion, whose
    /// bases the aligner never placed — such a read simply casts no vote for that side
    /// rather than voting its own alignment start plus a meaningless offset.
    ref_a: Option<i64>,
    ref_b: Option<i64>,
    // Whether this side's k-mer hits fall entirely within the record's CIGAR-matched
    // span (as opposed to a soft-clipped tail). `pos + offset` only yields a real
    // genomic coordinate for matched bases — a soft-clipped tail's bases were never
    // placed by the aligner, so `pos` (the record's own alignment start) has no
    // relationship to wherever that tail's true locus actually is. This mostly matters
    // when gene_a and gene_b share a chromosome: `sd.chrom == chrom_a` and
    // `sd.chrom == chrom_b` are then the same test, so without this flag a read whose
    // clipped tail happens to carry the *other* gene's k-mers would vote a bogus
    // position for that gene's breakpoint (its own locus, offset by the clip length)
    // instead of being excluded the way a chromosome mismatch would exclude it for an
    // inter-chromosomal fusion.
    a_matched: bool,
    b_matched: bool,
}

/// Length of the leading/trailing soft-clip in a CIGAR, in read-coordinate bases (0 if
/// the record isn't clipped on that side). Hard-clipped bases are never counted here —
/// they're absent from `record.seq()` entirely, so read-offset k-mer positions (which
/// are indices into `record.seq()`) never point at them in the first place.
fn cigar_clip_bounds(cigar: &bam::record::CigarStringView) -> (usize, usize) {
    let leading = match cigar.first() {
        Some(bam::record::Cigar::SoftClip(n)) => *n as usize,
        _ => 0,
    };
    let trailing = match cigar.last() {
        Some(bam::record::Cigar::SoftClip(n)) => *n as usize,
        _ => 0,
    };
    (leading, trailing)
}

/// Map a 0-based offset into the record's stored SEQ to its 0-based reference coordinate.
///
/// These two are NOT the same space, which is the whole reason this function exists.
/// `ReadHit` k-mer offsets (`kmer_pos_in_read`) index the full `record.seq()`, soft-clipped
/// bases included, because that is the buffer `assign_gene` scans. `record.pos()` is the
/// reference coordinate of the first *aligned* base — SEQ offset `clip_start`, not offset 0.
/// A bare `pos + offset` is therefore only correct for the accident of an unclipped read, and
/// junction reads are precisely the clipped ones: BWA places one partner and soft-clips the
/// other, so the retained partner's k-mer block sits behind a clip whose length is the *other*
/// partner's contribution to that read. Since shearing varies that length read to read, the
/// error is not a constant offset — it displaces the median AND inflates `bp_*_std`.
///
/// Returns `None` when `offset` lands inside a soft clip or an insertion: those bases were
/// never placed on the reference, so no reference coordinate exists for them. Callers drop
/// the estimate rather than inventing one.
///
/// An offset one past the last base of an aligned block maps to the reference coordinate one
/// past that block — the half-open junction boundary the `last_* + k` estimates want. A strict
/// interior match always wins over that boundary reading, so an offset that opens the next
/// aligned block resolves to the block's start (which matters across a deletion, where the two
/// readings differ by the deleted length).
fn read_offset_to_ref(
    cigar: &bam::record::CigarStringView,
    pos: i64,
    offset: usize,
) -> Option<i64> {
    use bam::record::Cigar;
    let mut read_i: usize = 0;
    let mut ref_i: i64 = pos;
    let mut boundary: Option<i64> = None;
    for op in cigar.iter() {
        let len = op.len() as usize;
        match op {
            Cigar::Match(_) | Cigar::Equal(_) | Cigar::Diff(_) => {
                if offset >= read_i && offset < read_i + len {
                    return Some(ref_i + (offset - read_i) as i64);
                }
                if offset == read_i + len {
                    boundary = Some(ref_i + len as i64);
                }
                read_i += len;
                ref_i += len as i64;
            }
            Cigar::Ins(_) | Cigar::SoftClip(_) => {
                // `offset == read_i` is the one-past-end boundary of the preceding aligned
                // block, already recorded above; only offsets strictly inside are unplaced.
                if offset > read_i && offset < read_i + len {
                    return None;
                }
                read_i += len;
            }
            Cigar::Del(_) | Cigar::RefSkip(_) => ref_i += len as i64,
            Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
    boundary
}

/// Positional data for a single-gene read approaching the fusion junction.
///
/// A read whose k-mers matched only one fusion partner — a concordant-pair mate.
/// Used as a breakpoint-estimation fallback when spanning reads are too sparse
/// (e.g. the breakpoint falls inside a repeat that is absent from the k-mer index,
/// so no single read can carry k-mers from both partners across the gap).
///
/// The junction-facing *alignment* edge estimates where this gene's sequence meets
/// the partner. We use the aligner's reference coordinates rather than k-mer offsets
/// because the aligner places the read through the repeat using its full sequence,
/// whereas the last/first matched k-mer stops at the edge of the indexed region and
/// scatters with where k-mers happen to fall in each read.
///   - gene-A reads: the alignment END   (gene-A sequence stops here)
///   - gene-B reads: the alignment START (gene-B sequence begins here)
#[derive(Clone)]
struct SingleGeneReadData {
    chrom: String,
    aln_start: i64, // 0-based reference start
    aln_end: i64,   // 0-based exclusive reference end
}

pub(crate) struct BreakpointAccumulator {
    gene_a_idx: u32,
    gene_b_idx: u32,
    gene_a_chrom_votes: HashMap<String, u32>,
    gene_b_chrom_votes: HashMap<String, u32>,
    spanning_reads: Vec<SpanningReadData>,
    /// Single-gene gene-A reads: used as concordant-pair fallback when there
    /// are too few spanning reads to satisfy the chimera filter (e.g. when the
    /// breakpoint falls inside a repetitive element that is absent from the
    /// k-mer index).
    gene_a_single_reads: Vec<SingleGeneReadData>,
    /// Single-gene gene-B reads (see gene_a_single_reads).
    gene_b_single_reads: Vec<SingleGeneReadData>,
}

impl BreakpointAccumulator {
    /// Fold another accumulator for the same fusion label into this one. Vectors are
    /// concatenated and chromosome votes summed; `compute_breakpoint_stats` consumes the
    /// merged multisets via medians and counts, which do not depend on the order, and a
    /// floating-point standard deviation (`bp_*_std`), which can, in its last bits, when summed
    /// in shard order (audit 7 C7-093). No output and no verdict reads `bp_*_std` (only unit
    /// tests do, since its filter was removed), so no output depends on the shard order.
    pub(crate) fn merge(&mut self, other: BreakpointAccumulator) {
        self.spanning_reads.extend(other.spanning_reads);
        self.gene_a_single_reads.extend(other.gene_a_single_reads);
        self.gene_b_single_reads.extend(other.gene_b_single_reads);
        for (chrom, n) in other.gene_a_chrom_votes {
            *self.gene_a_chrom_votes.entry(chrom).or_insert(0) += n;
        }
        for (chrom, n) in other.gene_b_chrom_votes {
            *self.gene_b_chrom_votes.entry(chrom).or_insert(0) += n;
        }
    }
}

/// Which contig each read-pair claims: per fusion label, one spanning-molecule set per
/// junction, in `JunctionCall` order (index 0 = dominant isoform).
///
/// This IS the ownership rule — a read-pair owns a contig only if it spans that contig's
/// junction. Membership is decided by `fusion_junctions::spanning_names`, which tests the
/// read's MATCHED k-mer footprint against the contig, so it is independent of where the
/// breakpoint sits. That independence is the whole point: the statistics computed over a
/// claimed set are no longer selected by the quantity they go on to measure.
///
/// An empty vec (or an absent label) means the pair produced no A->B contig. Nothing can
/// be claimed, so its evidence is pooled into a single accumulator — that pair still
/// deserves a verdict, and pooling is exactly the pre-contig-first behaviour.
pub(crate) type ClaimMap = HashMap<String, Vec<std::collections::HashSet<String>>>;

/// How many accumulators a label needs: one per junction, or one pooled when it has none.
fn n_slots(claims: &ClaimMap, label: &str) -> usize {
    claims.get(label).map(|v| v.len()).unwrap_or(0).max(1)
}

/// Seed one `BreakpointAccumulator` per (fusion label, junction) so every region task (and
/// the merge target) shares the same keys and gene-index assignments.
pub(crate) fn seed_breakpoint_accumulators(
    fusion_label: &HashMap<(u32, u32), String>,
    claims: &ClaimMap,
) -> HashMap<(String, usize), BreakpointAccumulator> {
    let mut map: HashMap<(String, usize), BreakpointAccumulator> = HashMap::new();
    for (&(ga, gb), label) in fusion_label {
        for ji in 0..n_slots(claims, label) {
            map.insert(
                (label.clone(), ji),
                BreakpointAccumulator {
                    gene_a_idx: ga,
                    gene_b_idx: gb,
                    gene_a_chrom_votes: HashMap::new(),
                    gene_b_chrom_votes: HashMap::new(),
                    spanning_reads: Vec::new(),
                    gene_a_single_reads: Vec::new(),
                    gene_b_single_reads: Vec::new(),
                },
            );
        }
    }
    map
}

/// Fold one detail-pass record into the breakpoint accumulators. Shared by the serial
/// and parallel detail drivers so their breakpoint output cannot diverge. The caller
/// has already filtered by fusion-qname membership and the calling-read gate (`read_policy`;
/// there is no MAPQ gate), and produced `rh` via `assign_gene(.., collect_detail = true)`.
pub(crate) fn accumulate_breakpoint_record(
    acc_map: &mut HashMap<(String, usize), BreakpointAccumulator>,
    claims: &ClaimMap,
    fusion_label_str: &str,
    record: &bam::Record,
    rh: &ReadHit,
    target_names: &[String],
    k: usize,
) {
    // Gene indices are fixed per label at seeding time, so any of its slots answers this.
    // Absent label = not a passing fusion; nothing to accumulate.
    let Some((gene_a_idx, gene_b_idx)) = acc_map
        .get(&(fusion_label_str.to_string(), 0))
        .map(|a| (a.gene_a_idx, a.gene_b_idx))
    else {
        return;
    };
    let n = n_slots(claims, fusion_label_str);
    let tid = record.tid();
    let chrom_str: &str = if tid >= 0 {
        target_names
            .get(tid as usize)
            .map(|s| s.as_str())
            .unwrap_or("*")
    } else {
        "*"
    };
    // 0-based alignment start. Every breakpoint estimate below — spanning-read and
    // single-gene alike — is expressed in this one origin; see `SpanningReadData::pos`.
    let aln_start = record.pos();

    // Partition k-mer hit positions by gene.
    let mut a_positions: Vec<usize> = Vec::new();
    let mut b_positions: Vec<usize> = Vec::new();
    for &(_, gene_idx, kmer_pos_in_read) in &rh.kmer_hits {
        if gene_idx == gene_a_idx {
            a_positions.push(kmer_pos_in_read);
        } else if gene_idx == gene_b_idx {
            b_positions.push(kmer_pos_in_read);
        }
    }

    // Which of this label's contigs this molecule CLAIMS. A pair with no A->B contig has
    // a single pooled slot that claims everything, so it still gets a verdict.
    let qname = std::str::from_utf8(record.qname()).unwrap_or("");
    let claimed: Vec<usize> = match claims.get(fusion_label_str) {
        Some(js) if !js.is_empty() => (0..js.len()).filter(|&ji| js[ji].contains(qname)).collect(),
        _ => vec![0],
    };
    // Every slot of the label. Used for evidence that is a property of the GENE rather
    // than of one junction — see the chromosome votes below.
    let all_targets: Vec<usize> = (0..n).collect();

    // THE OWNERSHIP RULE. One rule for both kinds of record: a record contributes to a
    // contig exactly when its MOLECULE claims that contig.
    //
    // The claim is per-molecule, not per-record, because `spanning_names` unions a
    // molecule's matched k-mer footprint across both its reads before testing it against
    // the junction. A concordant pair with one mate in each gene therefore claims the
    // contig even though NEITHER read carries both genes' k-mers on its own — which is the
    // DUX4 shape exactly: a breakpoint buried in a repeat that no single read can cross.
    // `strong_concordant_support()` keeps working for those, because the molecules it
    // depends on are genuine owners under this rule.
    //
    // What is gone is the circularity, and it is gone structurally: a mate is admitted by
    // its molecule's k-mer membership, never by how near its estimate sits to the
    // breakpoint that estimate is about to measure. The version this replaces assigned each
    // mate to whichever junction's breakpoint it sat NEAREST and then measured the spread
    // of those mates about that same breakpoint — select by nearness to X, measure
    // dispersion about X, and the dispersion is small by construction.
    //
    // A mate whose molecule claims nothing is an orphan and contributes nowhere.

    let mut fold = |targets: &[usize], f: &mut dyn FnMut(&mut BreakpointAccumulator)| {
        for &ji in targets {
            if let Some(acc) = acc_map.get_mut(&(fusion_label_str.to_string(), ji)) {
                f(acc);
            }
        }
    };

    if chrom_str == "*" {
        // Unmapped: skip for chromosome votes and breakpoint estimates.
    } else if !a_positions.is_empty() && b_positions.is_empty() {
        // A gene's chromosome is a fixed annotation, not a junction-level observation —
        // `compute_breakpoint_stats` only consults these votes when the index has no
        // annotated chromosome for the gene. Like `chimera_hub` they are genuinely
        // gene-level, so every slot of the label sees every vote. Partitioning them
        // would make a minor isoform's chromosome depend on how many reads happened to
        // claim it.
        fold(&all_targets, &mut |acc| {
            *acc.gene_a_chrom_votes
                .entry(chrom_str.to_string())
                .or_insert(0) += 1;
        });
        // Contributes to the contigs its MOLECULE claims — see the ownership rule above.
        // (Supplementary records never get here: `read_policy` drops them at input.)
        fold(&claimed, &mut |acc| {
            acc.gene_a_single_reads.push(SingleGeneReadData {
                chrom: chrom_str.to_string(),
                aln_start,
                aln_end: record.cigar().end_pos(),
            });
        });
    } else if a_positions.is_empty() && !b_positions.is_empty() {
        fold(&all_targets, &mut |acc| {
            *acc.gene_b_chrom_votes
                .entry(chrom_str.to_string())
                .or_insert(0) += 1;
        });
        fold(&claimed, &mut |acc| {
            acc.gene_b_single_reads.push(SingleGeneReadData {
                chrom: chrom_str.to_string(),
                aln_start,
                aln_end: record.cigar().end_pos(),
            });
        });
    } else if !a_positions.is_empty() && !b_positions.is_empty() {
        // Spanning read.
        let last_a = *a_positions.iter().max().unwrap();
        let first_a = *a_positions.iter().min().unwrap();
        let last_b = *b_positions.iter().max().unwrap();
        let first_b = *b_positions.iter().min().unwrap();
        let cigar = record.cigar();
        let (clip_start, clip_end) = cigar_clip_bounds(&cigar);
        let matched_end = (record.seq_len()).saturating_sub(clip_end);
        // `last_a`/`last_b` are the START offsets of the last matching k-mer, which occupies
        // `[last_*, last_* + k)`. Testing `last_* < matched_end` therefore accepted a k-mer that
        // begins inside the aligned span but runs off into the trailing soft clip — bases the
        // aligner never placed, so `pos + offset` is not a real coordinate for them. The k-mer
        // must fit ENTIRELY inside the matched span.
        let fits = |first: usize, last: usize| {
            first >= clip_start && last.saturating_add(k) <= matched_end
        };
        let a_matched = fits(first_a, last_a);
        let b_matched = fits(first_b, last_b);
        // Whichever gene's k-mer block sits FIRST in SEQ has the junction at the far end of
        // its block (one past its last k-mer, `last_* + k`); the gene whose block sits second
        // has the junction at the near start of its block (`first_*`). Resolve both to
        // reference coordinates HERE, while the record's clip and indel structure is still
        // available — `compute_breakpoint_stats` sees only the accumulated struct and cannot
        // reconstruct it.
        let a_before_b = first_a < first_b;
        let (off_a, off_b) = if a_before_b {
            (last_a + k, first_b)
        } else {
            (first_a, last_b + k)
        };
        let ref_a = read_offset_to_ref(&cigar, aln_start, off_a);
        let ref_b = read_offset_to_ref(&cigar, aln_start, off_b);
        // A spanning read testifies to the junction(s) it demonstrably crosses and to no
        // other. This is the claim: k-mer membership against the contig, decided in
        // `spanning_names`, with no reference to where the breakpoint sits. A molecule
        // that spans nothing is an orphan — it is excluded here and surfaced per pair as
        // `n_unassembled_fragments` rather than silently thinning a contig's support.
        fold(&claimed, &mut |acc| {
            acc.spanning_reads.push(SpanningReadData {
                name: qname.to_string(),
                chrom: chrom_str.to_string(),
                ref_a,
                ref_b,
                a_matched,
                b_matched,
            });
        });
    }
}

fn median_i64(values: &mut [i64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_unstable();
    let n = values.len();
    if n.is_multiple_of(2) {
        Some((values[n / 2 - 1] + values[n / 2]) as f64 / 2.0)
    } else {
        Some(values[n / 2] as f64)
    }
}

fn std_dev_i64(values: &[i64]) -> Option<f64> {
    if values.len() < 2 {
        return None;
    }
    let mean = values.iter().sum::<i64>() as f64 / values.len() as f64;
    let variance = values
        .iter()
        .map(|&v| (v as f64 - mean).powi(2))
        .sum::<f64>()
        / (values.len() - 1) as f64;
    Some(variance.sqrt())
}

/// Half-width (bp) of the window used to isolate the dominant breakpoint cluster
/// before measuring consensus spread. A genuine junction concentrates read-edge
/// estimates within a read-length or so; concordant mates deep in the gene body and
/// paralog/chimera artifacts sit kilobases away. Trimming to this window around the
/// median keeps a few distant reads from moving the reported breakpoint and its counts
/// (`bp_*_n`, `bp_*_modal_n`). No output carries the survivors' spread: `bp_*_std` is read
/// only by unit tests (the removed `--max-breakpoint-std` filter, far tighter than this
/// window, once read it).
const BREAKPOINT_CLUSTER_WINDOW: i64 = 1000;

/// [`cluster_around_median`] over estimates carrying a `is_spanning` tag, keeping the tag on each
/// survivor so per-source counts can be taken AFTER trimming. Selects exactly the same survivors
/// as the untagged form: the median is over the values alone, and sorting is by value.
fn cluster_around_median_tagged(estimates: &[(i64, bool)], window: i64) -> Vec<(i64, bool)> {
    if estimates.is_empty() {
        return Vec::new();
    }
    let mut sorted = estimates.to_vec();
    sorted.sort_unstable_by_key(|&(v, _)| v);
    let med = sorted[sorted.len() / 2].0;
    sorted
        .into_iter()
        .filter(|&(v, _)| (v - med).abs() <= window)
        .collect()
}

/// Half-width (bp) of the window used to count the reads in the DOMINANT modal
/// cluster of breakpoint-edge estimates. Far tighter than `BREAKPOINT_CLUSTER_WINDOW`:
/// a real junction concentrates its reads within a few tens of bp of one position,
/// whereas k-mer-transition and soft-clip noise spread a minority of reads over a wider
/// span that inflates the *std* without dispersing the mode. Feeds the `bp_*_modal_n`
/// statistic — a measurement, not a filter; the tier that once consumed it is gone.
const DOMINANT_JUNCTION_WINDOW: i64 = 50;

/// Size of the densest breakpoint cluster: the maximum number of estimates falling
/// within any `2 * half_width` bp band (i.e. within `half_width` of some center). A
/// sliding window over the sorted estimates makes this O(n log n). This is the
/// "dominant-junction support" — robust to a tail of scattered reads that would inflate
/// `std_dev_i64` but do not disperse the mode.
fn modal_cluster_count(estimates: &[i64], half_width: i64) -> usize {
    if estimates.is_empty() {
        return 0;
    }
    let mut sorted = estimates.to_vec();
    sorted.sort_unstable();
    let span = 2 * half_width;
    let mut best = 1usize;
    let mut lo = 0usize;
    for hi in 0..sorted.len() {
        while sorted[hi] - sorted[lo] > span {
            lo += 1;
        }
        best = best.max(hi - lo + 1);
    }
    best
}

/// Per-fusion breakpoint consensus, derived from the spanning reads collected in a
/// `BreakpointAccumulator`. Drives the breakpoints TSV, the junction TSV's `bp_*_modal_n`, the
/// VAF anchor and the report; no verdict. `bp_*_std` is `None` when fewer than two reads support that side (a standard
/// deviation is undefined); it was the input of the removed `--max-breakpoint-std` filter and
/// is now read only by the estimator's unit tests.
#[derive(Clone)]
pub(crate) struct BreakpointStats {
    pub(crate) gene_a_idx: u32,
    pub(crate) gene_b_idx: u32,
    pub(crate) chrom_a: String,
    pub(crate) chrom_b: String,
    /// Consensus breakpoint on each side, **0-based** — the median over that side's estimates,
    /// which now share one coordinate origin (see [`SpanningReadData::pos`]). The VAF path already
    /// consumed these as 0-based (`derive_junction_anchor` fetches with them and compares against
    /// `record.pos()`/`cigar().end_pos()`, both 0-based), so this is the origin the rest of the
    /// caller was written against. NOTE the `--fusion-junction-calls` TSV reports its own,
    /// independently derived `breakpoint_a`/`breakpoint_b` as 1-BASED; the two columns are not
    /// directly comparable without accounting for that.
    pub(crate) bp_a: Option<f64>,
    pub(crate) bp_a_n: usize,
    /// Spread of a side's estimates (standard deviation, bp; `None` below two estimates). Not an
    /// output and read by nothing outside the estimator's own unit tests: it used to choose the
    /// junction that represents a pair (the tightest); a pair's junctions are now listed by
    /// strength (`assemble::representative_junction`, audit 6 C6-023), without the alignment.
    #[cfg(test)]
    pub(crate) bp_a_std: Option<f64>,
    pub(crate) bp_b: Option<f64>,
    pub(crate) bp_b_n: usize,
    /// See `bp_a_std`.
    #[cfg(test)]
    pub(crate) bp_b_std: Option<f64>,
    /// Dominant-junction support: size of the densest breakpoint cluster on each side
    /// (estimates within ±`DOMINANT_JUNCTION_WINDOW` of the mode). Outlier-robust
    /// alternative to std for the dominant-junction rescue tier, and the numerator of
    /// the `concentration` measure (see `BreakpointStats::concentration`).
    pub(crate) bp_a_modal_n: usize,
    pub(crate) bp_b_modal_n: usize,
    pub(crate) n_spanning: usize,
    /// Biological 5'->3' orientation: Some(true) if gene_a (pair_key.0) is the 5'
    /// (donor) partner, Some(false) if gene_b is, None when undetermined (index lacks
    /// strand, unknown strands, ambiguous, or no read majority). Drives oriented
    /// partner ordering in the fusions/breakpoints output; None falls back to index order.
    pub(crate) gene_a_is_5prime: Option<bool>,
    /// The junction these estimates were read from, as the junction TSV names it: (`isoform`,
    /// `contig_idx`). `None` for a pair with no junction contig (its estimates are pooled) and
    /// until the pair's representative junction is chosen (`assemble::representative_junction`).
    pub(crate) junction: Option<(usize, usize)>,
}

/// Estimate both breakpoints and their dispersion from one fusion's spanning reads.
/// Each spanning read votes a position for whichever side(s) its alignment chromosome
/// matches; the median is the breakpoint and the standard deviation is the consensus
/// tightness. A real junction yields a tight cluster (std ~ a few bp); scattered
/// estimates (std in the thousands+) indicate paralog/chimera artifacts.
///
/// Takes no `k`: every spanning read's k-mer offsets were resolved to reference coordinates
/// back in `accumulate_breakpoint_record`, where the record's CIGAR was still available to
/// convert them. This reduction only medians and clusters coordinates.
///
/// Takes no junction argument either: the accumulator handed in already holds only the
/// records whose molecules claimed this contig, so there is nothing left to attribute.
pub(crate) fn compute_breakpoint_stats<HS: std::hash::BuildHasher + Sync>(
    acc: &BreakpointAccumulator,
    index: &FusionIndex<HS>,
    gene_a_is_5prime: Option<bool>,
) -> BreakpointStats {
    // A gene's chromosome is a fixed annotation, not a matter of read consensus. In a
    // panel-capture assay the supporting reads carry a large co-capture / chimeric
    // background that aligns off the gene's locus, so a majority vote over read alignment
    // chromosomes can elect the WRONG contig — and because the breakpoint-position
    // estimates below are filtered by `sd.chrom == chrom_a`, a wrong chromosome drags the
    // position onto it too. (The failure: one gene's correct chromosome narrowly outvoted by
    // its partner's co-capture background, putting both breakpoints inside the partner's locus.)
    // Use the annotated chromosome; fall back to the modal read vote only when a gene has
    // no annotated chromosome in the index. Ties in the fallback break to the
    // lexicographically smallest name so the choice is deterministic.
    let modal_chrom = |votes: &HashMap<String, u32>, fallback: &str| -> String {
        votes
            .iter()
            .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
            .map(|(c, _)| c.clone())
            .unwrap_or_else(|| fallback.to_string())
    };
    let chrom_of = |gene_idx: u32, votes: &HashMap<String, u32>| -> String {
        let annot = &index.gene_chroms[gene_idx as usize];
        if !annot.is_empty() && annot != "." {
            annot.clone()
        } else {
            modal_chrom(votes, annot)
        }
    };
    let chrom_a = chrom_of(acc.gene_a_idx, &acc.gene_a_chrom_votes);
    let chrom_b = chrom_of(acc.gene_b_idx, &acc.gene_b_chrom_votes);

    // `a_matched`/`b_matched` only need to be consulted when gene_a and gene_b share a
    // chromosome: that's the one case where `sd.chrom == chrom_a` and `sd.chrom ==
    // chrom_b` are the same test and can't tell which side a read's alignment actually
    // supports (see the field doc on `SpanningReadData`). For the ordinary
    // inter-chromosomal case the chromosome check alone already disambiguates
    // correctly, and real reads routinely carry incidental quality-trim soft-clips that
    // would otherwise cost genuine (already-correct) estimates for no benefit, which on a
    // borderline call is enough to lose it.
    let same_chrom = chrom_a == chrom_b;
    // Each estimate is tagged with whether it came from a SPANNING read (true) or a
    // single-gene concordant mate (false), so `strong_concordant_support` can count the
    // independent (non-spanning) evidence on each side exactly. It previously subtracted
    // `n_spanning` — a whole-call total, over both sides and before both the chromosome
    // filter and clustering — from a per-side post-clustering count, which over-removed.
    let mut bp_a_estimates: Vec<(i64, bool)> = Vec::new();
    let mut bp_b_estimates: Vec<(i64, bool)> = Vec::new();
    // `ref_a`/`ref_b` are already reference coordinates in the same 0-based origin as the
    // concordant-mate estimates appended below, which is what lets the two sources share
    // these vectors. They were `sd.pos + <SEQ offset>` until the audit's §2.1: that added a
    // read-space offset to a reference coordinate, so every estimate from a leading-clipped
    // read — i.e. every junction read whose retained partner is the clipped-past one — landed
    // `clip_start` bases downstream. Because shearing varies the clip length read to read,
    // that displaced the median AND manufactured spread in `bp_*_std`, which the
    // (since removed) `--max-breakpoint-std` and `asym_anchor_std` gates read.
    for sd in &acc.spanning_reads {
        if sd.chrom == chrom_a && (!same_chrom || sd.a_matched) {
            if let Some(est) = sd.ref_a {
                bp_a_estimates.push((est, true));
            }
        }
        if sd.chrom == chrom_b && (!same_chrom || sd.b_matched) {
            if let Some(est) = sd.ref_b {
                bp_b_estimates.push((est, true));
            }
        }
    }

    // Which partner is 5' is a property of the fusion, NOT of `gene_a`/`gene_b` — those
    // are just `gene_index` order, which an index rebuild can renumber. It is an INPUT here:
    // the junction contig's own sequence decides it (`fusions::orientation`), before this
    // pass, and the concordant-pair fallback below keys its edge choice on it.

    // Which GENOMIC edge of a gene faces the junction. A fusion takes the 5' partner's
    // 5'-portion and the 3' partner's 3'-portion — but which genomic end that is also
    // depends on the gene's STRAND:
    //
    //   role   strand   junction sits at        edge
    //   5'       +      gene's high coord       aln_end
    //   5'       -      gene's low coord        aln_start
    //   3'       +      gene's low coord        aln_start
    //   3'       -      gene's high coord       aln_end
    //
    // i.e. aln_end exactly when `is_5prime == (strand is '+')`. Note both partners can want
    // aln_end (e.g. a '+' 5' gene fused to a '-' 3' gene) — the two loci are independent, so
    // there is no rule that one uses START and the other END.
    //
    // When orientation is UNKNOWN (no reference, no strand in the index, or the contig's two
    // runs disagree), do not guess it. An earlier attempt broke the tie by gene NAME order
    // "for stability"; that fed this real rule a fabricated 5'/3', picked the wrong edge for a
    // '-'-strand 3' partner, and inflated a tight junction's std from 0.5 to 63.4 bp — turning
    // a PASS into a chimera. A fabricated input to a correct rule is worse than the arbitrary
    // rule it replaced. Instead, let the READS answer it: mates pile up AT the junction, so the
    // junction-facing edge is the one whose estimates cluster. That needs no inference and is
    // invariant to gene numbering. Only consulted when orientation is unknown, so it cannot
    // second-guess a known orientation.
    let edge_by_data = |reads: &[SingleGeneReadData], chrom: &str| -> bool {
        let ends: Vec<i64> = reads
            .iter()
            .filter(|r| r.chrom == chrom)
            .map(|r| r.aln_end)
            .collect();
        let starts: Vec<i64> = reads
            .iter()
            .filter(|r| r.chrom == chrom)
            .map(|r| r.aln_start)
            .collect();
        // < 2 reads has no spread to compare; aln_end keeps the historical default.
        if ends.len() < 2 {
            return true;
        }
        std_dev_i64(&ends).unwrap_or(f64::MAX) <= std_dev_i64(&starts).unwrap_or(f64::MAX)
    };
    let edge_is_end = |gene_idx: u32, is_5prime: bool| -> bool {
        is_5prime == (index.gene_strands[gene_idx as usize] == '+')
    };
    let (a_edge_is_end, b_edge_is_end) = match gene_a_is_5prime {
        Some(a5) => (
            edge_is_end(acc.gene_a_idx, a5),
            edge_is_end(acc.gene_b_idx, !a5),
        ),
        None => (
            edge_by_data(&acc.gene_a_single_reads, &chrom_a),
            edge_by_data(&acc.gene_b_single_reads, &chrom_b),
        ),
    };

    // Concordant-pair fallback: when spanning reads are too few to pin a breakpoint
    // (e.g. it falls inside a repeat absent from the k-mer index, so no single read
    // carries k-mers from both partners across the gap), supplement with single-gene
    // mates, using each gene's junction-facing edge as computed above. Off-modal-chromosome
    // reads (a gene's native locus, or paralogs) are excluded by the chrom filter;
    // deep-body mates kilobases away are trimmed by the clustering step below.
    //
    // This used to key on the a/b LABEL (gene-A => aln_end, gene-B => aln_start), which is
    // wrong twice over: the label is `gene_index` order (an index rebuild renumbers it, so
    // the SAME gene's mates got handed the opposite edge), and the label carries no strand
    // information, so a '-'-strand 3' partner was given aln_start when its junction is at
    // aln_end. For a '+'-strand 5' partner and a '-'-strand 3' partner, the 3' partner's mates
    // cluster on the breakpoint at aln_end but scatter at aln_start (by up to the read's
    // reference span), so the std swings on byte-identical reads — enough to flip a
    // borderline call across the consensus gate. The old code got the '-'-strand partner
    // right only when it happened to draw the lower gene_index.
    // See the order-invariance test in tests/integration.rs.
    for sg in &acc.gene_a_single_reads {
        if sg.chrom == chrom_a {
            bp_a_estimates.push((
                if a_edge_is_end {
                    sg.aln_end
                } else {
                    sg.aln_start
                },
                false,
            ));
        }
    }
    for sg in &acc.gene_b_single_reads {
        if sg.chrom == chrom_b {
            bp_b_estimates.push((
                if b_edge_is_end {
                    sg.aln_end
                } else {
                    sg.aln_start
                },
                false,
            ));
        }
    }

    // Reduce to the dominant breakpoint cluster before taking the median, counts and spread,
    // so a few distant reads (deep-body concordant mates, paralog hits) cannot move the
    // reported breakpoint of an otherwise tight, well-supported junction. A genuinely
    // scattered (non-consensus) signal has no dominant cluster; nothing fails on it (the
    // std is read only by unit tests; the filter that once read it was removed).
    let bp_a_tagged = cluster_around_median_tagged(&bp_a_estimates, BREAKPOINT_CLUSTER_WINDOW);
    let bp_b_tagged = cluster_around_median_tagged(&bp_b_estimates, BREAKPOINT_CLUSTER_WINDOW);
    // Concordant (non-spanning) survivors per side — the independent evidence.
    let bp_a_estimates: Vec<i64> = bp_a_tagged.into_iter().map(|(v, _)| v).collect();
    let bp_b_estimates: Vec<i64> = bp_b_tagged.into_iter().map(|(v, _)| v).collect();

    let n_spanning = acc.spanning_reads.len();
    #[cfg(test)]
    let bp_a_std = std_dev_i64(&bp_a_estimates);
    #[cfg(test)]
    let bp_b_std = std_dev_i64(&bp_b_estimates);
    let bp_a_n = bp_a_estimates.len();
    let bp_b_n = bp_b_estimates.len();
    // Dominant-junction support: densest cluster within the clustered estimates. A real
    // junction keeps a tight mode even when a tail of reads inflates the std.
    let bp_a_modal_n = modal_cluster_count(&bp_a_estimates, DOMINANT_JUNCTION_WINDOW);
    let bp_b_modal_n = modal_cluster_count(&bp_b_estimates, DOMINANT_JUNCTION_WINDOW);
    let mut bp_a_sorted = bp_a_estimates;
    let mut bp_b_sorted = bp_b_estimates;
    let bp_a = median_i64(&mut bp_a_sorted);
    let bp_b = median_i64(&mut bp_b_sorted);

    BreakpointStats {
        gene_a_idx: acc.gene_a_idx,
        gene_b_idx: acc.gene_b_idx,
        chrom_a,
        chrom_b,
        bp_a,
        bp_a_n,
        #[cfg(test)]
        bp_a_std,
        bp_b,
        bp_b_n,
        #[cfg(test)]
        bp_b_std,
        bp_a_modal_n,
        bp_b_modal_n,
        n_spanning,
        gene_a_is_5prime,
        junction: None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn median_handles_parity_and_empty() {
        assert_eq!(median_i64(&mut []), None);
        assert_eq!(median_i64(&mut [5]), Some(5.0));
        assert_eq!(median_i64(&mut [3, 1, 2]), Some(2.0)); // odd, sorted internally
        assert_eq!(median_i64(&mut [4, 1, 3, 2]), Some(2.5)); // even → mean of middle two
    }

    #[test]
    fn std_dev_requires_two_values() {
        assert_eq!(std_dev_i64(&[]), None);
        assert_eq!(std_dev_i64(&[7]), None);
        // sample std dev of {2,4}: mean 3, variance (1+1)/(2-1)=2
        let s = std_dev_i64(&[2, 4]).unwrap();
        assert!((s - 2f64.sqrt()).abs() < 1e-9);
    }

    #[test]
    fn modal_cluster_count_finds_densest_window() {
        // 5 estimates within 50 bp of 1000, plus 3 far-off outliers that inflate std but
        // do not disperse the mode. Window half-width 50 → densest band holds the 5.
        let est = vec![980, 1000, 1010, 1020, 1040, 1500, 1600, 300];
        assert_eq!(modal_cluster_count(&est, 50), 5);
        // Empty and singleton.
        assert_eq!(modal_cluster_count(&[], 50), 0);
        assert_eq!(modal_cluster_count(&[42], 50), 1);
    }

    // ── 5'->3' orientation inference ─────────────────────────────────────────
    fn mk_orient_index(strands: &[char], chroms: &[&str], has_strand: bool) -> FusionIndex {
        let n = strands.len();
        FusionIndex {
            kmer_to_gene: HashMap::new(),
            gene_names: (0..n).map(|i| format!("G{i}")).collect(),
            gene_chroms: chroms.iter().map(|c| c.to_string()).collect(),
            gene_strands: strands.to_vec(),
            // Two well-separated bodies on each chrom for the same-chrom test.
            gene_tx_start: (0..n).map(|i| (i as i64) * 1000).collect(),
            gene_tx_end: (0..n).map(|i| (i as i64) * 1000 + 500).collect(),
            has_strand,
            unique_kmers: None,
            gene_unique_total: None,
            multi_copy_kmers: None,
        }
    }

    fn mk_acc(spans: Vec<SpanningReadData>) -> BreakpointAccumulator {
        BreakpointAccumulator {
            gene_a_idx: 0,
            gene_b_idx: 1,
            gene_a_chrom_votes: HashMap::new(),
            gene_b_chrom_votes: HashMap::new(),
            spanning_reads: spans,
            gene_a_single_reads: Vec::new(),
            gene_b_single_reads: Vec::new(),
        }
    }

    /// A known orientation picks each gene's junction-facing edge from its role and strand, and
    /// overrides what the mates' spread would say; unknown leaves it to the spread. The 3'
    /// partner is on '-', so its junction is at its HIGH coordinate (aln_end), while these mates'
    /// starts cluster tighter than their ends, which is what the spread rule would follow.
    #[test]
    fn a_known_orientation_picks_the_junction_edge_from_role_and_strand() {
        let idx = mk_orient_index(&['+', '-'], &["chr1", "chr2"], true);
        let mut acc = mk_acc(Vec::new());
        for (s, e) in [(100, 250), (110, 260), (105, 255)] {
            acc.gene_a_single_reads.push(SingleGeneReadData {
                chrom: "chr1".into(),
                aln_start: s,
                aln_end: e,
            });
        }
        for e in [4100, 4130, 4160] {
            acc.gene_b_single_reads.push(SingleGeneReadData {
                chrom: "chr2".into(),
                aln_start: 4000,
                aln_end: e,
            });
        }
        // A ('+') is 5': A's junction at its high end, B ('-', 3') at its high end too.
        let a5 = compute_breakpoint_stats(&acc, &idx, Some(true));
        assert_eq!((a5.bp_a, a5.bp_b), (Some(255.0), Some(4130.0)));
        // B ('-') is 5': B's junction at its low end, A ('+', 3') at its low end.
        let b5 = compute_breakpoint_stats(&acc, &idx, Some(false));
        assert_eq!((b5.bp_a, b5.bp_b), (Some(105.0), Some(4000.0)));
        // Unknown: each side follows its own tighter edge (A's are tied, so its end).
        let unknown = compute_breakpoint_stats(&acc, &idx, None);
        assert_eq!((unknown.bp_a, unknown.bp_b), (Some(255.0), Some(4000.0)));
        assert_ne!(
            unknown.bp_b, a5.bp_b,
            "the orientation must reach the edge choice"
        );
    }

    // `chrom` picks the aligned gene. Stands in for an unclipped, indel-free record, so both
    // sides vote `pos` — the conversion these fixtures bypass is covered by the tests that
    // drive `accumulate_breakpoint_record` with real records instead.
    fn mk_span(chrom: &str, pos: i64) -> SpanningReadData {
        // Distinct per fixture read. Estimates are attributed to junctions by molecule
        // name, so fixtures sharing a name would collapse into one molecule and
        // silently change the counts these tests assert on.
        static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let seq = N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        SpanningReadData {
            name: format!("fixture_span_{seq}"),
            chrom: chrom.to_string(),
            ref_a: Some(pos),
            ref_b: Some(pos),
            a_matched: true,
            b_matched: true,
        }
    }

    // `n` identical spanning reads.
    fn mk_spans(chrom: &str, pos: i64, n: usize) -> Vec<SpanningReadData> {
        (0..n).map(|_| mk_span(chrom, pos)).collect()
    }

    /// The bug this refactor exists to fix.
    ///
    /// A pair with TWO genuine junctions — the EWSR1::FLI1 type-1 / type-2 shape, one
    /// donor exon joined to two different acceptors — had every spanning read pooled
    /// into one distribution keyed by the pair. The two modes sit far apart, so the
    /// pooled standard deviation is large and the call is tagged chimera/bp_scattered
    /// even though each junction on its own is razor sharp.
    #[test]
    fn two_real_junctions_are_not_scattered_once_attributed_separately() {
        let idx = mk_orient_index(&['.', '.'], &["chr1", "chr2"], false);

        // Side A is shared (same donor); side B differs by 300 bp between isoforms.
        let mut spans_1 = mk_spans("chr2", 5000, 8);
        let mut spans_2 = mk_spans("chr2", 5300, 8);
        let names_1: std::collections::HashSet<String> =
            spans_1.iter().map(|s| s.name.clone()).collect();
        let names_2: std::collections::HashSet<String> =
            spans_2.iter().map(|s| s.name.clone()).collect();
        spans_1.append(&mut spans_2);
        let acc = mk_acc(spans_1);

        // Pooled, as the caller used to do it: one bimodal distribution.
        let pooled = compute_breakpoint_stats(&acc, &idx, None);
        let pooled_std = pooled.bp_b_std.expect("pooled side B should have a spread");
        assert!(
            pooled_std > 100.0,
            "pooling two junctions 300bp apart should look scattered, got std {pooled_std}"
        );

        // Claimed per contig: each is sharp. The claim is k-mer membership — the molecule
        // sets below — with no breakpoint consulted, so the sharpness is a property of the
        // evidence rather than of how it was selected.
        let per: Vec<BreakpointStats> = [&names_1, &names_2]
            .iter()
            .map(|names| {
                let mut share = mk_acc(Vec::new());
                share.spanning_reads = acc
                    .spanning_reads
                    .iter()
                    .filter(|sd| names.contains(&sd.name))
                    .cloned()
                    .collect();
                compute_breakpoint_stats(&share, &idx, None)
            })
            .collect();
        assert_eq!(per.len(), 2);
        for (i, st) in per.iter().enumerate() {
            let std = st.bp_b_std.unwrap_or(f64::MAX);
            assert!(
                std < 1.0,
                "junction {i} should be sharp once claimed on its own, got std {std}"
            );
            assert_eq!(
                st.n_spanning, 8,
                "each junction keeps only its own molecules"
            );
        }
    }

    /// The claim is made on k-mer membership and NOTHING else.
    ///
    /// This is the structural form of the circularity fix, so it is asserted structurally:
    /// two junctions whose breakpoints sit 300 bp apart, driven through the real
    /// accumulator, must partition the spanning molecules exactly as their claim sets say —
    /// and must do so identically no matter what the breakpoints are, because the routing
    /// never sees them. The old `stats_per_junction` could not satisfy this: its answer was
    /// a function of `bp_a`/`bp_b`.
    #[test]
    fn spanning_reads_are_claimed_by_kmer_membership_not_breakpoint_proximity() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        const K: usize = 23;
        let target_names = vec!["chr1".to_string(), "chr2".to_string()];
        let label = "GENEA::GENEB";

        // Two molecules, both spanning, both aligned at exactly the same position — so
        // proximity to any breakpoint cannot tell them apart. Only the claim sets can.
        let mut claims = ClaimMap::new();
        claims.insert(
            label.to_string(),
            vec![
                ["mol_x".to_string()].into_iter().collect(),
                ["mol_y".to_string()].into_iter().collect(),
            ],
        );
        let mut acc_map = seed_breakpoint_accumulators(
            &[((0u32, 1u32), label.to_string())].into_iter().collect(),
            &claims,
        );

        let hit = crate::fusions::ReadHit::for_kmer_hits(vec![(0, 0, 5), (1, 1, 30)]);
        for name in [b"mol_x".as_slice(), b"mol_y".as_slice()] {
            let mut record = bam::Record::new();
            let cigar = CigarString(vec![Cigar::Match(60)]);
            record.set(name, Some(&cigar), &[b'A'; 60], &[b'I'; 60]);
            record.set_tid(0);
            record.set_pos(1000);
            record.set_flags(0);
            accumulate_breakpoint_record(
                &mut acc_map,
                &claims,
                label,
                &record,
                &hit,
                &target_names,
                K,
            );
        }

        let slot0 = &acc_map[&(label.to_string(), 0)];
        let slot1 = &acc_map[&(label.to_string(), 1)];
        assert_eq!(slot0.spanning_reads.len(), 1);
        assert_eq!(slot1.spanning_reads.len(), 1);
        assert_eq!(slot0.spanning_reads[0].name, "mol_x");
        assert_eq!(
            slot1.spanning_reads[0].name, "mol_y",
            "each contig takes exactly the molecules that span it — identical alignments, \
             so nothing but k-mer membership could have separated them"
        );
    }

    /// A molecule that spans no contig is an ORPHAN: it is excluded from every contig's
    /// metrics rather than being handed to the nearest one. Silently folding it in is what
    /// let evidence belonging to no junction prop up a junction's statistics.
    #[test]
    fn molecules_that_span_no_contig_are_excluded() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        const K: usize = 23;
        let target_names = vec!["chr1".to_string(), "chr2".to_string()];
        let label = "GENEA::GENEB";

        let mut claims = ClaimMap::new();
        claims.insert(
            label.to_string(),
            vec![["claimed".to_string()].into_iter().collect()],
        );
        let mut acc_map = seed_breakpoint_accumulators(
            &[((0u32, 1u32), label.to_string())].into_iter().collect(),
            &claims,
        );

        let hit = crate::fusions::ReadHit::for_kmer_hits(vec![(0, 0, 5), (1, 1, 30)]);
        let mut record = bam::Record::new();
        let cigar = CigarString(vec![Cigar::Match(60)]);
        record.set(b"orphan", Some(&cigar), &[b'A'; 60], &[b'I'; 60]);
        record.set_tid(0);
        record.set_pos(1000);
        record.set_flags(0);
        accumulate_breakpoint_record(
            &mut acc_map,
            &claims,
            label,
            &record,
            &hit,
            &target_names,
            K,
        );

        assert!(
            acc_map[&(label.to_string(), 0)].spanning_reads.is_empty(),
            "a molecule claimed by no contig must not reach any contig's metrics"
        );
    }

    /// A pair with no A->B contig has nothing to claim its reads, and still deserves a
    /// verdict. It gets a single pooled slot that takes everything — the pre-contig-first
    /// behaviour, preserved exactly for this case.
    #[test]
    fn pairs_without_contigs_keep_one_pooled_accumulator() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        const K: usize = 23;
        let target_names = vec!["chr1".to_string(), "chr2".to_string()];
        let label = "GENEA::GENEB";

        let claims = ClaimMap::new(); // no junctions for this label at all
        let mut acc_map = seed_breakpoint_accumulators(
            &[((0u32, 1u32), label.to_string())].into_iter().collect(),
            &claims,
        );
        assert_eq!(acc_map.len(), 1, "exactly one pooled slot");

        let hit = crate::fusions::ReadHit::for_kmer_hits(vec![(0, 0, 5), (1, 1, 30)]);
        let mut record = bam::Record::new();
        let cigar = CigarString(vec![Cigar::Match(60)]);
        record.set(b"mol", Some(&cigar), &[b'A'; 60], &[b'I'; 60]);
        record.set_tid(0);
        record.set_pos(1000);
        record.set_flags(0);
        accumulate_breakpoint_record(
            &mut acc_map,
            &claims,
            label,
            &record,
            &hit,
            &target_names,
            K,
        );

        assert_eq!(
            acc_map[&(label.to_string(), 0)].spanning_reads.len(),
            1,
            "a pair with no contig still accumulates its evidence"
        );
    }

    /// A concordant mate contributes to a contig exactly when its MOLECULE claims it —
    /// the same rule as a spanning read, applied to a record that could not have crossed
    /// the junction on its own.
    ///
    /// This is the DUX4 shape and the reason `strong_concordant_support()` still has
    /// evidence to work with. A pair with one mate in each gene never carries both genes'
    /// k-mers on a single read, but `spanning_names` unions the molecule's reads before
    /// testing the junction, so the PAIR is a genuine owner. Dropping such mates — reading
    /// the ownership rule per record instead of per molecule — zeroes `bp_*_n` for every
    /// junction whose breakpoint no single read can span.
    ///
    /// The other direction matters just as much: a mate whose molecule claims nothing is
    /// an orphan and must reach no contig at all.
    #[test]
    fn concordant_mates_contribute_exactly_where_their_molecule_claims() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        const K: usize = 23;
        let target_names = vec!["chr1".to_string(), "chr2".to_string()];
        let label = "GENEA::GENEB";

        // Contig 0 is claimed by the molecule "pair"; contig 1 is claimed by nobody.
        let mut claims = ClaimMap::new();
        claims.insert(
            label.to_string(),
            vec![
                ["pair".to_string()].into_iter().collect(),
                std::collections::HashSet::new(),
            ],
        );
        let mut acc_map = seed_breakpoint_accumulators(
            &[((0u32, 1u32), label.to_string())].into_iter().collect(),
            &claims,
        );

        // k-mers on gene 0 only -> a single-gene (concordant) gene-A record. On its own it
        // spans nothing; its molecule is what claims contig 0.
        let single = crate::fusions::ReadHit::for_kmer_hits(vec![(0, 0, 5)]);
        let cigar = CigarString(vec![Cigar::Match(60)]);
        for qname in [b"pair".as_slice(), b"orphan".as_slice()] {
            let mut record = bam::Record::new();
            record.set(qname, Some(&cigar), &[b'A'; 60], &[b'I'; 60]);
            record.set_tid(0);
            record.set_pos(1000);
            record.set_flags(0);
            accumulate_breakpoint_record(
                &mut acc_map,
                &claims,
                label,
                &record,
                &single,
                &target_names,
                K,
            );
        }

        assert_eq!(
            acc_map[&(label.to_string(), 0)].gene_a_single_reads.len(),
            1,
            "the claiming molecule's mate is evidence for the contig it claims — this is the \
             DUX4 case, where no single read can cross the junction"
        );
        assert!(
            acc_map[&(label.to_string(), 1)]
                .gene_a_single_reads
                .is_empty(),
            "a contig this molecule did not claim must not inherit its mate"
        );
        // The gene's chromosome is a fixed annotation, not a junction observation, so the
        // votes are gene-level and reach every slot regardless of claims.
        for ji in 0..2 {
            assert_eq!(
                acc_map[&(label.to_string(), ji)]
                    .gene_a_chrom_votes
                    .get("chr1"),
                Some(&2),
                "chromosome votes stay gene-level"
            );
        }
    }

    // ── Coordinate origin: spanning and concordant estimates must agree ───────

    /// A spanning read's breakpoint votes (`ref_a`/`ref_b`) are 0-BASED reference coordinates:
    /// the record's 0-based alignment start plus the read offset of each side's junction edge.
    ///
    /// This drives `accumulate_breakpoint_record` — the function that ESTABLISHES the
    /// origin — with one real `bam::Record`. Asserting on `compute_breakpoint_stats`
    /// instead would prove nothing: hand-built fixtures carry whatever origin the test
    /// chose, so the reduction agrees with itself either way.
    ///
    /// This test used to compare the spanning and single-gene branches against each other,
    /// because both fed the same `bp_*_estimates` vectors and `pos` was once 1-based while
    /// `aln_start` was 0-based — putting every concordant estimate exactly 1 bp off. Under
    /// the ownership rule concordant mates no longer accumulate at all, so there is no
    /// second branch left to disagree with. If `concordant_targets` is ever made non-empty,
    /// restore that comparison with it.
    #[test]
    fn spanning_read_votes_are_zero_based_reference_coordinates() {
        use rust_htslib::bam::record::{Cigar, CigarString};

        const K: usize = 23;
        const ALN_START: i64 = 1000; // 0-based
        let target_names = vec!["chr1".to_string(), "chr2".to_string()];

        // One primary, mapped record: 60 bases, fully matched, aligned at 0-based 1000.
        let mut record = bam::Record::new();
        let cigar = CigarString(vec![Cigar::Match(60)]);
        record.set(b"read1", Some(&cigar), &[b'A'; 60], &[b'I'; 60]);
        record.set_tid(0);
        record.set_pos(ALN_START);
        record.set_flags(0);

        let label = "GENEA::GENEB";
        let mut claims = ClaimMap::new();
        claims.insert(
            label.to_string(),
            vec![["read1".to_string()].into_iter().collect()],
        );
        let mut acc_map = seed_breakpoint_accumulators(
            &[((0u32, 1u32), label.to_string())].into_iter().collect(),
            &claims,
        );

        // k-mers on genes 0 AND 1 → a spanning read.
        let spanning = crate::fusions::ReadHit::for_kmer_hits(vec![(0, 0, 5), (1, 1, 30)]);
        accumulate_breakpoint_record(
            &mut acc_map,
            &claims,
            label,
            &record,
            &spanning,
            &target_names,
            K,
        );

        let acc = &acc_map[&(label.to_string(), 0)];
        assert_eq!(acc.spanning_reads.len(), 1);
        // Gene A's block (one k-mer at offset 5) comes first, so its junction edge is one past
        // that k-mer (5 + K); gene B's is its first k-mer (30). The record is fully matched.
        assert_eq!(acc.spanning_reads[0].ref_a, Some(ALN_START + 5 + K as i64));
        assert_eq!(acc.spanning_reads[0].ref_b, Some(ALN_START + 30));
    }

    /// `a_matched`/`b_matched` mean "this side's k-mers lie inside the CIGAR-matched span".
    /// `last_a`/`last_b` are k-mer START offsets, so the test must account for the k-mer's own
    /// length: one starting just inside the aligned span still runs off into the soft clip, whose
    /// bases the aligner never placed. The old test (`last_a < matched_end`) accepted those.
    #[test]
    fn kmer_running_into_the_soft_clip_is_not_matched() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        const K: usize = 23;

        // 40 aligned bases then a 20 bp soft clip: matched span is read offsets [0, 40).
        let mut record = bam::Record::new();
        let cigar = CigarString(vec![Cigar::Match(40), Cigar::SoftClip(20)]);
        record.set(b"clipped", Some(&cigar), &[b'A'; 60], &[b'I'; 60]);
        record.set_tid(0);
        record.set_pos(1000);
        record.set_flags(0);

        let target_names = vec!["chr1".to_string()];
        let label = "GENEA::GENEB";
        let mut claims = ClaimMap::new();
        claims.insert(
            label.to_string(),
            vec![["clipped".to_string()].into_iter().collect()],
        );
        let mk = || {
            seed_breakpoint_accumulators(
                &[((0u32, 1u32), label.to_string())].into_iter().collect(),
                &claims,
            )
        };

        // gene-A k-mer at offset 10 fits entirely inside [0, 40): 10 + 23 = 33 <= 40.
        let mut fits = mk();
        let rh = crate::fusions::ReadHit::for_kmer_hits(vec![(0, 0, 10), (1, 1, 45)]);
        accumulate_breakpoint_record(&mut fits, &claims, label, &record, &rh, &target_names, K);
        assert!(
            fits[&(label.to_string(), 0)].spanning_reads[0].a_matched,
            "a k-mer wholly inside the aligned span is matched"
        );

        // gene-A k-mer at offset 20 STARTS inside but ends at 43, past the 40 bp aligned span.
        let mut overruns = mk();
        let rh = crate::fusions::ReadHit::for_kmer_hits(vec![(0, 0, 20), (1, 1, 45)]);
        accumulate_breakpoint_record(
            &mut overruns,
            &claims,
            label,
            &record,
            &rh,
            &target_names,
            K,
        );
        assert!(
            !overruns[&(label.to_string(), 0)].spanning_reads[0].a_matched,
            "a k-mer that runs off into the soft clip must not count as matched — its bases were \
             never placed by the aligner, so pos + offset is not a real coordinate for them"
        );
    }

    // ── read-offset → reference conversion ───────────────────────────────────
    //
    // `ReadHit` k-mer offsets index the FULL stored SEQ, soft clips included, while
    // `record.pos()` is the reference coordinate of the first ALIGNED base — SEQ offset
    // `clip_start`, not offset 0. The two live in different spaces, so a bare
    // `pos + offset` is only correct for the accident of an unclipped read.

    /// Build one junction record: `lead`-base leading soft clip, the rest matched, aligned
    /// at 0-based `pos` on `tid`. Read length is fixed at `READ_LEN`.
    /// A claim map with ONE contig claiming the given molecules. The estimator tests
    /// below are about the CIGAR arithmetic, not about routing — they just need their
    /// records to reach a slot.
    fn one_contig_claiming(label: &str, names: &[&str]) -> ClaimMap {
        let mut m = ClaimMap::new();
        m.insert(
            label.to_string(),
            vec![names.iter().map(|n| n.to_string()).collect()],
        );
        m
    }

    fn mk_clipped(tid: i32, pos: i64, lead: usize) -> bam::Record {
        use rust_htslib::bam::record::{Cigar, CigarString};
        const READ_LEN: usize = 150;
        let mut rec = bam::Record::new();
        let cigar = if lead == 0 {
            CigarString(vec![Cigar::Match(READ_LEN as u32)])
        } else {
            CigarString(vec![
                Cigar::SoftClip(lead as u32),
                Cigar::Match((READ_LEN - lead) as u32),
            ])
        };
        rec.set(b"r", Some(&cigar), &[b'A'; READ_LEN], &[b'I'; READ_LEN]);
        rec.set_tid(tid);
        rec.set_pos(pos);
        rec.set_flags(0);
        rec
    }

    #[test]
    fn read_offset_to_ref_skips_the_leading_soft_clip() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        // 60S90M at 0-based 5_000_000: SEQ offset 60 is the first ALIGNED base.
        let c = CigarString(vec![Cigar::SoftClip(60), Cigar::Match(90)]).into_view(5_000_000);
        assert_eq!(read_offset_to_ref(&c, 5_000_000, 60), Some(5_000_000));
        assert_eq!(read_offset_to_ref(&c, 5_000_000, 61), Some(5_000_001));
        // Offsets inside the clip were never placed on the reference.
        assert_eq!(read_offset_to_ref(&c, 5_000_000, 0), None);
        assert_eq!(read_offset_to_ref(&c, 5_000_000, 59), None);
        // One past the last aligned base is the half-open junction boundary.
        assert_eq!(read_offset_to_ref(&c, 5_000_000, 150), Some(5_000_090));
    }

    #[test]
    fn read_offset_to_ref_consumes_deletions_and_skips() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        // 55M12D40M55S: 95 read bases span 107 reference bases.
        let c = CigarString(vec![
            Cigar::Match(55),
            Cigar::Del(12),
            Cigar::Match(40),
            Cigar::SoftClip(55),
        ])
        .into_view(1_000_000);
        assert_eq!(read_offset_to_ref(&c, 1_000_000, 0), Some(1_000_000));
        // Offset 55 is the first base AFTER the deletion, not 1_000_055.
        assert_eq!(read_offset_to_ref(&c, 1_000_000, 55), Some(1_000_067));
        // End of the aligned span: 55 + 12 + 40 = 107 reference bases consumed.
        assert_eq!(read_offset_to_ref(&c, 1_000_000, 95), Some(1_000_107));
        // An insertion consumes read but not reference, so its bases have no coordinate.
        let ins =
            CigarString(vec![Cigar::Match(50), Cigar::Ins(10), Cigar::Match(90)]).into_view(2_000);
        assert_eq!(read_offset_to_ref(&ins, 2_000, 55), None);
        assert_eq!(read_offset_to_ref(&ins, 2_000, 60), Some(2_050));
    }

    /// The canonical junction geometry, and the one §2.1 of the audit is about.
    ///
    /// A fusion's junction reads are sheared at different points, so the partner-sequence
    /// prefix — and therefore the leading soft clip — differs read to read. Adding the raw
    /// SEQ offset to `record.pos()` makes every estimate land `clip_start` bases past the
    /// junction, which both DISPLACES the median and injects the clip-length spread into
    /// `bp_*_std`, the quantity the (since removed) `--max-breakpoint-std` and `asym_anchor_std`
    /// gates read.
    ///
    /// Asserting `std == 0` is the load-bearing half: these reads agree exactly on the
    /// junction, so any spread at all is manufactured by the arithmetic.
    #[test]
    fn spanning_breakpoint_corrects_for_leading_soft_clip() {
        const K: usize = 23;
        const JUNCTION_B: i64 = 5_000_000; // first retained base of gene B
        const JUNCTION_A: i64 = 1_000_090; // half-open end of gene A's retained portion
        let idx = mk_orient_index(&['.', '.'], &["chr1", "chr2"], false);
        let target_names = vec!["chr1".to_string(), "chr2".to_string()];
        let label = "GENEA::GENEB";
        let claims = one_contig_claiming(label, &["r"]);
        let mut acc_map = seed_breakpoint_accumulators(
            &[((0u32, 1u32), label.to_string())].into_iter().collect(),
            &claims,
        );

        // B-anchored reads: SEQ is [gene A prefix][gene B], clipped at the junction. The
        // clip length varies with shearing; the alignment start does not.
        for lead in [40usize, 50, 60, 70, 80] {
            let rec = mk_clipped(1, JUNCTION_B, lead);
            let rh = crate::fusions::ReadHit::for_kmer_hits(vec![
                (0, 0, 0),        // gene A, first k-mer in the clip
                (1, 0, lead - K), // gene A, last k-mer wholly inside the clip
                (2, 1, lead),     // gene B, first k-mer at the aligned boundary
                (3, 1, 150 - K),  // gene B, last k-mer
            ]);
            accumulate_breakpoint_record(&mut acc_map, &claims, label, &rec, &rh, &target_names, K);
        }

        // A-anchored mirrors: SEQ is [gene A][gene B suffix]. Gene A's retained portion
        // ENDS at the junction, so a longer A portion means an earlier alignment start.
        for m in [70usize, 80, 90, 100, 110] {
            let mut rec = mk_clipped(0, JUNCTION_A - m as i64, 0);
            let cigar = rust_htslib::bam::record::CigarString(vec![
                rust_htslib::bam::record::Cigar::Match(m as u32),
                rust_htslib::bam::record::Cigar::SoftClip((150 - m) as u32),
            ]);
            rec.set(b"r", Some(&cigar), &[b'A'; 150], &[b'I'; 150]);
            rec.set_tid(0);
            rec.set_pos(JUNCTION_A - m as i64);
            rec.set_flags(0);
            let rh = crate::fusions::ReadHit::for_kmer_hits(vec![
                (0, 0, 0),
                (1, 0, m - K),
                (2, 1, m),
                (3, 1, 150 - K),
            ]);
            accumulate_breakpoint_record(&mut acc_map, &claims, label, &rec, &rh, &target_names, K);
        }

        let s = compute_breakpoint_stats(&acc_map[&(label.to_string(), 0)], &idx, None);
        assert_eq!(
            s.bp_b,
            Some(JUNCTION_B as f64),
            "gene B's breakpoint is the first ALIGNED base of every B-anchored read, \
             regardless of how much partner sequence was soft-clipped ahead of it"
        );
        assert_eq!(
            s.bp_b_std,
            Some(0.0),
            "these reads agree exactly on the junction — any spread is manufactured by \
             failing to subtract the leading soft clip, and it displaces the median"
        );
        assert_eq!(
            s.bp_a,
            Some(JUNCTION_A as f64),
            "gene A's side is anchored with no leading clip and was already correct"
        );
        assert_eq!(s.bp_a_std, Some(0.0));
    }

    /// The B-before-A geometry — SEQ carries the gene B prefix first, so gene A's block is
    /// second and its read is the leading-clipped one. Audit finding A1 records that this
    /// half of the estimator is executed by no existing test.
    #[test]
    fn spanning_breakpoint_corrects_clip_in_b_before_a_geometry() {
        const K: usize = 23;
        const JUNCTION_A: i64 = 1_000_000; // first retained base of gene A (3' partner)
        let idx = mk_orient_index(&['.', '.'], &["chr1", "chr2"], false);
        let target_names = vec!["chr1".to_string(), "chr2".to_string()];
        let label = "GENEA::GENEB";
        let claims = one_contig_claiming(label, &["r"]);
        let mut acc_map = seed_breakpoint_accumulators(
            &[((0u32, 1u32), label.to_string())].into_iter().collect(),
            &claims,
        );

        for lead in [40usize, 60, 80] {
            let rec = mk_clipped(0, JUNCTION_A, lead);
            // Gene B's block is FIRST in SEQ (inside the clip); gene A's is second.
            let rh = crate::fusions::ReadHit::for_kmer_hits(vec![
                (0, 1, 0),
                (1, 1, lead - K),
                (2, 0, lead),
                (3, 0, 150 - K),
            ]);
            accumulate_breakpoint_record(&mut acc_map, &claims, label, &rec, &rh, &target_names, K);
        }

        // The hits above put gene B's block first in SEQ, so this exercises the b-before-a branch.
        let acc = &acc_map[&(label.to_string(), 0)];
        let s = compute_breakpoint_stats(acc, &idx, None);
        assert_eq!(
            s.bp_a,
            Some(JUNCTION_A as f64),
            "gene A's block sits behind the leading clip, so its offset must be converted \
             through the CIGAR, not added to pos"
        );
        assert_eq!(s.bp_a_std, Some(0.0));
    }

    /// A k-mer that STARTS inside the aligned span but runs off into the trailing soft clip
    /// has no reference coordinate for its far end, so that read now casts no vote for that
    /// side rather than voting a position up to `k - 1` bp past the junction.
    ///
    /// This is a deliberate behaviour change and the one judgment call in the §2.1 fix. The
    /// same reads were already excluded on the same-chromosome path (`fits` requires the
    /// k-mer to fit ENTIRELY inside the matched span, and `a_matched`/`b_matched` gate on it);
    /// inter-chromosomal calls previously kept them with the overshoot baked in. Note the
    /// caveat at the `a_matched` consult site: applying the WHOLE-block requirement
    /// unconditionally costs a borderline call votes it needs. This is
    /// the narrower condition — only the single offset actually used must be placed — so a
    /// read with incidental quality-trim clipping still votes.
    #[test]
    fn kmer_overrunning_the_trailing_clip_casts_no_vote() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        const K: usize = 23;
        // 100 aligned bases then a 50 bp clip: matched span is read offsets [0, 100).
        let c = CigarString(vec![Cigar::Match(100), Cigar::SoftClip(50)]).into_view(1_000);
        // A k-mer starting at 77 ends exactly at the clip boundary — placed, so it votes.
        assert_eq!(read_offset_to_ref(&c, 1_000, 77 + K), Some(1_100));
        // One starting at 90 ends at 113, inside the clip — those bases were never placed.
        assert_eq!(read_offset_to_ref(&c, 1_000, 90 + K), None);
    }

    /// Reference-consuming CIGAR ops between the alignment start and the k-mer block.
    #[test]
    fn spanning_breakpoint_walks_cigar_indels() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        const K: usize = 23;
        const ALN_START: i64 = 1_000_000;
        let idx = mk_orient_index(&['.', '.'], &["chr1", "chr2"], false);
        let target_names = vec!["chr1".to_string(), "chr2".to_string()];
        let label = "GENEA::GENEB";
        let claims = one_contig_claiming(label, &["r"]);
        let mut acc_map = seed_breakpoint_accumulators(
            &[((0u32, 1u32), label.to_string())].into_iter().collect(),
            &claims,
        );

        // 55M12D40M55S — gene A's 95 aligned read bases span 107 reference bases.
        for _ in 0..3 {
            let mut rec = bam::Record::new();
            let cigar = CigarString(vec![
                Cigar::Match(55),
                Cigar::Del(12),
                Cigar::Match(40),
                Cigar::SoftClip(55),
            ]);
            rec.set(b"r", Some(&cigar), &[b'A'; 150], &[b'I'; 150]);
            rec.set_tid(0);
            rec.set_pos(ALN_START);
            rec.set_flags(0);
            let rh = crate::fusions::ReadHit::for_kmer_hits(vec![
                (0, 0, 0),
                (1, 0, 95 - K), // gene A's last k-mer ends at read offset 95
                (2, 1, 95),
                (3, 1, 150 - K),
            ]);
            accumulate_breakpoint_record(&mut acc_map, &claims, label, &rec, &rh, &target_names, K);
        }

        let s = compute_breakpoint_stats(&acc_map[&(label.to_string(), 0)], &idx, None);
        assert_eq!(
            s.bp_a,
            Some((ALN_START + 107) as f64),
            "the 12 bp deletion consumes reference the read offset does not — ignoring it \
             places the breakpoint 12 bp short"
        );
    }
}
