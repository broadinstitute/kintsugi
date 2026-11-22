//! Gene assignment and gene-pair formation — the RECALL stage.
//!
//! Extracted verbatim from the former monolithic `fusions.rs` during the
//! junction-first refactor. This stage is deliberately unchanged by that work:
//! it is cheap, sensitive, and k-mer-only, and it stays the unit at which
//! candidates are *found*. Everything downstream of it now operates per
//! junction rather than per pair.

use std::cell::RefCell;
use std::collections::HashMap;

use crate::fusion_index::FusionIndex;
use crate::kmer::kmer_iter;

use super::ReadHit;

thread_local! {
    // (gene_idx, total_count, unique_count, min_pos, max_pos) per matched gene.
    static GENE_HITS: RefCell<Vec<(u32, u32, u32, usize, usize)>> = const { RefCell::new(Vec::new()) };
}

pub(crate) fn assign_gene<HS: std::hash::BuildHasher + Sync>(
    seq: &[u8],
    index: &FusionIndex<HS>,
    k: usize,
    min_hits: u32,
    collect_detail: bool,
) -> Option<ReadHit> {
    // gene_idx → (total_count, unique_count, min_pos, max_pos)
    // total_count: all matching k-mers; unique_count: matching k-mers that are
    // genome-unique (only tracked when the unique-anchor filter is active). Gene
    // winner selection and the min_hits gate both use total_count.
    let mut kmer_hits: Vec<(u64, u32, usize)> = Vec::new();
    let unique_kmers = index.unique_kmers.as_ref();
    // The genome-copy filter (--max-kmer-copies) is applied at index load time:
    // excluded k-mers are absent from kmer_to_gene, so a plain lookup is correct.
    // A read matches a handful of genes, so a linear scan of a reused scratch Vec
    // replaces a per-read HashMap.
    GENE_HITS.with(|cell| {
        let mut gene_hits = cell.borrow_mut();
        gene_hits.clear();
        for (kmer, pos_in_read) in kmer_iter(seq, k) {
            if let Some(&gene_idx) = index.kmer_to_gene.get(&kmer) {
                let slot = match gene_hits.iter().position(|e| e.0 == gene_idx) {
                    Some(i) => i,
                    None => {
                        gene_hits.push((gene_idx, 0, 0, pos_in_read, pos_in_read));
                        gene_hits.len() - 1
                    }
                };
                let e = &mut gene_hits[slot];
                e.1 += 1;
                // Unique lookup only happens when the filter is on (unique_kmers is Some).
                if unique_kmers.is_some_and(|u| u.contains(&kmer)) {
                    e.2 += 1;
                }
                e.3 = e.3.min(pos_in_read);
                e.4 = e.4.max(pos_in_read);
                // Retaining every matching k-mer for every assigned read costs
                // gigabytes on deep BAMs; only do it when the detail TSV is requested.
                if collect_detail {
                    kmer_hits.push((kmer, gene_idx, pos_in_read));
                }
            }
        }

        // Top two genes by total_count desc, then gene_idx asc (a total order, so the
        // result does not depend on insertion order).
        let better = |a: &(u32, u32, u32, usize, usize), b: &(u32, u32, u32, usize, usize)| {
            a.1 > b.1 || (a.1 == b.1 && a.0 < b.0)
        };
        let mut first: Option<(u32, u32, u32, usize, usize)> = None;
        let mut second: Option<(u32, u32, u32, usize, usize)> = None;
        for e in gene_hits.iter() {
            match first {
                None => first = Some(*e),
                Some(f) if better(e, &f) => {
                    second = first;
                    first = Some(*e);
                }
                _ => match second {
                    Some(sc) if !better(e, &sc) => {}
                    _ => second = Some(*e),
                },
            }
        }

        let (winning_gene, count, g1_unique, g1_min, g1_max) = first?;
        if count < min_hits {
            return None;
        }

        // Expose the second gene whenever any k-mer matched it. Quality filtering is
        // handled separately: coherence requires >= min_anchor_kmers from each side
        // (enforced inside read_coherence), and fusion pair selection via
        // fragment_top_pair still relies on gene_idx (the primary, top-scoring gene) which
        // is limited by min_hits. Setting gene2_idx at the 1-k-mer level means
        // n_spanning_reads counts every read whose two top genes are the pair (no order or
        // position test), even when the anchor on one side is short (asymmetric junction coverage).
        let (gene2_idx, gene2_kmer_count, g2_unique, g2_min, g2_max) =
            if let Some((g2, c2, u2, mn2, mx2)) = second {
                (Some(g2), c2, u2, mn2, mx2)
            } else {
                (None, 0, 0, 0, 0)
            };

        Some(ReadHit {
            gene_idx: winning_gene,
            gene1_kmer_count: count,
            gene1_kmer_min: g1_min as u32,
            gene1_kmer_max: g1_max as u32,
            gene1_unique_count: g1_unique,
            gene2_idx,
            gene2_kmer_count,
            gene2_kmer_min: g2_min as u32,
            gene2_kmer_max: g2_max as u32,
            gene2_unique_count: g2_unique,
            mate: 0,
            family: 1,
            kmer_hits: std::mem::take(&mut kmer_hits),
        })
    })
}

/// Select the fusion gene-pair for a fragment's read hits.
///
/// Primary votes: each read casts 1 vote for its `gene_idx`. If fewer than two
/// distinct genes are identified by primary votes alone, a supplemental round adds
/// `gene2_kmer_count` votes for each read's `gene2_idx` — weighting by k-mer count
/// so a genuine junction read (many k-mers on both sides) outweighs a noise hit
/// (1 k-mer). This handles single-read chimeric fragments (mate unmapped/filtered)
/// and multi-read fragments where the junction falls late in every read so all
/// primary assignments land on one gene.
///
/// The top two genes are chosen by vote count descending, breaking ties by
/// **ascending gene index** so the result is deterministic. The pair is normalized
/// to `(min_index, max_index)` so it is a stable key for the whole run.
pub(crate) fn fragment_top_pair(read_hits: &[ReadHit]) -> Option<(u32, u32)> {
    let mut gene_vote: HashMap<u32, usize> = HashMap::new();
    for rh in read_hits {
        *gene_vote.entry(rh.gene_idx).or_insert(0) += 1;
    }
    if gene_vote.len() >= 2 {
        // Primary votes identified two or more distinct genes — pick top two
        // by vote count, breaking ties by ascending gene index.
        let mut sorted: Vec<(u32, usize)> = gene_vote.into_iter().collect();
        sorted.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        let ga = sorted[0].0;
        let gb = sorted[1].0;
        return Some(if ga <= gb { (ga, gb) } else { (gb, ga) });
    }
    // Primary votes identified only one gene. The primary gene must always be
    // part of the returned pair; supplemental evidence only selects its partner.
    // Adding supplemental k-mer-weighted votes into the same map would allow
    // two competing gene2 candidates to both outscore the primary gene and
    // exclude it from the pair — so we handle the two steps separately.
    let primary_gene = gene_vote.into_keys().next()?;
    let mut supp: HashMap<u32, usize> = HashMap::new();
    for rh in read_hits {
        if let Some(g2) = rh.gene2_idx {
            *supp.entry(g2).or_insert(0) += rh.gene2_kmer_count as usize;
        }
    }
    // Pick the partner with the highest total k-mer evidence; break ties by
    // ascending gene index so the choice is deterministic.
    let (partner, _) = supp
        .into_iter()
        .max_by(|a, b| a.1.cmp(&b.1).then_with(|| b.0.cmp(&a.0)))?;
    let (ga, gb) = (primary_gene, partner);
    Some(if ga <= gb { (ga, gb) } else { (gb, ga) })
}

/// Check whether a single read shows a coherent A-block→B-block k-mer partition for
/// the given fusion pair `(ga, gb)`.
///
/// Returns `(is_spanning, is_coherent)`:
/// - `is_spanning`: the read has k-mers assigned to both ga and gb.
/// - `is_coherent`: the read is spanning AND both gene blocks are non-overlapping
///   in `kmer_pos_in_read` AND each block has at least `min_anchor` k-mers.
///
/// A coherent read indicates a real junction splice (disjoint A-then-B or B-then-A
/// blocks). An interleaved read indicates homology / paralog artifact — the same
/// read bases match both genes, not a chimeric junction.
pub(crate) fn read_coherence(
    rh: &ReadHit,
    ga: u32,
    gb: u32,
    k: usize,
    min_anchor: u32,
) -> (bool, bool) {
    // Determine which side of the ReadHit corresponds to ga and which to gb.
    let (a_count, a_min, a_max, b_count, b_min, b_max) = if rh.gene_idx == ga {
        match rh.gene2_idx {
            Some(g2) if g2 == gb => (
                rh.gene1_kmer_count,
                rh.gene1_kmer_min,
                rh.gene1_kmer_max,
                rh.gene2_kmer_count,
                rh.gene2_kmer_min,
                rh.gene2_kmer_max,
            ),
            _ => return (false, false),
        }
    } else if rh.gene_idx == gb {
        match rh.gene2_idx {
            Some(g2) if g2 == ga => (
                rh.gene2_kmer_count,
                rh.gene2_kmer_min,
                rh.gene2_kmer_max,
                rh.gene1_kmer_count,
                rh.gene1_kmer_min,
                rh.gene1_kmer_max,
            ),
            _ => return (false, false),
        }
    } else {
        return (false, false);
    };

    // Spanning but without sufficient anchor on both sides → not coherent.
    if a_count < min_anchor || b_count < min_anchor {
        return (true, false);
    }

    // Two k-mer blocks [a_min, a_max+k) and [b_min, b_max+k) are non-overlapping iff
    // one ends before the other begins.
    let k32 = k as u32;
    let coherent = (a_max + k32 <= b_min) || (b_max + k32 <= a_min);
    (true, coherent)
}

/// Whether a read is anchored to `anchor_gene` by at least one genome-unique k-mer,
/// i.e. the read genuinely contains that gene's unique sequence rather than merely a
/// multi-copy repeat k-mer that also appears there. Drives the unique-anchor filter.
pub(crate) fn read_unique_anchored(rh: &ReadHit, anchor_gene: u32) -> bool {
    if rh.gene_idx == anchor_gene {
        rh.gene1_unique_count >= 1
    } else if rh.gene2_idx == Some(anchor_gene) {
        rh.gene2_unique_count >= 1
    } else {
        false
    }
}
