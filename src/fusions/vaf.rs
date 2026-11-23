//! Junction allele fraction (VAF): junction-anchored evidence counting around each
//! call's converged breakpoints, and the TSV that reports it. Alignment-dependent by
//! nature: this is the one measurement that needs an indexed BAM. `--reference` is optional
//! here; given, it adds anchored clip realignment (short partner tails), and without it a
//! fragment confirms the partner by its SA tag or a mate in the partner locus only.

use std::collections::HashMap;
use std::collections::HashSet;

use anyhow::{Context, Result};
use rust_htslib::bam;
use rust_htslib::bam::Read;
use tracing::info;

use crate::build_fusion_index::IndexedFasta;
use crate::cli::FusionsArgs;
use crate::fusion_breakpoints::BreakpointStats;
use crate::fusion_index::FusionIndex;
use crate::fusion_vaf;

use super::reads::{junction_first_clip, read_sa_tag, soft_clip_lengths};
use super::scan::open_indexed_for_scan;
use super::{fusion_pair_label, revcomp, FusionRecord};
use std::path::Path;

// ─── Junction allele fraction (VAF) ─────────────────────────────────────────────
//
// For a call whose breakpoints converge, estimate the fraction of molecules at each
// breakpoint that carry the fusion — the junction VAF. We count evidence
// **at the junction** (option 3, the principled method): fragments that directly
// observe the breakpoint, split into
//     alt  = fragments soft-clipped AT the breakpoint (the split-read fusion signature)
//     ref  = fragments aligned continuously ACROSS the breakpoint (wild-type)
// and report VAF = alt / (alt + ref) with an exact Clopper–Pearson interval. Because
// "split vs spans the junction" is defined relative to the breakpoint (not at a fixed
// base), this is immune to the 1-base soft-clip coverage cliff and to 0/1-based
// ambiguity that make single-base coverage denominators fragile at a junction.
//
// A soft-clip is only counted as `alt` if it is CONFIRMED to read into the PARTNER gene.
// That is what makes the clip a fusion split rather than an alignment artifact, adapter
// remnant, or same-gene reference divergence — all of which clip at a breakpoint without
// crossing into the partner. Combined with locality (a co-capture chimera soft-clips at a
// random position, not at this breakpoint), this is why no E[C] subtraction is applied.
//
// Confirmation is the aligner's own statement, an optional sequence check, or the second
// pass's own finding (see `junction_evidence`):
//   * the read's `SA:Z:` tag places a supplementary alignment inside the partner locus
//     (`fusion_vaf::sa_maps_to_partner`) — MAPQ-aware, and robust on untiled-intron and
//     repeat flanks where the clip carries no indexed k-mers; OR
//   * with `--reference`, the clipped tail matches one of the four junction-anchored
//     partner reference frames at >= VAF_ANCHOR_MIN_ID identity
//     (`fusion_vaf::anchored_identity`), which recovers partner tails too short to earn
//     an SA; OR
//   * the fragment was RECRUITED by the second pass (`--second-pass`): its read carries a
//     block of the junction's own genome-novel k-mers — sequence manufactured by this
//     breakpoint and found nowhere in the reference, which is a junction-specific
//     statement STRONGER than an SA. Without this tier, exactly the fragments the second
//     pass exists to find (junction reads whose partner stub earns no SA and, without
//     --reference, no anchor) were dropped from `alt` as unconfirmed, biasing VAF down
//     most at low allele fraction — where the recruits are the margin.
// An earlier design counted partner-gene k-mers in the clip against a
// `VAF_MIN_PARTNER_KMERS` floor; that constant no longer exists anywhere in the tree.
//
// A gap-inclusive coverage figure at the retained flank (`sanity_depth`, the max over
// bp±VAF_FLANK_OFFSET) is emitted ALONGSIDE, clearly labelled, purely as a cross-check —
// NOT as the estimator. The two sides (gene A / gene B breakpoints) are combined by
// inverse-variance weighting with a discordance flag. Emit-only: no `filter` tag changes.

/// Half-width of the region fetched around a breakpoint. Must exceed the largest insert
/// size so a fragment whose mates straddle the breakpoint (gap) is seen for the sanity cov.
const VAF_FETCH_PAD: i64 = 1000;
/// Minimum converged breakpoint reads on BOTH sides before VAF is attempted.
const VAF_MIN_BREAKPOINT_READS: usize = 5;
/// A soft-clip boundary within this many bp of the breakpoint counts as a split read.
const VAF_SPLIT_WINDOW: i64 = 10;
/// Minimum soft-clip length (bp) for the split-read signature (shorter clips: adapter/qual).
pub(crate) const VAF_MIN_CLIP: u32 = 15;
/// Flank offset (bp) for the option-1 sanity coverage (retained side = max of the two).
const VAF_FLANK_OFFSET: i64 = 2;
/// Minimum matched bp on EACH side of the junction for a read to count as a continuous
/// reference (wild-type) span.
const VAF_REF_MARGIN: i64 = 20;
/// A read's SA (or mate) is accepted as "into the partner" when it lands within this pad of the
/// partner gene's annotated body — gene-level localization is all that's needed.
const VAF_PARTNER_PAD: i64 = 2000;
/// Half-width (bp) of the partner-reference window fetched for anchored clip realignment.
const VAF_REF_WINDOW: i64 = 80;
/// Anchored-realignment acceptance: a clip's junction-first bases must match a partner-reference
/// frame at >= VAF_ANCHOR_MIN_ID over its first VAF_ANCHOR_PROBE bases (>= VAF_ANCHOR_MIN_INFORM
/// compared), within +-VAF_ANCHOR_OFFSET bp. Anchored at the junction base, so an out-of-phase
/// repeat (a different Alu copy) cannot pass — the repeat-robust replacement for the k-mer check.
const VAF_ANCHOR_PROBE: usize = 40;
const VAF_ANCHOR_MIN_INFORM: usize = 15;
const VAF_ANCHOR_MIN_ID: f64 = 0.85;
const VAF_ANCHOR_OFFSET: i64 = 3;

/// Junction evidence at one breakpoint side.
struct JunctionEvidence {
    /// Fragments split (soft-clipped) at the breakpoint — the fusion (alt) allele.
    alt: u64,
    /// Of `alt`, the splits confirmed ONLY by second-pass recruit membership (neither an
    /// SA into the partner nor an anchored-realignment match). Disclosure: the reader of
    /// a VAF that moved between versions can see how much of it rests on the new tier.
    alt_recruit: u64,
    /// Fragments spanning the breakpoint with continuous alignment — the reference allele.
    ref_span: u64,
    /// Option-1 sanity cross-check: gap-inclusive fragment coverage at the retained flank.
    sanity_depth: u64,
}

/// VAF at one breakpoint side: the principled counts + Clopper–Pearson, plus the sanity cov.
#[derive(Clone, Copy)]
struct SideJunctionVaf {
    alt: u64,
    alt_recruit: u64,
    ref_span: u64,
    vaf: fusion_vaf::SideVaf,
    sanity_depth: u64,
}

/// One junction's VAF (audit 6 C6-023): the breakpoints TSV row it was anchored on, by that
/// row's (`isoform`, `contig_idx`) (`None` for a pair's pooled row), and its estimate.
#[derive(Clone, Copy)]
pub(crate) struct JunctionVaf {
    pub(crate) junction: Option<(usize, usize)>,
    pub(crate) vaf: CallVaf,
}

/// Every VAF the pass measured, aligned with `records`.
pub(crate) struct Vafs {
    /// Per record, its representative junction's VAF (the pair's first breakpoints row): the calls
    /// TSV's and parquet's `vaf` columns. `None` where it does not apply.
    pub(crate) calls: Vec<Option<CallVaf>>,
    /// Per record, the VAF of every breakpoints TSV row it could be measured on, in row order:
    /// the VAF TSV's rows and each junction's own VCF records.
    pub(crate) junctions: Vec<Vec<JunctionVaf>>,
}

impl Vafs {
    fn none(n: usize) -> Self {
        Vafs {
            calls: vec![None; n],
            junctions: vec![Vec::new(); n],
        }
    }

    /// Record `ri`'s VAF at its junction `ji` (its index in the pair's `JunctionCall` list, which
    /// is the junction's `isoform`), when that junction is a breakpoints TSV row and was measured.
    pub(crate) fn at_junction(&self, ri: usize, ji: usize) -> Option<&CallVaf> {
        self.junctions
            .get(ri)?
            .iter()
            .find(|j| j.junction.map(|x| x.0) == Some(ji))
            .map(|j| &j.vaf)
    }
}

/// Per-call VAF: both breakpoint sides plus the combined estimate.
#[derive(Clone, Copy)]
pub(crate) struct CallVaf {
    /// Pair-level k-mer support, for reference (NOT the VAF numerator — see `alt`).
    support: i32,
    side_a: SideJunctionVaf,
    side_b: SideJunctionVaf,
    pub(crate) combined: fusion_vaf::CombinedVaf,
}

impl CallVaf {
    /// One side's `(ref_span, alt, raw VAF)` — `a` for the `pair_key.0` side, which is the
    /// record's `gene_a` only while `gene_a_is_pair_key_0`. What the VCF's per-breakend
    /// `VF`/`AF` sample fields are read from.
    pub(crate) fn side(&self, a: bool) -> (u64, u64, f64) {
        let s = if a { &self.side_a } else { &self.side_b };
        (s.ref_span, s.alt, s.vaf.vaf_raw)
    }
}

/// The four candidate junction-first reference frames around partner junction base `j` on
/// `chrom` (both directions × both strands), for anchored clip realignment. The true fusion
/// orientation matches exactly one; an unrelated/out-of-phase repeat matches none. Empty on a
/// reference-fetch failure. `w` is the window half-width.
fn partner_ref_frames(fai: &mut IndexedFasta, chrom: &str, j: i64, w: i64) -> Vec<Vec<u8>> {
    let up = |b: u8| b.to_ascii_uppercase();
    // `fetch` end is inclusive.
    let right = match fai.fetch(chrom, j.max(0) as usize, (j + w - 1).max(0) as usize) {
        Ok(s) => s.iter().map(|&b| up(b)).collect::<Vec<u8>>(),
        Err(_) => return vec![],
    };
    let left = match fai.fetch(chrom, (j - w + 1).max(0) as usize, j.max(0) as usize) {
        Ok(s) => s.iter().map(|&b| up(b)).collect::<Vec<u8>>(),
        Err(_) => return vec![],
    };
    let left_rev: Vec<u8> = left.iter().rev().copied().collect();
    vec![revcomp(&right), left_rev, right, revcomp(&left)]
}

/// Refine the junction to the data: the mode of soft-clip boundary positions of reads whose
/// supplementary alignment maps to the partner locus `[plo, phi]` on `partner_chrom`. The caller's
/// k-mer breakpoint estimate `bp` is only the fetch center (it can be tens–hundreds of bp off);
/// the split-read cluster is the true junction. Falls back to `bp` if none are found.
fn derive_junction_anchor(
    reader: &mut bam::IndexedReader,
    tid: u32,
    bp: i64,
    pad: i64,
    partner_chrom: &str,
    plo: i64,
    phi: i64,
) -> Result<i64> {
    let start = (bp - pad).max(0);
    reader
        .fetch(bam::FetchDefinition::Region(
            tid as i32,
            start,
            bp + pad + 1,
        ))
        .with_context(|| format!("VAF anchor fetch failed at tid {tid} bp {bp}"))?;
    let mut votes: HashMap<i64, u32> = HashMap::new();
    let mut record = bam::Record::new();
    while let Some(res) = reader.read(&mut record) {
        res?;
        if record.is_unmapped()
            || record.is_secondary()
            || record.is_supplementary()
            || record.is_duplicate()
            || record.is_quality_check_failed()
        {
            continue;
        }
        let Some(sa) = read_sa_tag(&record) else {
            continue;
        };
        if !fusion_vaf::sa_maps_to_partner(&sa, partner_chrom, plo, phi) {
            continue;
        }
        let cig = record.cigar();
        let (lead, trail) = soft_clip_lengths(&cig);
        if lead >= VAF_MIN_CLIP && lead >= trail {
            *votes.entry(record.pos()).or_insert(0) += 1;
        } else if trail >= VAF_MIN_CLIP {
            *votes.entry(cig.end_pos()).or_insert(0) += 1;
        }
    }
    // Highest vote count wins; ties break to the SMALLEST position so the anchor is
    // deterministic. `max_by_key` alone would return whichever tied entry `HashMap`
    // iteration happened to visit last — and that order is randomized per process, so two
    // runs over byte-identical input could pick different junction anchors and report
    // different VAFs. Every other modal/max reducer in the caller (`modal_chrom`,
    // `modal_breakpoints`, `fragment_top_pair`, `place`) tie-breaks explicitly; this one
    // did not.
    Ok(votes
        .into_iter()
        .max_by(|a, b| a.1.cmp(&b.1).then_with(|| b.0.cmp(&a.0)))
        .map(|(p, _)| p)
        .unwrap_or(bp))
}

/// Classify duplicate-free fragments crossing the data-derived junction `p` into fusion (`alt`)
/// vs wild-type (`ref_span`). A fragment is `alt` if a read *splits* at `p` and confirms the
/// partner — its `SA` maps to the partner locus, its qname is in `recruits` (the second pass
/// found the junction's genome-novel k-mers on it — junction-specific by construction), or
/// (when `frames` is given) its clipped tail matches the partner reference anchored in phase
/// (recovers short partner tails that don't earn an SA) — OR it *straddles* `p` with its mate
/// in the partner locus. `ref_span` = fragments aligned continuously across `p`. A clip at `p`
/// that confirms nothing is uninformative (excluded from both). The option-1 gap-inclusive
/// `sanity_depth` is counted in the same pass.
///
/// Duplicate-flagged records are skipped here and in `derive_junction_anchor` even under
/// `--keep-duplicate-flagged`: fragments are counted by qname with no molecule identity, so the
/// copies of one molecule would each count in `alt` and in depth.
#[allow(clippy::too_many_arguments)]
fn junction_evidence(
    reader: &mut bam::IndexedReader,
    tid: u32,
    p: i64,
    pad: i64,
    partner_tid: Option<u32>,
    partner_chrom: &str,
    plo: i64,
    phi: i64,
    frames: Option<&[Vec<u8>]>,
    recruits: Option<&HashSet<String>>,
) -> Result<JunctionEvidence> {
    let start = (p - pad).max(0);
    reader
        .fetch(bam::FetchDefinition::Region(tid as i32, start, p + pad + 1))
        .with_context(|| format!("VAF fetch failed at tid {tid} p {p}"))?;
    let mut alt_split: HashSet<Vec<u8>> = HashSet::new();
    // Splits whose ONLY confirmation is recruit membership, for the disclosure count.
    // A subset of `alt_split`; kept as qnames so precedence pruning applies to both.
    let mut alt_split_recruit: HashSet<Vec<u8>> = HashSet::new();
    let mut alt_mate: HashSet<Vec<u8>> = HashSet::new();
    let mut span: HashSet<Vec<u8>> = HashSet::new();
    let mut cov_left: HashSet<Vec<u8>> = HashSet::new();
    let mut cov_right: HashSet<Vec<u8>> = HashSet::new();
    let bp_l = p - VAF_FLANK_OFFSET;
    let bp_r = p + VAF_FLANK_OFFSET;
    let mut record = bam::Record::new();
    while let Some(res) = reader.read(&mut record) {
        res?;
        if record.is_unmapped()
            || record.is_secondary()
            || record.is_supplementary()
            || record.is_duplicate()
            || record.is_quality_check_failed()
        {
            continue;
        }
        let cig = record.cigar();
        let aln_start = record.pos();
        let aln_end = cig.end_pos();
        let (lead, trail) = soft_clip_lengths(&cig);
        let qname = record.qname().to_vec();

        // Option-1 sanity coverage (gap-inclusive) at the two flanks — labeled cross-check only.
        let proper = record.is_paired()
            && record.is_proper_pair()
            && !record.is_mate_unmapped()
            && record.tid() == record.mtid();
        let mpos = record.mpos();
        let isize = record.insert_size();
        if fusion_vaf::fragment_covers_position(bp_l, aln_start, aln_end, proper, mpos, isize) {
            cov_left.insert(qname.clone());
        }
        if fusion_vaf::fragment_covers_position(bp_r, aln_start, aln_end, proper, mpos, isize) {
            cov_right.insert(qname.clone());
        }

        let lead_at = lead >= VAF_MIN_CLIP && (aln_start - p).abs() <= VAF_SPLIT_WINDOW;
        let trail_at = trail >= VAF_MIN_CLIP && (aln_end - p).abs() <= VAF_SPLIT_WINDOW;
        if lead_at || trail_at {
            let sa_ok = read_sa_tag(&record)
                .map(|sa| fusion_vaf::sa_maps_to_partner(&sa, partner_chrom, plo, phi))
                .unwrap_or(false);
            let anchored_ok = !sa_ok
                && match frames {
                    Some(fr) => {
                        let seq = record.seq().as_bytes();
                        let clip = junction_first_clip(&seq, lead_at, lead, trail);
                        fr.iter().any(|f| {
                            fusion_vaf::anchored_identity(
                                &clip,
                                f,
                                VAF_ANCHOR_PROBE,
                                VAF_ANCHOR_MIN_INFORM,
                                VAF_ANCHOR_OFFSET,
                            ) >= VAF_ANCHOR_MIN_ID
                        })
                    }
                    None => false,
                };
            // Second-pass recruit membership: the pass already proved this molecule
            // carries the junction's genome-novel k-mers. Checked LAST so the
            // disclosure count names only splits that NOTHING else confirmed.
            let recruit_ok = !sa_ok
                && !anchored_ok
                && recruits
                    .is_some_and(|s| std::str::from_utf8(&qname).is_ok_and(|q| s.contains(q)));
            if sa_ok || anchored_ok || recruit_ok {
                if recruit_ok {
                    alt_split_recruit.insert(qname.clone());
                }
                alt_split.insert(qname);
            }
            continue; // a clipped read is not a clean reference span
        }
        // Wild-type reference: aligned continuously across `p`.
        if aln_start <= p - VAF_REF_MARGIN && aln_end >= p + VAF_REF_MARGIN {
            span.insert(qname);
            continue;
        }
        // Mate-spanning fusion fragment: mate aligned in the partner locus (junction in the gap).
        if let Some(ptid) = partner_tid {
            if record.mtid() == ptid as i32 && mpos >= plo && mpos <= phi {
                alt_mate.insert(qname);
            }
        }
    }
    // Precedence: a fragment counted as a split is not also mate/ref; a mate is not also ref.
    for q in &alt_split {
        alt_mate.remove(q);
        span.remove(q);
    }
    for q in &alt_mate {
        span.remove(q);
    }
    Ok(JunctionEvidence {
        alt: (alt_split.len() + alt_mate.len()) as u64,
        alt_recruit: alt_split_recruit
            .iter()
            .filter(|q| alt_split.contains(*q))
            .count() as u64,
        ref_span: span.len() as u64,
        sanity_depth: cov_left.len().max(cov_right.len()) as u64,
    })
}

/// Annotated body window `[lo, hi]` of gene `gidx` on its chromosome, padded, for partner-locus
/// SA/mate localization.
fn gene_window<HS: std::hash::BuildHasher + Sync>(
    index: &FusionIndex<HS>,
    gidx: u32,
) -> (String, i64, i64) {
    let i = gidx as usize;
    (
        index.gene_chroms[i].clone(),
        index.gene_tx_start[i] - VAF_PARTNER_PAD,
        index.gene_tx_end[i] + VAF_PARTNER_PAD,
    )
}

/// Estimate VAF for one call at one of its junctions (`stats`, a breakpoints TSV row), or `None`
/// if that junction's breakpoints have not converged on both sides or a locus is missing from the
/// BAM header. `fai`, when present, enables anchored clip realignment (recovers short partner
/// tails); without it the estimate uses SA + mate-spanning.
fn vaf_for_call<HS: std::hash::BuildHasher + Sync>(
    r: &FusionRecord,
    stats: &BreakpointStats,
    index: &FusionIndex<HS>,
    fai: Option<&mut IndexedFasta>,
    reader: &mut bam::IndexedReader,
    alpha: f64,
    recruits: Option<&HashSet<String>>,
) -> Option<CallVaf> {
    // VAF needs per-gene transcript bounds to place the partner window (gene_window). On a
    // legacy index without strand/tx coords those bounds are all 0, so the partner window
    // collapses to (chrom, -2000..+2000) around position 0 and `alt` is systematically
    // undercounted (VAF biased toward 0). Report NA rather than a silently wrong number.
    if !index.has_strand {
        return None;
    }
    if stats.bp_a_n < VAF_MIN_BREAKPOINT_READS || stats.bp_b_n < VAF_MIN_BREAKPOINT_READS {
        return None;
    }
    let bp_a = stats.bp_a?.round() as i64;
    let bp_b = stats.bp_b?.round() as i64;
    let tid_a = reader.header().tid(stats.chrom_a.as_bytes())?;
    let tid_b = reader.header().tid(stats.chrom_b.as_bytes())?;
    // Partner of side a is gene_b (and vice versa): the clip at gene_a's junction reads into gene_b.
    let (pchrom_a, plo_a, phi_a) = gene_window(index, stats.gene_b_idx);
    let (pchrom_b, plo_b, phi_b) = gene_window(index, stats.gene_a_idx);
    let ptid_a = reader.header().tid(pchrom_a.as_bytes());
    let ptid_b = reader.header().tid(pchrom_b.as_bytes());

    // Anchor each junction to its own split-read cluster (not the caller's k-mer estimate).
    let p_a =
        derive_junction_anchor(reader, tid_a, bp_a, VAF_FETCH_PAD, &pchrom_a, plo_a, phi_a).ok()?;
    let p_b =
        derive_junction_anchor(reader, tid_b, bp_b, VAF_FETCH_PAD, &pchrom_b, plo_b, phi_b).ok()?;

    // Partner-reference frames for anchored realignment: side a's clip reads into gene_b at p_b.
    // One `&mut` reader, two windows — reborrow rather than consuming the Option, so the
    // caller keeps it for the next record.
    let (frames_a, frames_b) = match fai {
        Some(f) => (
            Some(partner_ref_frames(f, &pchrom_a, p_b, VAF_REF_WINDOW)),
            Some(partner_ref_frames(f, &pchrom_b, p_a, VAF_REF_WINDOW)),
        ),
        None => (None, None),
    };

    let ev_a = junction_evidence(
        reader,
        tid_a,
        p_a,
        VAF_FETCH_PAD,
        ptid_a,
        &pchrom_a,
        plo_a,
        phi_a,
        frames_a.as_deref(),
        recruits,
    )
    .ok()?;
    let ev_b = junction_evidence(
        reader,
        tid_b,
        p_b,
        VAF_FETCH_PAD,
        ptid_b,
        &pchrom_b,
        plo_b,
        phi_b,
        frames_b.as_deref(),
        recruits,
    )
    .ok()?;

    // No E[C] subtraction: locality (the split-read cluster) already excludes diffuse chimera.
    let side_a = fusion_vaf::side_vaf(ev_a.alt, ev_a.alt + ev_a.ref_span, 0.0, 0.0, alpha);
    let side_b = fusion_vaf::side_vaf(ev_b.alt, ev_b.alt + ev_b.ref_span, 0.0, 0.0, alpha);
    // No evaluable depth on either side → no VAF for this call at all, rather than a row of
    // zeros that reads as a measured absence.
    let combined = fusion_vaf::combine_sides(&[side_a, side_b], alpha)?;
    Some(CallVaf {
        support: r.supporting_fragments,
        side_a: SideJunctionVaf {
            alt: ev_a.alt,
            alt_recruit: ev_a.alt_recruit,
            ref_span: ev_a.ref_span,
            vaf: side_a,
            sanity_depth: ev_a.sanity_depth,
        },
        side_b: SideJunctionVaf {
            alt: ev_b.alt,
            alt_recruit: ev_b.alt_recruit,
            ref_span: ev_b.ref_span,
            vaf: side_b,
            sanity_depth: ev_b.sanity_depth,
        },
        combined,
    })
}

/// Compute VAF for every call at every one of its breakpoints TSV rows (aligned with `records`):
/// one VAF per passing junction (audit 6 C6-023), the first row's standing for the call. Each
/// junction is anchored at its own breakpoints, so a pair with two passing junctions costs one
/// more pair of indexed fetches around its second junction's breakpoints.
fn compute_fusion_vaf<HS: std::hash::BuildHasher + Sync>(
    records: &[FusionRecord],
    breakpoint_stats: &HashMap<String, Vec<BreakpointStats>>,
    index: &FusionIndex<HS>,
    mut fai: Option<&mut IndexedFasta>,
    reader: &mut bam::IndexedReader,
    alpha: f64,
    recruited_names: &HashMap<(u32, u32), HashSet<String>>,
) -> Vafs {
    let mut out = Vafs {
        calls: Vec::with_capacity(records.len()),
        junctions: Vec::with_capacity(records.len()),
    };
    for r in records {
        let label = fusion_pair_label(r.pair_key, &index.gene_names);
        let rows = breakpoint_stats
            .get(&label)
            .map(Vec::as_slice)
            .unwrap_or(&[]);
        let measured: Vec<Option<CallVaf>> = rows
            .iter()
            .map(|s| {
                vaf_for_call(
                    r,
                    s,
                    index,
                    fai.as_deref_mut(),
                    reader,
                    alpha,
                    recruited_names.get(&r.pair_key),
                )
            })
            .collect();
        out.calls.push(measured.first().copied().flatten());
        out.junctions.push(
            rows.iter()
                .zip(measured)
                .filter_map(|(s, v)| {
                    Some(JunctionVaf {
                        junction: s.junction,
                        vaf: v?,
                    })
                })
                .collect(),
        );
    }
    out
}

/// Rich VAF TSV, one row per measured junction (per breakpoints TSV row; audit 6 C6-023), in
/// record order then the rows' order, so a call's representative junction comes first. `vaf*` =
/// principled junction VAF (alt / (alt+ref), option 3); `sanity_*` = the option-1 coverage
/// cross-check, NOT the estimate.
pub(super) fn write_fusion_vaf_tsv(
    records: &[FusionRecord],
    vafs: &[Vec<JunctionVaf>],
    output: &Path,
) -> Result<()> {
    use std::io::Write;
    let sanity_vaf = |alt: u64, depth: u64| -> f64 {
        if depth > 0 {
            alt as f64 / depth as f64
        } else {
            0.0
        }
    };
    let mut w = crate::out_file::OutFile::create(output)
        .with_context(|| format!("failed to create fusion VAF TSV: {}", output.display()))?;
    writeln!(
        w,
        "sample_id\tgene_a\tgene_b\tsupport\t\
         alt_a\tref_a\tdepth_a\tvaf_a\tvaf_a_lo\tvaf_a_hi\tsanity_depth_a\tsanity_vaf_a\t\
         alt_b\tref_b\tdepth_b\tvaf_b\tvaf_b_lo\tvaf_b_hi\tsanity_depth_b\tsanity_vaf_b\t\
         vaf\tvaf_lo\tvaf_hi\tq_pvalue\tsides_discordant\t\
         alt_recruit_a\talt_recruit_b\tisoform\tcontig_idx"
    )?;
    for (r, jv) in records
        .iter()
        .zip(vafs)
        .flat_map(|(r, v)| v.iter().map(move |j| (r, j)))
    {
        let cv = &jv.vaf;
        let (isoform, contig_idx) = match jv.junction {
            Some((i, c)) => (i.to_string(), c.to_string()),
            None => ("NA".to_string(), "NA".to_string()),
        };
        // `cv.side_a` is always the `pair_key.0` side, but `r.gene_a`/`r.gene_b` are swapped
        // IN PLACE by `reorient_five_prime_three_prime`, which runs BEFORE `compute_call_vafs`.
        // Emitting `side_a` under the `gene_a` header without consulting the swap flag
        // therefore attributed every per-side column to the wrong partner on roughly half of
        // orientation-resolved calls. The breakpoints TSV writer and `fusion_junctions.rs`
        // both flip correctly; this writer was the one consumer that did not.
        // The combined columns are order-symmetric and were never affected.
        let (a, b) = if r.gene_a_is_pair_key_0 {
            (&cv.side_a, &cv.side_b)
        } else {
            (&cv.side_b, &cv.side_a)
        };
        let c = &cv.combined;
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t\
             {}\t{}\t{}\t{:.5}\t{:.5}\t{:.5}\t{}\t{:.5}\t\
             {}\t{}\t{}\t{:.5}\t{:.5}\t{:.5}\t{}\t{:.5}\t\
             {:.5}\t{:.5}\t{:.5}\t{:.4}\t{}\t{}\t{}\t{}\t{}",
            r.sample_id,
            r.gene_a,
            r.gene_b,
            cv.support,
            a.alt,
            a.ref_span,
            a.alt + a.ref_span,
            a.vaf.vaf_raw,
            a.vaf.ci_raw_lo,
            a.vaf.ci_raw_hi,
            a.sanity_depth,
            sanity_vaf(a.alt, a.sanity_depth),
            b.alt,
            b.ref_span,
            b.alt + b.ref_span,
            b.vaf.vaf_raw,
            b.vaf.ci_raw_lo,
            b.vaf.ci_raw_hi,
            b.sanity_depth,
            sanity_vaf(b.alt, b.sanity_depth),
            c.vaf,
            c.ci_lo,
            c.ci_hi,
            c.q_pvalue,
            c.discordant,
            a.alt_recruit,
            b.alt_recruit,
            isoform,
            contig_idx,
        )?;
    }
    w.commit()
}

// ─── Junction VAF computation ───────────────────────────────────────────────────

/// Whether this run computes junction VAF: only when `--fusion-vaf-output` asks for it. VAF is
/// research-only, not a calling output, so no other output runs the pass on its own: without
/// the flag the calls TSV's `vaf`/`vaf_ci_*` columns are NA and the VCF carries no VAF field
/// (`KS_VAF`/`KS_VAF_CI`, `VF`/`AF`) and no definition of one. With it, all three carry the same
/// values from this one pass. (v0.1.21 also ran it for `--vcf-output`; v0.1.22 restores the
/// earlier rule.) `--fastq` refuses `--fusion-vaf-output` up front, so a FASTQ run never gets here.
pub(super) fn vaf_requested(args: &FusionsArgs) -> bool {
    args.fusion_vaf_output.is_some()
}

/// Compute per-call junction VAF (see [`vaf_requested`]). Opens an indexed reader over
/// `args.bam`; returns all-`None` (aligned with `records`) when VAF is not requested or the BAM
/// cannot be opened for indexed access.
pub(super) fn compute_call_vafs<HS: std::hash::BuildHasher + Sync>(
    args: &FusionsArgs,
    records: &[FusionRecord],
    breakpoint_stats: &HashMap<String, Vec<BreakpointStats>>,
    index: &FusionIndex<HS>,
    // `--second-pass` recruit qnames per pair (empty map with the pass off): the third
    // alt-confirmation tier. See the module comment and `junction_evidence`.
    recruited_names: &HashMap<(u32, u32), HashSet<String>>,
) -> Vafs {
    if !vaf_requested(args) {
        return Vafs::none(records.len());
    }
    match open_indexed_for_scan(args) {
        Ok(mut reader) => {
            // Optional reference enables anchored clip realignment (recovers short partner
            // tails, e.g. into repeat/untiled flanks). Without it: SA + mate-spanning only.
            let mut fai = args.reference.as_ref().and_then(|p| match IndexedFasta::open(p) {
                Ok(f) => Some(f),
                Err(e) => {
                    info!(error = %e, "VAF: --reference could not be opened; anchored realignment disabled");
                    None
                }
            });
            // Guard against a reference whose contig naming does not match the BAM (e.g. "21"
            // vs "chr21"): anchored realignment would otherwise SILENTLY no-op on every call,
            // undercounting alt.
            //
            // This deliberately does NOT probe with a trial fetch. That was the previous
            // implementation, and it was the bug: rust-htslib 0.47.1 hands the raw
            // `faidx_fetch_seq64` pointer to `CStr::from_ptr`, and htslib returns NULL for a
            // name absent from the index — so the probe written to DETECT a naming mismatch
            // dereferenced null on exactly the input it existed to catch, taking the run down
            // instead of degrading. `IndexedFasta` answers from the parsed `.fai`, touching no
            // htslib pointer.
            // header.target_names() aborts on a zero-target header (NULL array through
            // slice::from_raw_parts); take the first name via target_count/tid2name.
            let first_target =
                (reader.header().target_count() > 0).then(|| reader.header().tid2name(0).to_vec());
            let ref_contig_ok = match (&fai, first_target.as_deref()) {
                (Some(f), Some(name)) => {
                    let cn = String::from_utf8_lossy(name).into_owned();
                    f.sequences().iter().any(|(n, _)| *n == cn)
                }
                _ => true,
            };
            if !ref_contig_ok {
                info!(
                    "VAF: --reference does not contain the BAM's contigs (naming mismatch?); \
                       anchored realignment DISABLED, using SA + mate-spanning only"
                );
                fai = None;
            }
            if fai.is_none() && args.reference.is_none() {
                info!("VAF: no --reference; using SA + mate-spanning detection (no anchored realignment)");
            }
            let vafs = compute_fusion_vaf(
                records,
                breakpoint_stats,
                index,
                fai.as_mut(),
                &mut reader,
                0.05,
                recruited_names,
            );
            let n = vafs.calls.iter().filter(|v| v.is_some()).count();
            let nj: usize = vafs.junctions.iter().map(Vec::len).sum();
            info!(
                n_calls_with_vaf = n,
                n_junctions_with_vaf = nj,
                "junction VAF computed"
            );
            vafs
        }
        Err(e) => {
            info!(error = %e, "VAF requested but --bam is not indexed; emitting NA");
            Vafs::none(records.len())
        }
    }
}
