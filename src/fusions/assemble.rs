//! Between the pooled reads and the emitted contigs: junction identification across a
//! pair's contigs (merge-by-identity, the breakpoint representative), read-through clip
//! application, contig-private markers and the fragment labels they confer, foreign-
//! fragment repooling, and the assembly drivers. The de Bruijn walk itself lives in
//! `crate::fusion_assembly`; this module decides what goes in and what the results mean.

use std::collections::{HashMap, HashSet};

use tracing::info;

use crate::fusion_index::FusionIndex;

use super::measure::fusion_layout_track;
use super::scan::StageProgress;
use super::AsmRead;

/// Per-pair contig summary carried from assembly to the TSV writer.
pub(crate) struct PairContigMetrics {
    /// Longest assembled contig for the pair — the `contig_len` column.
    pub(crate) max_len: i64,
    /// Read-vs-contig agreement on the call's contig: its representative junction's (audit 7
    /// C7-013), else, with no representative junction, [`representative_contig`]'s. Not
    /// necessarily the contig `max_len` measures: a pair that bridged a short junction and also
    /// assembled a long single-gene arm reports the junction's agreement and the arm's length.
    pub(crate) mm: crate::fusion_report::AlignStats,
}

/// Index of a pair's fall-back contig: junction-bearing first, then longest, then lowest ordinal.
/// Used only for a pair with no representative junction; a call is otherwise described by its
/// representative junction's contig (audit 7 C7-013). `None` when nothing assembled above the
/// k-mer floor.
pub(super) fn representative_contig(
    contigs: &[crate::fusion_assembly::FusionContig],
    k: usize,
) -> Option<usize> {
    (0..contigs.len())
        .filter(|&i| contigs[i].seq.len() >= k)
        .min_by(|&a, &b| {
            let (ja, jb) = (
                contigs[a].junction_pos.is_some(),
                contigs[b].junction_pos.is_some(),
            );
            jb.cmp(&ja)
                .then(contigs[b].seq.len().cmp(&contigs[a].seq.len()))
                .then(a.cmp(&b))
        })
}

/// De-novo junction contig assembly + FASTA emission (--fusion-contigs-output). Run AFTER
/// every filter stage so each contig can be tagged with the fusion's FINAL `filter` outcome.
/// Assembly is cheap next to the read scan, even assembling all candidates,
/// so it runs for EVERY candidate pair present in `contig_reads`, not just PASS — the
/// disagreements between "assembled a clean A->B junction" and the filter's verdict are the
/// diagnostically interesting rows, and a future filter signal. Returns the per-pair contig
/// summary behind the `contig_len` / `contig_mm_*` TSV columns; empty when neither
/// --fusion-contigs-output nor --fusion-novel-kmers-output was requested (these columns are
/// gated on those flags, exactly as `contig_len` already was — no new second-pass predicate is
/// involved).
/// Assemble every candidate pair's contigs ONCE, up front.
///
/// Three call sites used to do this independently — the contigs FASTA writer, the
/// HTML report, and the junction caller — each rebuilding the same de Bruijn graph
/// from the same reads with identical arguments, so a single run could assemble the
/// same pair three times.
///
/// Sharing one assembly is also the precondition for junction-level calling: the
/// junctions have to exist before breakpoint estimates or filters can be attributed
/// to them, which is exactly what running assembly last used to prevent.
/// Describe each pair's junctions so breakpoint estimates can be attributed to them.
///
/// Keyed by fusion label, matching `breakpoint_stats`.
///
/// Gene sides follow PAIR_KEY order, deliberately, not the biological 5'->3' order.
/// `reorient_five_prime_three_prime` runs after the breakpoint pass, so `gene_a_is_pair_key_0`
/// is not set yet — and more importantly the accumulator's `gene_a_idx` was fixed at
/// accumulation time from `pair_key`. Using anything else here would attribute side A's
/// mates against side B's breakpoint.
/// The junctions a pair's breakpoints may be read from (F-015), by index in the pair's
/// `JunctionCall` order: its PASS junctions not oriented AGAINST it, those whose own 5'->3' order
/// (`own`) is the pair's (`pair`) and those with no order of their own (a contig reading one gene
/// in sense and the other antisense, or an unplaced run: D3). `own` is what each junction says
/// about the pair's order (`Orientations::junction_order`), not its contig's raw first A->B
/// transition: a junction whose anatomy is `undetermined` (it may carry either order) or
/// `reciprocal` (both) names none (`None`), so it is never against the pair (FIXREP-2). Every
/// PASS junction is eligible when the pair
/// has no order (none of them oriented, or two that disagree, as on a balanced reciprocal
/// translocation), or when no PASS junction carries the pair's order (D2); every junction when
/// none passes, so a pair that is not a call still has a breakpoints row. A pair with a junction
/// therefore always has one to be represented by. A junction that did not pass never sets a
/// call's breakpoints, and neither does the reciprocal of the junction that sets the pair's
/// order. (The pair's order is voted by its PASS junctions' own orders, so a pair whose order no
/// PASS junction carries does not arise from a run; D2 keeps the rule total.) Chosen after the
/// verdicts, from them; no verdict reads the result.
///
/// Until D2/D3 only the PASS junctions carrying the pair's order were eligible: a junction with
/// no order of its own was left out however strong (so one below the spanning gate could
/// represent a call one of whose junctions cleared it), and a pair whose order no PASS junction
/// carried had no representative at all.
pub(super) fn breakpoint_junctions(
    pass: &[bool],
    own: &[super::contig_geometry::FivePrime],
    pair: super::contig_geometry::FivePrime,
) -> Vec<usize> {
    let passing: Vec<usize> = (0..pass.len()).filter(|&j| pass[j]).collect();
    if passing.is_empty() {
        return (0..pass.len()).collect();
    }
    let order = |j: usize| own.get(j).copied().flatten();
    match pair {
        // D2: no PASS junction carries the pair's order.
        Some(o) if passing.iter().all(|&j| order(j) != Some(o)) => passing,
        // D3: only a junction oriented against the pair is left out.
        Some(o) => passing
            .into_iter()
            .filter(|&j| order(j) != Some(!o))
            .collect(),
        None => passing,
    }
}

/// How strong one junction's evidence is, for [`representative_junction`]. Ranked only by
/// [`rank_key`], which puts the pair's order between the gate and the molecule counts (CRIT-1);
/// deliberately not `Ord`, so nothing can rank junctions by these fields alone.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct JunctionStrength {
    /// The junction gate (`fusion_junctions::junction_passes`): its own verdict plus the
    /// spanning floor, as the junction TSV's `junction_pass` writes it.
    pub(super) gated_pass: bool,
    /// Independent molecules on the junction's contig (`ContigEvidence::independent`), the
    /// number `--min-contig-molecules` judged; 0 when the contig has no evidence row.
    pub(super) n_independent: usize,
    /// Spanning fragments (`JunctionCall::n_spanning`).
    pub(super) n_spanning: usize,
}

/// The ONE junction that represents a pair in every pair-level view: the call card's
/// breakpoints, the breakpoints TSV, the report's pair-level modal block, the VAF anchor
/// (audit 6 C6-023) and, for a PASS call none of whose junctions clears the spanning gate, the
/// VCF's call record (`FILTER=junction_span`) and the junction its anatomy is computed for (D1).
/// Computed once, in `listed_junctions`, and handed to each; for a gate-failed call whose
/// representative does not decompose, phase 2 hands on the next of [`ranked_junctions`] that
/// does instead (critic X-1). Among the junctions [`breakpoint_junctions`] allows, the first by
/// [`rank_key`]: gated, then carrying the pair's order, then independent molecules, then
/// spanning fragments (CRIT-1); a tie keeps the earlier junction (`JunctionCall` order,
/// dominant first). Nothing it reads comes from an alignment, so the same reads aligned or not give the
/// same junction. Chosen after the verdicts, from them; no verdict reads the result.
///
/// It used to be two rules: the card took the strongest passing junction, the other views the
/// one whose alignment-derived breakpoint estimates spread least, so a strong junction with
/// scattered concordant mates and a weak one with a few clean split reads put two junctions
/// under one heading, and which one the breakpoints TSV described depended on the aligner.
pub(super) fn representative_junction(
    pass: &[bool],
    own: &[super::contig_geometry::FivePrime],
    pair: super::contig_geometry::FivePrime,
    strength: &[JunctionStrength],
) -> Option<usize> {
    ranked_junctions(pass, own, pair, strength).first().copied()
}

/// The junctions [`breakpoint_junctions`] allows, in the order [`representative_junction`] ranks
/// them: strongest first by [`rank_key`], a tie keeping the earlier junction. Its first is the
/// representative. For a PASS call none of whose junctions clears the spanning gate the rest are
/// the fall-backs, in order, when the representative does not decompose against the reference
/// (critic X-1: `fusions::mod` phase 2).
pub(super) fn ranked_junctions(
    pass: &[bool],
    own: &[super::contig_geometry::FivePrime],
    pair: super::contig_geometry::FivePrime,
    strength: &[JunctionStrength],
) -> Vec<usize> {
    let mut out: Vec<usize> = breakpoint_junctions(pass, own, pair)
        .into_iter()
        .filter(|&j| j < strength.len())
        .collect();
    sort_by_rank(&mut out, own, pair, strength);
    out
}

/// THE REPRESENTATIVE RANK (CRIT-1), one key for every place junctions of a pair are ranked (the
/// representative and its X-1 fall-backs, [`ranked_junctions`]; the order the pair-level views
/// list the gated junctions after it, `fusions::mod`), compared as a tuple, larger first:
///
/// 1. `gated_pass`: the junction gate (its own verdict plus the spanning floor);
/// 2. carries the pair's order: its own 5'->3' order (`own`, what its anatomy says,
///    `Orientations::junction_order`) is the pair's (`pair`). A junction with no order of its own
///    (an `undetermined` or `reciprocal` anatomy, a sense/antisense contig, an unplaced run) is
///    eligible (D3, FIXREP-2) but ranks below a gated one that names the order the call is
///    reported in; with no pair order, no junction carries it and this key ties;
/// 3. `n_independent`, then 4. `n_spanning`.
///
/// Why the order sits between the gate and the counts: FIXREP-2 let a gated junction whose
/// anatomy names no order compete, so that a call whose only gated junction is `undetermined`
/// is represented by it, not by an ungated one (the gate still ranks first). Ranked on counts
/// alone, that also moved the representative of every reciprocal call whose junctions all clear
/// the gate: the `A::B::A'` contig's `undetermined` junction, usually the larger, displaced the
/// junction that carries the call's order from the card and the breakpoints TSV, while calls
/// and VCF were unchanged (CRIT-1).
pub(super) fn rank_key(
    j: usize,
    own: &[super::contig_geometry::FivePrime],
    pair: super::contig_geometry::FivePrime,
    strength: &[JunctionStrength],
) -> (bool, bool, usize, usize) {
    let s = strength[j];
    let carries_order = pair.is_some() && own.get(j).copied().flatten() == pair;
    (s.gated_pass, carries_order, s.n_independent, s.n_spanning)
}

/// Sort junction indices by [`rank_key`], strongest first; a full tie keeps the earlier junction
/// (`JunctionCall` order, dominant first).
pub(super) fn sort_by_rank(
    js: &mut [usize],
    own: &[super::contig_geometry::FivePrime],
    pair: super::contig_geometry::FivePrime,
    strength: &[JunctionStrength],
) {
    js.sort_by(|&x, &y| {
        rank_key(y, own, pair, strength)
            .cmp(&rank_key(x, own, pair, strength))
            .then(x.cmp(&y))
    });
}

/// Each pair's junction calls (`fusion_junctions::junction_calls`). `contig_ev` is every
/// contig's measured evidence, recruits credited: a cluster's representative is its complete
/// contig with the most independent molecules, counted exactly as the verdict's support floor
/// counts them (`ContigEvidence::independent`, 0 for a contig with no evidence row, as the
/// verdict reads it), so the junction is judged on the contig its evidence rests on.
pub(super) fn build_junctions<S1: std::hash::BuildHasher>(
    assembled: &HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    report_reads: &HashMap<(u32, u32), Vec<crate::fusion_report::ReadMeta>>,
    geometry: &super::contig_geometry::Geometry,
    contig_ev: &HashMap<(u32, u32), Vec<super::ContigEvidence>>,
    k: usize,
    // `--junction-straddle-max-insert` (`fusion_junctions::SpanTarget`).
    straddle_max_insert: i64,
    // The index's k-mer genes and multi-copy set, for each arm's panel-unique disclosure
    // (`fusion_junctions::panel_unique_arms`; `None` leaves it unknown).
    kmer_to_gene: &std::collections::HashMap<u64, u32, S1>,
    multi_copy: Option<&std::collections::HashSet<u64, S1>>,
) -> HashMap<(u32, u32), Vec<crate::fusion_junctions::JunctionCall>> {
    let mut out = HashMap::new();
    let mut prog = StageProgress::new("junction calling", assembled.len());
    for (pk, contigs) in assembled {
        prog.tick();
        let Some(reads) = report_reads.get(pk) else {
            continue;
        };
        let walls = |ci: usize| geometry.contig(*pk, ci).walls();
        // Each contig's further boundaries (the reciprocal join of an `A::B::A'` contig), each
        // with its own walls: a join is one junction however many contigs carry it (C6-024).
        let further = |ci: usize| geometry.further(*pk, ci).to_vec();
        let interval = |ci: usize| {
            let g = geometry.contig(*pk, ci);
            (g.junction_interval, g.junction_overlap)
        };
        let ev = contig_ev.get(pk);
        let independent = |ci: usize| {
            ev.and_then(|v| v.get(ci))
                .map_or(0, super::ContigEvidence::independent)
        };
        let mut calls = crate::fusion_junctions::junction_calls(
            contigs,
            reads,
            k,
            straddle_max_insert,
            &walls,
            &further,
            &interval,
            &independent,
        );
        for c in &mut calls {
            c.readings_ci = geometry
                .contig(*pk, c.contig_idx)
                .wall_readings
                .map(|r| [r.ci_a, r.ci_b]);
            c.panel_unique_arm = crate::fusion_junctions::panel_unique_arms(
                &contigs[c.contig_idx].seq,
                k,
                kmer_to_gene,
                multi_copy,
                *pk,
            );
        }
        if calls.is_empty() {
            continue; // no A->B contig: nothing to attribute, caller keeps pooled stats
        }
        out.insert(*pk, calls);
    }
    prog.finish();
    out
}

/// Emit each reciprocal sandwich contig's twin beside it (audit 7 C7-008,
/// `fusion_assembly::reciprocal_twin`): a contig through both joins of a reciprocal
/// translocation is a junction contig for each join, so every join gets its own junction, row,
/// evidence and verdict, whichever strand the assembler stored the contig on. Runs once, after
/// repool and before anything measures the contigs. The twin follows its original, with
/// `twin_of` naming the original's ordinal.
///
/// A twin claims a second join, so it is emitted only where the reference reads its junction as
/// one: its walls read (`WallReader::analyze`) say junction, not one locus (`one_locus ==
/// Some(false)`, the fact `nobreakpoint` reads). Gene labels alone read `X | Y | X` on a paralog
/// contig too (gene B's locus carrying a run of gene A's alleles), which has no join at all; and
/// an undecidable reading claims nothing either. Returns how many twins were added and how many
/// candidates were not twinned for that.
pub(super) fn add_reciprocal_twins<HS: std::hash::BuildHasher + Sync>(
    assembled: &mut HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    index: &FusionIndex<HS>,
    k: usize,
    walls: &mut super::contig_geometry::WallReader,
) -> anyhow::Result<(usize, usize)> {
    let lookup = |h: u64| index.kmer_to_gene.get(&h).copied();
    // Each pair's candidates, with the ordinal of the contig each twins.
    let mut candidates: HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>> =
        HashMap::new();
    let mut of: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    for (pk, contigs) in assembled.iter() {
        for (ci, c) in contigs.iter().enumerate() {
            if let Some(t) = crate::fusion_assembly::reciprocal_twin(c, k, pk.0, pk.1, &lookup) {
                candidates.entry(*pk).or_default().push(t);
                of.entry(*pk).or_default().push(ci);
            }
        }
    }
    if candidates.is_empty() {
        return Ok((0, 0));
    }
    let read = walls.analyze(index, &candidates, k)?;
    let (mut n, mut n_one_locus) = (0usize, 0usize);
    for (pk, twins) in candidates {
        let ordinals = of.remove(&pk).unwrap_or_default();
        let Some(contigs) = assembled.get_mut(&pk) else {
            continue;
        };
        let mut by_original: HashMap<usize, crate::fusion_assembly::FusionContig> = HashMap::new();
        for (ti, (t, ci)) in twins.into_iter().zip(ordinals).enumerate() {
            if read.contig(pk, ti).one_locus == Some(false) {
                by_original.insert(ci, t);
            } else {
                n_one_locus += 1;
            }
        }
        let originals = std::mem::take(contigs);
        for (ci, c) in originals.into_iter().enumerate() {
            contigs.push(c);
            if let Some(mut t) = by_original.remove(&ci) {
                t.twin_of = Some(contigs.len() - 1);
                contigs.push(t);
                n += 1;
            }
        }
    }
    Ok((n, n_one_locus))
}

/// The same junctions, reduced to what breakpoint attribution needs, keyed by label.
/// The ownership map: per fusion label, which molecules claim each of its contigs.
///
/// Only the spanning sets carry over. The junctions' `bp_a`/`bp_b` used to come with
/// them, because concordant mates were attributed to whichever breakpoint they sat
/// nearest — select by nearness to X, then measure spread about X, and the spread is
/// small by construction. Claiming by k-mer membership needs no breakpoint at all, which
/// is what makes the resulting statistics legitimate rather than circular.
pub(super) fn claim_map_from(
    junctions: &HashMap<(u32, u32), Vec<crate::fusion_junctions::JunctionCall>>,
    fusion_label: &HashMap<(u32, u32), String>,
) -> crate::fusion_breakpoints::ClaimMap {
    let mut out = crate::fusion_breakpoints::ClaimMap::new();
    for (pk, calls) in junctions {
        let Some(label) = fusion_label.get(pk) else {
            continue;
        };
        out.insert(
            label.clone(),
            calls.iter().map(|c| c.spanning.clone()).collect(),
        );
    }
    out
}

/// Infer each fragment's read-through clip from its own mate overlap, and record it on BOTH
/// read sets.
///
/// One derivation, at intake, stored on the records. The alternative — each consumer inferring
/// the clip when it needs one — is the duplicate-computation trap this codebase keeps falling
/// into, and here it would let the mismatch rate and the drawn pileup disagree about where a
/// read ends.
///
/// The inference runs over `report_reads`, which holds the calling records (`read_policy`:
/// primary, non-duplicate, not QC-fail): exactly the pairs that have two ends to overlap. The
/// result is then copied onto the assembly set by `(qname, mate)`, which takes the same records,
/// and only where the stored length matches (a guard kept from when the assembly set also held
/// supplementary alignments, whose hard-clipped `SEQ` must not be sliced with a primary's
/// offsets).
pub(super) fn apply_insert_clips(
    contig_reads: &mut HashMap<(u32, u32), Vec<AsmRead>>,
    report_reads: &mut HashMap<(u32, u32), Vec<crate::fusion_report::ReadMeta>>,
) {
    use crate::fusion_insert::{clips, MateRead};
    let mut prog = StageProgress::new("read-through clipping", report_reads.len());
    let mut n_clipped = 0usize;
    for (pk, reads) in report_reads.iter_mut() {
        prog.tick();
        // Scoped so the immutable borrow ends before the records are written back.
        let map = {
            let mates: Vec<MateRead> = reads
                .iter()
                .map(|r| MateRead {
                    name: &r.name,
                    mate: r.mate,
                    // Already the bases as sequenced (restored when collected, `read_policy`).
                    reverse: false,
                    seq: &r.seq,
                })
                .collect();
            clips(&mates)
        };
        if map.is_empty() {
            continue;
        }
        let mut primary_len: HashMap<(String, u8), usize> = HashMap::new();
        for r in reads.iter() {
            primary_len.insert((r.name.clone(), r.mate), r.seq.len());
        }
        for r in reads.iter_mut() {
            if let Some(c) = map.get(&(r.name.clone(), r.mate)) {
                r.clip = *c;
                n_clipped += 1;
            }
        }
        if let Some(asm) = contig_reads.get_mut(pk) {
            for r in asm.iter_mut() {
                let key = (r.name.clone(), r.mate);
                if let (Some(c), Some(&n)) = (map.get(&key), primary_len.get(&key)) {
                    if n == r.seq.len() {
                        r.clip = *c;
                    }
                }
            }
        }
    }
    prog.finish();
    info!(
        records_clipped = n_clipped,
        "read-through clips inferred from mate overlap"
    );
}

/// One contig's marker set and the labels it confers.
pub(crate) struct ContigMarkers {
    pub(crate) markers: crate::fusion_markers::Markers,
    /// qname -> label, over the fragments THIS contig won. A fragment the contig did not win is
    /// absent, which is not the same as `Unknown`: it is not this contig's read at all.
    pub(crate) labels: HashMap<String, crate::fusion_markers::Label>,
    pub(crate) n_member: usize,
    pub(crate) n_foreign: usize,
    pub(crate) n_unknown: usize,
}

impl ContigMarkers {
    /// Is this fragment excluded from the contig's metrics under `--marker-metrics`?
    ///
    /// ONLY `Foreign` — a fragment placed across a marker and carrying the other base. `Unknown`
    /// is kept, and that is the whole design: on a long contig most fragments never reach a
    /// marker, and dropping them would discard the majority of a contig's support for failing
    /// to answer a question they were never asked.
    pub(crate) fn excluded(&self, qname: &str) -> bool {
        matches!(
            self.labels.get(qname),
            Some(crate::fusion_markers::Label::Foreign)
        )
    }

    /// THE rule for whether a fragment counts toward a contig's metrics — one definition, read
    /// by the caller's `contig_mm` and by the report's pileup.
    ///
    /// An associated function over `Option<&Self>` rather than a method, so both call sites
    /// spell it identically whether or not a marker set exists. It landed as an inline
    /// predicate in the caller only, which left the report's `Pileup::mm` scoring the
    /// fragments the caller had dropped — the same drift `assign_reads_to_contigs` was hoisted
    /// here to end, one release later and with the marker filter instead of the competition.
    ///
    /// `marks: None` (no `--reference-kmers`) or a fragment with no label keeps the fragment:
    /// exclusion needs positive evidence, and absence of a label is not it.
    pub(crate) fn counts(marks: Option<&Self>, marker_metrics: bool, qname: &str) -> bool {
        !marker_metrics || marks.is_none_or(|m| !m.excluded(qname))
    }
}

/// Marker sets and per-fragment labels for every assembled contig.
///
/// Runs BEFORE the mismatch measurement, because `--marker-metrics` gates that measurement on
/// the labels. Empty without `--reference-kmers`: with no filter there is no novelty, so there
/// are no markers and nothing to say, and every consumer degrades to its previous behaviour.
pub(super) fn label_all(
    assembled: &HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    report_reads: &HashMap<(u32, u32), Vec<crate::fusion_report::ReadMeta>>,
    k: usize,
    ref_kmers: Option<&crate::reference_kmers::ReferenceKmers>,
) -> HashMap<(u32, u32), Vec<ContigMarkers>> {
    use crate::fusion_markers::{label_fragment, supported_markers, Label};
    let Some(rk) = ref_kmers else {
        return HashMap::new();
    };
    let no_reads: Vec<crate::fusion_report::ReadMeta> = Vec::new();
    let mut out: HashMap<(u32, u32), Vec<ContigMarkers>> = HashMap::new();
    let mut prog = StageProgress::new("marker labelling", assembled.len());
    for (pk, contigs) in assembled {
        prog.tick();
        let rd = report_reads.get(pk).unwrap_or(&no_reads);
        // Reads CLIPPED: a marker must be supported by insert sequence, never by adapter.
        let rseqs: Vec<&[u8]> = rd.iter().map(|r| r.clip.apply(&r.seq)).collect();
        let cseqs: Vec<&[u8]> = contigs.iter().map(|c| c.seq.as_slice()).collect();
        let owned = crate::fusion_report::assign_reads_to_contigs(&cseqs, &rseqs, k);
        let mut per_contig = Vec::with_capacity(contigs.len());
        for (ci, c) in contigs.iter().enumerate() {
            let markers = supported_markers(&c.seq, owned[ci].iter().map(|&j| rseqs[j]), k, rk);
            // One entry per FRAGMENT, not per read: the two mates are one molecule and either
            // may be the one that reaches a marker.
            let mut by_frag: HashMap<&str, Vec<usize>> = HashMap::new();
            for &j in &owned[ci] {
                by_frag.entry(rd[j].name.as_str()).or_default().push(j);
            }
            let mut labels = HashMap::new();
            let (mut n_member, mut n_foreign, mut n_unknown) = (0usize, 0usize, 0usize);
            let kpos =
                (!markers.is_empty()).then(|| crate::fusion_report::contig_kmer_pos(&c.seq, k));
            for (name, idxs) in by_frag {
                let label = match &kpos {
                    None => Label::Unknown,
                    Some(kpos) => {
                        let placed: Vec<Option<crate::fusion_report::Placement>> = idxs
                            .iter()
                            .map(|&j| crate::fusion_report::place_detailed(rseqs[j], kpos, k))
                            .collect();
                        // Each placed read in the orientation it was PLACED in (`p.seq`, base 0
                        // at column `p.off`), not as stored: `Foreign` reads the read's own bases
                        // over each marker window, and a no-call there is no disagreement. A
                        // reverse-placed read handed over as stored would be read mirror-wise.
                        let reads: Vec<&[u8]> = idxs
                            .iter()
                            .zip(&placed)
                            .map(|(&j, p)| p.as_ref().map_or(rseqs[j], |p| p.seq.as_slice()))
                            .collect();
                        let places: Vec<Option<(i64, i64)>> = placed
                            .iter()
                            .map(|p| p.as_ref().map(|p| (p.off, p.off + p.seq.len() as i64)))
                            .collect();
                        label_fragment(&reads, &places, k, &markers)
                    }
                };
                match label {
                    Label::Member => n_member += 1,
                    Label::Foreign => n_foreign += 1,
                    Label::Unknown => n_unknown += 1,
                }
                labels.insert(name.to_string(), label);
            }
            per_contig.push(ContigMarkers {
                markers,
                labels,
                n_member,
                n_foreign,
                n_unknown,
            });
        }
        out.insert(*pk, per_contig);
    }
    prog.finish();
    out
}

/// How deep the split may go before it is called a loop. Each level halves a pool at worst, so a
/// pool needing more than this is not converging on two clean alleles; it is being shredded.
const REPOOL_MAX_DEPTH: usize = 3;

/// How many times the two pools may trade reads before the split is accepted. A two-centroid
/// assignment loop converges fast or not at all, so a cap is cheaper than a convergence proof;
/// the loop exits early when the assignment stops moving, which is the common case.
const REPOOL_REFINE_ROUNDS: usize = 3;

/// One refinement round of a repool split: the pool `mine` (indices into `reads`, whose clipped
/// sequences are `clipped`) offered the two rebuilt contigs `ca` (side A, the successor of the
/// contig being replaced) and `cb`, and split by which it fits better. Returns (side A, side B), as
/// indices into `reads`, each ascending.
///
/// By FRAGMENT (A12): a molecule's reads move as one, to the side their combined fit favours
/// (`fusion_report::assign_fragments_to_contigs`: the read competition the caller already uses to
/// decide which contig owns a read, applied to the sum of the mates' fits). The seed splits whole
/// fragments; assigning each read on its own let a molecule's mates end in different pools, and
/// a mate that covers nothing the two contigs differ at could be pulled away from the mate that
/// does. A fragment the competition awards both contigs (a fit that good on both is evidence for
/// both) is in both pools, as such a read always was.
fn refine_assign(
    ca: &[u8],
    cb: &[u8],
    mine: &[usize],
    clipped: &[&[u8]],
    reads: &[AsmRead],
    k: usize,
) -> (Vec<usize>, Vec<usize>) {
    let cands: Vec<&[u8]> = vec![ca, cb];
    let mine_seqs: Vec<&[u8]> = mine.iter().map(|&j| clipped[j]).collect();
    // Fragment ids by name, in pool order: the name is the fragment, as the seed reads it.
    let mut ids: HashMap<&str, usize> = HashMap::new();
    let fragment: Vec<usize> = mine
        .iter()
        .map(|&j| {
            let n = ids.len();
            *ids.entry(reads[j].name.as_str()).or_insert(n)
        })
        .collect();
    let owned = crate::fusion_report::assign_fragments_to_contigs(&cands, &mine_seqs, &fragment, k);
    let to_idx = |v: &Vec<usize>| -> Vec<usize> { v.iter().map(|&pos| mine[pos]).collect() };
    let (mut na, nb) = (to_idx(&owned[0]), to_idx(&owned[1]));
    // A fragment placing on neither rebuilt contig stays with side A, the successor of the contig
    // being replaced. Dropping it would shrink the pool by attrition down the recursion rather
    // than by a decision about it.
    let claimed: std::collections::HashSet<usize> = na.iter().chain(nb.iter()).copied().collect();
    na.extend(mine.iter().copied().filter(|j| !claimed.contains(j)));
    na.sort_unstable();
    (na, nb)
}

/// The contig an assembly is represented by while pools trade reads: the longest, which is the
/// first, since `assemble_fusion` returns them longest-first.
fn rep_contig(contigs: &[crate::fusion_assembly::FusionContig]) -> Option<Vec<u8>> {
    contigs.first().map(|c| c.seq.clone())
}

/// The fraction of the smaller contig's distinct k-mers the larger must hold for [`same_contig`].
const REPOOL_SAME_SEQ_FRAC: f64 = 0.9;

/// Whether two contigs are the same sequence for repooling's purposes: the smaller one shares at
/// least `REPOOL_SAME_SEQ_FRAC` of its k-mers with the larger.
///
/// The guard the mismatch seed makes necessary. Flip-seeded orphans are foreign by construction
/// -- their k-mers name the other gene -- but a mismatch-seeded orphan pool can be nothing more
/// than the noisy tail of the contig's own reads, and noisy copies assemble into a CLEAN copy:
/// each read's errors are private k-mers below `MIN_KMER_COVERAGE`, so the walk reproduces the
/// consensus they share, which is the original contig. Emitting that is one junction presented
/// as two, each carrying half the evidence -- worse than the mixed contig the pass set out to
/// fix.
fn same_contig(a: &[u8], b: &[u8], k: usize) -> bool {
    if a.len() < k || b.len() < k {
        return false;
    }
    let ka: std::collections::HashSet<u64> = crate::fusion_report::contig_kmer_pos(a, k)
        .into_keys()
        .collect();
    let kb: std::collections::HashSet<u64> = crate::fusion_report::contig_kmer_pos(b, k)
        .into_keys()
        .collect();
    let (small, big) = if ka.len() <= kb.len() {
        (&ka, &kb)
    } else {
        (&kb, &ka)
    };
    small.intersection(big).count() as f64 >= REPOOL_SAME_SEQ_FRAC * small.len() as f64
}

/// Whether a repool split may replace the junction contig it splits: only when at least one side
/// rebuilt a contig that carries a junction (audit A13). Arms alone would remove the pair's
/// junction from the output.
fn split_keeps_a_junction(sides: &[Vec<crate::fusion_assembly::FusionContig>]) -> bool {
    sides.iter().flatten().any(|c| c.junction_pos.is_some())
}

/// A contig's junction-spanning k-mers: the canonical k-mers of the windows holding both bases
/// either side of `junction_pos` (the A->B transition of its labels), the sequence that is this
/// junction and no other. Empty without a junction or with no such window.
fn junction_kmers(c: &crate::fusion_assembly::FusionContig, k: usize) -> HashSet<u64> {
    let Some(jp) = c.junction_pos.filter(|&jp| jp >= 1) else {
        return HashSet::new();
    };
    let starts = (jp + 1).saturating_sub(k)..jp;
    crate::kmer::kmer_iter(&c.seq, k)
        .filter(|(_, off)| starts.contains(off))
        .map(|(h, _)| h)
        .collect()
}

/// Whether a split allowed by [`split_keeps_a_junction`] rebuilds only junctions OTHER than the
/// original's: no junction contig either side rebuilt carries any of the original's
/// junction-spanning k-mers ([`junction_kmers`], `original`). Such a split replaces the original
/// junction with a different one (the decided rule allows it: splitting a chimera pile into its
/// own junctions is what repooling is for), so it is counted and disclosed, never refused.
/// `false` when the original has no junction-spanning k-mer to look for.
fn split_rebuilds_only_other_junctions(
    original: &HashSet<u64>,
    sides: &[Vec<crate::fusion_assembly::FusionContig>],
    k: usize,
) -> bool {
    !original.is_empty()
        && !sides
            .iter()
            .flatten()
            .filter(|c| c.junction_pos.is_some())
            .any(|c| crate::kmer::kmer_iter(&c.seq, k).any(|(h, _)| original.contains(&h)))
}

/// What repooling refused or changed, for the log and qc.json.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct RepoolCounts {
    /// Splits refused because neither side rebuilt a junction contig (A13): the original kept.
    pub(super) splits_lost_junction: usize,
    /// Splits allowed whose sides rebuilt only junctions other than the original's
    /// ([`split_rebuilds_only_other_junctions`]): the original junction is gone from the output.
    pub(super) splits_other_junction_only: usize,
}

/// `--fusion-repool-flips`: rebuild a contig from a pool that excludes the fragments
/// contradicting it, and assemble those fragments into a contig of their own.
///
/// A contig whose pool holds reads from two different alleles is a consensus of both, and every
/// read pays for it: the mismatch rate is inflated by sequence that was never on the molecule,
/// which is how a real fusion comes to fail `--max-contig-mm-rate`. The reads that do not belong
/// announce themselves — their own k-mers name the other gene at columns where the contig names
/// this one (see `contig_flip_stats`), which a mismatch count cannot distinguish from noise.
///
/// A split DISCARDS the original contig, never keeping it beside its replacements. It is the
/// consensus of a pool now known to be mixed, so there is no reading of it that is about one
/// molecule; keeping it would put a contig in the output that its own evidence disowns.
///
/// The original is kept instead in three cases: when both sides rebuild the same sequence
/// ([`same_contig`], counted as `splits_cancelled`), when neither side rebuilds a junction contig
/// ([`split_keeps_a_junction`], counted as `splits_lost_junction`, audit A13), and when a contig
/// would still split at `REPOOL_MAX_DEPTH` (counted as `hit_depth_cap`). The A13 case matters
/// because replacing a junction contig with arms alone removes the pair's junction from the
/// output, and the call falls to `nocontig` with nothing to say a split caused it.
///
/// The orphans are assembled rather than dropped. Reads that agree with each other and not with
/// this contig are the definition of a second allele, and a caller that discards them cannot
/// find the thing they are evidence for.
///
/// Recursive, because a pool can hold more than two alleles: each replacement is re-examined and
/// split again until nothing in it contradicts it, to `REPOOL_MAX_DEPTH`.
///
/// ON by default (`--fusion-repool-flips 5`, `--fusion-repool-mismatches 8`); `0` disables a
/// seed, and both at `0` skip this pass (`fusions::detect_fusions`). It changes contigs, and
/// every verdict downstream is computed from those.
#[allow(clippy::too_many_arguments)]
pub(super) fn repool_foreign_fragments<HS: std::hash::BuildHasher + Sync>(
    assembled: &mut HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    contig_reads: &HashMap<(u32, u32), Vec<AsmRead>>,
    index: &FusionIndex<HS>,
    k: usize,
    boundary_scan: bool,
    seed_novel: Option<&crate::reference_kmers::ReferenceKmers>,
    // `--fusion-repool-flips`: a fragment with this many gene-label flips seeds a breakout.
    min_flips: Option<usize>,
    // `--fusion-repool-mismatches`: so does a fragment with this many mismatches against the
    // contig, flips or not -- the general criterion. Most foreign reads carry no flip, because
    // their differing bases form novel or unassigned k-mers rather than the partner gene's.
    min_mm: Option<usize>,
) -> RepoolCounts {
    let mut prog = StageProgress::new("repooling contradicting fragments", assembled.len());
    let (mut n_split, mut n_orphan_contigs, mut n_capped) = (0usize, 0usize, 0usize);
    let mut n_cancelled = 0usize;
    let mut n_lost_junction = 0usize;
    let mut n_other_junction_only = 0usize;
    for (pk, contigs) in assembled.iter_mut() {
        prog.tick();
        let no_reads: Vec<AsmRead> = Vec::new();
        let reads = contig_reads.get(pk).unwrap_or(&no_reads);
        if reads.is_empty() {
            continue;
        }
        // Assembly consumes WHOLE reads and the flip measure consumes clipped ones, exactly as
        // they do everywhere else -- this pass must not become a third opinion about either.
        let whole: Vec<&[u8]> = reads.iter().map(|r| r.seq.as_slice()).collect();
        let clipped: Vec<&[u8]> = reads.iter().map(|r| r.clip.apply(&r.seq)).collect();
        let fl_of: Vec<String> = clipped
            .iter()
            .map(|s| fusion_layout_track(s, k, &index.kmer_to_gene, pk.0, pk.1))
            .collect();
        // Coverage counts observations here as in the first assembly (C6-010): a sub-pool keeps
        // each read's observation from the whole pair pool, so a split cannot count one
        // observation twice either.
        let observation = super::molecules::assembly_observations(reads, k);

        let asm = |idx: &[usize]| -> Vec<crate::fusion_assembly::FusionContig> {
            let seqs: Vec<&[u8]> = idx.iter().map(|&j| whole[j]).collect();
            let obs: Vec<usize> = idx.iter().map(|&j| observation[j]).collect();
            let lookup = |kmer: u64| index.kmer_to_gene.get(&kmer).copied();
            let is_novel = |kmer: u64| seed_novel.is_some_and(|rk| !rk.contains(kmer));
            if seed_novel.is_some() {
                crate::fusion_assembly::assemble_fusion_seeding_novel_first(
                    &seqs,
                    &obs,
                    k,
                    pk.0,
                    pk.1,
                    lookup,
                    boundary_scan,
                    is_novel,
                )
            } else {
                crate::fusion_assembly::assemble_fusion(
                    &seqs,
                    &obs,
                    k,
                    pk.0,
                    pk.1,
                    lookup,
                    boundary_scan,
                )
            }
        };

        // Each contig carries the read indices it was built from. The first round starts from
        // the whole pair pool, which is what the original assembly consumed.
        let all: Vec<usize> = (0..reads.len()).collect();
        let mut done: Vec<crate::fusion_assembly::FusionContig> = Vec::new();
        // ONE ORIGINAL AT A TIME, in the order the assembler emitted them, each replaced in
        // place by whatever it becomes.
        //
        // A single queue over all of a pair's contigs looked equivalent and was not: it pops
        // LIFO, so a pair in which NOTHING splits came back with its contigs reversed. Contig
        // ordinals are load-bearing -- `contig_mm[i]`, the report's `contig_idx`, the
        // representative contig the TSV columns describe -- so reordering alone changes which
        // contig a verdict is about, on samples this flag was supposed to leave untouched.
        for c0 in contigs.drain(..) {
            let mut queue: Vec<(crate::fusion_assembly::FusionContig, Vec<usize>, usize)> =
                vec![(c0, all.clone(), 0)];
            while !queue.is_empty() {
                // FIFO. Depth-first would emit a contig's grandchildren before its sibling,
                // which is a second way to make the output order depend on the split.
                let (c, pool, depth) = queue.remove(0);
                // Junction contigs only. A contig with no A->B transition is an arm or an
                // off-target fragment -- no call rests on it, and splitting the 24 bp ones is work
                // spent on things no verdict reads.
                if c.junction_pos.is_none() {
                    done.push(c);
                    continue;
                }
                // Only the reads that PLACE on this contig are its pool; the rest of the pair's
                // reads belong to its siblings and cannot contradict a contig they never sat on.
                //
                // `fit_read` is the same call `contig_flip_stats` makes internally to decide the
                // same thing. Calling it again costs a placement; deciding placement some other way
                // here would cost the guarantee that the pool being split is the pool being scored.
                let kpos = crate::fusion_report::contig_kmer_pos(&c.seq, k);
                let mine: Vec<usize> = pool
                    .iter()
                    .copied()
                    .filter(|&j| {
                        crate::fusion_report::fit_read(clipped[j], &c.seq, &kpos, k).is_some()
                    })
                    .collect();
                if mine.is_empty() {
                    done.push(c);
                    continue;
                }
                let fr: Vec<crate::fusion_report::FlipRead<'_>> = mine
                    .iter()
                    .map(|&j| crate::fusion_report::FlipRead {
                        name: &reads[j].name,
                        seq: clipped[j],
                        fl: &fl_of[j],
                    })
                    .collect();
                let st = crate::fusion_report::contig_flip_stats(
                    &c.seq,
                    c.junction_pos,
                    &fr,
                    k,
                    &index.kmer_to_gene,
                    index.unique_kmers.as_ref(),
                    pk.0,
                    pk.1,
                );
                // BY FRAGMENT NAME: the seed splits whole fragments, so both mates of a molecule
                // start on the same side, and the refinement below moves whole fragments too
                // (`refine_assign`, A12), so they end on the same side.
                let mut disowns: std::collections::HashSet<String> = Default::default();
                if let Some(nf) = min_flips {
                    disowns.extend(
                        st.per_frag
                            .iter()
                            .filter(|(_, cols)| cols.len() >= nf)
                            .map(|(n, _)| n.clone()),
                    );
                }
                if let Some(nm) = min_mm {
                    disowns.extend(
                        crate::fusion_report::fragment_misfit(&c.seq, &fr, k)
                            .into_iter()
                            .filter(|(_, mm)| *mm >= nm)
                            .map(|(n, _)| n),
                    );
                }
                if disowns.is_empty() {
                    done.push(c);
                    continue;
                }
                if depth >= REPOOL_MAX_DEPTH {
                    // Kept, and counted. A contig that would still split is not a clean contig, and
                    // emitting it silently would present it as one.
                    n_capped += 1;
                    done.push(c);
                    continue;
                }
                let (orphan, keep): (Vec<usize>, Vec<usize>) = mine
                    .iter()
                    .copied()
                    .partition(|&j| disowns.contains(reads[j].name.as_str()));
                n_split += 1;
                // FLIPS ONLY SEED THE SPLIT. They do not decide who belongs to which pool.
                //
                // A read from the other allele flips only if its differing bases happen to form
                // k-mers the index assigns to the PARTNER gene; when they form novel or
                // unassigned k-mers instead it is merely mismatch-dense, and invisible to
                // `disowns`. Many mismatch-dense fragments of the other allele do not flip at
                // all. Splitting on flips alone leaves those in a pool they demonstrably do
                // not belong to, and the rebuilt
                // contig is still a consensus of two alleles -- just a quieter one.
                //
                // So flip-carriers BUILD the second allele, and then every fragment in the pool is
                // offered both contigs and goes to whichever its reads together fit better
                // (`refine_assign`): the competition the caller already uses to decide which
                // contig owns a read. Repeated, because a contig built from a better pool
                // attracts fragments the seed version could not reach.
                let mut side_a: Vec<usize> = keep;
                let mut side_b: Vec<usize> = orphan;
                for _ in 0..REPOOL_REFINE_ROUNDS {
                    let (Some(ca), Some(cb)) =
                        (rep_contig(&asm(&side_a)), rep_contig(&asm(&side_b)))
                    else {
                        break;
                    };
                    let (na, nb) = refine_assign(&ca, &cb, &mine, &clipped, reads, k);
                    if na == side_a && nb == side_b {
                        break; // stable
                    }
                    if na.is_empty() || nb.is_empty() {
                        break; // one side took everything; keep the split that got us here
                    }
                    side_a = na;
                    side_b = nb;
                }
                // Each side's replacement contigs, assembled once and used for both checks below and
                // for the replacement itself.
                let built_a = asm(&side_a);
                let built_b = asm(&side_b);
                // Both sides rebuilt into the same sequence means the "orphans" were this
                // contig's own noisy reads, not another molecule: cancel, keep the original,
                // and count the cancellation so a threshold that only ever cancels is visible.
                if let (Some(ca), Some(cb)) = (rep_contig(&built_a), rep_contig(&built_b)) {
                    if same_contig(&ca, &cb, k) {
                        n_cancelled += 1;
                        n_split -= 1; // counted at partition time; it did not happen
                        done.push(c);
                        continue;
                    }
                }
                // A13: neither side rebuilt a junction contig. Replacing the original would remove
                // the pair's junction from the output, and the call would fall to `nocontig` with
                // nothing saying why. Refuse the split, keep the original, and count it.
                let sides = [built_a, built_b];
                if !split_keeps_a_junction(&sides) {
                    n_lost_junction += 1;
                    n_split -= 1; // counted at partition time; it did not happen
                    done.push(c);
                    continue;
                }
                // Allowed, but the sides may carry only a junction other than this one: the
                // original junction leaves the output. Disclosed (log and qc.json), not refused.
                if split_rebuilds_only_other_junctions(&junction_kmers(&c, k), &sides, k) {
                    n_other_junction_only += 1;
                }
                let [built_a, built_b] = sides;
                for (built, sub, is_orphan) in [(built_a, side_a, false), (built_b, side_b, true)] {
                    if sub.is_empty() {
                        continue;
                    }
                    for nc in built {
                        if is_orphan {
                            n_orphan_contigs += 1;
                        }
                        queue.push((nc, sub.clone(), depth + 1));
                    }
                }
            }
        }
        // Longest-first, the invariant every consumer relies on for "the pair's longest contig".
        // `sort_by_key` is STABLE, and `done` was built in the assembler's own order, so equal
        // lengths keep that order and a pair in which nothing split is byte-identical to a run
        // with the flag off.
        done.sort_by_key(|c| std::cmp::Reverse(c.seq.len()));
        *contigs = done;
    }
    prog.finish();
    info!(
        min_flips,
        min_mismatches = min_mm,
        contigs_split = n_split,
        orphan_contigs = n_orphan_contigs,
        splits_cancelled = n_cancelled,
        splits_lost_junction = n_lost_junction,
        splits_other_junction_only = n_other_junction_only,
        hit_depth_cap = n_capped,
        "repooled foreign fragments"
    );
    if n_other_junction_only > 0 {
        tracing::warn!(
            n = n_other_junction_only,
            "repool split(s) rebuilt only a junction other than the original contig's (no rebuilt \
             junction contig carries its junction-spanning k-mers): the original junction is no \
             longer in the output"
        );
    }
    if n_lost_junction > 0 {
        tracing::warn!(
            n = n_lost_junction,
            "repool split(s) refused: no side rebuilt a junction contig, so the original junction \
             contig was kept"
        );
    }
    if n_capped > 0 {
        tracing::warn!(
            n = n_capped,
            depth = REPOOL_MAX_DEPTH,
            "contig(s) still had contradicting fragments at the depth cap and were kept as-is"
        );
    }
    RepoolCounts {
        splits_lost_junction: n_lost_junction,
        splits_other_junction_only: n_other_junction_only,
    }
}

pub(super) fn assemble_all<HS: std::hash::BuildHasher + Sync>(
    contig_reads: &HashMap<(u32, u32), Vec<AsmRead>>,
    index: &FusionIndex<HS>,
    k: usize,
    boundary_scan: bool,
    // `--seed-novel-first`. `None` leaves the seed order exactly as it was.
    seed_novel: Option<&crate::reference_kmers::ReferenceKmers>,
    // `--fusion-seams-output`: collect the k-1 adjacencies between emitted contigs as they are
    // assembled, because the coverage map the degrees are read from dies with the assembly.
    // `None` skips the scan entirely, so the default path pays nothing.
    mut seams: Option<&mut HashMap<(u32, u32), Vec<crate::fusion_assembly::Seam>>>,
) -> HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>> {
    let mut out = HashMap::new();
    let mut prog = StageProgress::new("contig assembly", contig_reads.len());
    for (pk, reads) in contig_reads {
        prog.tick();
        // Whole reads, deliberately: the trim feeds MEASUREMENT only. Its one effect on assembly
        // is through `observation` below, which is decided on each read's insert.
        let seqs: Vec<&[u8]> = reads.iter().map(|r| r.seq.as_slice()).collect();
        // Which reads are one observation (one molecule read from one end), so a k-mer's
        // coverage counts observations (C6-010): copies of a read collapse, a fragment's two
        // mates stay two, even when both read through into one tail.
        let observation = super::molecules::assembly_observations(reads, k);
        let lookup = |kmer: u64| index.kmer_to_gene.get(&kmer).copied();
        // `is_novel` is consulted only in the seed sort. `--seed-novel-first` is on by default
        // (with `--reference-kmers`); with it off, `is_novel` is constantly false, so the
        // ordering, and every contig, is byte-identical to a run without novel-first seeding.
        let is_novel = |kmer: u64| seed_novel.is_some_and(|rk| !rk.contains(kmer));
        let contigs = if let Some(acc) = seams.as_mut() {
            let (contigs, s) = crate::fusion_assembly::assemble_fusion_with_seams(
                &seqs,
                &observation,
                k,
                pk.0,
                pk.1,
                lookup,
                boundary_scan,
                is_novel,
            );
            if !s.is_empty() {
                acc.insert(*pk, s);
            }
            contigs
        } else if seed_novel.is_some() {
            crate::fusion_assembly::assemble_fusion_seeding_novel_first(
                &seqs,
                &observation,
                k,
                pk.0,
                pk.1,
                lookup,
                boundary_scan,
                is_novel,
            )
        } else {
            // Coverage order alone (`--seed-novel-first false`, or no reference k-mer filter): the
            // original call, unchanged, so that order is a fact about the code and not a claim
            // about a closure that happens to return false.
            crate::fusion_assembly::assemble_fusion(
                &seqs,
                &observation,
                k,
                pk.0,
                pk.1,
                lookup,
                boundary_scan,
            )
        };
        // Each contig's permanent ID: its ordinal as assembled, the seams' numbering (audit 8
        // G3-5). Later passes reorder and rebuild the list; the ID stays with the contig.
        let mut contigs = contigs;
        for (i, c) in contigs.iter_mut().enumerate() {
            c.assembly_id = Some(i);
        }
        out.insert(*pk, contigs);
    }
    prog.finish();
    out
}

#[cfg(test)]
mod repool_junction_guard_tests {
    use super::{junction_kmers, split_keeps_a_junction, split_rebuilds_only_other_junctions};
    use crate::fusion_assembly::FusionContig;

    fn contig(junction: bool) -> FusionContig {
        FusionContig {
            seq: b"ACGTACGTACGT".to_vec(),
            min_coverage: 2,
            kmer_genes: Vec::new(),
            junction_pos: junction.then_some(6),
            core_len: None,
            twin_of: None,
            assembly_id: None,
        }
    }

    /// A13: a split may replace a junction contig only when some side rebuilds a junction
    /// contig. When both sides rebuild only arms (or nothing), the replacement would remove the
    /// pair's junction from the output, so the split is refused and the original is kept.
    #[test]
    fn a_split_that_rebuilds_no_junction_is_refused() {
        assert!(!split_keeps_a_junction(&[
            vec![contig(false)],
            vec![contig(false)]
        ]));
        assert!(!split_keeps_a_junction(&[vec![], vec![contig(false)]]));
        assert!(!split_keeps_a_junction(&[vec![], vec![]]));
    }

    fn seq(n: usize, seed: u64) -> Vec<u8> {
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

    fn junction_contig(seq: Vec<u8>, jp: usize) -> FusionContig {
        FusionContig {
            seq,
            min_coverage: 2,
            kmer_genes: Vec::new(),
            junction_pos: Some(jp),
            core_len: None,
            twin_of: None,
            assembly_id: None,
        }
    }

    /// The original's junction is carried on when a rebuilt junction contig holds any window
    /// across it (here a shorter rebuild of the same molecule, or its reverse complement); a
    /// rebuilt junction elsewhere carries none, and an arm is not looked at, even one holding the
    /// original's junction sequence. An original with no window across its junction says nothing.
    #[test]
    fn another_junction_is_one_holding_none_of_the_originals_junction_kmers() {
        let k = 23;
        let a = seq(200, 3);
        let original = junction_contig(a.clone(), 100);
        let jk = junction_kmers(&original, k);
        assert_eq!(jk.len(), k - 1, "the windows holding bases 99 and 100");
        let same = junction_contig(a[60..160].to_vec(), 40);
        let same_rc = junction_contig(crate::fusions::revcomp(&a[60..160]), 60);
        let other = junction_contig(seq(200, 5), 100);
        let mut arm = contig(false);
        arm.seq = a[60..160].to_vec();
        assert!(!split_rebuilds_only_other_junctions(
            &jk,
            &[vec![same], vec![other.clone()]],
            k
        ));
        assert!(!split_rebuilds_only_other_junctions(
            &jk,
            &[vec![], vec![same_rc]],
            k
        ));
        assert!(split_rebuilds_only_other_junctions(
            &jk,
            &[vec![arm], vec![other.clone()]],
            k
        ));
        let none = junction_kmers(&junction_contig(a.clone(), 0), k);
        assert!(none.is_empty());
        assert!(!split_rebuilds_only_other_junctions(
            &none,
            &[vec![other], vec![]],
            k
        ));
    }

    /// Either side carrying a junction is enough: the orphans' contig may be the junction the
    /// split exists to find, and the kept side may be the original junction rebuilt cleanly.
    #[test]
    fn a_split_with_a_junction_on_either_side_proceeds() {
        assert!(split_keeps_a_junction(&[
            vec![contig(true)],
            vec![contig(false)]
        ]));
        assert!(split_keeps_a_junction(&[
            vec![contig(false)],
            vec![contig(true)]
        ]));
        assert!(split_keeps_a_junction(&[
            vec![contig(false), contig(true)],
            vec![]
        ]));
    }
}

#[cfg(test)]
mod marker_exclusion_tests {
    use super::ContigMarkers;
    use crate::fusion_markers::Label;
    use std::collections::HashMap;

    fn marks(pairs: &[(&str, Label)]) -> ContigMarkers {
        let labels: HashMap<String, Label> =
            pairs.iter().map(|(n, l)| (n.to_string(), *l)).collect();
        ContigMarkers {
            markers: Default::default(),
            labels,
            n_member: 0,
            n_foreign: 0,
            n_unknown: 0,
        }
    }

    /// `--marker-metrics` off means nothing is excluded, whatever the labels say. Labels are
    /// measured whenever `--reference-kmers` was supplied, so a `Foreign` fragment is
    /// identifiable without the flag — and the report dimmed those rows and claimed they were
    /// excluded on that basis alone.
    #[test]
    fn labels_alone_exclude_nothing() {
        let m = marks(&[("frag", Label::Foreign)]);
        assert!(ContigMarkers::counts(Some(&m), false, "frag"));
        assert!(!ContigMarkers::counts(Some(&m), true, "frag"));
    }

    /// Only `Foreign`. `Unknown` is the majority on a long contig and dropping it would discard
    /// the bulk of a contig's support for failing to answer a question it was never put.
    #[test]
    fn only_foreign_is_dropped() {
        let m = marks(&[
            ("member", Label::Member),
            ("foreign", Label::Foreign),
            ("unknown", Label::Unknown),
        ]);
        assert!(ContigMarkers::counts(Some(&m), true, "member"));
        assert!(!ContigMarkers::counts(Some(&m), true, "foreign"));
        assert!(ContigMarkers::counts(Some(&m), true, "unknown"));
    }

    /// No marker set, or a fragment this contig never labelled: kept. Exclusion needs positive
    /// evidence, and the assembly read set admits records the label pass never saw.
    #[test]
    fn an_absent_label_keeps_the_fragment() {
        assert!(ContigMarkers::counts(None, true, "frag"));
        let m = marks(&[("other", Label::Foreign)]);
        assert!(ContigMarkers::counts(Some(&m), true, "frag"));
    }
}

#[cfg(test)]
mod breakpoint_representative_tests {
    use super::{
        breakpoint_junctions, ranked_junctions, representative_junction, JunctionStrength,
    };

    fn s(gated_pass: bool, n_independent: usize, n_spanning: usize) -> JunctionStrength {
        JunctionStrength {
            gated_pass,
            n_independent,
            n_spanning,
        }
    }

    /// A stronger junction that did not pass never represents a call.
    #[test]
    fn a_failed_junction_does_not_set_the_breakpoints() {
        let st = [s(false, 40, 50), s(true, 6, 8)];
        assert_eq!(
            representative_junction(&[false, true], &[Some(true), Some(true)], Some(true), &st),
            Some(1)
        );
    }

    /// An oriented pair is represented by a PASS junction not oriented against it: one that
    /// orients it, or one with no order of its own (its contig reads one gene in sense and the
    /// other antisense), which is eligible beside them (D3). Only a PASS junction oriented
    /// AGAINST the pair is left out: the reciprocal never sets a call's breakpoints. (Until D3 a
    /// PASS junction with no order of its own was left out too, however strong, so a weaker
    /// junction below the spanning gate could represent a call one of whose junctions cleared
    /// it.) Eligible is not equal: among gated junctions the one carrying the pair's order ranks
    /// first (CRIT-1), so the unoriented junction represents the pair only when it alone clears
    /// the gate.
    #[test]
    fn an_oriented_pair_reads_every_junction_not_oriented_against_it() {
        let st = [s(true, 40, 50), s(true, 6, 8)];
        assert_eq!(
            representative_junction(&[true, true], &[None, Some(false)], Some(false), &st),
            Some(1),
            "both gated: the junction carrying the order ranks above the stronger unoriented one"
        );
        assert_eq!(
            representative_junction(
                &[true, true],
                &[None, Some(false)],
                Some(false),
                &[s(true, 40, 50), s(false, 60, 80)]
            ),
            Some(0),
            "the unoriented junction competes, and the gate ranks first"
        );
        assert_eq!(
            breakpoint_junctions(&[true, true], &[None, Some(false)], Some(false)),
            vec![0, 1]
        );
        // The reciprocal, however strong, is left out while a junction carries the order.
        assert_eq!(
            representative_junction(&[true, true], &[Some(true), Some(false)], Some(false), &st),
            Some(1)
        );
        assert_eq!(
            breakpoint_junctions(
                &[true, true, true],
                &[Some(true), None, Some(false)],
                Some(false)
            ),
            vec![1, 2]
        );
    }

    /// D2. A pair with an order that none of its PASS junctions carries (each is oriented
    /// against it) still has a representative: every PASS junction is eligible, as when the pair
    /// has no order. A PASS call with a junction never loses its representative, so it never
    /// vanishes from the views that read it (the card, the breakpoints TSV, the VCF's call
    /// record). Until D2 the eligible set was empty and the representative `None`.
    #[test]
    fn a_pair_whose_order_no_pass_junction_carries_keeps_a_representative() {
        let st = [s(false, 4, 12), s(false, 8, 8)];
        assert_eq!(
            breakpoint_junctions(&[true, true], &[Some(false), Some(false)], Some(true)),
            vec![0, 1]
        );
        assert_eq!(
            representative_junction(&[true, true], &[Some(false), Some(false)], Some(true), &st),
            Some(1)
        );
        assert_eq!(
            representative_junction(&[true], &[Some(false)], Some(true), &st[..1]),
            Some(0)
        );
    }

    /// Every pair with a junction has a representative, whatever its verdicts, orientations and
    /// order; it is a PASS junction whenever one passes, and it is oriented against the pair only
    /// when no PASS junction carries the pair's order.
    #[test]
    fn every_pair_with_a_junction_has_a_representative() {
        let orders = [None, Some(true), Some(false)];
        for n in 1..=3usize {
            for pass_bits in 0..(1u32 << n) {
                let pass: Vec<bool> = (0..n).map(|j| pass_bits >> j & 1 == 1).collect();
                for own_code in 0..3usize.pow(n as u32) {
                    let own: Vec<Option<bool>> = (0..n)
                        .map(|j| orders[own_code / 3usize.pow(j as u32) % 3])
                        .collect();
                    for pair in orders {
                        let st: Vec<JunctionStrength> = (0..n).map(|j| s(false, j, 1)).collect();
                        let rep = representative_junction(&pass, &own, pair, &st);
                        let what = format!("pass {pass:?} own {own:?} pair {pair:?}");
                        // The fall-back order (X-1) leads with the representative and holds
                        // exactly the eligible junctions.
                        let ranked = ranked_junctions(&pass, &own, pair, &st);
                        assert_eq!(ranked.first().copied(), rep, "{what}");
                        let mut eligible = ranked.clone();
                        eligible.sort_unstable();
                        assert_eq!(eligible, breakpoint_junctions(&pass, &own, pair), "{what}");
                        let r = rep.unwrap_or_else(|| panic!("no representative: {what}"));
                        if pass.iter().any(|&p| p) {
                            assert!(pass[r], "{what}: {r}");
                            let against =
                                |j: usize| matches!((own[j], pair), (Some(o), Some(p)) if o != p);
                            if against(r) {
                                assert!(
                                    (0..n).filter(|&j| pass[j]).all(|j| own[j] != pair),
                                    "{what}: {r}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    /// The strongest eligible junction wins: the spanning gate first, then independent
    /// molecules, then spanning fragments; a full tie keeps the earlier junction.
    #[test]
    fn the_strongest_eligible_junction_represents_the_pair() {
        let own = [Some(true), Some(true), Some(true)];
        let pass = [true, true, true];
        let rep = |st: &[JunctionStrength]| representative_junction(&pass, &own, Some(true), st);
        assert_eq!(
            rep(&[s(true, 6, 8), s(true, 12, 12), s(true, 12, 9)]),
            Some(1)
        );
        assert_eq!(
            rep(&[s(false, 30, 30), s(true, 5, 6), s(true, 5, 6)]),
            Some(1)
        );
        assert_eq!(rep(&[s(true, 5, 6), s(true, 5, 6), s(true, 5, 6)]), Some(0));
    }

    /// CRIT-1, the tiered rank: gated, then carrying the pair's order, then independent
    /// molecules, then spanning fragments. A reciprocal call whose junctions all clear the gate:
    /// the `A::B::A'` contig's junction (anatomy `undetermined`, so its own order is `None`) has
    /// the most molecules, and the junction that carries the pair's order still represents it,
    /// as it did before FIXREP-2 made the undetermined junction eligible. The reciprocal (oriented
    /// against the pair) is never the representative while one carries the order (D3). A gated
    /// undetermined junction still outranks an ungated one carrying the order (FIXREP-2). Among
    /// junctions that tie on the first two keys the counts decide, as before.
    #[test]
    fn a_gated_junction_carrying_the_pairs_order_outranks_a_stronger_one_naming_none() {
        let own = [None, Some(true), Some(false)];
        let pass = [true, true, true];
        let st = [s(true, 90, 120), s(true, 30, 40), s(true, 60, 70)];
        assert_eq!(
            ranked_junctions(&pass, &own, Some(true), &st),
            vec![1, 0],
            "the order-carrying junction first, the undetermined one next, the reciprocal out"
        );
        assert_eq!(
            representative_junction(&pass, &own, Some(true), &st),
            Some(1)
        );
        // FIXREP-2 kept: the gate ranks above the order.
        let st2 = [s(true, 90, 120), s(false, 30, 40), s(true, 60, 70)];
        assert_eq!(
            representative_junction(&pass, &own, Some(true), &st2),
            Some(0)
        );
        // With no pair order nothing carries it, and the counts decide.
        assert_eq!(ranked_junctions(&pass, &own, None, &st), vec![0, 2, 1]);
        // Two junctions carrying the order: the counts decide between them.
        let own2 = [Some(true), None, Some(true)];
        let st3 = [s(true, 10, 12), s(true, 90, 99), s(true, 20, 5)];
        assert_eq!(
            ranked_junctions(&pass, &own2, Some(true), &st3),
            vec![2, 0, 1]
        );
        // The list the pair-level views show after the representative uses the same rank.
        let mut rest = vec![0usize, 2];
        super::sort_by_rank(&mut rest, &own, Some(true), &st);
        assert_eq!(rest, vec![0, 2]);
        let mut rest = vec![2usize, 0, 1];
        super::sort_by_rank(&mut rest, &own2, Some(true), &st3);
        assert_eq!(rest, vec![2, 0, 1]);
    }

    /// An undetermined pair (a balanced reciprocal: two PASS junctions naming opposite 5'
    /// partners) takes the strongest of its PASS junctions; a pair with none passing keeps a
    /// representative from all of them.
    #[test]
    fn without_an_order_or_a_pass_every_eligible_junction_competes() {
        let own = [Some(true), Some(false), Some(true)];
        let st = [s(true, 6, 8), s(true, 9, 9), s(false, 20, 20)];
        assert_eq!(
            representative_junction(&[true, true, false], &own, None, &st),
            Some(1)
        );
        // None passes, so none clears the gate either.
        let failed = [s(false, 6, 8), s(false, 9, 9), s(false, 20, 20)];
        assert_eq!(
            representative_junction(&[false, false, false], &own, None, &failed),
            Some(2)
        );
        assert_eq!(breakpoint_junctions(&[], &[], None), Vec::<usize>::new());
        assert_eq!(representative_junction(&[], &[], None, &[]), None);
    }
}

#[cfg(test)]
mod repool_refine_tests {
    use super::refine_assign;
    use crate::fusions::AsmRead;

    fn gen_seq(n: usize, seed: u64) -> Vec<u8> {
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

    fn other(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        }
    }

    fn read(name: &str, mate: u8, seq: Vec<u8>) -> AsmRead {
        AsmRead {
            seq,
            name: name.to_string(),
            mate,
            umi: String::new(),
            clip: Default::default(),
        }
    }

    /// A12: two rebuilt contigs, A and B, that differ at five sites 15 bases apart (40-100) and at
    /// one site further on (220). Molecule `m`'s first mate reads B's five sites (so it places
    /// on B alone: no 23-mer of it is A's), and its second mate reads A's base at the lone site,
    /// so on its own it fits A better (B loses the 23 k-mers over that site). Read by read, the
    /// mates were split: the first to B, the second to A. By fragment, the first mate's
    /// evidence decides for the pair, and both go to B. A molecule placing on neither contig
    /// stays with side A whole; a one-read fragment is assigned as its read always was.
    #[test]
    fn a_molecules_mates_stay_in_one_pool() {
        let k = 23;
        let ca = gen_seq(300, 7);
        let mut cb = ca.clone();
        for p in [40, 55, 70, 85, 100, 220] {
            cb[p] = other(ca[p]);
        }
        let reads = vec![
            read("m", 1, cb[20..120].to_vec()),
            read("m", 2, crate::fusions::revcomp(&ca[180..280])),
            // An unpaired read of A's lone site: A alone, as before.
            read("u", 0, ca[180..280].to_vec()),
            // A molecule from neither contig.
            read("x", 1, gen_seq(100, 11)),
            read("x", 2, gen_seq(100, 13)),
        ];
        let clipped: Vec<&[u8]> = reads.iter().map(|r| r.seq.as_slice()).collect();
        let mine: Vec<usize> = (0..reads.len()).collect();
        let (a, b) = refine_assign(&ca, &cb, &mine, &clipped, &reads, k);
        assert_eq!(
            (a, b),
            (vec![2, 3, 4], vec![0, 1]),
            "both mates of `m` go to B; `u` and the unplaced molecule `x` stay with A"
        );
    }
}
