//! What survives of the filter layer, plus 5'->3' reorientation.
//!
//! The caller used to carry four PAIR-level filter stages — `chimera` (breakpoint consensus with
//! a five-tier rescue chain), `chimera_hub`, `samelocus` and `no_unique_anchor` — run
//! back-to-back in a precedence-ordered sequence. All four are gone.
//!
//! They judged a gene PAIR. A pair routinely assembles several contigs (a clean junction
//! plus two ragged arms, or two isoforms), so one verdict covered several distinct claims
//! and the pair's aggregates let a dominant isoform lend evidence to whatever assembled
//! beside it. The contig is what actually asserts a fusion, so filtering moved there:
//! every filter now judges each contig (`contig_verdict` below; `--min-contig-molecules`, the
//! support floor, is one of several), on the molecules that span ITS junction.
//!
//! The pair-level `filter` column survives as a ROLLUP of its contigs' verdicts rather
//! than a verdict of its own — see `FilterSet::from_contigs`.

use super::FusionRecord;

/// The metrics one contig is judged on. Every field is measured on THAT contig, except
/// `n_isoforms` — see its note.
#[derive(Clone, Copy, Default)]
pub(crate) struct ContigMetrics {
    /// Molecules spanning this contig's junction, BEFORE duplicate grouping: the contig's OWN
    /// measured population (`ContigEvidence::n_span`) — the molecules the read-to-contig
    /// competition awarded to it, less any `--marker-support` excluded. `None` for a contig with
    /// no junction: nothing to span, so it makes no fusion claim and can never pass.
    ///
    /// It is the junction sentinel (`nojunction`), and the support floor's fallback when
    /// `n_independent` is absent. It is NOT what the support floor reads (see `n_independent`);
    /// `nobreakpoint` reads `one_locus`, not a molecule count. And it is NOT the junction's pair-wide union
    /// (`JunctionCall::n_spanning`), which the outputs display but no contig metric may read: see
    /// [`ContigMetrics::for_contig`]. (The per-junction spanning gate reads `n_independent`, the
    /// support floor's count, since audit 7 C7-004.)
    pub(crate) n_span: Option<usize>,
    /// Independent molecules spanning this contig's junction — what `min_fragments` is checked
    /// against. Always [`ContigEvidence::independent`]; never assembled by hand, see
    /// [`ContigMetrics::for_contig`].
    ///
    /// Duplicates are not independent observations, so the evidence in a call is the number of
    /// distinct originals. The floor used to read `n_span`, which counts copies: a contig with
    /// four fragments that grouped to two molecules cleared a floor of four on two molecules
    /// of evidence, and `--max-contig-dup-ratio` existed to catch that afterwards — a ceiling
    /// on a ratio, discarding the numerator and rising with sequencing depth. One floor on the
    /// right number replaces both.
    ///
    /// It then read `n_footprints` alone, on the grounds that the UMI can only split a position
    /// group further and so position is the conservative count. That holds only while position
    /// grouping merges copies correctly, and on chimeric reads it does not: there is no
    /// contiguous placement, the aligner picks among near-tied positions, and copies of one
    /// molecule land apart. `independent()` takes the SMALLER of position and tag for that
    /// reason — see its note for the failure shape it closes.
    pub(crate) n_independent: Option<usize>,
    /// Read-vs-contig mismatch rate. `None` when no reads placed, which is not the same as
    /// a clean contig and must not be read as 0.
    pub(crate) mm_rate: Option<f64>,
    /// Fraction of this contig's spanning molecules that collapsed under contig-space
    /// duplicate grouping. `None` when there was nothing to group.
    pub(crate) dup_ratio: Option<f64>,
    /// Coherent molecules among those claiming this contig — fragments showing a clean
    /// A-block->B-block k-mer layout. Interleaved blocks are homology, not a cut.
    pub(crate) n_coherent: usize,
    /// Longest run of CONSECUTIVE k-mers on the weaker of the two arms, each arm taken at the
    /// BETTER of its two measurements: the INDEXED run (`run_a`/`run_b`), and — when measured —
    /// the run against the gene's own reference window (`run_ref_a`/`run_ref_b`, see
    /// `anatomy::arm_ref_runs`). The index's k-mer set is depleted at build time, so a real arm
    /// in a depleted stretch of its gene can look one k-mer long to the index while the genome
    /// says otherwise; both measurements answer "is this gene genuinely on the contig", and the
    /// verdict should not reject an arm for the depleted measurement when the undepleted one
    /// clears the same floor.
    ///
    /// `kmers_a`/`kmers_b` say how MUCH of each gene is present; this says whether any of it is
    /// contiguous. `find_junction` accepts `[A, B]` — one k-mer per side — as a clean A→B
    /// transition, so a contig can be a "junction" on 23 bp of coincidence per arm. The weaker
    /// arm is the one that matters: a fusion needs both genes genuinely present, and a strong
    /// arm cannot vouch for a nonexistent partner.
    ///
    /// `None` for a contig with no junction, where there is no second arm to measure.
    pub(crate) min_arm_run: Option<usize>,
    /// Distinct START positions among the spanning molecules, positions only — the UMI plays
    /// no part. Copies of one molecule share a start; independently sheared molecules tile the
    /// contig, so one read defines its left edge and the rest begin after it. Every read
    /// beginning at the same base means no read reaches further left than any other.
    ///
    /// Deliberately blunter than `dup_ratio`, and answers a question the UMI cannot: a molecule
    /// that chimerised in library prep carries a DIFFERENT tag at the far end, so the tags look
    /// independent while the positions do not.
    ///
    /// ORGANIC only: recruits' distinct starts (`n_recruit_starts`, from the aligner's
    /// positions) are shown in the HTML report but never counted here. A symmetric-credit design was built and
    /// removed — it dissolves the one gate holding back
    /// recurrent-chimera contigs (one organic molecule plus a few sub-cap recruits of
    /// the same repeat family).
    ///
    /// `None` for a contig with no junction.
    pub(crate) n_starts: Option<usize>,
    /// One locus rather than a junction, from the contig's own sequence
    /// (`contig_geometry::one_locus_either`): a gene's reference spells the contig from its run
    /// to the contig's end, or explains it across the junction at least as well as the junction
    /// does (`kmer_wall::one_locus`). That is the
    /// paralog-homology class (a run of gene A's k-mers spelled inside gene B, read end to end
    /// with a few mismatches), invisible to every other metric here — such a contig has real
    /// molecules, a clean consensus and, through the reference-window rescue, arms that clear the
    /// `shortarm` floor. A real junction stops both genes' references at it. `None` when it cannot
    /// be read, or for a contig with no junction.
    pub(crate) one_locus: Option<bool>,
    /// Either of the contig's walls is NA (`ContigEvidence::wall_na`): its own sequence does not
    /// place the junction on both sides by genome-unique evidence. `None` when no wall was read
    /// (no `--reference`, an index without gene strands), or for a contig with no junction.
    pub(crate) wall_na: Option<bool>,
    /// The weaker arm's longest run against the INDEX alone (`min(run_a, run_b)`), before the
    /// reference-window rescue takes the better measurement per arm (`min_arm_run`). Read only
    /// to disclose a `wall_na` contig that cleared `shortarm` through the rescue
    /// ([`JunctionVerdict::rescue_would_pass`]); no gate reads it. `None` for a contig with no
    /// junction.
    pub(crate) indexed_arm_run: Option<usize>,
}

impl ContigMetrics {
    /// THE construction, from the measurements every caller already holds.
    ///
    /// Three sites built this by hand — the FASTA header, the junction TSV and the HTML report —
    /// and every field was derived identically from `ContigEvidence` at all three except one.
    /// That is three copies of a rule, and it drifted exactly as this codebase's other duplicate
    /// derivations did: when the support floor moved from `n_footprints` to `independent()`, two
    /// sites were updated and the report was not, so the report passed contigs the caller
    /// rejected — including contigs of the shape `independent()` exists to catch,
    /// `n_footprints=3, n_umis=1`.
    ///
    /// The one exception was `n_span`, which used to be a per-site parameter: the junction's
    /// pair-wide union for the junction verdict, the contig's own count for the report. That
    /// made the `nobreakpoint` gate compare `n_contiguous`, counted over the contig's own
    /// awarded, marker-filtered molecules, against a union that also holds molecules a sibling
    /// contig won, a merged sibling carried, or `--marker-support` excluded. Any one of those
    /// left the two counts unequal, the gate silently did not fire, and the junction verdict
    /// passed a contig the report showed as `nobreakpoint`. So there is no per-site parameter
    /// any more: everything is `ev`, and taking it from `ev` here is what keeps the three
    /// verdicts one verdict. The union stays where it belongs — the displayed `n_spanning` and
    /// the per-junction spanning gate (`junction_passes`) — outside every contig metric.
    ///
    /// `has_junction` gates every field that presumes two arms: a one-gene contig must never be
    /// rejected for a partner it never claimed.
    pub(crate) fn for_contig(
        ev: &super::ContigEvidence,
        has_junction: bool,
        mm_rate: Option<f64>,
    ) -> Self {
        ContigMetrics {
            n_span: ev.n_span.filter(|_| has_junction),
            n_independent: has_junction.then(|| ev.independent()),
            mm_rate,
            dup_ratio: ev.dup_ratio,
            n_coherent: ev.n_coherent,
            min_arm_run: has_junction.then(|| {
                ev.run_a
                    .max(ev.run_ref_a.unwrap_or(0))
                    .min(ev.run_b.max(ev.run_ref_b.unwrap_or(0)))
            }),
            n_starts: has_junction.then_some(ev.n_starts),
            one_locus: ev.one_locus.filter(|_| has_junction),
            wall_na: ev.wall_na.filter(|_| has_junction),
            indexed_arm_run: has_junction.then(|| ev.run_a.min(ev.run_b)),
        }
    }
}

/// The contig filter thresholds.
///
/// Note the convention split, which is deliberate:
///   - `min_fragments` is a FLOOR, so `0` means "no floor" — off.
///   - the ceilings are `Option`, because `0` is a meaningful (strictest) setting for them.
///     `--max-contig-mm-rate 0` must mean "reject any contig with a single mismatch", not
///     "disable the filter". Reusing the 0-is-off convention would make the strictest
///     setting unexpressible, which is the same trap `Option` flags avoid elsewhere here.
#[derive(Clone, Copy, Default)]
pub(crate) struct ContigFilterParams {
    pub(crate) min_fragments: u32,
    /// Floor, so `0` = off — same convention as `min_fragments`.
    pub(crate) min_coherent: u32,
    /// Ceiling, so UNSET = off and `0` is strictest — same convention as `max_mm_rate`.
    pub(crate) max_dup_ratio: Option<f64>,
    pub(crate) max_mm_rate: Option<f64>,
    /// Floor on the weaker arm's longest consecutive-k-mer run, so `0` = off.
    pub(crate) min_arm_run: u32,
    /// Floor on distinct start positions among the spanning molecules, so `0` = off.
    pub(crate) min_distinct_starts: u32,
    /// Reject a junction contig whose own sequence is one locus (`one_locus == Some(true)`:
    /// `nobreakpoint`, `--require-breakpoint`). A switch: read from the contig's sequence against
    /// the reference, never from an alignment; an unreadable `one_locus` (`None`) never rejects.
    /// (It once asked for a spanning molecule with a clipped-alignment breakpoint,
    /// `n_anchored >= 1`; that field and rule are gone.)
    pub(crate) require_breakpoint: bool,
}

/// THE contig verdict. One function, so the contigs FASTA, the junction TSV and the HTML
/// report cannot disagree about which contigs are calls.
///
/// Returns `"PASS"` or the first failed reason. Only one is reported, so the check order decides
/// which reason a rejected contig shows. The order is not by cost: `nojunction`, `shortarm`,
/// `nobreakpoint`, `lowfrag`, `mismatch`, `highdup`, `samestart`, `lowcoherence`, `wall_na`; each
/// check's comment gives the reason for its place where there is one. A contig rejected for
/// support is not additionally interesting for its mismatch rate.
pub(crate) fn contig_verdict(m: &ContigMetrics, p: &ContigFilterParams) -> &'static str {
    // No junction = no fusion claim. Independent of every threshold.
    let Some(n_span) = m.n_span else {
        return "nojunction";
    };
    // Checked BEFORE the support floor, because it is a stronger statement. `lowfrag` says
    // "not enough molecules vouch for this junction"; `shortarm` says one of the two genes is
    // barely on the contig at all, so there is no two-gene junction here for molecules to
    // vouch for. Reporting the support reason for a contig whose arm is one k-mer long sends
    // a reader looking for more depth when the problem is that the arm is not real.
    if p.min_arm_run > 0 && m.min_arm_run.is_some_and(|r| (r as u32) < p.min_arm_run) {
        return "shortarm";
    }
    // Also before the support floor, for the same reason as `shortarm`: it says the junction is
    // not real, not that it is under-supported. At a real fusion junction the partner's sequence
    // does not continue either gene, so each gene's reference stops spelling the contig there
    // (the walls the junction TSV reports). When one gene's reference instead goes on spelling
    // the contig across the "junction", to the contig's end or at least as well as the
    // partner's reference spells the partner's side (`contig_geometry::one_locus_either`), the
    // contig is that locus's sequence
    // with the other gene's k-mers spelled inside it — the paralog-homology false positive. Read
    // off the contig's own sequence against the reference, never off where its reads aligned,
    // so aligned and unaligned input of the same reads get the same verdict.
    if p.require_breakpoint && m.one_locus == Some(true) {
        return "nobreakpoint";
    }
    // Independent molecules, not reads and not copies. Falls back to `n_span` only when the
    // independent count is absent, which cannot happen for a contig with a junction — the two
    // are measured in one pass — and is the permissive direction if it ever does.
    if p.min_fragments > 0 && (m.n_independent.unwrap_or(n_span) as u32) < p.min_fragments {
        return "lowfrag";
    }
    // A contig whose reads disagree with the consensus they produced is not one molecular
    // species — the read set attributed to it came from more than one locus.
    if let Some(max) = p.max_mm_rate {
        if m.mm_rate.is_some_and(|r| r > max) {
            return "mismatch";
        }
    }
    // Support that is not independent. Copies of one physical molecule place at the same
    // contig coordinates; the aligner scattered them across the genome so neither duplicate
    // marking nor UMI grouping (which keys on position) collapsed them, and each was counted
    // as separate evidence. Checked after the support floor (with `mismatch` between them)
    // because it says the floor was cleared on evidence that is not there.
    if let Some(max) = p.max_dup_ratio {
        if m.dup_ratio.is_some_and(|r| r > max) {
            return "highdup";
        }
    }
    // Support that occupies one position. Checked right after `highdup` because it is the same
    // question asked without the UMI: `highdup` catches copies that carry the same tag, this
    // catches copies whose tags differ — a fragment that chimerised in library prep keeps the
    // real molecule's tag at one end and picks up its partner's at the other, so the tags look
    // independent while every read still begins at the same base.
    if p.min_distinct_starts > 0
        && m.n_starts
            .is_some_and(|n| (n as u32) < p.min_distinct_starts)
    {
        return "samestart";
    }
    // Reads whose two genes' k-mers interleave rather than forming one clean A->B
    // transition are showing homology, not a junction.
    if p.min_coherent > 0 && (m.n_coherent as u32) < p.min_coherent {
        return "lowcoherence";
    }
    // The missing-wall guard (audit 6 WALLNA, audit 7 D4-1): a junction contig whose own
    // sequence does not place both walls cannot pass. A wall is where a gene's reference stops
    // spelling the contig, read along the gene's genome-unique k-mers; without one, nothing
    // shows the junction is where the contig's k-mer labels change, and two holes go through
    // exactly that gap. (1) A paralog contig whose decisive end lies within a few bases of a
    // base the gene's reference does not spell (End::Short): no wall, `one_locus` cannot say
    // one locus, and it passed. (2) An arm in an index-depleted stretch (a repeat) has no
    // placed run, so no wall and no sense; the reference-window rescue clears `shortarm` for it,
    // but its window placement is a locality prior, not genome-unique evidence, so it is
    // disclosed (`run_ref_*`, `rescue_would_pass`) and never stands in for a wall. Checked last:
    // `wall_na` means "would otherwise pass", so its count is exactly what the guard costs.
    // Silent when no wall was read (`None`), as `nobreakpoint` is: not a missing wall.
    if m.wall_na == Some(true) {
        return "wall_na";
    }
    "PASS"
}

/// Whether a contig cleared `shortarm` only through the reference-window rescue: its weaker
/// INDEXED run is under the floor, the better-of-both measurement (`min_arm_run`) is not.
fn cleared_by_rescue(m: &ContigMetrics, p: &ContigFilterParams) -> bool {
    p.min_arm_run > 0
        && m.indexed_arm_run
            .is_some_and(|r| (r as u32) < p.min_arm_run)
        && m.min_arm_run.is_some_and(|r| (r as u32) >= p.min_arm_run)
}

/// One junction's verdict.
///
/// This used to carry a `pass_tier` naming which of five breakpoint-consensus tiers admitted
/// the junction, plus a `same_locus` rejection. The tier chain is gone; what remains is the
/// contig filter, asked of this junction's own metrics.
pub(crate) struct JunctionVerdict {
    pub(crate) reason: &'static str,
    /// `wall_na`, and the contig cleared `shortarm` only through the reference-window rescue:
    /// a junction v0.1.26 passed through the rescue that the missing-wall guard now rejects
    /// (audit 7, D4-1). Disclosed per junction (the junction TSV's `rescue_would_pass`) and
    /// counted in qc.json, so such junctions can be listed for review; never a verdict.
    pub(crate) rescue_would_pass: bool,
    /// The junction's verdict fails on its representative, while another complete member of the
    /// same merged junction (a contig placing both walls of it) passes its own verdict (audit 7
    /// fix review F2-3; Mark: A). The representative is the complete member with the most
    /// independent molecules, so a member with fewer can pass a gate the representative's own
    /// assembly fails (`shortarm` on a stubby arm). Disclosed (the junction TSV's
    /// `member_would_pass`, a qc.json count) so the reach is measured; never a verdict.
    pub(crate) member_would_pass: bool,
}

/// [`JunctionVerdict::member_would_pass`]: the representative's verdict `rep` fails and one of the
/// junction's other complete members, judged on its own metrics by the same rule, passes.
pub(crate) fn member_would_pass(
    rep: &str,
    members: &[ContigMetrics],
    params: &ContigFilterParams,
) -> bool {
    rep != "PASS" && members.iter().any(|m| contig_verdict(m, params) == "PASS")
}

impl JunctionVerdict {
    pub(crate) fn pass(&self) -> bool {
        self.reason == "PASS"
    }
    /// Reason string for the junction TSV, `PASS` when it clears every threshold.
    pub(crate) fn filter(&self) -> String {
        self.reason.to_string()
    }
}

/// Junction `ji`'s own verdict, as every view reads it (one source, D1): `verdicts` is its
/// pair's, in junction order. A junction with no verdict was never judged, so it does not pass.
/// (The caller judges every junction of every record, so in a run none is missing.)
pub(crate) fn own_pass(verdicts: Option<&Vec<JunctionVerdict>>, ji: usize) -> bool {
    verdicts
        .and_then(|v| v.get(ji))
        .is_some_and(JunctionVerdict::pass)
}

/// [`own_pass`] for each of a pair's `n` junctions.
pub(crate) fn own_verdicts(verdicts: Option<&Vec<JunctionVerdict>>, n: usize) -> Vec<bool> {
    (0..n).map(|ji| own_pass(verdicts, ji)).collect()
}

/// Judge each of a pair's junctions on its OWN metrics, through [`contig_verdict`].
pub(crate) fn junction_verdicts_for(
    metrics: &[ContigMetrics],
    params: &ContigFilterParams,
) -> Vec<JunctionVerdict> {
    metrics
        .iter()
        .map(|m| {
            let reason = contig_verdict(m, params);
            JunctionVerdict {
                reason,
                rescue_would_pass: reason == "wall_na" && cleared_by_rescue(m, params),
                // Needs the junction's other members: set by `judge_junctions`.
                member_would_pass: false,
            }
        })
        .collect()
}

/// Present partners in biological 5'->3' order (donor first) where the pair's junction contigs
/// determine it (`fusions::contig_geometry`: sequence only). NOT a filter — it relabels, never
/// rejects. A pair whose PASS junctions name both genes as the 5' partner is `reciprocal`: both
/// orientations observed, genes kept in gene-index order (no rule picks a main derivative).
pub(crate) fn reorient_five_prime_three_prime(
    records: &mut [FusionRecord],
    orient: &super::contig_geometry::Orientations,
) {
    for r in records.iter_mut() {
        if orient.is_reciprocal(r.pair_key) {
            r.partner_order = "reciprocal".to_string();
            continue;
        }
        match orient.pair(r.pair_key) {
            Some(true) => r.partner_order = "5to3".to_string(),
            Some(false) => {
                std::mem::swap(&mut r.gene_a, &mut r.gene_b);
                std::mem::swap(&mut r.chrom_a, &mut r.chrom_b);
                r.gene_a_is_pair_key_0 = !r.gene_a_is_pair_key_0;
                r.partner_order = "5to3".to_string();
            }
            None => {} // undetermined → leave gene-index order, partner_order = "index"
        }
    }
}

#[cfg(test)]
mod member_would_pass_tests {
    use super::{member_would_pass, ContigFilterParams, ContigMetrics};

    fn on(molecules: usize) -> ContigMetrics {
        ContigMetrics {
            n_span: Some(molecules),
            n_independent: Some(molecules),
            ..Default::default()
        }
    }

    /// F2-3's shape: the representative fails while another complete member passes on its own.
    #[test]
    fn a_failing_representative_with_a_passing_member_is_disclosed() {
        let p = ContigFilterParams {
            min_fragments: 3,
            ..Default::default()
        };
        assert!(member_would_pass("shortarm", &[on(1), on(4)], &p));
    }

    /// Not when the representative passes, nor when no member would, nor with no other member.
    #[test]
    fn otherwise_it_is_not() {
        let p = ContigFilterParams {
            min_fragments: 3,
            ..Default::default()
        };
        assert!(!member_would_pass("PASS", &[on(4)], &p));
        assert!(!member_would_pass("shortarm", &[on(1), on(2)], &p));
        assert!(!member_would_pass("lowfrag", &[], &p));
    }
}

#[cfg(test)]
mod independent_support_tests {
    use super::{contig_verdict, ContigFilterParams, ContigMetrics};

    /// The support floor counts INDEPENDENT molecules, not copies.
    ///
    /// The failure shape: four spanning fragments that group to two molecules — two of them a
    /// duplex pair (the same coordinates with the two tag halves swapped) and two sharing one
    /// tag at an identical placement. A floor that read `n_span`, which counts copies, would
    /// clear `--min-contig-molecules 4` on two molecules of evidence.
    #[test]
    fn four_copies_of_two_molecules_do_not_clear_a_floor_of_four() {
        let p = ContigFilterParams {
            min_fragments: 4,
            ..Default::default()
        };
        let m = ContigMetrics {
            n_span: Some(4),
            n_independent: Some(2),
            ..Default::default()
        };
        assert_eq!(
            contig_verdict(&m, &p),
            "lowfrag",
            "four fragments from two molecules is two molecules of evidence"
        );
        // And the same contig with four GENUINELY independent molecules still passes, or the
        // filter would just be stricter rather than better.
        let real = ContigMetrics {
            n_independent: Some(4),
            ..m
        };
        assert_eq!(contig_verdict(&real, &p), "PASS");
    }

    /// `n_span` alone must no longer decide it. If this ever passes with `n_independent` set
    /// low, the floor has drifted back onto the pre-dedup count.
    #[test]
    fn a_large_span_cannot_rescue_a_contig_with_one_molecule() {
        let p = ContigFilterParams {
            min_fragments: 2,
            ..Default::default()
        };
        let m = ContigMetrics {
            n_span: Some(200),
            n_independent: Some(1),
            ..Default::default()
        };
        assert_eq!(
            contig_verdict(&m, &p),
            "lowfrag",
            "200 reads of one molecule is one molecule"
        );
    }

    /// A contig with no junction is rejected before support is consulted at all, so an absent
    /// independent count must not be read as zero support and mislabelled `lowfrag`.
    #[test]
    fn no_junction_still_outranks_the_support_floor() {
        let p = ContigFilterParams {
            min_fragments: 4,
            ..Default::default()
        };
        let m = ContigMetrics {
            n_span: None,
            n_independent: None,
            ..Default::default()
        };
        assert_eq!(contig_verdict(&m, &p), "nojunction");
    }
}

/// `ContigMetrics::for_contig` — the ONE construction the FASTA header, the junction TSV and the
/// HTML report all go through.
///
/// These exist because the bug they pin was not a wrong formula anywhere. `independent()` was
/// right, its own unit tests passed, and the two caller sites called it; the report assembled the
/// struct by hand and read `n_footprints`. Nothing that tested a rule in isolation could catch
/// that, so what is tested here is that the construction takes its fields FROM `ContigEvidence`
/// rather than from whatever a call site happens to have in scope.
#[cfg(test)]
mod for_contig_tests {
    use super::{contig_verdict, ContigFilterParams, ContigMetrics};
    use crate::fusions::ContigEvidence;

    /// The shape `independent()` exists to catch: one molecule the aligner scattered across
    /// three near-tied positions, so `n_footprints=3` while the tag says `n_umis=1`.
    fn one_molecule_three_footprints() -> ContigEvidence {
        ContigEvidence {
            n_span: Some(3),
            n_footprints: 3,
            n_starts: 3,
            n_umis: Some(1),
            n_no_umi: 0,
            n_coherent: 3,
            run_a: 40,
            run_b: 40,
            ..Default::default()
        }
    }

    /// The report used to pass this contig while the caller rejected it, because it read
    /// `n_footprints` (3) where the floor means independent molecules (1). One construction now,
    /// so there is no second answer to give.
    #[test]
    fn a_molecule_counted_three_times_does_not_clear_a_floor_of_two() {
        let ev = one_molecule_three_footprints();
        let m = ContigMetrics::for_contig(&ev, true, Some(0.0));
        assert_eq!(
            m.n_independent,
            Some(1),
            "the floor's input is independent molecules, not footprints"
        );
        let p = ContigFilterParams {
            min_fragments: 2,
            ..Default::default()
        };
        assert_eq!(contig_verdict(&m, &p), "lowfrag");
    }

    /// The property that actually prevents the recurrence: a call site has nothing to vary. The
    /// FASTA, the junction TSV and the report each pass the contig's evidence and its mismatch
    /// rate, and nothing else reaches the verdict — the junction's unioned spanning count used to,
    /// as `n_span`, and moved the `nobreakpoint` gate.
    #[test]
    fn a_call_site_has_no_parameter_to_vary() {
        let ev = one_molecule_three_footprints();
        let fasta = ContigMetrics::for_contig(&ev, true, Some(0.01));
        let junction = ContigMetrics::for_contig(&ev, true, Some(0.01));
        assert_eq!(fasta.n_span, ev.n_span, "the contig's own population");
        assert_eq!(fasta.n_span, junction.n_span);
        assert_eq!(fasta.n_independent, junction.n_independent);
        assert_eq!(fasta.min_arm_run, junction.min_arm_run);
        assert_eq!(fasta.n_starts, junction.n_starts);
        assert_eq!(fasta.dup_ratio, junction.dup_ratio);
        assert_eq!(fasta.n_coherent, junction.n_coherent);
        assert_eq!(fasta.one_locus, junction.one_locus);
    }

    /// `nobreakpoint` reads the contig's own one-locus fact (its sequence against the reference),
    /// carried from the measurement unchanged: one locus fires it, a junction or an undecidable
    /// contig does not, and off means off.
    #[test]
    fn the_breakpoint_gate_reads_the_contigs_one_locus_fact() {
        let p = ContigFilterParams {
            min_fragments: 3,
            require_breakpoint: true,
            ..Default::default()
        };
        let ev = ContigEvidence {
            n_span: Some(4),
            one_locus: Some(true),
            n_footprints: 4,
            n_starts: 4,
            n_umis: Some(4),
            n_coherent: 4,
            run_a: 40,
            run_b: 40,
            ..Default::default()
        };
        let v = |e: &ContigEvidence| contig_verdict(&ContigMetrics::for_contig(e, true, None), &p);
        assert_eq!(v(&ev), "nobreakpoint");
        // Both genes' references stop at the junction: a junction.
        assert_eq!(
            v(&ContigEvidence {
                one_locus: Some(false),
                ..ev
            }),
            "PASS"
        );
        // Not decidable (no reference, a change point at the contig's end): the gate holds open.
        assert_eq!(
            v(&ContigEvidence {
                one_locus: None,
                ..ev
            }),
            "PASS"
        );
        // An arm contig has no junction to judge, whatever the field says.
        assert_eq!(
            ContigMetrics::for_contig(&ev, false, None).one_locus,
            None,
            "no junction, no one-locus fact"
        );
        // Off means off.
        let off = ContigFilterParams {
            require_breakpoint: false,
            ..p
        };
        assert_eq!(
            contig_verdict(&ContigMetrics::for_contig(&ev, true, None), &off),
            "PASS"
        );
    }

    /// A deep true call keeps its support: the tag reads two lower and that is all it loses.
    #[test]
    fn a_deep_true_call_still_passes() {
        let ev = ContigEvidence {
            n_span: Some(42),
            n_footprints: 42,
            n_starts: 30,
            n_umis: Some(40),
            n_coherent: 42,
            run_a: 89,
            run_b: 60,
            dup_ratio: Some(0.0),
            ..Default::default()
        };
        let m = ContigMetrics::for_contig(&ev, true, Some(0.001));
        assert_eq!(m.n_independent, Some(40));
        assert_eq!(
            contig_verdict(
                &m,
                &ContigFilterParams {
                    min_fragments: 4,
                    ..Default::default()
                }
            ),
            "PASS"
        );
    }

    /// `has_junction: false` must leave every two-arm field absent rather than zero — a one-gene
    /// contig makes no fusion claim and must not be rejected for a partner it never claimed.
    #[test]
    fn a_contig_with_no_junction_carries_no_two_arm_metrics() {
        let ev = one_molecule_three_footprints();
        let m = ContigMetrics::for_contig(&ev, false, Some(0.0));
        assert_eq!(m.n_independent, None);
        assert_eq!(m.min_arm_run, None);
        assert_eq!(m.n_starts, None);
        assert_eq!(
            contig_verdict(
                &m,
                &ContigFilterParams {
                    min_fragments: 4,
                    ..Default::default()
                }
            ),
            "nojunction",
            "absent support must not be read as zero support"
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn m(n_span: usize, mm_rate: f64) -> ContigMetrics {
        ContigMetrics {
            n_span: Some(n_span),
            // These fixtures test the OTHER filters, so their molecules are all independent —
            // the support floor must behave exactly as it did before this field existed.
            n_independent: Some(n_span),
            mm_rate: Some(mm_rate),
            n_coherent: n_span,
            dup_ratio: Some(0.0),
            // Long enough that the arm-run floor never fires unless a test sets it.
            min_arm_run: Some(50),
            // Diverse enough that the start floor never fires unless a test sets it.
            n_starts: Some(50),
            // A junction by sequence, so the breakpoint gate never fires unless a test sets it.
            one_locus: Some(false),
            // Both walls read, so the missing-wall guard never fires unless a test sets it.
            wall_na: Some(false),
            indexed_arm_run: Some(50),
        }
    }

    /// The ceiling must admit the TP extreme and reject past it — on observed data true
    /// contigs keep dup_ratio well below the ceiling while duplication-driven artifacts
    /// cluster near 1.0, and a threshold that rejects at the TP maximum buys FPs at the
    /// cost of real calls.
    #[test]
    fn duplicate_ceiling_admits_the_tp_extreme_and_rejects_past_it() {
        let p = ContigFilterParams {
            max_dup_ratio: Some(0.6),
            ..Default::default()
        };
        let mut c = m(9, 0.0);
        c.dup_ratio = Some(0.600);
        assert_eq!(
            contig_verdict(&c, &p),
            "PASS",
            "the TP maximum must survive"
        );
        c.dup_ratio = Some(0.601);
        assert_eq!(contig_verdict(&c, &p), "highdup");
    }

    /// Unset = off, and a contig with nothing to group is not silently treated as 0% or
    /// 100% duplicated.
    #[test]
    fn duplicate_ceiling_is_off_when_unset_and_ignores_unmeasured() {
        let off = ContigFilterParams::default();
        let mut c = m(9, 0.0);
        c.dup_ratio = Some(0.99);
        assert_eq!(contig_verdict(&c, &off), "PASS");

        let strict = ContigFilterParams {
            max_dup_ratio: Some(0.0),
            ..Default::default()
        };
        c.dup_ratio = None;
        assert_eq!(
            contig_verdict(&c, &strict),
            "PASS",
            "unmeasured is not rejected"
        );
    }

    #[test]
    fn coherence_is_a_floor_and_zero_disables_it() {
        let p = ContigFilterParams {
            min_coherent: 4,
            ..Default::default()
        };
        let mut low = m(9, 0.0);
        low.n_coherent = 3;
        assert_eq!(contig_verdict(&low, &p), "lowcoherence");
        low.n_coherent = 4;
        assert_eq!(contig_verdict(&low, &p), "PASS");

        // 0 = off, like every other floor here.
        let off = ContigFilterParams::default();
        let mut none = m(9, 0.0);
        none.n_coherent = 0;
        assert_eq!(contig_verdict(&none, &off), "PASS");
    }

    /// Coherence is counted over the molecules that CLAIMED this contig, so it can be
    /// lower than the contig's spanning count but never describes another contig's reads.
    #[test]
    fn coherence_is_per_contig_not_per_pair() {
        let p = ContigFilterParams {
            min_fragments: 5,
            min_coherent: 5,
            ..Default::default()
        };
        let mut c = m(9, 0.0);
        c.n_coherent = 2; // 9 molecules span it, only 2 are coherent
        assert_eq!(
            contig_verdict(&c, &p),
            "lowcoherence",
            "a contig with plenty of spanning molecules can still be incoherent"
        );
    }

    #[test]
    fn contig_with_no_junction_never_passes() {
        // Independent of thresholds: nothing to span means no fusion claim.
        let none = ContigMetrics {
            n_span: None,
            n_independent: None,
            mm_rate: Some(0.0),
            n_coherent: 0,
            dup_ratio: None,
            min_arm_run: None,
            n_starts: None,
            one_locus: None,
            wall_na: None,
            indexed_arm_run: None,
        };
        assert_eq!(
            contig_verdict(&none, &ContigFilterParams::default()),
            "nojunction"
        );
    }

    #[test]
    fn spanning_floor_is_the_fragment_filter() {
        let p = ContigFilterParams {
            min_fragments: 5,
            ..Default::default()
        };
        assert_eq!(contig_verdict(&m(9, 0.0), &p), "PASS");
        assert_eq!(contig_verdict(&m(4, 0.0), &p), "lowfrag");
    }

    /// A FLOOR of 0 disables its filter. Pinned because the ceilings deliberately do NOT
    /// use this convention, and the two must not be conflated.
    #[test]
    fn a_zero_floor_disables_the_fragment_filter() {
        let p = ContigFilterParams::default();
        assert_eq!(contig_verdict(&m(0, 0.0), &p), "PASS");
    }

    /// A CEILING of 0 is the STRICTEST setting, not "off" — off is `None`.
    ///
    /// Reusing the floor's 0-is-off convention here would make "reject any contig with a
    /// single mismatch" unexpressible, and would silently disable a filter the user asked
    /// for in its tightest form.
    #[test]
    fn a_zero_ceiling_is_strictest_not_off() {
        let strict = ContigFilterParams {
            max_mm_rate: Some(0.0),
            ..Default::default()
        };
        assert_eq!(contig_verdict(&m(9, 0.0), &strict), "PASS");
        assert_eq!(contig_verdict(&m(9, 0.0001), &strict), "mismatch");

        let off = ContigFilterParams::default();
        assert_eq!(contig_verdict(&m(9, 0.9), &off), "PASS", "None means off");
    }

    #[test]
    fn the_mismatch_ceiling_bites_at_its_threshold() {
        let p = ContigFilterParams {
            min_fragments: 5,
            max_mm_rate: Some(0.005),
            ..Default::default()
        };
        // The ceiling must admit its exact value and reject just past it (audit 7 C7-103: this
        // test said so and checked 0.004 and 0.006 only).
        assert_eq!(
            contig_verdict(&m(9, 0.005), &p),
            "PASS",
            "the exact ceiling"
        );
        assert_eq!(
            contig_verdict(&m(9, 0.005 + 1e-12), &p),
            "mismatch",
            "just past it"
        );
        assert_eq!(contig_verdict(&m(9, 0.004), &p), "PASS");
        assert_eq!(contig_verdict(&m(9, 0.006), &p), "mismatch");
    }

    /// An absent mm_rate means no reads placed on the contig — which is not a clean contig.
    /// Treating `None` as 0.0 would let exactly the contigs with no read support through the
    /// mismatch filter untouched.
    #[test]
    fn absent_mismatch_rate_is_not_treated_as_clean() {
        let p = ContigFilterParams {
            max_mm_rate: Some(0.0),
            ..Default::default()
        };
        let unmeasured = ContigMetrics {
            n_span: Some(9),
            n_independent: Some(9),
            mm_rate: None,
            n_coherent: 9,
            dup_ratio: Some(0.0),
            min_arm_run: Some(50),
            n_starts: Some(50),
            one_locus: Some(false),
            wall_na: Some(false),
            indexed_arm_run: Some(50),
        };
        // It passes the mismatch gate (nothing measured to reject), but the point is that it
        // is not silently scored as 0.0 by some other path — the Option must survive.
        assert_eq!(contig_verdict(&unmeasured, &p), "PASS");
        assert!(unmeasured.mm_rate.is_none());
    }

    #[test]
    fn low_support_is_reported_before_mismatch_rate() {
        let p = ContigFilterParams {
            min_fragments: 5,
            max_mm_rate: Some(0.005),
            ..Default::default()
        };
        // Fails both; support is the one reported — a contig rejected for having no
        // evidence is not additionally interesting for its mismatch rate.
        assert_eq!(contig_verdict(&m(1, 0.9), &p), "lowfrag");
    }

    #[test]
    fn junction_verdicts_use_the_same_rule() {
        let p = ContigFilterParams {
            min_fragments: 5,
            ..Default::default()
        };
        let v = junction_verdicts_for(&[m(9, 0.0), m(2, 0.0)], &p);
        assert!(v[0].pass());
        assert!(!v[1].pass());
        assert_eq!(v[1].filter(), "lowfrag");
    }

    /// A contig whose weaker arm is one k-mer long is not a two-gene junction.
    ///
    /// `find_junction` accepts `[A, B]` as a clean A→B transition, so this contig is a
    /// "junction" on 23 bp of coincidence per arm — an observed false-positive mode. The
    /// support floor cannot catch it: plenty of molecules can span a junction that is not one.
    #[test]
    fn a_one_kmer_arm_is_rejected_as_shortarm() {
        let p = ContigFilterParams {
            min_arm_run: 5,
            ..Default::default()
        };
        let mut c = m(50, 0.0);
        c.min_arm_run = Some(1);
        assert_eq!(contig_verdict(&c, &p), "shortarm");
        c.min_arm_run = Some(4);
        assert_eq!(contig_verdict(&c, &p), "shortarm", "the floor is inclusive");
        c.min_arm_run = Some(5);
        assert_eq!(
            contig_verdict(&c, &p),
            "PASS",
            "exactly at the floor passes"
        );
    }

    /// A reference-window run clears the shortarm floor the indexed run failed.
    ///
    /// The index's k-mer set is depleted at build time, so a real arm in a depleted
    /// stretch reads short to the index while the genome says otherwise. `for_contig`
    /// takes each arm at the better of its two measurements; the floor itself never moves,
    /// and a contig whose arm fails BOTH measurements is still `shortarm`.
    #[test]
    fn a_reference_confirmed_arm_clears_the_shortarm_floor() {
        let p = ContigFilterParams {
            min_arm_run: 6,
            ..Default::default()
        };
        let ev = super::super::ContigEvidence {
            n_span: Some(10),
            n_footprints: 10,
            n_starts: 8,
            n_umis: Some(10),
            run_a: 35,
            run_b: 4, // under the floor as the index measures it
            run_ref_a: Some(35),
            run_ref_b: Some(40), // the genome says the arm is real
            ..Default::default()
        };
        let m = ContigMetrics::for_contig(&ev, true, None);
        assert_eq!(
            m.min_arm_run,
            Some(35),
            "each arm at its better measurement"
        );
        assert_eq!(contig_verdict(&m, &p), "PASS");

        // Fails both measurements: still shortarm — the rescue is a second measurement
        // of the same statistic, not a bypass.
        let ev = super::super::ContigEvidence {
            run_ref_b: Some(3),
            ..ev
        };
        let m = ContigMetrics::for_contig(&ev, true, None);
        assert_eq!(m.min_arm_run, Some(4));
        assert_eq!(contig_verdict(&m, &p), "shortarm");

        // Not measured (no --reference, or the index already cleared): unchanged behavior.
        let ev = super::super::ContigEvidence {
            run_ref_a: None,
            run_ref_b: None,
            ..ev
        };
        let m = ContigMetrics::for_contig(&ev, true, None);
        assert_eq!(m.min_arm_run, Some(4));
        assert_eq!(contig_verdict(&m, &p), "shortarm");
    }

    /// `shortarm` outranks `lowfrag`: it is the stronger statement about the same contig.
    ///
    /// Reporting "not enough molecules" for a contig whose arm is one k-mer long sends a
    /// reader looking for more depth, when the problem is that the arm is not real.
    #[test]
    fn shortarm_is_reported_before_lowfrag() {
        let p = ContigFilterParams {
            min_arm_run: 5,
            min_fragments: 10,
            ..Default::default()
        };
        let mut c = m(2, 0.0); // fails BOTH
        c.min_arm_run = Some(1);
        assert_eq!(contig_verdict(&c, &p), "shortarm");
    }

    /// `0` means off — the floor convention, not the ceiling one. (`--min-arm-kmer-run` is on by
    /// default, at 6; `ContigFilterParams::default()` is the all-off test baseline.)
    #[test]
    fn the_arm_run_floor_is_off_at_zero() {
        let mut c = m(50, 0.0);
        c.min_arm_run = Some(1); // the worst possible arm
        assert_eq!(contig_verdict(&c, &ContigFilterParams::default()), "PASS");
        let p = ContigFilterParams {
            min_arm_run: 0,
            ..Default::default()
        };
        assert_eq!(contig_verdict(&c, &p), "PASS");
    }

    /// A contig with no junction is never rejected for a partner arm it never claimed.
    #[test]
    fn an_arm_contig_is_not_judged_on_its_missing_partner() {
        let p = ContigFilterParams {
            min_arm_run: 5,
            ..Default::default()
        };
        let c = ContigMetrics {
            n_span: None,
            min_arm_run: None,
            ..Default::default()
        };
        assert_eq!(contig_verdict(&c, &p), "nojunction");
    }

    /// Every spanning molecule beginning at the same contig base is one molecule's worth of
    /// evidence, whatever its tags say.
    ///
    /// The failure shape: several spanning molecules with distinct UMIs — so neither the
    /// support floor nor `dup_ratio` fires — all beginning at contig position 0. A
    /// fragment that chimerised in library prep keeps the real molecule's tag at one end and
    /// picks up its partner's at the other, which is exactly how tags look independent while
    /// positions do not.
    #[test]
    fn support_that_occupies_one_start_is_rejected() {
        let p = ContigFilterParams {
            min_distinct_starts: 2,
            ..Default::default()
        };
        let mut c = m(7, 0.0);
        c.n_starts = Some(1);
        assert_eq!(contig_verdict(&c, &p), "samestart");
        c.n_starts = Some(2);
        assert_eq!(contig_verdict(&c, &p), "PASS", "the floor is inclusive");
    }

    /// `0` means off — the floor convention. (`--min-distinct-starts` is on by default, at 2;
    /// `ContigFilterParams::default()` is the all-off test baseline.)
    #[test]
    fn the_distinct_start_floor_is_off_at_zero() {
        let mut c = m(7, 0.0);
        c.n_starts = Some(1);
        assert_eq!(contig_verdict(&c, &ContigFilterParams::default()), "PASS");
    }

    /// Recruits' distinct starts are DISCLOSURE, never verdict input: the samestart
    /// gate reads organic starts only. A symmetric-credit design was built and removed:
    /// it dissolves the one gate holding back recurrent-chimera contigs.
    #[test]
    fn recruit_starts_never_count_toward_samestart() {
        let p = ContigFilterParams {
            min_distinct_starts: 2,
            ..Default::default()
        };
        let ev = super::super::ContigEvidence {
            n_span: Some(1),
            n_footprints: 1,
            n_starts: 1,
            n_recruited: 2,
            n_recruit_raw: 2,
            n_recruit_starts: 2,
            ..Default::default()
        };
        let m = ContigMetrics::for_contig(&ev, true, None);
        assert_eq!(m.n_starts, Some(1), "disclosure without credit");
        assert_eq!(contig_verdict(&m, &p), "samestart");
    }

    /// `highdup` still wins when both fire: it is the more specific statement, naming the
    /// duplication the UMI actually confirmed rather than the positional proxy for it.
    #[test]
    fn highdup_outranks_samestart() {
        let p = ContigFilterParams {
            min_distinct_starts: 2,
            max_dup_ratio: Some(0.6),
            ..Default::default()
        };
        let mut c = m(7, 0.0);
        c.n_starts = Some(1);
        c.dup_ratio = Some(0.9);
        assert_eq!(contig_verdict(&c, &p), "highdup");
    }

    /// The paralog-homology class: a call between two paralogs — a few molecules, a clean
    /// consensus, arms that clear `shortarm` through the reference-window rescue, and one gene's
    /// reference spelling the contig straight across the "junction" (the other arm is a short
    /// stretch the two share). One locus is `nobreakpoint`; two walls are a junction.
    #[test]
    fn a_contig_one_reference_spells_across_the_junction_is_nobreakpoint() {
        let p = ContigFilterParams {
            min_fragments: 3,
            require_breakpoint: true,
            ..Default::default()
        };
        let m = ContigMetrics {
            n_span: Some(3),
            n_independent: Some(3),
            one_locus: Some(true),
            ..Default::default()
        };
        assert_eq!(contig_verdict(&m, &p), "nobreakpoint");
        let real = ContigMetrics {
            one_locus: Some(false),
            ..m
        };
        assert_eq!(contig_verdict(&real, &p), "PASS");
    }

    /// Off by request, or unmeasured (`None`, a contig with no junction is `nojunction`
    /// first anyway): the gate must not fire.
    #[test]
    fn nobreakpoint_is_a_switch_and_needs_a_measurement() {
        let m = ContigMetrics {
            n_span: Some(3),
            n_independent: Some(3),
            one_locus: Some(true),
            ..Default::default()
        };
        let off = ContigFilterParams {
            min_fragments: 3,
            require_breakpoint: false,
            ..Default::default()
        };
        assert_eq!(contig_verdict(&m, &off), "PASS");
        let on = ContigFilterParams {
            min_fragments: 3,
            require_breakpoint: true,
            ..Default::default()
        };
        let unmeasured = ContigMetrics {
            one_locus: None,
            ..m
        };
        assert_eq!(contig_verdict(&unmeasured, &on), "PASS");
    }

    /// Structural reasons before support reasons: a contig that is both under-supported and one
    /// locus is reported as `nobreakpoint`, because more depth would not make it real.
    #[test]
    fn nobreakpoint_is_reported_before_lowfrag_and_after_shortarm() {
        let p = ContigFilterParams {
            min_fragments: 3,
            min_arm_run: 6,
            require_breakpoint: true,
            ..Default::default()
        };
        let m = ContigMetrics {
            n_span: Some(1),
            n_independent: Some(1),
            one_locus: Some(true),
            min_arm_run: Some(10),
            ..Default::default()
        };
        assert_eq!(contig_verdict(&m, &p), "nobreakpoint");
        let short = ContigMetrics {
            min_arm_run: Some(1),
            ..m
        };
        assert_eq!(contig_verdict(&short, &p), "shortarm");
    }
}

/// The missing-wall guard (`wall_na`; audit 6 WALLNA, audit 7 D4-1).
#[cfg(test)]
mod wall_na_tests {
    use super::{contig_verdict, junction_verdicts_for, ContigFilterParams, ContigMetrics};
    use crate::fusions::ContigEvidence;

    /// The gates as the binary sets them by default.
    fn params() -> ContigFilterParams {
        ContigFilterParams {
            min_fragments: 3,
            min_arm_run: 6,
            min_distinct_starts: 2,
            require_breakpoint: true,
            ..Default::default()
        }
    }

    /// Five independent molecules, arms well indexed, both walls read: a call.
    fn walled() -> ContigEvidence {
        ContigEvidence {
            n_span: Some(5),
            n_footprints: 5,
            n_starts: 5,
            n_umis: Some(5),
            n_coherent: 5,
            run_a: 40,
            run_b: 40,
            one_locus: Some(false),
            wall_na: Some(false),
            ..Default::default()
        }
    }

    /// A wall NA cannot pass, whatever `one_locus` reads; walls not read at all (`None`: no
    /// `--reference`) are not a missing wall and hold the gate open, as `nobreakpoint` does. It
    /// has no switch of its own: `--require-breakpoint false` turns off `nobreakpoint` only.
    #[test]
    fn a_junction_contig_with_a_wall_na_cannot_pass() {
        let v = |e: &ContigEvidence, p: &ContigFilterParams| {
            contig_verdict(&ContigMetrics::for_contig(e, true, None), p)
        };
        let p = params();
        assert_eq!(v(&walled(), &p), "PASS");
        for one_locus in [Some(false), None] {
            let na = ContigEvidence {
                wall_na: Some(true),
                one_locus,
                ..walled()
            };
            assert_eq!(v(&na, &p), "wall_na", "one_locus {one_locus:?}");
            let off = ContigFilterParams {
                require_breakpoint: false,
                ..p
            };
            assert_eq!(v(&na, &off), "wall_na", "not a --require-breakpoint gate");
        }
        let unread = ContigEvidence {
            wall_na: None,
            ..walled()
        };
        assert_eq!(v(&unread, &p), "PASS", "no wall read is not a wall NA");
        assert_eq!(
            ContigMetrics::for_contig(
                &ContigEvidence {
                    wall_na: Some(true),
                    ..walled()
                },
                false,
                None
            )
            .wall_na,
            None,
            "no junction, no wall to miss"
        );
    }

    /// Checked last, so `wall_na` means "would otherwise pass": a contig that fails another gate
    /// keeps that reason, and the guard's count is exactly what it costs.
    #[test]
    fn wall_na_is_the_last_check() {
        let p = params();
        let one = ContigEvidence {
            n_span: Some(1),
            n_footprints: 1,
            n_starts: 1,
            n_umis: Some(1),
            wall_na: Some(true),
            ..walled()
        };
        assert_eq!(
            contig_verdict(&ContigMetrics::for_contig(&one, true, None), &p),
            "lowfrag"
        );
        let paralog = ContigEvidence {
            one_locus: Some(true),
            wall_na: Some(true),
            ..walled()
        };
        assert_eq!(
            contig_verdict(&ContigMetrics::for_contig(&paralog, true, None), &p),
            "nobreakpoint"
        );
        let short = ContigEvidence {
            run_b: 2,
            wall_na: Some(true),
            ..walled()
        };
        assert_eq!(
            contig_verdict(&ContigMetrics::for_contig(&short, true, None), &p),
            "shortarm",
            "no rescue measured: the index's run stands"
        );
    }

    /// The disclosure (audit 7, D4-1): a `wall_na` junction whose arm cleared `shortarm` only
    /// through the reference-window rescue (2 indexed k-mers in a row, 68 in the gene's window)
    /// is flagged `rescue_would_pass`: v0.1.26 passed it. Not one rejected for something else,
    /// not one whose arms the index already clears, and not a rescued contig with both walls,
    /// which still passes: the rescue still clears `shortarm`; it no longer stands in for a wall.
    #[test]
    fn a_rescued_contig_with_a_wall_na_is_flagged() {
        let p = params();
        let rescued = ContigEvidence {
            run_b: 2,
            run_ref_a: Some(40),
            run_ref_b: Some(68),
            one_locus: None,
            wall_na: Some(true),
            ..walled()
        };
        let indexed = ContigEvidence {
            run_ref_a: None,
            run_ref_b: None,
            run_b: 40,
            ..rescued
        };
        let rescued_walled = ContigEvidence {
            wall_na: Some(false),
            ..rescued
        };
        let rescued_lowfrag = ContigEvidence {
            n_span: Some(1),
            n_footprints: 1,
            n_starts: 1,
            n_umis: Some(1),
            ..rescued
        };
        let metrics: Vec<ContigMetrics> = [rescued, indexed, rescued_walled, rescued_lowfrag]
            .iter()
            .map(|e| ContigMetrics::for_contig(e, true, None))
            .collect();
        let got: Vec<(&str, bool)> = junction_verdicts_for(&metrics, &p)
            .iter()
            .map(|v| (v.reason, v.rescue_would_pass))
            .collect();
        assert_eq!(
            got,
            [
                ("wall_na", true),
                ("wall_na", false),
                ("PASS", false),
                ("lowfrag", false)
            ]
        );
    }
}
