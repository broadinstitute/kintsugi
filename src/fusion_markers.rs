//! Contig-private marker k-mers, and the fragment labels they support.
//!
//! # The idea
//!
//! A contig k-mer that occurs in NO reference locus is private to this contig. A clean junction
//! creates `k - 1` of them — the windows straddling the join — and a variant carried only on
//! this allele creates up to `k` more at its own position. A fragment carrying one of those
//! k-mers exactly is carrying sequence that exists nowhere in the genome, which is far stronger
//! evidence of belonging to this contig than "its bases happen to match here".
//!
//! The motivating problem is reads that are pooled into a contig they did not come from. Best-fit
//! assignment already makes contigs compete for reads, but it compares how WELL a read fits, and
//! two alleles of the same gene fit a contig's arm about equally. A marker asks a different
//! question, one that a read from the other allele cannot answer.
//!
//! # Placement-independence, and where it ends
//!
//! `Member` is decided by exact k-mer carriage alone — no alignment, no placement. That is the
//! point: the label does not inherit the errors of the placement it might be used to check.
//!
//! Separating the two ways of NOT being a member does need placement, and only for reporting:
//!
//! - `Foreign` — the fragment was placed across a marker position, read that whole window with
//!   called bases, and does not carry the marker: it observed those bases and disagreed. Real
//!   evidence it came from elsewhere.
//! - `Unknown`  — the fragment never observed a marker window. No evidence either way, and by far
//!   the commonest case: on a long contig most fragments sit nowhere near a marker. A fragment
//!   that reached markers only through no-call bases (an `N` in a consensus read) is here too:
//!   an undetermined base is not a disagreement.
//!
//! Collapsing `Unknown` into `Foreign` would discard most of a contig's support on the grounds
//! that it failed to answer a question it was never asked.
//!
//! # What this cannot do
//!
//! It attributes reads to a contig; it does not validate the contig. A FABRICATED join also
//! produces sequence found in no genome, and the reads that produced the fabrication are exactly
//! the ones that would carry its markers. Confirming membership launders a bad contig rather
//! than exposing it.

use std::collections::HashSet;

use crate::reference_kmers::ReferenceKmers;

/// A fragment's relationship to one contig's marker set.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Label {
    /// Carries a marker k-mer exactly.
    Member,
    /// Placed across a marker position, read its whole window with called bases (A/C/G/T), and
    /// does not carry the marker.
    Foreign,
    /// Never observed a marker window — never reached one, or reached them only where its own
    /// bases were no-calls — so it was never asked.
    Unknown,
}

/// One contig's private k-mers, by value and by position.
#[derive(Default)]
pub(crate) struct Markers {
    /// `(contig offset, canonical k-mer)`, ascending by offset. Both are needed and they have to
    /// stay paired: the value decides `Member`, the offset decides whether a non-member ever had
    /// the chance to be one.
    entries: Vec<(usize, u64)>,
    /// The same k-mers as a set, so membership is one hash lookup per read k-mer.
    pub(crate) kmers: HashSet<u64>,
}

impl Markers {
    pub(crate) fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
    pub(crate) fn len(&self) -> usize {
        self.entries.len()
    }
    #[cfg(test)]
    pub(crate) fn positions(&self) -> impl Iterator<Item = usize> + '_ {
        self.entries.iter().map(|&(p, _)| p)
    }
    fn from_entries(entries: Vec<(usize, u64)>) -> Self {
        let kmers = entries.iter().map(|&(_, kmer)| kmer).collect();
        Markers { entries, kmers }
    }
}

/// Every k-mer of `contig` that the reference filter does not contain.
///
/// The filter's false positives make this a LOWER bound: a k-mer wrongly reported present is
/// simply not a marker. That is the harmless direction — the marker set thins, and the markers
/// that survive are still private. It is the reason to query the filter here, once per contig,
/// rather than per read, where the same error rate would reject genuine reads at random.
pub(crate) fn markers(contig: &[u8], k: usize, rk: &ReferenceKmers) -> Markers {
    Markers::from_entries(
        crate::kmer::kmer_iter(contig, k)
            .filter(|&(kmer, _)| !rk.contains(kmer))
            .map(|(kmer, pos)| (pos, kmer))
            .collect(),
    )
}

/// The markers a contig can actually be labelled on: novel k-mers that at least one of its own
/// reads carries, with the reads given ALREADY CLIPPED.
///
/// Novelty is a property of the assembled contig, and assembly deliberately consumes untrimmed
/// reads — so adapter read-through can be assembled in, and adapter is in no genome, which would
/// make it a marker and confer `Member` on exactly the reads that read through. Intersecting
/// with clipped read sequence is where "trim the adapter before deciding what is novel" can
/// actually be enforced, since the contig itself cannot be retroactively trimmed.
///
/// It removes a second class of phantom as well: k-mers the assembly walk produced that no
/// molecule carries. Those are harmless for `Member` — nothing can match them — but they are not
/// harmless for `Foreign`, because a read placed across a marker it could never have carried
/// would be labelled foreign on the strength of an artefact. The support test is what keeps
/// `Foreign` meaning something.
pub(crate) fn supported_markers<'a>(
    contig: &[u8],
    reads: impl Iterator<Item = &'a [u8]>,
    k: usize,
    rk: &ReferenceKmers,
) -> Markers {
    let novel = markers(contig, k, rk);
    if novel.is_empty() {
        return novel;
    }
    // Only novel k-mers are worth remembering, so this stays bounded by the marker set rather
    // than by the reads.
    let mut seen: HashSet<u64> = HashSet::new();
    for read in reads {
        for (kmer, _) in crate::kmer::kmer_iter(read, k) {
            if novel.kmers.contains(&kmer) {
                seen.insert(kmer);
            }
        }
    }
    Markers::from_entries(
        novel
            .entries
            .into_iter()
            .filter(|&(_, kmer)| seen.contains(&kmer))
            .collect(),
    )
}

/// Does this read carry any marker k-mer?
///
/// `kmer_iter` yields CANONICAL hashes, the same form `markers` stored, so a read matches
/// whichever strand it was stored on and no reverse-complement handling is needed here.
fn carries(read: &[u8], k: usize, m: &Markers) -> bool {
    crate::kmer::kmer_iter(read, k).any(|(kmer, _)| m.kmers.contains(&kmer))
}

/// Did this read OBSERVE a marker window and disagree with it?
///
/// THE RULE (C6-001): a read is evidence against a marker only where it read the marker's WHOLE
/// window with CALLED bases — A/C/G/T in either case, `kmer_iter`'s own validity test — and those
/// bases are not the marker. A window holding a no-call (`N`, or any other non-ACGT code) was not
/// observed: that base was not determined, so it is evidence of neither agreement nor
/// disagreement, which is the rule the mismatch rate already applies to the same bases
/// (`fusion_report::unambiguous`). A called base that differs is still a disagreement.
///
/// Why it matters: every marker of a clean junction holds both junction-flanking bases, so one
/// `N` at either of them masks every marker window. Read as a contradiction, it made the molecule
/// `Foreign`, `--marker-support` dropped it, and a call at the support floor failed on one
/// undetermined base.
///
/// `[start, end)` are contig columns, and `read` is in the orientation it was placed in, so its
/// base at contig column `c` is `read[c - start]`. A marker at `p` occupies `[p, p + k)`, so the
/// placement has to contain all of it — a read ending one base into a marker never observed the
/// k-mer and cannot be said to disagree with it. A window the placement covers but the read has
/// no base for was not observed either.
fn contradicts_a_marker(read: &[u8], start: i64, end: i64, k: usize, m: &Markers) -> bool {
    m.entries.iter().any(|&(p, marker)| {
        let p = p as i64;
        if p < start || p + k as i64 > end {
            return false; // not spanned
        }
        let i = (p - start) as usize;
        let Some(window) = read.get(i..i + k) else {
            return false; // no read base there
        };
        // The window's one k-mer, or none when it holds a no-call.
        crate::kmer::kmer_iter(window, k)
            .next()
            .is_some_and(|(kmer, _)| kmer != marker)
    })
}

/// Label a FRAGMENT — all the records sharing one qname — against a contig's markers.
///
/// Fragment-level, not read-level, because the two mates are one molecule: a fragment whose R1
/// sits far out on an arm is still confirmed if its R2 reaches the junction. On a short insert
/// both mates cover the same span and the pair adds nothing, but on a long one the mates sit
/// apart and this is what rescues the arm reads.
///
/// `placements` is the contig interval each read was placed over, or `None` for a read that did
/// not place. A placed read must be given in the ORIENTATION it was placed in (`reads[i][0]` sits
/// at column `placements[i].0`): `Foreign` reads the read's own bases over each marker window
/// (see [`contradicts_a_marker`]). `Member` does not care, since it compares canonical k-mers.
/// An empty marker set — no `--reference-kmers`, or a contig with no private k-mers — yields
/// `Unknown` for everything, so the caller degrades to today's behaviour rather than pruning a
/// whole contig on absent evidence.
pub(crate) fn label_fragment(
    reads: &[&[u8]],
    placements: &[Option<(i64, i64)>],
    k: usize,
    m: &Markers,
) -> Label {
    if m.is_empty() {
        return Label::Unknown;
    }
    if reads.iter().any(|r| carries(r, k, m)) {
        return Label::Member;
    }
    // Not a member. Did it observe a marker window, with called bases, and disagree?
    let observed = reads
        .iter()
        .zip(placements)
        .any(|(r, p)| p.is_some_and(|(s, e)| contradicts_a_marker(r, s, e, k, m)));
    if observed {
        Label::Foreign
    } else {
        Label::Unknown
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference_kmers::Builder;

    const K: usize = 23;

    fn dna(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    /// A filter over one synthetic "genome".
    fn filter(genome: &[u8]) -> ReferenceKmers {
        let b = Builder::new(K as u8, 8_000, 24);
        let mut n = 0u64;
        for (kmer, _) in crate::kmer::kmer_iter(genome, K) {
            b.insert(kmer);
            n += 1;
        }
        b.finish(n)
    }

    /// A contig made of reference sequence with a private stretch spliced in — the shape of a
    /// junction, or of an allele-private insertion.
    fn fixture() -> (Vec<u8>, ReferenceKmers, usize) {
        let genome = dna(3_000, 99);
        let rk = filter(&genome);
        let mut contig = genome[0..300].to_vec();
        let at = contig.len();
        contig.extend_from_slice(&dna(40, 777)); // in no genome
        contig.extend_from_slice(&genome[300..600]);
        (contig, rk, at)
    }

    #[test]
    fn markers_are_the_contig_kmers_absent_from_the_reference() {
        let (contig, rk, at) = fixture();
        let m = markers(&contig, K, &rk);
        assert!(!m.is_empty(), "a 40 bp private stretch must yield markers");
        // Every marker sits in the window the private sequence touches: the first k-mer that
        // includes it starts k-1 before the splice, the last starts at its final base.
        let lo = at - (K - 1);
        let hi = at + 40;
        assert!(
            m.positions().all(|p| p >= lo && p <= hi),
            "markers must be local to the private stretch, got {:?}",
            m.positions().collect::<Vec<_>>()
        );
        // The filter's false positives thin this set, so assert a lower bound, not equality.
        assert!(m.len() > 20, "got {}", m.len());
    }

    /// The positive call, and the property that makes it worth having: it needs no placement.
    #[test]
    fn a_read_carrying_a_marker_is_a_member_without_being_placed() {
        let (contig, rk, at) = fixture();
        let m = markers(&contig, K, &rk);
        let read = &contig[at - 30..at + 30]; // straddles the private stretch
        assert_eq!(
            label_fragment(&[read], &[None], K, &m),
            Label::Member,
            "carriage alone decides membership"
        );
    }

    /// Placed across a marker and not carrying it: it observed the base and disagreed.
    #[test]
    fn a_read_placed_across_a_marker_without_it_is_foreign() {
        let (contig, rk, at) = fixture();
        let m = markers(&contig, K, &rk);
        // Reference sequence from elsewhere — carries no marker — but placed over the junction.
        let genome = dna(3_000, 99);
        let elsewhere = &genome[1_000..1_060];
        let placed = Some(((at - 40) as i64, (at + 40) as i64));
        assert_eq!(
            label_fragment(&[elsewhere], &[placed], K, &m),
            Label::Foreign
        );
    }

    /// The common case, and the one that must not be confused with `Foreign`: a read sitting on
    /// an arm never reached a marker, so it has no opinion.
    #[test]
    fn a_read_that_never_reaches_a_marker_is_unknown_not_foreign() {
        let (contig, rk, at) = fixture();
        let m = markers(&contig, K, &rk);
        let arm = &contig[0..60];
        assert_eq!(
            label_fragment(&[arm], &[Some((0, 60))], K, &m),
            Label::Unknown,
            "absence of evidence is not evidence of absence"
        );
        // And a read stopping one base short of covering a whole marker window still has not
        // observed it.
        let edge = Some((0, (at - 1) as i64));
        assert_eq!(label_fragment(&[arm], &[edge], K, &m), Label::Unknown);
    }

    /// One molecule, two mates: the fragment is confirmed if EITHER end reaches a marker. This
    /// is what rescues an arm read whose partner spans the junction.
    #[test]
    fn either_mate_can_confirm_the_fragment() {
        let (contig, rk, at) = fixture();
        let m = markers(&contig, K, &rk);
        let arm = &contig[0..60];
        let spanner = &contig[at - 30..at + 30];
        assert_eq!(
            label_fragment(&[arm, spanner], &[Some((0, 60)), None], K, &m),
            Label::Member
        );
    }

    /// Adapter assembled into a contig is novel — it is in no genome — so it would become a
    /// marker and confer `Member` on exactly the reads that read through into it. Intersecting
    /// with CLIPPED read sequence is what stops that, and it is the only place it can be
    /// stopped, since the contig cannot be retroactively trimmed.
    #[test]
    fn adapter_on_a_contig_is_not_a_marker_when_no_clipped_read_carries_it() {
        let genome = dna(3_000, 99);
        let rk = filter(&genome);
        let adapter = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCTCGTA";
        // A contig whose tail is adapter the assembler walked into.
        let mut contig = genome[0..300].to_vec();
        contig.extend_from_slice(adapter);

        // Raw novelty sees the adapter.
        let raw = markers(&contig, K, &rk);
        assert!(raw.len() > 10, "adapter is novel: {}", raw.len());

        // The clipped reads stop at the insert, so nothing carries it.
        let clipped: Vec<&[u8]> = vec![&contig[0..300], &contig[100..300]];
        let m = supported_markers(&contig, clipped.into_iter(), K, &rk);
        assert!(
            m.is_empty(),
            "adapter must not survive as a marker, {} left",
            m.len()
        );
    }

    /// The support test must not throw away real markers: a private stretch the reads DO carry
    /// survives it intact.
    #[test]
    fn read_supported_markers_survive_the_intersection() {
        let (contig, rk, at) = fixture();
        let raw = markers(&contig, K, &rk);
        let spanning: Vec<&[u8]> = vec![&contig[at - 60..at + 60]];
        let m = supported_markers(&contig, spanning.into_iter(), K, &rk);
        assert!(!m.is_empty());
        assert!(
            m.len() <= raw.len(),
            "support can only remove markers, never add"
        );
        // A read covering the whole private stretch keeps essentially all of them.
        assert!(m.len() > raw.len() / 2, "{} of {}", m.len(), raw.len());
    }

    /// A marker falling in the UNSEQUENCED GAP between two mates is not evidence against the
    /// fragment: nobody looked there. The fragment straddles the marker, but neither read
    /// covers it, and calling that `Foreign` would penalise a molecule for a base the
    /// instrument never read.
    ///
    /// This is why placements are tested PER READ rather than as one outer span from the first
    /// mate's start to the last mate's end. The outer span contains the gap, so it would report
    /// the marker as observed and the fragment as foreign.
    #[test]
    fn a_marker_in_the_gap_between_mates_is_unknown_not_foreign() {
        let (contig, rk, at) = fixture();
        let m = markers(&contig, K, &rk);
        let genome = dna(3_000, 99);
        let elsewhere = &genome[1_000..1_060];
        // A long fragment: mate 1 well before the private stretch, mate 2 well after it, with
        // the markers falling in the unsequenced middle.
        let r1 = Some((0i64, 60i64));
        let r2 = Some(((at + 80) as i64, (at + 140) as i64));
        assert_eq!(
            label_fragment(&[elsewhere, elsewhere], &[r1, r2], K, &m),
            Label::Unknown,
            "no read covered a marker, so the fragment has no opinion"
        );
        // The same fragment IS foreign once one of its mates actually covers a marker.
        let r2_over = Some(((at - 40) as i64, (at + 40) as i64));
        assert_eq!(
            label_fragment(&[elsewhere, elsewhere], &[r1, r2_over], K, &m),
            Label::Foreign
        );
    }

    /// A contig with the shape of a clean junction: two reference stretches joined, so its only
    /// private k-mers are the `k - 1` windows straddling the join — and every one of them holds
    /// BOTH junction-flanking bases, `at - 1` and `at`.
    fn junction_fixture() -> (Vec<u8>, ReferenceKmers, usize) {
        let genome = dna(3_000, 99);
        let rk = filter(&genome);
        let mut contig = genome[0..300].to_vec();
        let at = contig.len();
        contig.extend_from_slice(&genome[2_000..2_300]);
        (contig, rk, at)
    }

    /// An N is a NO-CALL: the base was not determined, so it is evidence of neither agreement
    /// nor disagreement (the mismatch rate's rule, `fusion_report::unambiguous`). One N at
    /// either junction-flanking base sits in every marker window of a clean junction, so the
    /// read carries no marker — but it did not observe a different base there either. Labelling
    /// it `Foreign` let `--marker-support` drop the molecule, and a call at the 3-molecule floor
    /// went PASS -> lowfrag on one masked base (C6-001).
    #[test]
    fn a_no_call_at_a_junction_base_is_unknown_not_foreign() {
        let (contig, rk, at) = junction_fixture();
        let m = markers(&contig, K, &rk);
        assert!(!m.is_empty(), "a clean join must yield markers");
        assert!(
            m.positions().all(|p| p < at && p + K > at),
            "every marker of a clean join straddles it"
        );
        let placed = Some(((at - 40) as i64, (at + 40) as i64));
        let read = contig[at - 40..at + 40].to_vec();
        // Not vacuous: the clean read is a member, and the same read placed the same way with a
        // CALLED different base at the junction is foreign (an observed disagreement).
        assert_eq!(label_fragment(&[&read], &[placed], K, &m), Label::Member);
        let mut called = read.clone();
        called[40] = if called[40] == b'A' { b'C' } else { b'A' };
        assert_eq!(label_fragment(&[&called], &[placed], K, &m), Label::Foreign);
        // The first 3' base (contig column `at`) and the last 5' base (`at - 1`).
        for (what, i) in [("first 3' base", 40usize), ("last 5' base", 39)] {
            for nocall in *b"Nn" {
                let mut r = read.clone();
                r[i] = nocall;
                assert_eq!(
                    label_fragment(&[&r], &[placed], K, &m),
                    Label::Unknown,
                    "a no-call ({}) at the {what} observed no marker base",
                    nocall as char
                );
            }
        }
    }

    /// The no-call hides only the windows it sits in. A read whose spanned marker windows
    /// include one it read in full, with called bases that are not the marker, observed a
    /// disagreement there — `Foreign`, whatever its no-calls elsewhere.
    #[test]
    fn a_no_call_does_not_hide_a_fully_called_contradiction() {
        let (contig, rk, at) = fixture();
        let m = markers(&contig, K, &rk);
        let genome = dna(3_000, 99);
        // Reference sequence from elsewhere, placed across the private stretch, with one N.
        let mut elsewhere = genome[1_000..1_080].to_vec();
        elsewhere[40] = b'N';
        let placed = Some(((at - 40) as i64, (at + 40) as i64));
        assert_eq!(
            label_fragment(&[&elsewhere], &[placed], K, &m),
            Label::Foreign
        );
    }

    // W0's three no-call cases (4651741), ported to this signature: a placement is the contig
    // interval `[start, end)` and the read is passed as placed. W0's fixture joins a different
    // stretch of the same synthetic genome, so it is kept under its own name.

    /// A clean junction: two reference pieces joined, so the only markers are the `k - 1`
    /// windows straddling the join, and every one of them contains the last 5' base (`at - 1`)
    /// and the first 3' base (`at`).
    fn w0_junction_fixture() -> (Vec<u8>, ReferenceKmers, usize) {
        let genome = dna(3_000, 99);
        let rk = filter(&genome);
        let mut contig = genome[0..300].to_vec();
        let at = contig.len();
        contig.extend_from_slice(&genome[1_000..1_300]);
        (contig, rk, at)
    }

    /// A no-call at either junction-flanking base masks every marker window of a clean junction.
    /// The read did not observe those bases, so it has no opinion: `Unknown`, never `Foreign`.
    #[test]
    fn a_no_call_at_the_junction_is_unknown_not_foreign() {
        let (contig, rk, at) = w0_junction_fixture();
        let m = markers(&contig, K, &rk);
        assert!(
            m.positions().all(|p| p < at && at < p + K),
            "fixture: every marker straddles the join"
        );
        assert!(m.len() > 15, "got {}", m.len());
        for (pos, nocall) in [(at, b'N'), (at - 1, b'N'), (at, b'n'), (at - 1, b'.')] {
            let mut read = contig[at - 50..at + 50].to_vec();
            read[pos - (at - 50)] = nocall;
            let placed = Some(((at - 50) as i64, (at + 50) as i64));
            assert_eq!(
                label_fragment(&[&read], &[placed], K, &m),
                Label::Unknown,
                "a no-call at contig column {pos} is not evidence against the junction"
            );
        }
    }

    /// The same position read as a DIFFERENT base is evidence: the read observed every base of
    /// the windows and carries none of them. Only a no-call is exempt.
    #[test]
    fn an_acgt_mismatch_at_the_junction_is_still_foreign() {
        let (contig, rk, at) = w0_junction_fixture();
        let m = markers(&contig, K, &rk);
        let mut read = contig[at - 50..at + 50].to_vec();
        let i = 50;
        read[i] = if read[i] == b'A' { b'C' } else { b'A' };
        let placed = Some(((at - 50) as i64, (at + 50) as i64));
        assert_eq!(label_fragment(&[&read], &[placed], K, &m), Label::Foreign);
    }

    /// A no-call away from the two flanking bases masks only the windows that cover it; the
    /// windows that miss it are still observed, so the read carries them (`Member`) or, when a
    /// real base differs at the join, observed and disagreed (`Foreign`).
    #[test]
    fn a_no_call_off_the_flanking_bases_leaves_markers_to_carry() {
        let (contig, rk, at) = w0_junction_fixture();
        let m = markers(&contig, K, &rk);
        let mut read = contig[at - 50..at + 50].to_vec();
        read[50 + 5] = b'N'; // contig column at + 5
        let placed = Some(((at - 50) as i64, (at + 50) as i64));
        assert_eq!(label_fragment(&[&read], &[placed], K, &m), Label::Member);
        read[50] = if read[50] == b'A' { b'C' } else { b'A' };
        assert_eq!(label_fragment(&[&read], &[placed], K, &m), Label::Foreign);
    }

    /// No filter, or a contig with nothing private: every fragment is `Unknown`, so a caller
    /// degrades to its previous behaviour instead of pruning a contig's whole read set.
    #[test]
    fn an_empty_marker_set_labels_nothing() {
        let m = Markers::default();
        let read = b"ACGTACGTACGTACGTACGTACGT";
        assert_eq!(
            label_fragment(&[read], &[Some((0, 24))], K, &m),
            Label::Unknown
        );
    }
}
