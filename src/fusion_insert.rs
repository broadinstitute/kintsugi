//! Fragment (insert) length inferred from a read pair's own overlap, and the read-through clip
//! that follows from it.
//!
//! # The problem
//!
//! cfDNA fragments are short. When the fragment is shorter than the read, sequencing runs off
//! the end of the insert and into the adapter, and those bases are not sample DNA. They reach
//! the caller intact: `SEQ` carries soft-clipped bases, and the caller reads `SEQ` rather than the aligned
//! portion — deliberately, because a junction-spanning read is soft-clipped by the aligner
//! *precisely* because half of it comes from the other gene, so honouring the aligner's clips
//! would delete the signal.
//!
//! Downstream, `contig_align_stats` counts those adapter bases as mismatches. It skips bases
//! projecting past the contig's ENDS, but a short fragment inside a long contig sits in the
//! interior, so its adapter tail lands on real columns. Neither fit path saves it: the ungapped
//! path keeps the whole read, and in the gapped path an insertion and a substitution both cost
//! 1, with ties broken toward substitution — so an interior adapter tail aligns as a run of
//! mismatches rather than being clipped. A ~30 bp read-through contributes ~22 mismatches
//! (adapter agrees with the contig about one base in four) and drags `mm_rate` up across the
//! contig, which is enough to fail `--max-contig-mm-rate` on a real call.
//!
//! # Why not the mate's COORDINATES
//!
//! The obvious insert estimate is `TLEN`. It is useless here. Read-through happens only on
//! fragments shorter than the read, which means both mates cover the whole insert — so for a
//! fusion fragment both mates cross the junction, the aligner puts them on different genes, and
//! `TLEN` is 0 or nonsense. Coordinate-based inference fails on exactly the reads that motivate
//! it.
//!
//! # What this does instead
//!
//! The two mates are the two ends of one molecule read inward, so over the insert each is the
//! reverse complement of the other. Overlaying them in READ space recovers the fragment length
//! with no reference, no `TLEN` and no contig, and it behaves identically for chimeric and
//! ordinary pairs because it never asks where anything aligned.

/// Shortest fragment worth believing. Below this the "overlap" is a few bases of coincidence.
const MIN_INSERT: usize = 30;
/// Bases of mate-vs-mate overlap required before a fragment length is accepted.
const MIN_OVERLAP: usize = 25;
/// Agreement required across that overlap. Not 1.0: the two mates are independent observations
/// of the same molecule and disagree at sequencing errors.
const MIN_IDENTITY: f64 = 0.90;
/// The best candidate's score (matches minus mismatches) must beat every other candidate's by
/// at least this much. A tandem repeat
/// inside the insert offers several plausible offsets, and picking one on a hair's difference
/// would clip real sequence; an ambiguous pair is left untrimmed instead.
const MIN_MARGIN: usize = 5;

/// One accepted mate-overlap solution.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Insert {
    /// Fragment length in bases.
    pub(crate) len: usize,
    /// Bases compared to reach it.
    pub(crate) overlap: usize,
    /// Fraction of those that agreed.
    pub(crate) identity: f64,
}

/// Reverse complement, for putting a mate into the other read's frame.
fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' => b'A',
            other => other,
        })
        .collect()
}

/// `N` is a no-call: evidence of neither agreement nor disagreement, so it is excluded from
/// both the numerator and the denominator — the same rule `contig_align_stats` applies.
fn comparable(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't')
}

/// Score one candidate fragment length: lay `c` (mate 2, brought into mate 1's frame) so that
/// the fragment ends at `insert`, and compare it against `a` where they overlap.
///
/// Returns `(matches, compared)`.
fn score(a: &[u8], c: &[u8], insert: usize) -> (usize, usize) {
    // `c` covers fragment positions [insert - c.len(), insert); `a` covers [0, a.len()).
    let c_start = insert as i64 - c.len() as i64;
    let lo = c_start.max(0);
    let hi = (insert as i64).min(a.len() as i64);
    if hi <= lo {
        return (0, 0);
    }
    let (mut m, mut n) = (0usize, 0usize);
    for p in lo..hi {
        let ab = a[p as usize];
        let cb = c[(p - c_start) as usize];
        if !comparable(ab) || !comparable(cb) {
            continue;
        }
        n += 1;
        if ab.eq_ignore_ascii_case(&cb) {
            m += 1;
        }
    }
    (m, n)
}

/// Infer the fragment length from a read pair, both mates given in SEQUENCING orientation
/// (5'→3' as the instrument read them, i.e. `SEQ` reverse-complemented for a reverse-strand
/// record).
///
/// Returns `None` unless a single fragment length explains the pair — no overlap, too little
/// overlap, poor agreement, or two candidates too close to separate all leave the pair
/// untrimmed. That is the conservative direction: this can under-trim, never over-trim.
///
/// Only fragment lengths SHORTER than the longer read are considered, because a fragment at
/// least as long as the read has no read-through and nothing to clip. That also keeps the scan
/// bounded by read length rather than by fragment length.
pub(crate) fn infer_insert(a: &[u8], b: &[u8]) -> Option<Insert> {
    if a.is_empty() || b.is_empty() {
        return None;
    }
    let c = revcomp(b);
    let longest = a.len().max(c.len());
    if longest <= MIN_INSERT {
        return None;
    }

    // Matches MINUS mismatches, not raw matches. The overlap grows with the candidate fragment
    // length, so counting matches alone rewards over-long inserts — an insert 10 bases past the
    // truth adds 10 disagreeing columns and still scores higher. Penalising disagreement makes
    // the true length the maximum instead of a local dip.
    let (mut best, mut best_s, mut runner_s) = (None, i64::MIN, i64::MIN);
    for insert in MIN_INSERT..longest {
        let (m, n) = score(a, &c, insert);
        if n < MIN_OVERLAP {
            continue;
        }
        let identity = m as f64 / n as f64;
        if identity < MIN_IDENTITY {
            continue;
        }
        let s = 2 * m as i64 - n as i64; // = matches - mismatches
        if s > best_s {
            runner_s = best_s;
            best_s = s;
            best = Some(Insert {
                len: insert,
                overlap: n,
                identity,
            });
        } else if s > runner_s {
            runner_s = s;
        }
    }
    best?;
    // Ambiguous: two fragment lengths explain the pair about equally well, and choosing between
    // them on a few bases would clip real sequence. Note that periodicity alone does NOT land
    // here — with reads longer than the insert, the true length also maximises the overlap, so
    // a tandem repeat still resolves. This fires when two offsets genuinely tie.
    if runner_s > i64::MIN && best_s - runner_s < MIN_MARGIN as i64 {
        return None;
    }
    best
}

/// Bases to remove from the 3' end of a read of `read_len`, given the fragment length.
///
/// Both mates are clipped to the fragment: whatever either read holds past position `insert` is
/// past the end of the molecule.
pub(crate) fn clip_len(read_len: usize, insert: usize) -> usize {
    read_len.saturating_sub(insert)
}

/// One record's read-through clip, expressed in STORED `SEQ` coordinates.
///
/// `SEQ` is reference-forward, so a reverse-strand record holds the read's 3' end at the START
/// of the stored bases. Recording `lead`/`trail` here rather than "clip the 3' end" keeps that
/// reversal in one place; every consumer slices `seq[lead .. len - trail]` and cannot get it
/// backwards.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub(crate) struct Clip {
    pub(crate) lead: usize,
    pub(crate) trail: usize,
    /// The inferred fragment length that produced it — carried for the report and for
    /// diagnosis, never re-derived.
    pub(crate) insert: usize,
}

impl Clip {
    /// The kept portion of a stored sequence.
    pub(crate) fn apply<'a>(&self, seq: &'a [u8]) -> &'a [u8] {
        let lo = self.lead.min(seq.len());
        let hi = seq.len().saturating_sub(self.trail).max(lo);
        &seq[lo..hi]
    }
    pub(crate) fn is_empty(&self) -> bool {
        self.lead == 0 && self.trail == 0
    }
}

/// One record, as `clips` needs to see it.
pub(crate) struct MateRead<'a> {
    pub(crate) name: &'a str,
    /// 1 = first-in-template, 2 = last-in-template, 0 = unpaired.
    pub(crate) mate: u8,
    /// SAM reverse-strand flag: whether stored `SEQ` is the reverse complement of what was read.
    pub(crate) reverse: bool,
    /// Stored `SEQ`, reference-forward.
    pub(crate) seq: &'a [u8],
}

/// Read-through clips for a set of records, keyed by `(qname, mate)`.
///
/// Records are paired by name; a fragment with anything other than one mate-1 and one mate-2 is
/// skipped, because the overlap is the whole method and there is nothing to overlap against.
/// Pairs with no inferable fragment length are simply absent from the map — see `infer_insert`
/// for why that is the conservative direction.
pub(crate) fn clips(reads: &[MateRead]) -> std::collections::HashMap<(String, u8), Clip> {
    use std::collections::HashMap;
    // `Slot` rather than `Option<usize>`, because ambiguity has to be STICKY. Poisoning the slot
    // back to `None` reads as "nothing seen yet", so a THIRD record on the same mate side found
    // it empty and re-armed it — and the record that then supplied the sequence was the one that
    // made the pairing ambiguous in the first place. Unreachable through today's caller, which
    // passes the primary non-duplicate set (one record per mate side), but this function's whole
    // contract is that it may under-trim and must never over-trim, and a clip inferred from a
    // hard-clipped supplementary would over-trim the primary it is keyed to.
    enum Slot {
        Empty,
        One(usize),
        Ambiguous,
    }
    impl Slot {
        fn saw(&mut self, i: usize) {
            *self = match self {
                Slot::Empty => Slot::One(i),
                _ => Slot::Ambiguous,
            };
        }
        fn only(&self) -> Option<usize> {
            match self {
                Slot::One(i) => Some(*i),
                _ => None,
            }
        }
    }
    let mut by_name: HashMap<&str, (Slot, Slot)> = HashMap::new();
    for (i, r) in reads.iter().enumerate() {
        let slot = by_name.entry(r.name).or_insert((Slot::Empty, Slot::Empty));
        match r.mate {
            1 => slot.0.saw(i),
            2 => slot.1.saw(i),
            _ => {}
        }
    }

    let mut out = HashMap::new();
    for (name, (s1, s2)) in by_name {
        let (Some(i1), Some(i2)) = (s1.only(), s2.only()) else {
            continue;
        };
        let (r1, r2) = (&reads[i1], &reads[i2]);
        // Into SEQUENCING orientation: the two mates read inward from opposite ends, so this is
        // the frame in which one is the reverse complement of the other.
        let s1 = if r1.reverse {
            revcomp(r1.seq)
        } else {
            r1.seq.to_vec()
        };
        let s2 = if r2.reverse {
            revcomp(r2.seq)
        } else {
            r2.seq.to_vec()
        };
        let Some(ins) = infer_insert(&s1, &s2) else {
            continue;
        };
        for (r, mate) in [(r1, 1u8), (r2, 2u8)] {
            let n = clip_len(r.seq.len(), ins.len);
            if n == 0 {
                continue;
            }
            // The 3' end is the start of stored SEQ on the reverse strand.
            let clip = if r.reverse {
                Clip {
                    lead: n,
                    trail: 0,
                    insert: ins.len,
                }
            } else {
                Clip {
                    lead: 0,
                    trail: n,
                    insert: ins.len,
                }
            };
            out.insert((name.to_string(), mate), clip);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A fragment, and the two reads an instrument would produce from it at `read_len`,
    /// with `adapter` appended once the insert runs out — the read-through this exists to find.
    fn pair(frag: &[u8], read_len: usize, adapter: &[u8]) -> (Vec<u8>, Vec<u8>) {
        let mut r1: Vec<u8> = frag.iter().take(read_len).copied().collect();
        while r1.len() < read_len {
            r1.push(adapter[(r1.len() - frag.len()) % adapter.len()]);
        }
        let rc = revcomp(frag);
        let mut r2: Vec<u8> = rc.iter().take(read_len).copied().collect();
        while r2.len() < read_len {
            r2.push(adapter[(r2.len() - frag.len()) % adapter.len()]);
        }
        (r1, r2)
    }

    /// Deterministic pseudo-random sequence — a real insert is not a homopolymer, and a
    /// repetitive fixture would make the ambiguity guard fire for the wrong reason.
    fn seq(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    /// The clip does not depend on how the records were stored. The same read-through pair as an
    /// aligner stores it (mate 2 reverse-complemented, flagged 0x10) and as sequenced (no flag)
    /// keeps the same bases of each read once restored to sequencing orientation.
    #[test]
    fn clips_keep_the_same_bases_whether_mates_are_stored_reversed_or_as_sequenced() {
        let frag = seq(120, 77);
        let (r1, r2) = pair(&frag, 150, b"AGATCGGAAGAGC");
        let kept = |reads: &[MateRead]| -> Vec<Vec<u8>> {
            let map = clips(reads);
            reads
                .iter()
                .map(|r| {
                    let c = map
                        .get(&(r.name.to_string(), r.mate))
                        .copied()
                        .unwrap_or_default();
                    let k = c.apply(r.seq).to_vec();
                    if r.reverse {
                        revcomp(&k)
                    } else {
                        k
                    }
                })
                .collect()
        };
        let r2_stored = revcomp(&r2);
        let aligned = [
            MateRead {
                name: "q",
                mate: 1,
                reverse: false,
                seq: &r1,
            },
            MateRead {
                name: "q",
                mate: 2,
                reverse: true,
                seq: &r2_stored,
            },
        ];
        let sequenced = [
            MateRead {
                name: "q",
                mate: 1,
                reverse: false,
                seq: &r1,
            },
            MateRead {
                name: "q",
                mate: 2,
                reverse: false,
                seq: &r2,
            },
        ];
        let (a, b) = (kept(&aligned), kept(&sequenced));
        assert_eq!(a, b);
        assert_eq!(a[0].len(), 120, "the read-through is clipped, not ignored");
    }

    #[test]
    fn recovers_a_short_fragment_that_read_through() {
        let frag = seq(90, 12345);
        let (r1, r2) = pair(&frag, 150, b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC");
        let ins = infer_insert(&r1, &r2).expect("mates overlap over 90 bases");
        assert_eq!(ins.len, 90);
        assert_eq!(clip_len(r1.len(), ins.len), 60);
        assert_eq!(clip_len(r2.len(), ins.len), 60);
    }

    #[test]
    fn tolerates_sequencing_errors_in_the_overlap() {
        let frag = seq(80, 999);
        let (mut r1, r2) = pair(&frag, 150, b"AGATCGGAAGAGC");
        // Three substitutions inside the overlap: 96% identity, above the floor.
        for i in [10usize, 40, 70] {
            r1[i] = if r1[i] == b'A' { b'C' } else { b'A' };
        }
        let ins = infer_insert(&r1, &r2).expect("errors must not defeat the overlap");
        assert_eq!(ins.len, 80);
        assert!(ins.identity >= MIN_IDENTITY);
    }

    /// A fragment at least as long as the read has no read-through, and inventing an insert
    /// here would clip real sequence off a perfectly good read.
    #[test]
    fn a_long_fragment_yields_no_clip() {
        let frag = seq(400, 7);
        let (r1, r2) = pair(&frag, 150, b"AGATCGGAAGAGC");
        assert_eq!(infer_insert(&r1, &r2), None);
    }

    /// Unrelated mates must not produce a fragment length. This is the failure that would
    /// silently truncate reads, so it is the one worth being strict about.
    #[test]
    fn unrelated_reads_do_not_overlap() {
        let a = seq(150, 1);
        let b = seq(150, 2);
        assert_eq!(infer_insert(&a, &b), None);
    }

    /// A tandem repeat inside the insert is NOT ambiguous, which is worth pinning down because
    /// it looks as though it should be. Shifting by the repeat period still agrees perfectly,
    /// but over a SHORTER overlap, so the true length still scores highest — and a shift the
    /// other way pulls adapter into the comparison and fails the identity floor.
    #[test]
    fn a_tandem_repeat_still_resolves_to_the_true_length() {
        let unit = b"ACGTACGTAC";
        let frag: Vec<u8> = unit.iter().cycle().take(100).copied().collect();
        let (r1, r2) = pair(&frag, 150, b"AGATCGGAAGAGC");
        let ins = infer_insert(&r1, &r2).expect("the true length maximises the overlap");
        assert_eq!(ins.len, 100);
    }

    /// Too little overlap to believe. A fragment only a few bases shorter than the read shares
    /// almost the whole read between mates, but one barely shorter than twice the read shares
    /// almost nothing — and a handful of agreeing bases is coincidence, not a measurement.
    #[test]
    fn too_little_overlap_is_not_a_measurement() {
        let frag = seq(145, 31337);
        let (r1, r2) = pair(&frag, 80, b"AGATCGGAAGAGC");
        // Reads of 80 from a 145 bp fragment overlap by 15 bases — under MIN_OVERLAP.
        assert_eq!(infer_insert(&r1, &r2), None);
    }

    /// Ns are no-calls on both sides: excluded from the comparison rather than counted as
    /// disagreement, matching `contig_align_stats`.
    #[test]
    fn ns_are_excluded_rather_than_counted_as_mismatches() {
        let frag = seq(80, 4242);
        let (mut r1, r2) = pair(&frag, 150, b"AGATCGGAAGAGC");
        for b in r1.iter_mut().take(20) {
            *b = b'N';
        }
        let ins = infer_insert(&r1, &r2).expect("20 no-calls leave 60 comparable bases");
        assert_eq!(ins.len, 80);
        assert_eq!(ins.overlap, 60);
        assert_eq!(ins.identity, 1.0);
    }

    #[test]
    fn empty_input_is_not_a_fragment() {
        assert_eq!(infer_insert(b"", b"ACGT"), None);
        assert_eq!(infer_insert(b"ACGT", b""), None);
    }

    /// The reversal that is easiest to get backwards: `SEQ` is reference-forward, so a
    /// reverse-strand record holds the read's 3' end at the START of the stored bases and must
    /// be clipped from the front. Clipping the wrong end would delete real sequence and leave
    /// the adapter in place — worse than not trimming at all.
    #[test]
    fn a_reverse_strand_record_is_clipped_from_the_front() {
        let frag = seq(90, 555);
        let (r1, r2) = pair(&frag, 150, b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC");
        // As stored: mate 1 forward, mate 2 reverse-complemented to reference-forward.
        let stored2 = revcomp(&r2);
        let m = clips(&[
            MateRead {
                name: "frag",
                mate: 1,
                reverse: false,
                seq: &r1,
            },
            MateRead {
                name: "frag",
                mate: 2,
                reverse: true,
                seq: &stored2,
            },
        ]);
        let c1 = m[&("frag".to_string(), 1u8)];
        let c2 = m[&("frag".to_string(), 2u8)];
        assert_eq!((c1.lead, c1.trail), (0, 60), "forward: clip the tail");
        assert_eq!((c2.lead, c2.trail), (60, 0), "reverse: clip the head");
        assert_eq!(c1.insert, 90);
        // Both keep exactly the insert. Note mate 2's kept bases are the fragment in REFERENCE
        // orientation, not its reverse complement: stored `SEQ` is already reference-forward,
        // so removing the adapter from the front leaves the molecule as the contig sees it.
        assert_eq!(c1.apply(&r1), &frag[..]);
        assert_eq!(c2.apply(&stored2), &frag[..]);
    }

    /// A fragment that is not exactly one mate-1 plus one mate-2 has nothing to overlap
    /// against, so it is left alone rather than guessed at.
    #[test]
    fn unpaired_and_duplicated_mate_sides_are_skipped() {
        let frag = seq(90, 42);
        let (r1, _r2) = pair(&frag, 150, b"AGATCGGAAGAGC");
        let lone = clips(&[MateRead {
            name: "f",
            mate: 1,
            reverse: false,
            seq: &r1,
        }]);
        assert!(lone.is_empty(), "a lone mate cannot be measured");

        let twice = clips(&[
            MateRead {
                name: "f",
                mate: 1,
                reverse: false,
                seq: &r1,
            },
            MateRead {
                name: "f",
                mate: 1,
                reverse: false,
                seq: &r1,
            },
        ]);
        assert!(
            twice.is_empty(),
            "two records on one mate side is ambiguous"
        );
    }

    /// Ambiguity is STICKY. Poisoning the slot back to "empty" meant a THIRD record on the same
    /// mate side found it free and re-armed it — with the very record that made the pairing
    /// ambiguous. A chimeric read carrying two supplementary alignments beside its primary is
    /// three records on one side, and this set is the fusion read set, so the shape is not
    /// hypothetical. The supplementary's `SEQ` is hard-clipped, so the insert inferred from it
    /// is short, and a short insert over-trims the full-length primary it is keyed to — the one
    /// direction this function promises never to fail in.
    #[test]
    fn a_third_record_on_one_mate_side_does_not_re_arm_the_pairing() {
        let frag = seq(90, 4242);
        let (r1, r2) = pair(&frag, 150, b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC");
        let hard_clipped = &r1[..60]; // a supplementary's partial SEQ
        let three = clips(&[
            MateRead {
                name: "f",
                mate: 1,
                reverse: false,
                seq: &r1,
            },
            MateRead {
                name: "f",
                mate: 1,
                reverse: false,
                seq: hard_clipped,
            },
            MateRead {
                name: "f",
                mate: 1,
                reverse: false,
                seq: hard_clipped,
            },
            MateRead {
                name: "f",
                mate: 2,
                reverse: false,
                seq: &r2,
            },
        ]);
        assert!(
            three.is_empty(),
            "three records on one mate side stays ambiguous, got {three:?}"
        );
    }

    #[test]
    fn clip_apply_is_bounded_by_the_sequence() {
        let c = Clip {
            lead: 10,
            trail: 10,
            insert: 0,
        };
        assert_eq!(c.apply(b"ACGT"), b"");
        assert!(Clip::default().is_empty());
        assert_eq!(Clip::default().apply(b"ACGT"), b"ACGT");
    }

    #[test]
    fn clip_len_never_underflows() {
        assert_eq!(clip_len(150, 200), 0);
        assert_eq!(clip_len(150, 150), 0);
        assert_eq!(clip_len(150, 100), 50);
    }
}
