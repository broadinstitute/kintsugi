//! Junction arm reconstruction from the reference (`genotype --reference`).
//!
//! The signature's novel k-mers only see reads that CROSS the junction. Two more kinds
//! of fragment carry information about the fusion without carrying a single signature
//! k-mer: the mate of a junction-crossing read (it lands in the partner arm: the fragment is
//! a whole junction molecule, not a stray k-mer hit or a one-read chimera; a carryover or
//! index-hopped molecule is whole too and carries its mate, so this does not rule those out,
//! audit 7 C7-038), and the gap-straddling
//! fragment (one read wholly in each arm, no read crossing — common at typical insert
//! sizes, and pure corroboration since it is breakpoint-UNspecific: any junction of the
//! same two windows produces it).
//!
//! Both need the arm sequences: the reference sequence adjacent to each breakpoint, in
//! the orientation the fused allele reads it. The junction calls TSV has coordinates but
//! not strands, and none are needed — the junction-straddling novel run carries up to
//! k-1 bases of true arm sequence on each side of the breakpoint, and finding that flank
//! in a reference window around the breakpoint pins both the strand and the exact
//! boundary. Patient SNVs are tolerated (approximate search); a flank that matches
//! nowhere, or ambiguously, skips that junction's arms with a warning rather than
//! guessing.
//!
//! Arm k-mers are REFERENCE k-mers — every wild-type library over these loci is full of
//! them. A bare arm hit means nothing; only fragment TOPOLOGY (both arms in one
//! molecule, or an armed mate on a junction fragment) is evidence, and the scanner never
//! counts anything less.

use anyhow::{Context, Result};
use std::collections::HashMap;

use crate::build_fusion_index::IndexedFasta;

use super::signature::Signature;

/// One junction's reconstructed arms, in CONTIG orientation: `arm_a` ENDS at the
/// junction, `arm_b` BEGINS at it. Sides are CONTIG sides (the report's A/B), and each
/// carries the genomic locus it actually resolved to — which may be either of the
/// junction row's breakpoints (see the assignment attempt in [`reconstruct`]).
pub struct ArmPair {
    pub chrom_a: String,
    pub bp_a: u64,
    pub chrom_b: String,
    pub bp_b: u64,
    pub arm_a: Vec<u8>,
    pub arm_b: Vec<u8>,
}

/// Where one arm k-mer sits: which side, which junction's template, and the k-mer's
/// start within that template — enough to anchor a read for error-recovery alignment.
#[derive(Clone, Copy)]
pub struct ArmKmer {
    /// 0 = A (contig-left), 1 = B.
    pub side: u8,
    /// Index into [`Arms::pairs`] / [`Arms::templates`].
    pub pair: u32,
    /// K-mer start within the junction template.
    pub tpos: u32,
}

/// Arms for one signature: the reconstructed windows plus the k-mer map the scanner
/// reads. A k-mer occurring on BOTH sides is dropped — an ambiguous k-mer cannot vouch
/// for topology.
pub struct Arms {
    pub pairs: Vec<ArmPair>,
    /// Per junction: the fused template the error-broken junction read is realigned against.
    pub templates: Vec<Template>,
    /// canonical arm k-mer -> its location.
    pub kmers: HashMap<u64, ArmKmer>,
}

/// One junction's fused template: `arm_a + arm_b`, the boundary (arm_a's length), and how far a
/// WILD-TYPE read agrees with it across the boundary (the junction's microhomology, measured on
/// the reference): `wt_agree[0]` bases past the boundary for a read of gene A continuing into its
/// own sequence, `wt_agree[1]` bases before it for a read of gene B.
pub struct Template {
    pub seq: Vec<u8>,
    pub boundary: usize,
    pub wt_agree: [usize; 2],
}

/// How far a wild-type read agrees with the fused template across the boundary: the common
/// prefix of A's own continuation `wt_past_a` with `arm_b`, and the common suffix of B's own
/// upstream `wt_before_b` with `arm_a`.
fn wt_agreement(arm_a: &[u8], arm_b: &[u8], wt_past_a: &[u8], wt_before_b: &[u8]) -> [usize; 2] {
    let past = wt_past_a
        .iter()
        .zip(arm_b)
        .take_while(|(w, t)| w.eq_ignore_ascii_case(t))
        .count();
    let before = wt_before_b
        .iter()
        .rev()
        .zip(arm_a.iter().rev())
        .take_while(|(w, t)| w.eq_ignore_ascii_case(t))
        .count();
    [past, before]
}

/// Can `read` be the junction template's sequence across the boundary, despite errors
/// that destroyed its signature k-mers?
///
/// Anchored gapless comparison: the read's matched arm k-mer (at `rpos` in the read,
/// `tpos` in the template) implies exactly one placement; the read is tried as stored
/// and reverse-complemented (the anchor was canonical, so either could be the match).
/// Recovered when the placement CROSSES the boundary by `min_cross` bases on both sides,
/// counted past the junction's microhomology (`wt_agree`, the bases a wild-type read of the
/// gene on that side reads exactly across the boundary), with at most `max_mm` mismatches over
/// the whole overlap. Past the microhomology the template is the OTHER gene's sequence, so a
/// wild-type read's mismatches grow with every base; within it they are zero, which is why the
/// crossing is not counted there (audit 7 C7-037: at 8 bases of microhomology a wild-type read
/// ending 10 bases past the boundary had at most 2 mismatches and was credited).
///
/// **Known limitation** (audit 8 G5-2): the microhomology is measured as EXACT agreement
/// (`wt_agree`), while a crossing tolerates `max_mm` mismatches. Where the other gene continues
/// almost like this one past the boundary (a homeologous junction: identical for 20 bases but
/// one, say), `wt_agree` stops at the first difference, and a wild-type read ending a little past
/// it crosses by `min_cross` with one or two mismatches and is still credited. Measuring the
/// microhomology with the same tolerance as the crossing would close it; until then a signature
/// at such a junction can over-count in a sample carrying the wild-type allele.
#[allow(clippy::too_many_arguments)]
pub fn recovery_check(
    template: &[u8],
    boundary: usize,
    wt_agree: [usize; 2],
    read: &[u8],
    tpos: usize,
    rpos: usize,
    k: usize,
    min_cross: usize,
    max_mm: u32,
) -> Option<(usize, u32)> {
    let attempt = |read: &[u8], rpos: usize| -> Option<(usize, u32)> {
        // The anchor must actually match as stored, or this orientation is not it. Case-blind,
        // as the mismatch count below is: the reverse-complemented try is uppercase, and the
        // forward one must not depend on how the input spelled its bases.
        if !read
            .get(rpos..rpos + k)?
            .eq_ignore_ascii_case(template.get(tpos..tpos + k)?)
        {
            return None;
        }
        let start = tpos as isize - rpos as isize;
        let lo = start.max(0) as usize;
        let hi = ((start + read.len() as isize) as usize).min(template.len());
        if hi <= lo {
            return None;
        }
        // A crossing counts only past the junction's microhomology: within it a wild-type read
        // of either gene reads the template exactly (audit 7 C7-037).
        let cross = (boundary as isize - lo as isize - wt_agree[1] as isize)
            .min(hi as isize - boundary as isize - wt_agree[0] as isize);
        if cross < min_cross as isize {
            return None;
        }
        let mm = (lo..hi)
            .filter(|&t| {
                let r = (t as isize - start) as usize;
                !template[t].eq_ignore_ascii_case(&read[r])
            })
            .count() as u32;
        (mm <= max_mm).then_some((cross as usize, mm))
    };
    let fwd = attempt(read, rpos);
    if fwd.is_some() {
        return fwd;
    }
    let rc = revcomp(read);
    let rc_rpos = read.len().checked_sub(k + rpos)?;
    attempt(&rc, rc_rpos)
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => x,
        })
        .collect()
}

/// Best approximate occurrence of `needle` in `hay`: (position, mismatches), unique
/// winners only. `None` when nothing matches within `max_mm`, or two positions tie —
/// a repeat context where the flank cannot pin the junction.
fn find_approx(hay: &[u8], needle: &[u8], max_mm: usize) -> Option<(usize, usize)> {
    if needle.is_empty() || hay.len() < needle.len() {
        return None;
    }
    let mut best: Option<(usize, usize)> = None;
    let mut tied = false;
    for p in 0..=(hay.len() - needle.len()) {
        let mm = hay[p..p + needle.len()]
            .iter()
            .zip(needle)
            .filter(|(a, b)| !a.eq_ignore_ascii_case(b))
            .count();
        if mm > max_mm {
            continue;
        }
        match best {
            Some((_, bm)) if mm > bm => {}
            Some((_, bm)) if mm == bm => tied = true,
            _ => {
                best = Some((p, mm));
                tied = false;
            }
        }
    }
    if tied {
        None
    } else {
        best
    }
}

/// Locate `flank` in `window` on either strand and return the arm in contig orientation.
///
/// `junction_at_right` says which end of the flank touches the junction: true for the A
/// side (the flank's LAST base is junction-adjacent), false for the B side. The returned
/// arm always includes the flank and extends `arm_len` bases away from the junction
/// (clipped at the window edge).
fn resolve_arm(
    window: &[u8],
    flank: &[u8],
    junction_at_right: bool,
    arm_len: usize,
) -> Option<(Vec<u8>, Vec<u8>)> {
    let max_mm = if flank.len() >= 16 { 2 } else { 1 };
    let fwd = find_approx(window, flank, max_mm);
    let rc = revcomp(flank);
    let rev = find_approx(window, &rc, max_mm);
    let (p, forward) = match (fwd, rev) {
        (Some((p, m1)), Some((_, m2))) if m1 < m2 => (p, true),
        (Some((_, m1)), Some((p, m2))) if m2 < m1 => (p, false),
        (Some(_), Some(_)) => return None, // both strands match equally — ambiguous
        (Some((p, _)), None) => (p, true),
        (None, Some((p, _))) => (p, false),
        (None, None) => return None,
    };
    let n = flank.len();
    // Junction boundary in window coordinates, then take `arm_len` bases on the arm's
    // side of it and orient them as the contig reads them.
    let arm = match (junction_at_right, forward) {
        // A arm, genome-forward: junction at p+n, arm is the window up to it.
        (true, true) => window[(p + n).saturating_sub(arm_len)..p + n].to_vec(),
        // A arm, genome-reverse: contig reads the genome rightward from p, complemented.
        (true, false) => revcomp(&window[p..(p + arm_len).min(window.len())]),
        // B arm, genome-forward: junction at p, arm reads rightward from it.
        (false, true) => window[p..(p + arm_len).min(window.len())].to_vec(),
        // B arm, genome-reverse: contig reads the genome leftward into p+n, complemented.
        (false, false) => revcomp(&window[(p + n).saturating_sub(arm_len)..p + n]),
    };
    // The gene's own sequence on the far side of the junction, in contig orientation: what a
    // wild-type read of this gene reads where the fused allele reads the partner (audit 7
    // C7-037). Clipped at the window edge like the arm.
    let wt = match (junction_at_right, forward) {
        (true, true) => window[p + n..(p + n + arm_len).min(window.len())].to_vec(),
        (true, false) => revcomp(&window[p.saturating_sub(arm_len)..p]),
        (false, true) => window[p.saturating_sub(arm_len)..p].to_vec(),
        (false, false) => {
            revcomp(&window[(p + n).min(window.len())..(p + n + arm_len).min(window.len())])
        }
    };
    Some((arm, wt))
}

/// Reconstruct every junction's arms for one signature.
///
/// The flanks come from the signature's longest junction-straddling run (most arm
/// sequence on each side). One flank pair serves every breakpoint tuple of the pair:
/// isoforms of one event share the junction neighbourhood or fail the match and are
/// skipped individually.
pub fn reconstruct(
    fasta: &mut IndexedFasta,
    sig: &Signature,
    arm_len: usize,
    k: usize,
    warnings: &mut Vec<String>,
) -> Option<Arms> {
    // The run with the most sequence on its weaker side pins orientation best.
    let run = sig
        .runs
        .iter()
        .max_by_key(|r| r.junction_in_run.min(r.seq.len() - r.junction_in_run))?;
    let (fa, fb) = run.seq.as_bytes().split_at(run.junction_in_run);
    if fa.len() < 8 || fb.len() < 8 {
        warnings.push(format!(
            "{}: junction run has under 8 bases on one side of the junction — cannot pin \
             the arm orientation; --reference tiers disabled for this signature",
            sig.pair
        ));
        return None;
    }

    let mut pairs = Vec::new();
    for &(ref chrom_a, bp_a, ref chrom_b, bp_b) in &sig.breakpoints {
        let mut fetch_window = |chrom: &str, bp: u64| -> Result<Vec<u8>> {
            let lo = (bp as usize).saturating_sub(arm_len + 50);
            let hi = bp as usize + arm_len + 50;
            // Uppercased: a soft-masked reference spells repeats in lowercase, and every
            // comparison below (flank match, k-mers, realignment) is against uppercase reads.
            // Without this the arms of a masked region silently failed to resolve.
            let mut w = fasta
                .fetch(chrom, lo, hi)
                .with_context(|| format!("failed to fetch {chrom}:{lo}-{hi} from the reference"))?;
            w.make_ascii_uppercase();
            Ok(w)
        };
        let (wa, wb) = match (fetch_window(chrom_a, bp_a), fetch_window(chrom_b, bp_b)) {
            (Ok(a), Ok(b)) => (a, b),
            (ra, rb) => {
                for r in [ra.err(), rb.err()].into_iter().flatten() {
                    warnings.push(format!("{}: {r:#}", sig.pair));
                }
                continue;
            }
        };
        // The contig's left arm may sit at EITHER breakpoint — the pair key orders genes
        // by index, the contig by assembly, and the two agree only by luck. Try both
        // assignments; exactly one must resolve, and the flank match decides the labels.
        let attempt =
            |w_left: &[u8], w_right: &[u8]| -> Option<((Vec<u8>, Vec<u8>), (Vec<u8>, Vec<u8>))> {
                Some((
                    resolve_arm(w_left, fa, true, arm_len)?,
                    resolve_arm(w_right, fb, false, arm_len)?,
                ))
            };
        let direct = attempt(&wa, &wb);
        let swapped = attempt(&wb, &wa);
        let pair = match (direct, swapped) {
            (Some(_), Some(_)) | (None, None) => {
                warnings.push(format!(
                    "{}: junction flanks not found (or ambiguous) in the reference around \
                     {chrom_a}:{bp_a} / {chrom_b}:{bp_b} — arms skipped for this junction",
                    sig.pair
                ));
                continue;
            }
            (Some(((arm_a, wt_past_a), (arm_b, wt_before_b))), None) => (
                ArmPair {
                    chrom_a: chrom_a.clone(),
                    bp_a,
                    chrom_b: chrom_b.clone(),
                    bp_b,
                    arm_a,
                    arm_b,
                },
                (wt_past_a, wt_before_b),
            ),
            (None, Some(((arm_a, wt_past_a), (arm_b, wt_before_b)))) => (
                ArmPair {
                    chrom_a: chrom_b.clone(),
                    bp_a: bp_b,
                    chrom_b: chrom_a.clone(),
                    bp_b: bp_a,
                    arm_a,
                    arm_b,
                },
                (wt_past_a, wt_before_b),
            ),
        };
        pairs.push(pair);
    }
    if pairs.is_empty() {
        return None;
    }
    let templates: Vec<Template> = pairs
        .iter()
        .map(|(p, (wt_past_a, wt_before_b))| {
            let mut seq = p.arm_a.clone();
            seq.extend_from_slice(&p.arm_b);
            Template {
                seq,
                boundary: p.arm_a.len(),
                wt_agree: wt_agreement(&p.arm_a, &p.arm_b, wt_past_a, wt_before_b),
            }
        })
        .collect();
    let pairs: Vec<ArmPair> = pairs.into_iter().map(|(p, _)| p).collect();

    // K-mer map with template positions. Ambiguous k-mers (both sides) are dropped;
    // signature k-mers are novel and arms are reference, so overlap there is impossible
    // by construction. First placement wins within a side — any anchor serves.
    let mut kmers: HashMap<u64, ArmKmer> = HashMap::new();
    let mut ambiguous: Vec<u64> = Vec::new();
    for (pi, p) in pairs.iter().enumerate() {
        let boundary = p.arm_a.len();
        for (side, arm, off) in [(0u8, &p.arm_a, 0usize), (1u8, &p.arm_b, boundary)] {
            for (km, pos) in crate::kmer::kmer_iter(arm, k) {
                match kmers.get(&km) {
                    Some(a) if a.side != side => ambiguous.push(km),
                    Some(_) => {}
                    None => {
                        kmers.insert(
                            km,
                            ArmKmer {
                                side,
                                pair: pi as u32,
                                tpos: (off + pos) as u32,
                            },
                        );
                    }
                }
            }
        }
    }
    for km in ambiguous {
        kmers.remove(&km);
    }
    Some(Arms {
        pairs,
        templates,
        kmers,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gen(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed | 1;
        let mut s = Vec::with_capacity(n);
        for _ in 0..n {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            s.push(b"ACGT"[(x & 3) as usize]);
        }
        s
    }

    /// All four orientation cases resolve to the same contig-frame arm.
    #[test]
    fn resolve_arm_handles_both_strands_and_both_sides() {
        let genome = gen(7, 400);
        // The "true" contig A arm is genome[180..200] extended left; flank = its tail.
        let flank = &genome[184..200];
        // A side, forward.
        let (arm, wt) = resolve_arm(&genome, flank, true, 50).unwrap();
        assert_eq!(arm, genome[150..200].to_vec());
        // Each side also returns its gene's own sequence across the junction, in contig frame
        // (audit 7 C7-037: what a wild-type read of that gene reads there).
        assert_eq!(wt, genome[200..250].to_vec());
        // A side, reverse: the genome carries the revcomp of the arm region.
        let rc_genome = revcomp(&genome);
        let (arm2, wt2) = resolve_arm(&rc_genome, flank, true, 50).unwrap();
        assert_eq!(arm2, genome[150..200].to_vec());
        assert_eq!(wt2, genome[200..250].to_vec());
        // B side, forward: arm reads rightward from the junction.
        let flank_b = &genome[200..216];
        let (armb, wtb) = resolve_arm(&genome, flank_b, false, 50).unwrap();
        assert_eq!(armb, genome[200..250].to_vec());
        assert_eq!(wtb, genome[150..200].to_vec());
        // B side, reverse.
        let (armb2, wtb2) = resolve_arm(&rc_genome, flank_b, false, 50).unwrap();
        assert_eq!(armb2, genome[200..250].to_vec());
        assert_eq!(wtb2, genome[150..200].to_vec());
    }

    /// One SNV in the flank still resolves; a flank from nowhere does not.
    #[test]
    fn approximate_match_tolerates_a_snv_and_rejects_junk() {
        let genome = gen(9, 400);
        let mut flank = genome[184..200].to_vec();
        flank[8] = match flank[8] {
            b'A' => b'C',
            _ => b'A',
        };
        assert!(resolve_arm(&genome, &flank, true, 50).is_some());
        assert!(resolve_arm(&genome, &gen(99, 16), true, 50).is_none());
    }

    /// Error recovery: a junction read whose SNVs killed every signature k-mer still
    /// realigns across the boundary; a wild-type read never crosses; excess mismatches
    /// and shallow crossings are refused; the reverse-complement orientation recovers.
    #[test]
    fn recovery_check_crosses_boundaries_and_rejects_wildtype() {
        let arm_a = gen(31, 60);
        let arm_b = gen(32, 60);
        let mut template = arm_a.clone();
        template.extend_from_slice(&arm_b);
        let boundary = 60usize;
        let k = 23;
        // A junction read crossing by 30 on each side, with SNVs at boundary±5 — every
        // junction-crossing k-mer contains one of them.
        let mut read = template[30..90].to_vec();
        for off in [25usize, 35] {
            read[off] = match read[off] {
                b'A' => b'C',
                _ => b'A',
            };
        }
        // Anchor: an intact arm-A k-mer at read start (template pos 30).
        let got = recovery_check(&template, boundary, [0, 0], &read, 30, 0, k, 10, 2);
        assert_eq!(got, Some((30, 2)));
        // Reverse-complement orientation recovers identically.
        let rc = revcomp(&read);
        let rc_rpos = read.len() - k;
        let got_rc = recovery_check(&template, boundary, [0, 0], &rc, 30, rc_rpos, k, 10, 2);
        assert_eq!(got_rc, Some((30, 2)));
        // GS-7: the read's case does not matter in either orientation.
        let lower = read.to_ascii_lowercase();
        assert_eq!(
            recovery_check(&template, boundary, [0, 0], &lower, 30, 0, k, 10, 2),
            Some((30, 2))
        );
        let lower_rc = rc.to_ascii_lowercase();
        assert_eq!(
            recovery_check(
                &template,
                boundary,
                [0, 0],
                &lower_rc,
                30,
                rc_rpos,
                k,
                10,
                2
            ),
            Some((30, 2))
        );
        // A wild-type read: arm A continuing into DIFFERENT sequence past the boundary.
        let mut wt = template[30..60].to_vec();
        wt.extend_from_slice(&gen(35, 30));
        assert_eq!(
            recovery_check(&template, boundary, [0, 0], &wt, 30, 0, k, 10, 2),
            None
        );
        // Three mismatches: not an error being rescued.
        let mut noisy = template[30..90].to_vec();
        for off in [25usize, 35, 45] {
            noisy[off] = match noisy[off] {
                b'A' => b'C',
                _ => b'A',
            };
        }
        assert_eq!(
            recovery_check(&template, boundary, [0, 0], &noisy, 30, 0, k, 10, 2),
            None
        );
        // A shallow crossing (read ends 5bp past the boundary) fails the floor.
        let shallow = template[20..65].to_vec();
        assert_eq!(
            recovery_check(&template, boundary, [0, 0], &shallow, 20, 0, k, 10, 2),
            None
        );
    }

    /// The wild-type agreement is the junction's microhomology on each side: A's own
    /// continuation against arm B's start, B's own upstream against arm A's end.
    #[test]
    fn wt_agreement_is_the_microhomology_on_each_side() {
        let arm_a = gen(41, 60);
        let h = gen(43, 8);
        let arm_b = [&h[..], &gen(45, 52)[..]].concat();
        // A's own continuation shares the 8 bases, then differs.
        let mut wt_past_a = [&h[..], &gen(47, 42)[..]].concat();
        if wt_past_a[8] == arm_b[8] {
            wt_past_a[8] = if arm_b[8] == b'A' { b'C' } else { b'A' };
        }
        // B's own upstream ends in arm A's last 3 bases, the base before them differs.
        let mut wt_before_b = [&gen(49, 47)[..], &arm_a[57..]].concat();
        if wt_before_b[46] == arm_a[56] {
            wt_before_b[46] = if arm_a[56] == b'A' { b'C' } else { b'A' };
        }
        assert_eq!(
            wt_agreement(&arm_a, &arm_b, &wt_past_a, &wt_before_b),
            [8, 3]
        );
        assert_eq!(wt_agreement(&arm_a, &arm_b, &[], &[]), [0, 0]);
    }

    /// Audit 7 C7-037: with 8 bases of microhomology a wild-type gene-A read ending 10 bases past
    /// the boundary disagrees with the template at most twice, and was credited. A crossing now
    /// counts only past the microhomology.
    #[test]
    fn recovery_credits_only_a_crossing_past_the_microhomology() {
        let arm_a = gen(51, 60);
        let h = gen(53, 8);
        let arm_b = [&h[..], &gen(55, 52)[..]].concat();
        let template = [&arm_a[..], &arm_b[..]].concat();
        let boundary = 60usize;
        let k = 23;
        let wt_past_a = [&h[..], &gen(57, 42)[..]].concat();
        // A wild-type A read ending 10 bases past the boundary: 8 homologous + 2 of A's own.
        let wt = [&arm_a[30..], &wt_past_a[..10]].concat();
        assert!(
            recovery_check(&template, boundary, [0, 0], &wt, 30, 0, k, 10, 2).is_some(),
            "blind to the homology, the wild-type read is credited"
        );
        assert_eq!(
            recovery_check(&template, boundary, [8, 0], &wt, 30, 0, k, 10, 2),
            None
        );
        // A junction read 20 bases past the boundary crosses 12 past the homology: credited,
        // and the crossing reported is the part past the homology.
        let jr = template[30..80].to_vec();
        assert_eq!(
            recovery_check(&template, boundary, [8, 0], &jr, 30, 0, k, 10, 2),
            Some((12, 0))
        );
        // 17 past the boundary is 9 past the homology: under the floor.
        let short = template[30..77].to_vec();
        assert_eq!(
            recovery_check(&template, boundary, [8, 0], &short, 30, 0, k, 10, 2),
            None
        );
        // The A side: a wild-type B read's agreement shortens the crossing into arm A.
        let left = template[48..100].to_vec(); // 12 bases of arm A
        let anchor = 70; // an arm-B k-mer (template 70..93, inside the read)
        assert_eq!(
            recovery_check(
                &template,
                boundary,
                [0, 3],
                &left,
                anchor,
                anchor - 48,
                k,
                10,
                2
            ),
            None,
            "12 into arm A, 9 past B's 3 bases of agreement"
        );
        assert_eq!(
            recovery_check(
                &template,
                boundary,
                [0, 2],
                &left,
                anchor,
                anchor - 48,
                k,
                10,
                2
            ),
            Some((10, 0))
        );
    }

    /// A flank present on both strands (palindromic context) is refused, not guessed.
    #[test]
    fn ambiguous_context_is_refused() {
        let mut genome = gen(11, 200);
        let flank = genome[100..116].to_vec();
        let rc = revcomp(&flank);
        genome.extend_from_slice(&rc); // now both orientations exist
        assert!(resolve_arm(&genome, &flank, true, 30).is_none());
    }
}
