//! Tests of `genotype/arms.rs`: `reconstruct` (arm reconstruction from the reference) and
//! `recovery_check`.

use super::fixture::*;
use crate::build_fusion_index::IndexedFasta;
use crate::genotype::arms::{reconstruct, recovery_check, Arms};
use crate::genotype::signature::{derive, DeriveParams, Signature};

pub(super) fn signature_of(p: &Pair) -> Signature {
    let d = derive(&DeriveParams {
        novel: std::slice::from_ref(&p.novel),
        junctions: std::slice::from_ref(&p.junctions),
        contigs: &[],
        controls: &[],
        pair: None,
        contig: None,
        k: K,
    })
    .unwrap();
    d.signatures.into_iter().next().unwrap()
}

pub(super) fn arms_of(p: &Pair, sig: &Signature, arm_len: usize) -> (Option<Arms>, Vec<String>) {
    let mut fasta = IndexedFasta::open(&p.fasta).unwrap();
    let mut warnings = Vec::new();
    let arms = reconstruct(&mut fasta, sig, arm_len, K, &mut warnings);
    (arms, warnings)
}

fn canon(seq: &[u8]) -> u64 {
    crate::kmer::kmer_iter(seq, K).next().unwrap().0
}

#[test]
fn the_arms_are_the_reference_bases_either_side_of_the_breakpoint() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let sig = signature_of(&p);
    let (arms, warnings) = arms_of(&p, &sig, 100);
    let arms = arms.unwrap();
    assert!(warnings.is_empty(), "{warnings:?}");
    assert_eq!(arms.pairs.len(), 1);
    let pair = &arms.pairs[0];
    assert_eq!(pair.chrom_a, "chrA");
    assert_eq!(pair.bp_a, 1000);
    assert_eq!(pair.chrom_b, "chrB");
    assert_eq!(pair.arm_a, p.a[BP - 100..BP].to_vec());
    assert_eq!(pair.arm_b, p.b[BP..BP + 100].to_vec());
    // The template is the fused allele, boundary at the end of arm A; a clean break shares no
    // bases with either gene's own continuation.
    let t = &arms.templates[0];
    assert_eq!(t.seq, p.fused());
    assert_eq!(t.boundary, 100);
    assert_eq!(t.wt_agree, [0, 0]);
    // Every window of each arm is a k-mer on its side, at its template position.
    assert_eq!(arms.kmers.len(), 2 * (100 - K + 1));
    let a0 = arms.kmers[&canon(&p.a[BP - 100..BP - 100 + K])];
    assert_eq!((a0.side, a0.pair, a0.tpos), (0, 0, 0));
    let b0 = arms.kmers[&canon(&p.b[BP..BP + K])];
    assert_eq!((b0.side, b0.pair, b0.tpos), (1, 0, 100));
}

#[test]
fn breakpoints_listed_in_the_other_order_resolve_to_the_same_arms() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let mut sig = signature_of(&p);
    // The pair key orders genes by name, the contig by assembly: the two orders agree only by
    // luck, so the arms are labelled by where the flanks are found.
    sig.breakpoints = vec![("chrB".to_string(), 1000, "chrA".to_string(), 1000)];
    let (arms, warnings) = arms_of(&p, &sig, 100);
    let arms = arms.unwrap();
    assert!(warnings.is_empty(), "{warnings:?}");
    let pair = &arms.pairs[0];
    assert_eq!(pair.chrom_a, "chrA");
    assert_eq!(pair.chrom_b, "chrB");
    assert_eq!(pair.arm_a, p.a[BP - 100..BP].to_vec());
    assert_eq!(pair.arm_b, p.b[BP..BP + 100].to_vec());
}

#[test]
fn microhomology_after_the_junction_is_measured_on_the_reference() {
    let dir = tempfile::tempdir().unwrap();
    // Three bases after the breakpoint are the same in both genes, the fourth differs.
    let p = build_pair_with(dir.path(), |a, b| {
        b[BP..BP + 3].copy_from_slice(&a[BP..BP + 3]);
        b[BP + 3] = other(a[BP + 3]);
    });
    let sig = signature_of(&p);
    let (arms, _) = arms_of(&p, &sig, 100);
    assert_eq!(arms.unwrap().templates[0].wt_agree, [3, 0]);
}

#[test]
fn a_k_mer_found_in_both_arms_is_dropped() {
    let dir = tempfile::tempdir().unwrap();
    // Gene B's arm carries a copy of one 23-mer of gene A's arm.
    let p = build_pair_with(dir.path(), |a, b| {
        let copy = a[BP - 60..BP - 37].to_vec();
        b[BP + 40..BP + 63].copy_from_slice(&copy);
    });
    let sig = signature_of(&p);
    let (arms, _) = arms_of(&p, &sig, 100);
    let arms = arms.unwrap();
    let shared = canon(&p.a[BP - 60..BP - 37]);
    assert!(!arms.kmers.contains_key(&shared));
    // Every other window of both arms stays: 78 + 78 windows, less the shared one on each side.
    assert_eq!(arms.kmers.len(), 2 * (100 - K + 1) - 2);
}

#[test]
fn a_run_with_under_eight_bases_on_one_side_disables_the_tiers_for_it() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let mut sig = signature_of(&p);
    sig.runs[0].junction_in_run = 5;
    let (arms, warnings) = arms_of(&p, &sig, 100);
    assert!(arms.is_none());
    assert_eq!(warnings.len(), 1);
    assert!(warnings[0].contains("GENEA::GENEB"), "{}", warnings[0]);
    assert!(warnings[0].contains("under 8 bases"), "{}", warnings[0]);
}

#[test]
fn flanks_that_are_nowhere_in_the_reference_skip_the_junction_with_a_warning() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let mut sig = signature_of(&p);
    sig.runs[0].seq = String::from_utf8(pseudo(44, 99)).unwrap();
    let (arms, warnings) = arms_of(&p, &sig, 100);
    assert!(arms.is_none());
    assert!(
        warnings
            .iter()
            .any(|w| w.contains("junction flanks not found (or ambiguous)")),
        "{warnings:?}"
    );
}

#[test]
fn a_flank_present_twice_exactly_is_ambiguous_and_skipped() {
    let dir = tempfile::tempdir().unwrap();
    // Gene A's flank (the 22 bases before the breakpoint) recurs 50 bases after it.
    let p = build_pair_with(dir.path(), |a, _| {
        let flank = a[BP - 22..BP].to_vec();
        a[BP + 50..BP + 72].copy_from_slice(&flank);
    });
    let sig = signature_of(&p);
    let (arms, warnings) = arms_of(&p, &sig, 100);
    assert!(arms.is_none());
    assert!(
        warnings
            .iter()
            .any(|w| w.contains("not found (or ambiguous)")),
        "{warnings:?}"
    );
}

#[test]
fn a_worse_second_copy_of_the_flank_does_not_displace_the_exact_one() {
    // A copy with one mismatch, before and after the true flank: the exact match wins either way.
    for before in [true, false] {
        let dir = tempfile::tempdir().unwrap();
        let p = build_pair_with(dir.path(), |a, _| {
            let mut flank = a[BP - 22..BP].to_vec();
            flank[5] = other(flank[5]);
            let at = if before { BP - 130 } else { BP + 50 };
            a[at..at + 22].copy_from_slice(&flank);
        });
        let sig = signature_of(&p);
        let (arms, warnings) = arms_of(&p, &sig, 100);
        let arms = arms.unwrap_or_else(|| panic!("before={before}: {warnings:?}"));
        assert_eq!(arms.pairs[0].arm_a, p.a[BP - 100..BP].to_vec(), "{before}");
    }
}

#[test]
fn an_unknown_chromosome_is_a_warning_not_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let mut sig = signature_of(&p);
    sig.breakpoints = vec![("chrZ".to_string(), 1000, "chrB".to_string(), 1000)];
    let (arms, warnings) = arms_of(&p, &sig, 100);
    assert!(arms.is_none());
    assert!(
        warnings.iter().any(|w| w.contains("failed to fetch chrZ")),
        "{warnings:?}"
    );
}

#[test]
fn a_breakpoint_near_the_chromosome_start_clips_the_window_and_still_resolves() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    // A breakpoint 30 bases in: the window starts at 0 (clamped), so the arm is only 30 long.
    let a = &p.a;
    let b = &p.b;
    let mut chr_a: Vec<u8> = a[BP - 30..BP].to_vec();
    chr_a.extend_from_slice(&a[BP..BP + 300]);
    let fasta = write_fasta(dir.path(), "short.fa", &[("chrA", &chr_a), ("chrB", b)]);
    let mut sig = signature_of(&p);
    sig.breakpoints = vec![("chrA".to_string(), 30, "chrB".to_string(), 1000)];
    let mut fa = IndexedFasta::open(&fasta).unwrap();
    let mut warnings = Vec::new();
    let arms = reconstruct(&mut fa, &sig, 100, K, &mut warnings).unwrap();
    assert_eq!(arms.pairs[0].arm_a, a[BP - 30..BP].to_vec());
    assert_eq!(arms.pairs[0].bp_a, 30);
}

#[test]
fn recovery_counts_a_non_acgt_base_as_a_mismatch_in_either_orientation() {
    let template = pseudo(120, 61);
    let boundary = 60;
    let mut read = template[30..90].to_vec();
    read[40] = b'N';
    // Forward: the anchor is the 23 bases at the read's start (template position 30).
    let got = recovery_check(&template, boundary, [0, 0], &read, 30, 0, K, 10, 2);
    assert_eq!(got, Some((30, 1)));
    // Reverse-complemented read: the same anchor now sits at its end, and the N stays an N.
    let rc = revcomp(&read);
    let got = recovery_check(&template, boundary, [0, 0], &rc, 30, rc.len() - K, K, 10, 2);
    assert_eq!(got, Some((30, 1)));
    // With no mismatch allowed the N refuses the recovery.
    assert_eq!(
        recovery_check(&template, boundary, [0, 0], &read, 30, 0, K, 10, 0),
        None
    );
}

#[test]
fn a_recovery_anchor_that_does_not_fit_the_read_or_template_is_refused() {
    let template = pseudo(120, 62);
    let read = template[30..90].to_vec();
    // An anchor running off the template's end.
    assert_eq!(
        recovery_check(&template, 60, [0, 0], &read, 110, 0, K, 10, 2),
        None
    );
    // An anchor running off the read's end, and a read too short for the reverse orientation.
    assert_eq!(
        recovery_check(&template, 60, [0, 0], &read, 30, 50, K, 10, 2),
        None
    );
}
