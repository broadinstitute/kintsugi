//! Unit tests for `src/fusions/reads.rs`: the reverse complement.
use crate::fusions::revcomp;

#[test]
fn the_reverse_complement_reverses_and_complements_each_base() {
    assert_eq!(revcomp(b"AACGT"), b"ACGTT");
    assert_eq!(revcomp(b"GATTACA"), b"TGTAATC");
}

#[test]
fn the_reverse_complement_of_the_empty_sequence_is_empty() {
    assert!(revcomp(b"").is_empty());
}

#[test]
fn reverse_complementing_twice_returns_the_original_upper_case_sequence() {
    let s = b"GCTAAAGACAATTACATAACATAC";
    assert_eq!(revcomp(&revcomp(s)), s);
}

#[test]
fn a_no_call_stays_a_no_call_in_the_mirrored_position() {
    assert_eq!(revcomp(b"ACNGT"), b"ACNGT");
    assert_eq!(revcomp(b"NAC"), b"GTN");
}

#[test]
fn lower_case_bases_come_out_upper_case_pins_the_current_output() {
    // Pins the current output: the match upper-cases before complementing.
    assert_eq!(revcomp(b"acgt"), b"ACGT");
}
