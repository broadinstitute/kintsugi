//! Unit tests for `src/fusion_insert.rs`.

use crate::fusion_insert::{clips, infer_insert, Clip, Insert, MateRead};

/// Deterministic pseudo-random bases (a xorshift stream), so fixtures are not repetitive.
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

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

/// The two reads sequenced from a fragment of 50 bases at read length 60: each holds the
/// fragment end it starts from, then 10 bases of adapter.
fn read_through_pair() -> (Vec<u8>, Vec<u8>) {
    let frag = dna(50, 5);
    let adapter = dna(10, 6);
    let r1 = [frag.clone(), adapter.clone()].concat();
    let r2 = [revcomp(&frag), adapter].concat();
    (r1, r2)
}

#[test]
fn reads_no_longer_than_the_minimum_insert_have_no_fragment_length() {
    // A 30-base fragment read in full by both mates: below the shortest believable fragment.
    let frag = dna(30, 9);
    assert_eq!(infer_insert(&frag, &revcomp(&frag)), None);
}

#[test]
fn a_no_call_in_the_second_mate_is_excluded_from_the_overlap() {
    let (r1, mut r2) = read_through_pair();
    // r2[3] pairs with fragment position 46; the N is not a mismatch and is not counted.
    r2[3] = b'N';
    let got = infer_insert(&r1, &r2).expect("the fragment length is still unique");
    assert_eq!(
        got,
        Insert {
            len: 50,
            overlap: 49,
            identity: 1.0
        }
    );
}

#[test]
fn a_homopolymer_pair_is_ambiguous_and_left_untrimmed() {
    // Every candidate length matches perfectly, so adjacent lengths score within the margin.
    let a = vec![b'A'; 60];
    let b = vec![b'T'; 60];
    assert_eq!(infer_insert(&a, &b), None);
}

#[test]
fn only_the_mate_longer_than_the_fragment_is_clipped() {
    let (r1, r2) = read_through_pair();
    // Mate 1 is shortened to 40 bases: it ends inside the 50-base fragment, so nothing to clip.
    let short1 = r1[..40].to_vec();
    let reads = [
        MateRead {
            name: "f",
            mate: 1,
            reverse: false,
            seq: &short1,
        },
        MateRead {
            name: "f",
            mate: 2,
            reverse: false,
            seq: &r2,
        },
    ];
    let got = clips(&reads);
    assert_eq!(got.len(), 1);
    assert_eq!(
        got[&("f".to_string(), 2)],
        Clip {
            lead: 0,
            trail: 10,
            insert: 50
        }
    );
}

#[test]
fn a_reverse_strand_first_mate_is_clipped_from_the_front_of_its_stored_bases() {
    let (r1, r2) = read_through_pair();
    // Mate 1 stored reverse-complemented (SAM reverse flag): its 3' end is the start of SEQ.
    let stored1 = revcomp(&r1);
    let reads = [
        MateRead {
            name: "f",
            mate: 1,
            reverse: true,
            seq: &stored1,
        },
        MateRead {
            name: "f",
            mate: 2,
            reverse: false,
            seq: &r2,
        },
    ];
    let got = clips(&reads);
    assert_eq!(
        got[&("f".to_string(), 1)],
        Clip {
            lead: 10,
            trail: 0,
            insert: 50
        }
    );
    assert_eq!(
        got[&("f".to_string(), 2)],
        Clip {
            lead: 0,
            trail: 10,
            insert: 50
        }
    );
    // The kept bases are the 50-base fragment in the stored frame.
    assert_eq!(
        got[&("f".to_string(), 1)].apply(&stored1),
        &revcomp(&r1[..50])[..]
    );
}
