//! Unit tests for `src/fusions/tail_cert.rs` (the named-tail uniqueness certificate).

use crate::fusions::tail_cert::{certify, CertQuery, MemGenome, Verdict};

/// Deterministic pseudo-random bases (xorshift).
fn bases(seed: u64, n: usize) -> Vec<u8> {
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

fn query(s: &[u8], chrom: &str, pos: i64, margin: usize) -> CertQuery {
    CertQuery {
        s: s.to_vec(),
        p_chrom: chrom.into(),
        p_pos: pos,
        p_strand: '+',
        margin,
    }
}

#[test]
fn each_verdict_has_its_own_label_and_only_pass_is_a_pass() {
    let cases = [
        (
            Verdict::Pass {
                by_unique_pieces: true,
            },
            "pass",
            true,
        ),
        (
            Verdict::Pass {
                by_unique_pieces: false,
            },
            "pass",
            true,
        ),
        (
            Verdict::Fail {
                other: ("chr2".into(), 10, '-'),
            },
            "fail",
            false,
        ),
        (Verdict::HighCopy { chosen_hits: 5 }, "high_copy", false),
        (Verdict::ShortForMargin, "short_for_margin", false),
    ];
    for (v, label, pass) in cases {
        assert_eq!(v.label(), label);
        assert_eq!(v.is_pass(), pass, "{label}");
    }
}

/// A unique tail on chr1 whose only other sequence is far away: it passes by the scan.
fn plain_genome(extra: Vec<(String, Vec<u8>)>) -> (MemGenome, Vec<u8>) {
    let mut chr1 = bases(31, 6_000);
    let tail = bases(41, 60);
    chr1[2_000..2_060].copy_from_slice(&tail);
    let mut contigs = vec![("chr1".to_string(), chr1)];
    contigs.extend(extra);
    (
        MemGenome {
            contigs,
            sample_mod: u32::MAX,
        },
        tail,
    )
}

#[test]
fn a_copy_that_follows_a_run_of_no_calls_in_a_contig_is_still_found() {
    // chr2 holds a run of N and then an exact copy of the tail. A scan that let the N run
    // poison the k-mers after it would miss the copy and pass the tail.
    let (_, tail) = plain_genome(vec![]);
    let mut chr2 = bases(33, 4_000);
    chr2[1_000..1_010].copy_from_slice(b"NNNNNNNNNN");
    chr2[1_010..1_070].copy_from_slice(&tail);
    let (mut g, tail) = plain_genome(vec![("chr2".into(), chr2)]);
    let v = certify(&mut g, &[query(&tail, "chr1", 2_001, 1)], 1).unwrap();
    match &v[0] {
        Verdict::Fail { other } => {
            assert_eq!(other.0, "chr2");
            assert_eq!(other.1, 1_011, "1-based start of the copy");
            assert_eq!(other.2, '+');
        }
        v => panic!("{v:?}"),
    }
}

#[test]
fn a_tail_with_no_call_bases_between_its_seeds_has_too_few_seeds_for_its_margin() {
    // 48 bases at margin 2 are cut into two 23-mer seeds at offsets 0 and 23. An N inside each
    // leaves no seed to look up, so the tail cannot be certified at margin 2.
    let (mut g, tail) = plain_genome(vec![]);
    let mut s = tail[..48].to_vec();
    s[5] = b'N';
    let v = certify(&mut g, &[query(&s, "chr1", 2_001, 2)], 1).unwrap();
    assert_eq!(v, vec![Verdict::ShortForMargin]);
}

#[test]
fn a_tail_shorter_than_twelve_bases_per_margin_is_short_for_margin_without_a_scan() {
    let (mut g, tail) = plain_genome(vec![]);
    let v = certify(
        &mut g,
        &[
            query(&tail[..23], "chr1", 2_001, 2),
            query(&tail[..24], "chr1", 2_001, 2),
        ],
        1,
    )
    .unwrap();
    // 12 * margin = 24: the 23-base tail is refused, the 24-base one is looked up (and unique).
    assert_eq!(v[0], Verdict::ShortForMargin);
    assert!(v[1].is_pass(), "{:?}", v[1]);
}

#[test]
fn no_queries_certify_to_no_verdicts() {
    let (mut g, _) = plain_genome(vec![]);
    assert_eq!(certify(&mut g, &[], 2).unwrap(), Vec::<Verdict>::new());
}

#[test]
fn verdicts_come_back_in_query_order_whatever_route_decided_each() {
    let (mut g, tail) = plain_genome(vec![]);
    let qs = [
        query(&tail[..10], "chr1", 2_001, 1),
        query(&tail, "chr1", 2_001, 1),
        query(&tail[..11], "chr1", 2_001, 1),
    ];
    let v = certify(&mut g, &qs, 2).unwrap();
    assert_eq!(v[0], Verdict::ShortForMargin);
    assert!(v[1].is_pass());
    assert_eq!(v[2], Verdict::ShortForMargin);
}
