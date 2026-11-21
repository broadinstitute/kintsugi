//! Tests of `genotype/mod.rs`: `scan`, the one pass over the reads, with and without arms.

use super::arms::{arms_of, signature_of};
use super::fixture::*;
use crate::genotype::{scan, ReadInput};

fn fastq_pair(dir: &std::path::Path, mols: &[(&str, Vec<u8>, Vec<u8>)]) -> Vec<std::path::PathBuf> {
    let r1: Vec<(&str, &[u8])> = mols.iter().map(|(n, a, _)| (*n, a.as_slice())).collect();
    let r2: Vec<(&str, &[u8])> = mols.iter().map(|(n, _, b)| (*n, b.as_slice())).collect();
    vec![
        write_fastq(dir, "r1.fq", &r1),
        write_fastq(dir, "r2.fq", &r2),
    ]
}

/// The fused allele with two substitutions, 12 bases before and 10 after the junction: every
/// 23-mer over the junction contains one of them, so no signature k-mer survives.
fn broken(fused: &[u8]) -> Vec<u8> {
    let mut r = fused[40..190].to_vec();
    r[48] = other(r[48]);
    r[70] = other(r[70]);
    r
}

#[test]
fn arm_tiers_separate_junction_mates_gap_straddlers_and_error_broken_reads() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let f = p.fused();
    let sig = signature_of(&p);
    let (arms, warnings) = arms_of(&p, &sig, 100);
    assert!(warnings.is_empty(), "{warnings:?}");
    let arms = arms.unwrap();
    let junk = |seed| pseudo(50, seed);
    let mols = vec![
        // A junction read whose mate lies in arm B.
        ("frag_a", f[50..200].to_vec(), revcomp(&p.b[1050..1100])),
        // A junction read whose mate lies in arm A.
        ("frag_b", f[60..200].to_vec(), revcomp(&p.a[920..970])),
        // A junction read whose mate is in neither arm.
        ("frag_c", f[70..200].to_vec(), junk(5)),
        // No read crosses; one read wholly in each arm.
        ("gap_1", p.a[930..980].to_vec(), revcomp(&p.b[1020..1070])),
        // Both reads in arm A: not a straddler.
        ("gap_2", p.a[930..980].to_vec(), p.a[940..990].to_vec()),
        // A junction read whose errors destroyed its signature k-mers, mate unrelated.
        ("rec_1", broken(&f), junk(6)),
        // The same broken read, but its mate is a clean junction read: tier 1 already has it.
        ("mix_1", broken(&f), f[60..200].to_vec()),
    ];
    let files = fastq_pair(dir.path(), &mols);
    let sigs = std::slice::from_ref(&sig);
    let (res, totals) = scan(ReadInput::Fastq(&files), sigs, &[Some(arms)], K, 8, 10, 2).unwrap();
    assert_eq!(totals.records, 14);
    assert_eq!(totals.fragments, 7);
    assert_eq!(totals.skipped_flagged, 0);
    assert_eq!(totals.hard_clipped, 0);
    let r = &res[0];
    // Fragments carrying a signature k-mer: the three junction fragments and mix_1 (its mate).
    let names: Vec<&str> = r.fragments.iter().map(|x| x.qname.as_str()).collect();
    assert_eq!(names, ["frag_a", "frag_b", "frag_c", "mix_1"]);
    // A read crossing the junction carries all 22 windows over it, as one block.
    assert!(r.fragments.iter().all(|x| x.max_block == 22));
    // Four reads carry each window.
    assert_eq!(r.kmer_depth.len(), 22);
    assert!(r.kmer_depth.values().all(|&d| d == 4));
    // Mates: 50 bases wholly in one arm give 50 - 23 + 1 = 28 arm k-mers on that side.
    assert_eq!(r.fragments[0].mate_arm, Some((1, 28)));
    assert_eq!(r.fragments[1].mate_arm, Some((0, 28)));
    assert_eq!(r.fragments[2].mate_arm, None);
    // mix_1's broken read: 26 arm-A windows left of its first error, 57 arm-B windows right of
    // its second; the side with more k-mers is reported.
    assert_eq!(r.fragments[3].mate_arm, Some((1, 57)));
    // Tier 3: only the fragment with one read wholly in each arm.
    assert_eq!(r.gap_straddlers.len(), 1);
    let g = &r.gap_straddlers[0];
    assert_eq!((g.qname.as_str(), g.kmers_a, g.kmers_b), ("gap_1", 28, 28));
    // Recovery: rec_1's read realigns across the boundary, crossing it by 60 bases on its
    // weaker side with both errors; mix_1 is a signature fragment, so not counted here.
    assert_eq!(r.recovered.len(), 1);
    let rc = &r.recovered[0];
    assert_eq!(
        (rc.qname.as_str(), rc.reads, rc.cross, rc.mm),
        ("rec_1", 1, 60, 2)
    );
}

#[test]
fn without_arms_only_signature_fragments_are_reported() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let f = p.fused();
    let sig = signature_of(&p);
    let mols = vec![
        ("m1", f[50..200].to_vec(), pseudo(50, 3)),
        ("m2", p.a[930..980].to_vec(), revcomp(&p.b[1020..1070])),
        ("m3", broken(&f), pseudo(50, 4)),
    ];
    let files = fastq_pair(dir.path(), &mols);
    let (res, totals) = scan(
        ReadInput::Fastq(&files),
        std::slice::from_ref(&sig),
        &[None],
        K,
        8,
        10,
        2,
    )
    .unwrap();
    assert_eq!((totals.records, totals.fragments), (6, 3));
    assert_eq!(res[0].fragments.len(), 1);
    assert_eq!(res[0].fragments[0].qname, "m1");
    assert_eq!(res[0].fragments[0].mate_arm, None);
    assert!(res[0].gap_straddlers.is_empty());
    assert!(res[0].recovered.is_empty());
}

#[test]
fn single_end_reads_match_in_either_orientation_and_in_lower_case() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let f = p.fused();
    let sig = signature_of(&p);
    let fwd = f[50..200].to_vec();
    let rev = revcomp(&fwd);
    let lower = fwd.to_ascii_lowercase();
    let fq = write_fastq(
        dir.path(),
        "se.fq",
        &[("fwd", &fwd), ("rev", &rev), ("low", &lower)],
    );
    let files = [fq];
    let (res, totals) = scan(
        ReadInput::Fastq(&files),
        std::slice::from_ref(&sig),
        &[None],
        K,
        8,
        10,
        2,
    )
    .unwrap();
    assert_eq!((totals.records, totals.fragments), (3, 3));
    let mut names: Vec<&str> = res[0].fragments.iter().map(|x| x.qname.as_str()).collect();
    names.sort_unstable();
    assert_eq!(names, ["fwd", "low", "rev"]);
    // The stored read is the sequence as scanned: upper case, as a BAM would give it.
    let low = res[0].fragments.iter().find(|x| x.qname == "low").unwrap();
    assert_eq!(low.reads[0].seq, String::from_utf8(fwd).unwrap());
    // Each match is (run, k-mer start in run, k-mer start in read); the read starts 50 bases
    // before the junction, so the 22 spanning windows start at read offsets 28..=49.
    let mut starts: Vec<usize> = low.reads[0].matches.iter().map(|m| m.2).collect();
    starts.sort_unstable();
    assert_eq!(starts, (28..=49).collect::<Vec<_>>());
}

#[test]
fn a_bam_skips_the_aligners_copies_and_marked_duplicates_and_counts_hard_clips() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let f = p.fused();
    let sig = signature_of(&p);
    let junction_read = &f[50..200];
    let mut clipped = rec("h1", &f[60..200], 0);
    clipped.hard_clip = 5;
    let recs = vec![
        rec("u1", junction_read, 0x4),
        // The same read written again as a secondary and as a supplementary record.
        rec("u1", junction_read, 0x4 | 0x100),
        rec("s1", junction_read, 0x4 | 0x800),
        // A marked duplicate and a QC failure: neither is a molecule.
        rec("d1", junction_read, 0x4 | 0x400),
        rec("q1", junction_read, 0x4 | 0x200),
        clipped,
        // A pair: only the first read starts a fragment.
        rec("p1", &f[70..200], 0x1 | 0x4 | 0x8 | 0x40),
        rec("p1", &pseudo(50, 8), 0x1 | 0x4 | 0x8 | 0x80),
    ];
    let bam = write_bam(dir.path(), "reads.bam", &recs);
    let (res, totals) = scan(
        ReadInput::Bam(&bam, None),
        std::slice::from_ref(&sig),
        &[None],
        K,
        8,
        10,
        2,
    )
    .unwrap();
    assert_eq!(totals.skipped_flagged, 2);
    assert_eq!(totals.records, 4);
    assert_eq!(totals.fragments, 3);
    assert_eq!(totals.hard_clipped, 1);
    let names: Vec<&str> = res[0].fragments.iter().map(|x| x.qname.as_str()).collect();
    assert_eq!(names, ["h1", "p1", "u1"]);
    // u1 appears once: its secondary copy was not read, so one read carries the windows.
    assert_eq!(res[0].fragments[2].reads.len(), 1);
    // p1's hit read is its first; the second read carries nothing.
    assert_eq!(res[0].fragments[1].reads.len(), 1);
    assert_eq!(res[0].fragments[1].reads[0].mate, 1);
}
