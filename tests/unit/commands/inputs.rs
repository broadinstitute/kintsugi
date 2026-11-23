//! Tests for `src/input_check.rs`, `src/reads_input.rs`, `src/fastq.rs`, `src/read_policy.rs`,
//! `src/bam_header.rs` and `src/mem.rs`: the shared input, header and memory helpers.
use std::io::Write;
use std::path::{Path, PathBuf};

use rust_htslib::bam::{self, Read};

use super::fixtures::*;

// ---------------------------------------------------------------------------------------------
// A CRAM and its reference.

struct CramFixture {
    dir: tempfile::TempDir,
    fasta: PathBuf,
    cram: PathBuf,
}

fn cram_fixture() -> CramFixture {
    let dir = tempfile::tempdir().unwrap();
    let seq = dna(41, 400);
    let fasta = dir.path().join("ref.fa");
    write_fasta(&fasta, &[("chr1", &seq)]);
    let cram = dir.path().join("in.cram");
    let h = header(&[("chr1", 400)], None);
    let mut w = bam::Writer::from_path(&cram, &h, bam::Format::Cram).unwrap();
    w.set_reference(&fasta).unwrap();
    for (i, pos) in [10usize, 50, 90].iter().enumerate() {
        let sub = &seq[*pos..*pos + 40];
        let mut rec = bam::Record::new();
        let cigar = bam::record::CigarString(vec![bam::record::Cigar::Match(40)]);
        rec.set(
            format!("r{i}").as_bytes(),
            Some(&cigar),
            sub.as_bytes(),
            &[30u8; 40],
        );
        rec.set_tid(0);
        rec.set_pos(*pos as i64);
        rec.set_mapq(60);
        w.write(&rec).unwrap();
    }
    drop(w);
    CramFixture { dir, fasta, cram }
}

fn plain_bam(dir: &Path) -> PathBuf {
    let p = dir.join("plain.bam");
    let seq = dna(42, 40);
    write_bam(
        &p,
        &header(&[("chr1", 400)], None),
        &[Rec::mapped("a", 10, &seq)],
    );
    p
}

#[test]
fn is_cram_reads_the_magic_bytes_of_regular_files_only() {
    let f = cram_fixture();
    assert!(crate::reads_input::is_cram(&f.cram));
    assert!(!crate::reads_input::is_cram(&plain_bam(f.dir.path())));
    assert!(!crate::reads_input::is_cram(f.dir.path()), "a directory");
    assert!(!crate::reads_input::is_cram(&f.dir.path().join("absent")));
    let short = f.dir.path().join("short");
    std::fs::write(&short, b"CRA").unwrap();
    assert!(
        !crate::reads_input::is_cram(&short),
        "fewer than four bytes"
    );
    let text = f.dir.path().join("text");
    std::fs::write(&text, b"CRAM is not a header here? it is: magic only").unwrap();
    assert!(
        crate::reads_input::is_cram(&text),
        "the magic alone decides"
    );
}

#[test]
fn require_reference_passes_anything_that_is_not_a_cram() {
    let f = cram_fixture();
    let bam = plain_bam(f.dir.path());
    crate::reads_input::require_reference(&bam, "--bam", None).unwrap();
    crate::reads_input::require_reference(&bam, "--bam", Some(&f.fasta)).unwrap();
}

#[test]
fn a_cram_without_a_reference_is_refused_and_one_with_its_reference_passes() {
    let f = cram_fixture();
    let e = crate::reads_input::require_reference(&f.cram, "--bam", None)
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("--bam") && e.contains("is CRAM, which needs --reference"),
        "{e}"
    );
    crate::reads_input::require_reference(&f.cram, "--bam", Some(&f.fasta)).unwrap();
}

#[test]
fn a_reference_without_a_fai_is_refused_naming_the_expected_index() {
    let f = cram_fixture();
    let bare = f.dir.path().join("bare.fa");
    std::fs::write(&bare, ">chr1\nACGT\n").unwrap();
    let e = format!(
        "{:#}",
        crate::reads_input::require_reference(&f.cram, "--bam", Some(&bare)).unwrap_err()
    );
    assert!(e.contains("has no readable .fai index"), "{e}");
    assert!(e.contains("bare.fa.fai"), "{e}");
}

#[test]
fn a_header_contig_missing_from_the_reference_is_counted_and_listed() {
    let f = cram_fixture();
    let other = f.dir.path().join("other.fa");
    write_fasta(&other, &[("chrX", "ACGTACGT")]);
    let e = crate::reads_input::require_reference(&f.cram, "--bam", Some(&other))
        .unwrap_err()
        .to_string();
    assert!(e.contains("header names 1 contig that --reference"), "{e}");
    assert!(e.contains("(chr1)"), "{e}");
}

#[test]
fn more_than_five_missing_contigs_are_abbreviated() {
    let dir = tempfile::tempdir().unwrap();
    let names: Vec<String> = (1..=7).map(|i| format!("c{i}")).collect();
    let seqs: Vec<String> = (0..7).map(|i| dna(50 + i, 100)).collect();
    let contigs: Vec<(&str, &str)> = names
        .iter()
        .zip(&seqs)
        .map(|(n, q)| (n.as_str(), q.as_str()))
        .collect();
    let fasta = dir.path().join("ref.fa");
    write_fasta(&fasta, &contigs);
    let cram = dir.path().join("in.cram");
    let sq: Vec<(&str, usize)> = names.iter().map(|n| (n.as_str(), 100)).collect();
    let mut w = bam::Writer::from_path(&cram, &header(&sq, None), bam::Format::Cram).unwrap();
    w.set_reference(&fasta).unwrap();
    drop(w);
    let other = dir.path().join("other.fa");
    write_fasta(&other, &[("chrX", "ACGT")]);
    let e = crate::reads_input::require_reference(&cram, "--reads", Some(&other))
        .unwrap_err()
        .to_string();
    assert!(e.contains("names 7 contigs"), "{e}");
    assert!(e.contains("(c1, c2, c3, c4, c5, ...)"), "{e}");
}

#[test]
fn open_refuses_a_cram_without_a_reference_and_reads_it_with_one() {
    let f = cram_fixture();
    let e = match crate::reads_input::open(&f.cram, None) {
        Err(e) => e.to_string(),
        Ok(_) => panic!("opened a CRAM with no reference"),
    };
    assert!(e.contains("needs --reference"), "{e}");
    let mut r = crate::reads_input::open(&f.cram, Some(&f.fasta)).unwrap();
    let names: Vec<String> = r
        .records()
        .map(|x| String::from_utf8(x.unwrap().qname().to_vec()).unwrap())
        .collect();
    assert_eq!(names, ["r0", "r1", "r2"]);
}

#[test]
fn open_names_a_reference_htslib_cannot_use() {
    let f = cram_fixture();
    let missing = f.dir.path().join("absent.fa");
    let e = match crate::reads_input::open(&f.cram, Some(&missing)) {
        Err(e) => format!("{e:#}"),
        Ok(_) => panic!("accepted a reference with no .fai"),
    };
    assert!(
        e.contains("failed to set reference") && e.contains("absent.fa"),
        "{e}"
    );
}

#[test]
fn open_reads_a_bam_with_or_without_a_reference_and_names_a_missing_file() {
    let f = cram_fixture();
    let bam = plain_bam(f.dir.path());
    assert_eq!(
        crate::reads_input::open(&bam, None)
            .unwrap()
            .records()
            .count(),
        1
    );
    assert_eq!(
        crate::reads_input::open(&bam, Some(&f.fasta))
            .unwrap()
            .records()
            .count(),
        1
    );
    let e = match crate::reads_input::open(&f.dir.path().join("absent.bam"), None) {
        Err(e) => e.to_string(),
        Ok(_) => panic!("opened a missing file"),
    };
    assert!(
        e.contains("failed to open BAM/CRAM") && e.contains("absent.bam"),
        "{e}"
    );
}

#[test]
fn open_indexed_needs_a_reference_for_a_cram_and_fetches_a_region() {
    let f = cram_fixture();
    bam::index::build(&f.cram, None, bam::index::Type::Bai, 1).unwrap();
    let e = match crate::reads_input::open_indexed(&f.cram, None) {
        Err(e) => e.to_string(),
        Ok(_) => panic!("opened a CRAM with no reference"),
    };
    assert!(e.contains("needs --reference"), "{e}");
    let mut r = crate::reads_input::open_indexed(&f.cram, Some(&f.fasta)).unwrap();
    r.fetch(("chr1", 0, 60)).unwrap();
    // r0 (10..50) and r1 (50..90) overlap 0..60; r2 (90..130) does not.
    assert_eq!(r.records().count(), 2);
}

#[test]
fn open_indexed_on_a_bam_without_an_index_is_refused() {
    let f = cram_fixture();
    let bam = plain_bam(f.dir.path());
    let e = match crate::reads_input::open_indexed(&bam, None) {
        Err(e) => e.to_string(),
        Ok(_) => panic!("opened without an index"),
    };
    assert!(e.contains("failed to open indexed BAM/CRAM"), "{e}");
    bam::index::build(&bam, None, bam::index::Type::Bai, 1).unwrap();
    crate::reads_input::open_indexed(&bam, None).unwrap();
}

#[test]
fn header_of_a_cram_needs_no_reference() {
    let f = cram_fixture();
    let h = crate::reads_input::header(&f.cram).unwrap();
    assert_eq!(h.target_count(), 1);
    assert_eq!(h.tid2name(0), b"chr1");
    let e = crate::reads_input::header(&f.dir.path().join("absent"))
        .unwrap_err()
        .to_string();
    assert!(e.contains("failed to open BAM/CRAM"), "{e}");
}

// ---------------------------------------------------------------------------------------------
// input_check::require_complete

#[test]
fn a_complete_cram_passes_and_a_cram_without_its_eof_container_is_refused() {
    let f = cram_fixture();
    crate::input_check::require_complete(&f.cram, "--bam").unwrap();
    let bytes = std::fs::read(&f.cram).unwrap();
    let cut = f.dir.path().join("cut.cram");
    // htslib's 3.x end-of-file container is 38 bytes; dropping it leaves a CRAM that ends early.
    std::fs::write(&cut, &bytes[..bytes.len() - 38]).unwrap();
    let e = crate::input_check::require_complete(&cut, "--bam")
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("--bam") && e.contains("truncated") && e.contains("CRAM"),
        "{e}"
    );
}

#[test]
fn a_cram_of_an_unchecked_version_and_plain_text_pass() {
    let d = tempfile::tempdir().unwrap();
    for (name, bytes) in [
        ("v1.cram", b"CRAM\x01\x00abcdefgh".to_vec()),
        ("v2_0.cram", b"CRAM\x02\x00abcdefgh".to_vec()),
        ("reads.sam", b"@HD\tVN:1.6\n".to_vec()),
        ("empty", Vec::new()),
    ] {
        let p = d.path().join(name);
        std::fs::write(&p, bytes).unwrap();
        crate::input_check::require_complete(&p, "--bam").unwrap_or_else(|e| panic!("{name}: {e}"));
    }
}

#[test]
fn a_cram_21_or_3x_header_without_its_eof_container_is_refused_by_version() {
    let d = tempfile::tempdir().unwrap();
    for (name, head) in [
        ("v21", b"CRAM\x02\x01"),
        ("v30", b"CRAM\x03\x00"),
        ("v40", b"CRAM\x04\x00"),
    ] {
        let p = d.path().join(name);
        let mut bytes = head.to_vec();
        bytes.extend(std::iter::repeat_n(0u8, 100));
        std::fs::write(&p, bytes).unwrap();
        let e = crate::input_check::require_complete(&p, "--reads")
            .unwrap_err()
            .to_string();
        assert!(
            e.contains("--reads") && e.contains("CRAM end-of-file marker"),
            "{name}: {e}"
        );
    }
}

#[test]
fn a_directory_is_not_checked_and_a_missing_path_is_named() {
    let d = tempfile::tempdir().unwrap();
    crate::input_check::require_complete(d.path(), "--bam").unwrap();
    let e = format!(
        "{:#}",
        crate::input_check::require_complete(&d.path().join("absent.bam"), "--bam").unwrap_err()
    );
    assert!(e.contains("--bam") && e.contains("absent.bam"), "{e}");
}

// ---------------------------------------------------------------------------------------------
// fastq

fn fq(dir: &Path, name: &str, text: &str) -> PathBuf {
    let p = dir.join(name);
    std::fs::write(&p, text).unwrap();
    p
}

fn next_err(files: &[PathBuf]) -> String {
    let mut src = crate::fastq::FastqSource::open(files).unwrap();
    loop {
        match src.next_read() {
            Ok(Some(_)) => {}
            Ok(None) => panic!("no error"),
            Err(e) => return e.to_string(),
        }
    }
}

#[test]
fn single_end_reads_have_mate_one_normalised_names_and_phred_qualities() {
    let d = tempfile::tempdir().unwrap();
    let p = fq(
        d.path(),
        "a.fq",
        "@x/2 comment here\nACGT\n+ignored\n!5I~\n@y\nGG\n+\n\u{1}\u{1}\n",
    );
    let mut src = crate::fastq::FastqSource::open(&[p]).unwrap();
    assert!(!src.paired());
    let (n, s, q, m) = src.next_read().unwrap().unwrap();
    assert_eq!((n.as_str(), s.as_slice(), m), ("x", b"ACGT".as_slice(), 1));
    // Phred+33: '!' = 0, '5' = 20, 'I' = 40, '~' = 93.
    assert_eq!(q, [0, 20, 40, 93]);
    let (n, _, q, _) = src.next_read().unwrap().unwrap();
    // A byte below 33 saturates at 0 instead of wrapping.
    assert_eq!((n.as_str(), q), ("y", vec![0, 0]));
    assert!(src.next_read().unwrap().is_none());
    assert!(src.next_read().unwrap().is_none(), "EOF stays EOF");
}

#[test]
fn an_empty_fastq_yields_no_reads_and_a_paired_source_says_so() {
    let d = tempfile::tempdir().unwrap();
    let a = fq(d.path(), "a.fq", "");
    let b = fq(d.path(), "b.fq", "");
    let mut src = crate::fastq::FastqSource::open(&[a, b]).unwrap();
    assert!(src.paired());
    assert!(src.next_read().unwrap().is_none());
}

#[test]
fn zero_or_three_fastq_files_are_refused() {
    let d = tempfile::tempdir().unwrap();
    let a = fq(d.path(), "a.fq", "");
    for files in [vec![], vec![a.clone(), a.clone(), a.clone()]] {
        let e = match crate::fastq::FastqSource::open(&files) {
            Err(e) => e.to_string(),
            Ok(_) => panic!("accepted {} files", files.len()),
        };
        assert!(e.contains("--fastq takes one file"), "{e}");
    }
}

#[test]
fn a_missing_fastq_names_the_flag_and_path() {
    let d = tempfile::tempdir().unwrap();
    let e = match crate::fastq::FastqSource::open(&[d.path().join("none.fq")]) {
        Err(e) => format!("{e:#}"),
        Ok(_) => panic!("opened a missing file"),
    };
    assert!(e.contains("--fastq") && e.contains("none.fq"), "{e}");
}

#[test]
fn a_record_that_does_not_start_with_at_is_refused_with_its_number() {
    let d = tempfile::tempdir().unwrap();
    let p = fq(d.path(), "a.fq", "@a\nAC\n+\nII\n>b\nAC\n+\nII\n");
    let e = next_err(&[p]);
    assert!(
        e.contains("record 2") && e.contains("expected a header line starting with '@'"),
        "{e}"
    );
}

#[test]
fn truncated_records_name_the_missing_line() {
    let d = tempfile::tempdir().unwrap();
    for (text, what) in [
        ("@a\n", "sequence"),
        ("@a\nAC\n", "separator"),
        ("@a\nAC\n+\n", "quality"),
    ] {
        let p = fq(d.path(), "t.fq", text);
        let e = next_err(&[p]);
        assert!(
            e.contains(&format!("truncated ({what} line missing)")),
            "{text:?}: {e}"
        );
        assert!(e.contains("record 1"), "{e}");
    }
}

#[test]
fn a_separator_without_plus_and_a_quality_of_the_wrong_length_are_refused() {
    let d = tempfile::tempdir().unwrap();
    let p = fq(d.path(), "s.fq", "@a\nACGT\nIIII\nIIII\n");
    assert!(next_err(&[p]).contains("expected '+' separator"));
    let p = fq(d.path(), "q.fq", "@a\nACGT\n+\nIII\n");
    let e = next_err(&[p]);
    assert!(e.contains("quality length 3 != sequence length 4"), "{e}");
}

#[test]
fn paired_files_with_an_extra_r2_record_are_not_a_pair() {
    let d = tempfile::tempdir().unwrap();
    let r1 = fq(d.path(), "r1.fq", "@a/1\nAC\n+\nII\n");
    let r2 = fq(d.path(), "r2.fq", "@a/2\nGT\n+\nII\n@b/2\nGT\n+\nII\n");
    let e = next_err(&[r1, r2]);
    assert!(
        e.contains("r2.fq has more records than") && e.contains("r1.fq"),
        "{e}"
    );
}

#[test]
fn a_short_r2_and_mismatched_names_are_errors_with_the_record_number() {
    let d = tempfile::tempdir().unwrap();
    let r1 = fq(d.path(), "r1.fq", "@a/1\nAC\n+\nII\n@b/1\nAC\n+\nII\n");
    let short = fq(d.path(), "short.fq", "@a/2\nGT\n+\nII\n");
    let e = next_err(&[r1.clone(), short]);
    assert!(
        e.contains("short.fq ended at record 1") && e.contains("not an R1/R2 pair"),
        "{e}"
    );
    let wrong = fq(d.path(), "wrong.fq", "@a/2\nGT\n+\nII\n@c/2\nGT\n+\nII\n");
    let e = next_err(&[r1, wrong]);
    assert!(
        e.contains("record 2") && e.contains("\"b\"") && e.contains("\"c\""),
        "{e}"
    );
}

#[test]
fn a_bgzipped_fastq_reads_like_plain_text_and_a_cut_one_is_refused() {
    let d = tempfile::tempdir().unwrap();
    let gz = d.path().join("a.fq.gz");
    let mut w = rust_htslib::bgzf::Writer::from_path(&gz).unwrap();
    w.write_all(b"@a/1\nACGT\n+\nIIII\n").unwrap();
    drop(w);
    let mut src = crate::fastq::FastqSource::open(std::slice::from_ref(&gz)).unwrap();
    let (n, s, _, _) = src.next_read().unwrap().unwrap();
    assert_eq!((n.as_str(), s.as_slice()), ("a", b"ACGT".as_slice()));
    let bytes = std::fs::read(&gz).unwrap();
    let cut = d.path().join("cut.fq.gz");
    std::fs::write(&cut, &bytes[..bytes.len() - 28]).unwrap();
    let e = match crate::fastq::FastqSource::open(&[cut]) {
        Err(e) => e.to_string(),
        Ok(_) => panic!("opened a truncated bgzf"),
    };
    assert!(e.contains("--fastq") && e.contains("truncated"), "{e}");
}

// ---------------------------------------------------------------------------------------------
// read_policy

use crate::read_policy::{self, DuplicatePrimaries, ReadPolicy};

#[test]
fn the_flag_masks_are_the_documented_bits() {
    assert_eq!(read_policy::ALIGNER_COPY, 0x900);
    assert_eq!(read_policy::DUPLICATE, 0x400);
    assert_eq!(read_policy::NOT_A_CALLING_READ, 0xF00);
}

#[test]
fn qc_fail_records_are_never_calling_reads_under_either_policy() {
    for keep in [false, true] {
        let p = ReadPolicy {
            keep_duplicate_flagged: keep,
        };
        assert!(!p.is_calling_read(0x200));
        assert!(!p.is_calling_read(0x200 | 0x400));
        assert!(p.is_calling_read(0x1 | 0x2 | 0x40 | 0x10));
    }
}

#[test]
fn mate_of_gives_zero_for_unpaired_and_for_paired_without_a_mate_flag() {
    assert_eq!(read_policy::mate_of(0), 0);
    assert_eq!(
        read_policy::mate_of(0x40),
        0,
        "0x40 without 0x1 is unpaired"
    );
    assert_eq!(read_policy::mate_of(0x80), 0);
    assert_eq!(
        read_policy::mate_of(0x1),
        0,
        "paired with neither READ1 nor READ2"
    );
    assert_eq!(
        read_policy::mate_of(0x1 | 0x40 | 0x80),
        1,
        "READ1 wins when both are set"
    );
    assert_eq!(read_policy::mate_of(0x1 | 0x80), 2);
}

#[test]
fn as_sequenced_reverse_complements_only_reverse_stored_records() {
    assert!(read_policy::stored_reversed(0x10));
    assert!(!read_policy::stored_reversed(0x1 | 0x20));
    assert_eq!(read_policy::as_sequenced(b"AACG", 0), b"AACG");
    assert_eq!(read_policy::as_sequenced(b"AACG", 0x10), b"CGTT");
    assert_eq!(read_policy::as_sequenced(b"", 0x10), b"");
}

#[test]
fn duplicate_primary_messages_name_the_mate_and_pluralise_the_extra_count() {
    let mut d = DuplicatePrimaries::default();
    d.note(b"q", 2, 2);
    let e = d.check(false, "in pass 2").unwrap_err().to_string();
    assert!(e.contains("`q` has 2 primary records for read 2"), "{e}");
    assert!(
        e.contains("found in pass 2; 1 such extra record so far"),
        "{e}"
    );
    assert!(e.contains("--allow-duplicate-primary-records"), "{e}");
    d.note(b"r", 0, 3);
    let e = d.check(false, "in pass 2").unwrap_err().to_string();
    // Read-name order: `q` precedes `r`; three extra records in all.
    assert!(
        e.contains("`q`") && e.contains("3 such extra records so far"),
        "{e}"
    );
    let mut u = DuplicatePrimaries::default();
    u.note(b"u", 0, 2);
    assert!(u
        .check(false, "x")
        .unwrap_err()
        .to_string()
        .contains("for an unpaired read"));
}

#[test]
fn duplicate_primary_counting_ignores_single_records_and_keeps_the_larger_count() {
    let mut d = DuplicatePrimaries::default();
    d.note(b"a", 1, 0);
    d.note(b"a", 1, 1);
    assert_eq!(d.n_records(), 0);
    d.note(b"a", 1, 4);
    d.note(b"a", 1, 2);
    assert_eq!(d.n_records(), 3);
    // Same name, other mate: a separate key.
    d.note(b"a", 2, 2);
    assert_eq!(d.n_records(), 4);
    d.check(true, "anywhere").unwrap();
}

// ---------------------------------------------------------------------------------------------
// bam_header

#[test]
fn the_unaligned_header_is_one_hd_line_saying_unsorted() {
    let h = crate::bam_header::unaligned();
    assert_eq!(h.to_bytes(), b"@HD\tVN:1.6\tSO:unsorted".to_vec());
}

#[test]
fn the_run_pg_record_carries_this_processs_command_line() {
    let mut h = crate::bam_header::unaligned();
    crate::bam_header::push_run_pg(&mut h);
    let text = String::from_utf8(h.to_bytes()).unwrap();
    let pg = text.lines().find(|l| l.starts_with("@PG")).unwrap();
    let cl = crate::bam_header::format_command_line(
        std::env::args_os().map(|a| a.to_string_lossy().into_owned()),
    );
    assert_eq!(crate::bam_header::command_line(), cl);
    assert!(pg.starts_with("@PG\tID:kintsugi\tPN:kintsugi\tVN:"), "{pg}");
    assert!(pg.ends_with(&format!("\tCL:{cl}")), "{pg}");
}

#[test]
fn a_cycle_of_pp_links_chains_to_the_last_pg_line() {
    let text = b"@HD\tVN:1.6\n@PG\tID:a\tPP:b\n@PG\tID:b\tPP:a\n";
    let rec = crate::bam_header::pg_record(text, "cmd");
    let mut h = bam::Header::new();
    h.push_record(&rec);
    let out = String::from_utf8(h.to_bytes()).unwrap();
    assert!(out.contains("ID:kintsugi") && out.contains("PP:b"), "{out}");
}

#[test]
fn pg_lines_without_an_id_are_ignored() {
    let text = b"@PG\tPN:noid\n@PG\tID:real\tPN:real\n";
    let rec = crate::bam_header::pg_record(text, "cmd");
    let mut h = bam::Header::new();
    h.push_record(&rec);
    let out = String::from_utf8(h.to_bytes()).unwrap();
    assert!(out.contains("PP:real"), "{out}");
}

#[test]
fn the_coordinate_sorted_header_drops_so_go_and_ss_and_keeps_other_fields() {
    let t = "@HD\tVN:1.6\tSO:unsorted\tSS:unsorted:x\n@SQ\tSN:chr1\tLN:9\n";
    let h = crate::bam_header::from_template_coordinate_sorted(&bam::HeaderView::from_bytes(
        t.as_bytes(),
    ));
    assert_eq!(
        String::from_utf8(h.to_bytes()).unwrap().trim_end(),
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:9"
    );
}

// ---------------------------------------------------------------------------------------------
// mem

#[cfg(target_os = "linux")]
#[test]
fn resident_memory_tracks_a_touched_allocation_and_peak_is_never_below_current() {
    let block = vec![1u8; 96 << 20];
    // Every byte of the block is written, so it is resident while it is held.
    assert!(block.iter().all(|&b| b == 1));
    let current = crate::mem::current_rss_mb().unwrap();
    assert!(current >= 96, "current {current} MiB with 96 MiB held");
    assert!(crate::mem::peak_rss_mb().unwrap() >= current);
    assert!(crate::mem::current_rss_mb_or_zero() >= 96);
    crate::mem::log_peak();
    drop(block);
}
