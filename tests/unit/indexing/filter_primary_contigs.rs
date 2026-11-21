//! Unit tests for `src/filter_primary_contigs.rs`: the command's argument handling and the
//! error messages, gzip in and out, line endings and the `.fai` it writes.

use std::io::{Read, Write};
use std::path::{Path, PathBuf};

use flate2::write::GzEncoder;

use crate::cli::FilterPrimaryContigsArgs;
use crate::filter_primary_contigs::{
    filter_annotation, filter_fasta, is_primary_contig, run, FASTA_LINE_BASES,
};

fn args(
    fasta: Option<(&Path, &Path)>,
    annotation: Option<(&Path, &Path)>,
) -> FilterPrimaryContigsArgs {
    FilterPrimaryContigsArgs {
        fasta: fasta.map(|f| f.0.to_path_buf()),
        out_fasta: fasta.map(|f| f.1.to_path_buf()),
        annotation: annotation.map(|a| a.0.to_path_buf()),
        out_annotation: annotation.map(|a| a.1.to_path_buf()),
    }
}

fn gz_bytes(text: &str) -> Vec<u8> {
    let mut e = GzEncoder::new(Vec::new(), flate2::Compression::default());
    e.write_all(text.as_bytes()).unwrap();
    e.finish().unwrap()
}

fn read_maybe_gz(path: &Path) -> String {
    let bytes = std::fs::read(path).unwrap();
    if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut s = String::new();
        flate2::read::MultiGzDecoder::new(&bytes[..])
            .read_to_string(&mut s)
            .unwrap();
        s
    } else {
        String::from_utf8(bytes).unwrap()
    }
}

fn path(dir: &tempfile::TempDir, name: &str) -> PathBuf {
    dir.path().join(name)
}

#[test]
fn the_line_width_is_sixty_bases() {
    assert_eq!(FASTA_LINE_BASES, 60);
}

#[test]
fn a_leading_zero_or_sign_is_not_a_chromosome_number() {
    for n in [
        "chr023", "chr+2", "-1", "chr 1", "chr1.1", "chrXY", "chrMt", "mt",
    ] {
        assert!(!is_primary_contig(n), "{n}");
    }
    for n in ["chr10", "10", "chrMT", "MT"] {
        assert!(is_primary_contig(n), "{n}");
    }
}

#[test]
fn a_run_with_no_input_names_the_options() {
    let e = run(&args(None, None)).unwrap_err().to_string();
    assert!(e.contains("nothing to do") && e.contains("--fasta"), "{e}");
}

#[test]
fn a_run_with_only_an_annotation_writes_only_the_annotation() {
    let dir = tempfile::tempdir().unwrap();
    let src = path(&dir, "a.gtf");
    let dst = path(&dir, "out.gtf");
    std::fs::write(
        &src,
        "chr1\ts\tgene\t1\t10\t.\t+\t.\tgene_name \"G1\";\nchrUn_x\ts\tgene\t1\t10\t.\t+\t.\tgene_name \"G2\";\n",
    )
    .unwrap();
    run(&args(None, Some((&src, &dst)))).unwrap();
    assert_eq!(
        std::fs::read_to_string(&dst).unwrap(),
        "chr1\ts\tgene\t1\t10\t.\t+\t.\tgene_name \"G1\";\n"
    );
    assert!(!path(&dir, "out.gtf.fai").exists());
}

#[test]
fn a_run_with_only_a_fasta_writes_the_fasta_and_its_index() {
    let dir = tempfile::tempdir().unwrap();
    let src = path(&dir, "in.fa");
    let dst = path(&dir, "out.fa");
    std::fs::write(&src, ">chr2\nACGTACGT\n>chrUn_1\nTTTT\n").unwrap();
    run(&args(Some((&src, &dst)), None)).unwrap();
    assert_eq!(std::fs::read_to_string(&dst).unwrap(), ">chr2\nACGTACGT\n");
    assert_eq!(
        std::fs::read_to_string(path(&dir, "out.fa.fai")).unwrap(),
        "chr2\t8\t6\t8\t9\n"
    );
}

#[test]
fn a_run_with_both_inputs_filters_both() {
    let dir = tempfile::tempdir().unwrap();
    let (fa, fa_out) = (path(&dir, "in.fa"), path(&dir, "out.fa"));
    let (gtf, gtf_out) = (path(&dir, "a.gtf"), path(&dir, "o.gtf"));
    std::fs::write(&fa, ">chr1\nACGT\n>alt\nGGGG\n").unwrap();
    std::fs::write(&gtf, "chr1\ts\tgene\t1\t4\t.\t+\t.\tgene_name \"G\";\nalt\ts\tgene\t1\t4\t.\t+\t.\tgene_name \"G\";\n").unwrap();
    run(&args(Some((&fa, &fa_out)), Some((&gtf, &gtf_out)))).unwrap();
    assert_eq!(std::fs::read_to_string(&fa_out).unwrap(), ">chr1\nACGT\n");
    assert_eq!(
        std::fs::read_to_string(&gtf_out).unwrap().lines().count(),
        1
    );
}

#[test]
fn a_plain_annotation_can_be_written_gzipped_and_a_gzipped_one_plain() {
    let dir = tempfile::tempdir().unwrap();
    let body = "#header\nchr1\ts\tgene\t1\t10\t.\t+\t.\tgene_name \"G1\";\nchr1_random\ts\tgene\t1\t10\t.\t+\t.\tgene_name \"G2\";\n";
    let kept = "#header\nchr1\ts\tgene\t1\t10\t.\t+\t.\tgene_name \"G1\";\n";
    // Plain in, gzip out: the name ends in .gz, so the output is a gzip stream.
    let plain = path(&dir, "a.gtf");
    std::fs::write(&plain, body).unwrap();
    let gz_out = path(&dir, "o.gtf.gz");
    filter_annotation(&plain, &gz_out).unwrap();
    assert!(std::fs::read(&gz_out).unwrap().starts_with(&[0x1f, 0x8b]));
    assert_eq!(read_maybe_gz(&gz_out), kept);
    // Gzip in, plain out.
    let gz_in = path(&dir, "b.gtf.gz");
    std::fs::write(&gz_in, gz_bytes(body)).unwrap();
    let plain_out = path(&dir, "p.gtf");
    filter_annotation(&gz_in, &plain_out).unwrap();
    assert!(!std::fs::read(&plain_out)
        .unwrap()
        .starts_with(&[0x1f, 0x8b]));
    assert_eq!(read_maybe_gz(&plain_out), kept);
}

#[test]
fn annotation_blank_lines_and_headers_are_kept_and_short_rows_are_dropped() {
    let dir = tempfile::tempdir().unwrap();
    let src = path(&dir, "a.gtf");
    // A GTF row with fewer than nine columns is skipped by the builder, so it is dropped here.
    std::fs::write(
        &src,
        "#h1\n\nchr1\ts\tgene\t1\t10\t.\t+\t.\tgene_name \"G1\";\nchr1\ts\tgene\t1\t10\n#h2\n",
    )
    .unwrap();
    let dst = path(&dir, "o.gtf");
    filter_annotation(&src, &dst).unwrap();
    assert_eq!(
        std::fs::read_to_string(&dst).unwrap(),
        "#h1\n\nchr1\ts\tgene\t1\t10\t.\t+\t.\tgene_name \"G1\";\n#h2\n"
    );
}

#[test]
fn annotation_crlf_rows_are_filtered_and_copied_unchanged() {
    let dir = tempfile::tempdir().unwrap();
    let src = path(&dir, "t.txt");
    std::fs::write(
        &src,
        "GENEA\tNM_1\tchr1\t+\t5\t50\r\nGENEB\tNM_2\tchrUn_x\t+\t5\t50\r\n",
    )
    .unwrap();
    let dst = path(&dir, "o.txt");
    filter_annotation(&src, &dst).unwrap();
    assert_eq!(
        std::fs::read_to_string(&dst).unwrap(),
        "GENEA\tNM_1\tchr1\t+\t5\t50\r\n"
    );
}

#[test]
fn annotation_without_a_final_newline_keeps_its_last_row() {
    let dir = tempfile::tempdir().unwrap();
    let src = path(&dir, "t.txt");
    std::fs::write(&src, "GENEA\tNM_1\tchr1\t+\t5\t50").unwrap();
    let dst = path(&dir, "o.txt");
    filter_annotation(&src, &dst).unwrap();
    assert_eq!(
        std::fs::read_to_string(&dst).unwrap(),
        "GENEA\tNM_1\tchr1\t+\t5\t50"
    );
}

#[test]
fn an_annotation_output_name_in_the_other_format_is_refused_in_both_directions() {
    let dir = tempfile::tempdir().unwrap();
    let gtf = path(&dir, "a.gtf");
    let txt = path(&dir, "a.txt");
    std::fs::write(&gtf, "chr1\ts\tgene\t1\t10\t.\t+\t.\tgene_name \"G\";\n").unwrap();
    std::fs::write(&txt, "GENEA\tNM_1\tchr1\t+\t5\t50\n").unwrap();
    let e = filter_annotation(&gtf, &path(&dir, "o.txt"))
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("a genePred table") && e.contains("is GTF"),
        "{e}"
    );
    let e = filter_annotation(&txt, &path(&dir, "o.gtf"))
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("would be read as GTF") && e.contains("a genePred table"),
        "{e}"
    );
}

#[test]
fn a_missing_annotation_is_refused_by_name_and_leaves_no_output() {
    let dir = tempfile::tempdir().unwrap();
    let dst = path(&dir, "o.gtf");
    let e = format!(
        "{:#}",
        filter_annotation(&path(&dir, "absent.gtf"), &dst).unwrap_err()
    );
    assert!(e.contains("absent.gtf"), "{e}");
    assert!(!dst.exists());
}

#[test]
fn a_fasta_header_without_a_name_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let src = path(&dir, "in.fa");
    let dst = path(&dir, "out.fa");
    std::fs::write(&src, ">chr1\nACGT\n>\nACGT\n").unwrap();
    let e = filter_fasta(&src, &dst).unwrap_err().to_string();
    assert!(e.contains("header has no name"), "{e}");
    assert!(!dst.exists());
}

#[test]
fn a_gz_output_name_for_the_fasta_is_refused_before_anything_is_written() {
    let dir = tempfile::tempdir().unwrap();
    let src = path(&dir, "in.fa");
    std::fs::write(&src, ">chr1\nACGT\n").unwrap();
    let dst = path(&dir, "out.fa.GZ");
    let e = filter_fasta(&src, &dst).unwrap_err().to_string();
    assert!(
        e.contains("ends in .gz") && e.contains("uncompressed"),
        "{e}"
    );
    assert!(!dst.exists());
}

#[test]
fn fasta_error_messages_name_the_cause() {
    let dir = tempfile::tempdir().unwrap();
    let dst = path(&dir, "out.fa");
    for (body, fragment) in [
        (">chr1\n>chr2\nACGT\n", "has no bases"),
        (">chr1\nACGT\n>chr1\nACGT\n", "appears twice"),
        (">chrUn_x\nACGT\n", "no primary contig"),
        (
            "ACGT\n>chr1\nACGT\n",
            "sequence before the first FASTA header",
        ),
        ("", "no primary contig"),
    ] {
        let src = path(&dir, "in.fa");
        std::fs::write(&src, body).unwrap();
        let e = filter_fasta(&src, &dst).unwrap_err().to_string();
        assert!(e.contains(fragment), "{body:?}: {e}");
    }
}

#[test]
fn a_gzipped_fasta_with_crlf_lines_is_rewrapped_and_indexed() {
    let dir = tempfile::tempdir().unwrap();
    let src = path(&dir, "in.fa.gz");
    let bases = "ACGT".repeat(20); // 80 bases
    std::fs::write(
        &src,
        gz_bytes(&format!(
            ">chrX desc\r\n{}\r\n{}\r\n>chrUn_1\r\nGGGG\r\n",
            &bases[..30],
            &bases[30..]
        )),
    )
    .unwrap();
    let dst = path(&dir, "out.fa");
    filter_fasta(&src, &dst).unwrap();
    assert_eq!(
        std::fs::read_to_string(&dst).unwrap(),
        format!(">chrX\n{}\n{}\n", &bases[..60], &bases[60..])
    );
    // 6 bytes of header, then 80 bases at 60 per line.
    assert_eq!(
        std::fs::read_to_string(path(&dir, "out.fa.fai")).unwrap(),
        "chrX\t80\t6\t60\t61\n"
    );
}

#[test]
fn a_contig_of_exactly_one_line_has_no_trailing_partial_line() {
    let dir = tempfile::tempdir().unwrap();
    let src = path(&dir, "in.fa");
    let exact = "ACGT".repeat(15); // 60 bases
    std::fs::write(&src, format!(">chr1\n{exact}\n>chr2\n{exact}A\n")).unwrap();
    let dst = path(&dir, "out.fa");
    filter_fasta(&src, &dst).unwrap();
    assert_eq!(
        std::fs::read_to_string(&dst).unwrap(),
        format!(">chr1\n{exact}\n>chr2\n{exact}\nA\n")
    );
    // chr1: header 6 bytes, 60 bases + newline; chr2 starts at 6 + 61 + 6 = 73.
    assert_eq!(
        std::fs::read_to_string(path(&dir, "out.fa.fai")).unwrap(),
        "chr1\t60\t6\t60\t61\nchr2\t61\t73\t60\t61\n"
    );
}

#[test]
fn blank_lines_inside_a_fasta_contig_are_not_sequence() {
    let dir = tempfile::tempdir().unwrap();
    let src = path(&dir, "in.fa");
    std::fs::write(&src, ">chr1\nAC\n\nGT\n\n").unwrap();
    let dst = path(&dir, "out.fa");
    filter_fasta(&src, &dst).unwrap();
    assert_eq!(std::fs::read_to_string(&dst).unwrap(), ">chr1\nACGT\n");
}
