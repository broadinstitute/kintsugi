//! Tests for `src/out_file.rs`: complete-or-absent outputs, staging paths and the BGZF checks.

use std::io::Write;
use std::path::Path;

use crate::out_file::{
    close_bam, ends_with_bgzf_eof, write_atomic, write_bgzf_vcf_indexed, OutFile, OutPath,
    ToFileOrStdout,
};

/// The 28-byte empty BGZF block of SAM spec section 4.1.2, written out here from the spec.
const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

fn names_in(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

#[test]
fn to_file_or_stdout_with_a_path_writes_the_file_only_on_commit() {
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("report.txt");
    let mut w = ToFileOrStdout::create(Some(&dest)).unwrap();
    w.write_all(b"line one\n").unwrap();
    w.write_all(b"line two\n").unwrap();
    w.flush().unwrap();
    assert!(!dest.exists());
    w.commit().unwrap();
    assert_eq!(std::fs::read(&dest).unwrap(), b"line one\nline two\n");
    assert_eq!(names_in(dir.path()), vec!["report.txt"]);
}

#[test]
fn to_file_or_stdout_write_returns_the_count_for_a_file() {
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("r.txt");
    let mut w = ToFileOrStdout::create(Some(&dest)).unwrap();
    assert_eq!(w.write(b"abc").unwrap(), 3);
    w.commit().unwrap();
    assert_eq!(std::fs::read(&dest).unwrap(), b"abc");
}

#[test]
fn to_file_or_stdout_without_a_path_writes_and_flushes_stdout() {
    let mut w = ToFileOrStdout::create(None).unwrap();
    assert!(matches!(w, ToFileOrStdout::Stdout(_)));
    assert_eq!(w.write(b"").unwrap(), 0);
    w.flush().unwrap();
    w.commit().unwrap();
}

#[test]
fn to_file_or_stdout_with_a_missing_directory_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("no_such_dir").join("r.txt");
    let e = ToFileOrStdout::create(Some(&dest)).err().unwrap();
    assert!(
        format!("{e:#}").contains("cannot create a temporary file"),
        "{e:#}"
    );
}

#[test]
fn write_atomic_replaces_an_existing_file_whole() {
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("o.txt");
    std::fs::write(&dest, "old content that is longer").unwrap();
    write_atomic(&dest, "new").unwrap();
    assert_eq!(std::fs::read_to_string(&dest).unwrap(), "new");
    assert_eq!(names_in(dir.path()), vec!["o.txt"]);
}

#[test]
fn out_file_staging_file_is_named_after_the_destination_in_its_directory() {
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("calls.tsv");
    let mut w = OutFile::create(&dest).unwrap();
    w.write_all(b"x").unwrap();
    w.flush().unwrap();
    let names = names_in(dir.path());
    assert_eq!(names.len(), 1, "{names:?}");
    assert!(
        names[0].starts_with(".calls.tsv.") && names[0].ends_with(".tmp"),
        "{names:?}"
    );
}

#[cfg(unix)]
#[test]
fn a_committed_out_file_has_the_mode_file_create_gives() {
    use std::os::unix::fs::PermissionsExt;
    let dir = tempfile::tempdir().unwrap();
    let plain = dir.path().join("plain");
    std::fs::File::create(&plain).unwrap();
    let want = std::fs::metadata(&plain).unwrap().permissions().mode() & 0o777;
    let dest = dir.path().join("out");
    write_atomic(&dest, "x").unwrap();
    assert_eq!(
        std::fs::metadata(&dest).unwrap().permissions().mode() & 0o777,
        want
    );
}

#[test]
fn ends_with_bgzf_eof_needs_the_whole_28_byte_block_at_the_end() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("f");
    std::fs::write(&p, &EOF_BLOCK[..27]).unwrap();
    assert!(!ends_with_bgzf_eof(&p).unwrap());
    std::fs::write(&p, EOF_BLOCK).unwrap();
    assert!(ends_with_bgzf_eof(&p).unwrap());
    let mut longer = b"payload".to_vec();
    longer.extend_from_slice(&EOF_BLOCK);
    std::fs::write(&p, &longer).unwrap();
    assert!(ends_with_bgzf_eof(&p).unwrap());
    let mut altered = EOF_BLOCK;
    altered[27] = 1;
    std::fs::write(&p, altered).unwrap();
    assert!(!ends_with_bgzf_eof(&p).unwrap());
    let mut trailing = EOF_BLOCK.to_vec();
    trailing.push(0);
    std::fs::write(&p, &trailing).unwrap();
    assert!(!ends_with_bgzf_eof(&p).unwrap());
}

#[test]
fn ends_with_bgzf_eof_of_a_missing_file_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    assert!(ends_with_bgzf_eof(&dir.path().join("gone")).is_err());
}

#[test]
fn close_bam_refuses_a_file_that_ends_without_the_eof_block() {
    use rust_htslib::bam;
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("x.bam");
    let writer = bam::Writer::from_path(&path, &bam::Header::new(), bam::Format::Bam).unwrap();
    // Swap the file at the path for one without the end block; the writer closes the old inode.
    std::fs::remove_file(&path).unwrap();
    std::fs::write(&path, b"truncated").unwrap();
    let e = close_bam(writer, &path, "evidence BAM")
        .unwrap_err()
        .to_string();
    assert!(e.contains("evidence BAM"), "{e}");
    assert!(e.contains("incomplete (no BGZF end-of-file block)"), "{e}");
}

#[test]
fn close_bam_reports_a_file_that_is_gone() {
    use rust_htslib::bam;
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("x.bam");
    let writer = bam::Writer::from_path(&path, &bam::Header::new(), bam::Format::Bam).unwrap();
    std::fs::remove_file(&path).unwrap();
    let e = close_bam(writer, &path, "output BAM").unwrap_err();
    assert!(format!("{e:#}").contains("output BAM"), "{e:#}");
    assert!(format!("{e:#}").contains("was not written"), "{e:#}");
}

#[test]
fn out_path_for_a_missing_directory_names_the_staging_directory() {
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("absent").join("db.duckdb");
    let e = OutPath::create(&dest).err().unwrap();
    assert!(
        format!("{e:#}").contains("cannot create a staging directory"),
        "{e:#}"
    );
}

#[test]
fn out_path_for_a_device_writes_in_place_and_commits_without_checks() {
    let out = OutPath::create(Path::new("/dev/null")).unwrap();
    assert_eq!(out.path(), Path::new("/dev/null"));
    out.commit().unwrap();
    let out = OutPath::create(Path::new("/dev/null")).unwrap();
    out.commit_bam(&[".bai"]).unwrap();
}

#[test]
fn out_path_staging_file_has_the_destinations_name_in_a_hidden_directory_beside_it() {
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("db.duckdb");
    let out = OutPath::create(&dest).unwrap();
    assert_eq!(out.path().file_name(), dest.file_name());
    let staging = out.path().parent().unwrap();
    assert_eq!(staging.parent().unwrap(), dir.path());
    let n = staging.file_name().unwrap().to_string_lossy().into_owned();
    assert!(n.starts_with(".db.duckdb.") && n.ends_with(".tmp"), "{n}");
}

#[test]
fn commit_bam_replaces_a_stale_sidecar_and_leaves_no_staging_directory() {
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("r.bam");
    let old_bai = dir.path().join("r.bam.bai");
    std::fs::write(&dest, b"old bam").unwrap();
    std::fs::write(&old_bai, b"old index").unwrap();
    let out = OutPath::create(&dest).unwrap();
    let mut bam = b"new bam".to_vec();
    bam.extend_from_slice(&EOF_BLOCK);
    std::fs::write(out.path(), &bam).unwrap();
    let mut bai = out.path().as_os_str().to_owned();
    bai.push(".bai");
    std::fs::write(&bai, b"new index").unwrap();
    out.commit_bam(&[".bai"]).unwrap();
    assert_eq!(std::fs::read(&dest).unwrap(), bam);
    assert_eq!(std::fs::read(&old_bai).unwrap(), b"new index");
    assert_eq!(names_in(dir.path()), vec!["r.bam", "r.bam.bai"]);
}

#[test]
fn commit_bam_with_a_missing_staged_file_says_it_was_not_written() {
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("r.bam");
    let out = OutPath::create(&dest).unwrap();
    let e = out.commit_bam(&[]).unwrap_err();
    assert!(format!("{e:#}").contains("was not written"), "{e:#}");
    assert!(!dest.exists());
}

#[test]
fn out_path_commit_of_a_missing_staged_file_leaves_the_previous_destination() {
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("db.duckdb");
    std::fs::write(&dest, b"previous").unwrap();
    let out = OutPath::create(&dest).unwrap();
    let e = out.commit().unwrap_err();
    assert!(format!("{e:#}").contains("was not written"), "{e:#}");
    assert_eq!(std::fs::read(&dest).unwrap(), b"previous");
    assert_eq!(names_in(dir.path()), vec!["db.duckdb"]);
}

const VCF: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n\
##contig=<ID=chr2,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
chr1\t10\t.\tA\tC\t.\t.\t.\nchr1\t20\t.\tG\tT\t.\t.\t.\nchr2\t5\t.\tC\tA\t.\t.\t.\n";

#[test]
fn a_bgzf_vcf_decompresses_to_its_input_with_a_tabix_index() {
    use std::io::Read;
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("calls.vcf.gz");
    write_bgzf_vcf_indexed(&dest, VCF.as_bytes()).unwrap();
    let mut text = String::new();
    rust_htslib::bgzf::Reader::from_path(&dest)
        .unwrap()
        .read_to_string(&mut text)
        .unwrap();
    assert_eq!(text, VCF);
    assert_eq!(
        names_in(dir.path()),
        vec!["calls.vcf.gz", "calls.vcf.gz.tbi"]
    );
    assert!(ends_with_bgzf_eof(&dest).unwrap());
}

#[test]
fn a_bgzf_vcf_to_a_device_is_refused_because_it_cannot_be_indexed() {
    let e = write_bgzf_vcf_indexed(Path::new("/dev/null"), VCF.as_bytes())
        .unwrap_err()
        .to_string();
    assert!(e.contains("is not a regular file"), "{e}");
    assert!(e.contains("tabix index"), "{e}");
}

#[test]
fn an_unsorted_vcf_fails_the_index_and_leaves_no_destination() {
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("calls.vcf.gz");
    let unsorted = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
chr1\t20\t.\tG\tT\t.\t.\t.\nchr1\t10\t.\tA\tC\t.\t.\t.\n";
    let e = write_bgzf_vcf_indexed(&dest, unsorted.as_bytes())
        .unwrap_err()
        .to_string();
    assert!(e.contains("failed to build the tabix index"), "{e}");
    assert!(e.contains("are its records sorted?"), "{e}");
    assert!(names_in(dir.path()).is_empty());
}

#[test]
fn a_new_bgzf_vcf_replaces_an_old_one_and_its_index() {
    use std::io::Read;
    let dir = tempfile::tempdir().unwrap();
    let dest = dir.path().join("calls.vcf.gz");
    std::fs::write(&dest, b"old").unwrap();
    std::fs::write(dir.path().join("calls.vcf.gz.tbi"), b"old index").unwrap();
    write_bgzf_vcf_indexed(&dest, VCF.as_bytes()).unwrap();
    let mut text = String::new();
    rust_htslib::bgzf::Reader::from_path(&dest)
        .unwrap()
        .read_to_string(&mut text)
        .unwrap();
    assert_eq!(text, VCF);
    assert_ne!(
        std::fs::read(dir.path().join("calls.vcf.gz.tbi")).unwrap(),
        b"old index"
    );
}
