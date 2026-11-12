//! Input completeness: refuse a sequencing input whose end-of-file marker is missing.
//!
//! # Why
//!
//! A BAM is a series of BGZF blocks, and htslib's writer ends every block at a record boundary.
//! A file that lost whole trailing blocks — a writer killed or out of disk, a copy or upload that
//! stopped at a block boundary — is therefore a shorter BAM that decodes cleanly: htslib prints
//! `EOF marker is absent` on stderr and returns a clean end of file after the last whole block.
//! Every pass of a run reads the same prefix, so the outputs agree with each other and look whole
//! while the molecules in the lost blocks are simply not there: calls vanish, the support of the
//! rest is under-reported, and the run exits 0.
//!
//! The format already carries the answer. A complete BGZF file ends with a fixed 28-byte empty
//! block (SAM spec §4.1.2), and a complete CRAM (2.1 and later) with a fixed end-of-file container.
//! Their absence is the observable trace of truncation, the same test [`crate::out_file`] applies
//! to the BAMs kintsugi writes itself. It is checked here once, at command start, before any pass
//! or output is opened: every later reader of the file reads the same bytes.
//!
//! # What it cannot see
//!
//! Formats with no end-of-file marker — SAM, plain text FASTQ, plain (non-BGZF) gzip, CRAM 1.x and
//! 2.0 — pass unchecked; a plain gzip member's own CRC catches a cut inside a member, but nothing
//! catches a multi-member file that lost whole members. A path that is not a regular file (a FIFO,
//! `/dev/stdin`) cannot be read from the end without consuming it and is not checked; a warning
//! says so.
//!
//! # CRAM, as htslib checks it
//!
//! The container is chosen and compared as htslib's `cram_check_EOF` does: CRAM 2.1 against its
//! 30-byte container, every later version against the 38-byte 3.x one, and byte 8 under the mask
//! `0x0f` (early writers set its high bits; htslib reads such a file as complete, so it is not
//! refused here either).

use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

use anyhow::{bail, Context, Result};

/// The CRAM 3.x end-of-file container (CRAM spec §9), as htslib writes it for 3.0 and 3.1.
const CRAM3_EOF: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

/// The CRAM 2.1 end-of-file container (no CRC fields before 3.0).
const CRAM21_EOF: [u8; 30] = [
    0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
];

/// What the leading bytes say the file is, as far as completeness goes.
#[derive(Debug, PartialEq, Eq)]
enum Container {
    /// gzip with the `BC` extra subfield: BAM, or a bgzipped FASTQ.
    Bgzf,
    /// CRAM, with its major and minor version.
    Cram(u8, u8),
    /// Anything without an end-of-file marker to look for.
    Unmarked,
}

fn sniff(head: &[u8]) -> Container {
    if head.len() >= 6 && &head[..4] == b"CRAM" {
        return Container::Cram(head[4], head[5]);
    }
    // gzip magic, deflate, FEXTRA set; XLEN at 10..12, then the first subfield's identifier. BGZF
    // puts `BC` first (SAM spec §4.1), so checking the first subfield is the spec's own test.
    if head.len() >= 16
        && head[0] == 0x1f
        && head[1] == 0x8b
        && head[2] == 0x08
        && head[3] & 0x04 != 0
        && u16::from_le_bytes([head[10], head[11]]) >= 6
        && head[12] == b'B'
        && head[13] == b'C'
    {
        return Container::Bgzf;
    }
    Container::Unmarked
}

/// Does the file end with the CRAM end-of-file container `template`? Byte 8 is compared under
/// the mask `0x0f`, as htslib's `cram_check_EOF` compares it: early writers encoded it with the
/// high bits set, and htslib reads those files as complete.
fn ends_with_cram_eof(f: &mut File, len: u64, template: &[u8]) -> Result<bool> {
    if len < template.len() as u64 {
        return Ok(false);
    }
    let mut buf = vec![0u8; template.len()];
    f.seek(SeekFrom::End(-(template.len() as i64)))?;
    f.read_exact(&mut buf)?;
    buf[8] &= 0x0f;
    Ok(buf == template)
}

/// Refuse `path` (described as `what`, e.g. `--bam`) when it is BGZF or CRAM and lacks the
/// end-of-file marker its format defines. Formats without one pass; see the module docs.
pub(crate) fn require_complete(path: &Path, what: &str) -> Result<()> {
    let meta = std::fs::metadata(path).with_context(|| format!("{what} {}", path.display()))?;
    if !meta.file_type().is_file() {
        tracing::warn!(
            "{what} {} is not a regular file (a pipe, device or directory): its end cannot be read \
             without consuming it, so it is not checked for truncation",
            path.display()
        );
        return Ok(());
    }
    let mut f = File::open(path).with_context(|| format!("{what} {}", path.display()))?;
    let mut head = [0u8; 16];
    let n = f.read(&mut head)?;
    let kind = sniff(&head[..n]);
    let complete = match &kind {
        Container::Bgzf => crate::out_file::ends_with_bgzf_eof(path)?,
        // htslib's template choice: 2.1 has its own container, every later version the 3.x one.
        Container::Cram(2, 1) => ends_with_cram_eof(&mut f, meta.len(), &CRAM21_EOF)?,
        Container::Cram(major, _) if *major >= 3 => {
            ends_with_cram_eof(&mut f, meta.len(), &CRAM3_EOF)?
        }
        Container::Cram(major, minor) => {
            tracing::warn!(
                "{what} {} is CRAM {major}.{minor}, whose end-of-file marker this build does not \
                 check; its completeness is not verified",
                path.display()
            );
            true
        }
        Container::Unmarked => true,
    };
    if !complete {
        bail!(
            "{what} {} is truncated: it has no {} end-of-file marker, so it ends part-way through \
             (a failed write or an interrupted copy). Reading it would silently drop every record \
             after the cut; re-copy or regenerate the file.",
            path.display(),
            if kind == Container::Bgzf {
                "BGZF"
            } else {
                "CRAM"
            }
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn write(dir: &Path, name: &str, bytes: &[u8]) -> std::path::PathBuf {
        let p = dir.join(name);
        std::fs::File::create(&p).unwrap().write_all(bytes).unwrap();
        p
    }

    /// A BGZF file of two blocks: one data block (empty payload is fine for the check) then the
    /// end-of-file block. Built from the EOF block itself, which is a valid BGZF block.
    fn bgzf_eof() -> Vec<u8> {
        vec![
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ]
    }

    #[test]
    fn a_bgzf_file_with_its_eof_block_passes_and_without_it_is_refused() {
        let d = tempfile::tempdir().unwrap();
        let whole: Vec<u8> = [bgzf_eof(), bgzf_eof()].concat();
        let ok = write(d.path(), "ok.bam", &whole);
        require_complete(&ok, "--bam").unwrap();
        // Cut at the block boundary: what is left is a valid BGZF block, but not the EOF one.
        let mut cut = bgzf_eof();
        cut[16] = 0x1c; // any change to the 28 bytes makes it a data block, not the marker
        let bad = write(d.path(), "cut.bam", &[bgzf_eof(), cut].concat());
        let e = require_complete(&bad, "--bam").unwrap_err().to_string();
        assert!(e.contains("truncated") && e.contains("BGZF"), "{e}");
        // A file shorter than the marker itself.
        let tiny = write(d.path(), "tiny.bam", &bgzf_eof()[..20]);
        assert!(require_complete(&tiny, "--bam").is_err());
    }

    #[test]
    fn cram_eof_containers_are_checked_by_version() {
        let d = tempfile::tempdir().unwrap();
        let mut c3 = b"CRAM\x03\x01".to_vec();
        c3.extend_from_slice(&[0u8; 20]);
        let ok3 = write(
            d.path(),
            "ok3.cram",
            &[c3.clone(), CRAM3_EOF.to_vec()].concat(),
        );
        require_complete(&ok3, "--bam").unwrap();
        let bad3 = write(d.path(), "bad3.cram", &c3);
        let e = require_complete(&bad3, "--bam").unwrap_err().to_string();
        assert!(e.contains("truncated") && e.contains("CRAM"), "{e}");
        let mut c21 = b"CRAM\x02\x01".to_vec();
        c21.extend_from_slice(&[0u8; 20]);
        let ok21 = write(
            d.path(),
            "ok21.cram",
            &[c21.clone(), CRAM21_EOF.to_vec()].concat(),
        );
        require_complete(&ok21, "--bam").unwrap();
        assert!(require_complete(&write(d.path(), "bad21.cram", &c21), "--bam").is_err());
        // The 3.x container does not satisfy a 2.1 file, nor the reverse.
        let mixed = write(d.path(), "mixed.cram", &[c21, CRAM3_EOF.to_vec()].concat());
        assert!(require_complete(&mixed, "--bam").is_err());
    }

    /// CRAM byte 8 is compared under the mask 0x0f, as htslib's `cram_check_EOF` does: an intact
    /// CRAM 2.1 whose writer set the high bits there (early Java writers) is read by htslib as
    /// complete and is not refused. The same holds for the 3.x container. Any other byte still has
    /// to match.
    #[test]
    fn cram_eof_byte_8_is_compared_under_htslibs_mask() {
        let d = tempfile::tempdir().unwrap();
        let mut c21 = b"CRAM\x02\x01".to_vec();
        c21.extend_from_slice(&[0u8; 20]);
        let mut java21 = CRAM21_EOF.to_vec();
        java21[8] = 0xff;
        let ok = write(d.path(), "java21.cram", &[c21.clone(), java21].concat());
        require_complete(&ok, "--bam").unwrap();
        let mut c3 = b"CRAM\x03\x00".to_vec();
        c3.extend_from_slice(&[0u8; 20]);
        let mut hi3 = CRAM3_EOF.to_vec();
        hi3[8] = 0x7f;
        let ok3 = write(d.path(), "hi3.cram", &[c3.clone(), hi3].concat());
        require_complete(&ok3, "--bam").unwrap();
        // The mask covers byte 8's high bits only: its low bits, and every other byte, must match.
        let mut low = CRAM21_EOF.to_vec();
        low[8] = 0xf0;
        let bad = write(d.path(), "low21.cram", &[c21, low].concat());
        assert!(require_complete(&bad, "--bam").is_err());
        let mut other = CRAM3_EOF.to_vec();
        other[9] ^= 0x01;
        let bad3 = write(d.path(), "other3.cram", &[c3, other].concat());
        assert!(require_complete(&bad3, "--bam").is_err());
    }

    /// htslib's template choice: every version after 2.1 is held to the 3.x container (there is
    /// no 4.x one), and 2.0 / 1.x define none.
    #[test]
    fn cram_after_3_is_held_to_the_3x_container() {
        let d = tempfile::tempdir().unwrap();
        let mut c4 = b"CRAM\x04\x00".to_vec();
        c4.extend_from_slice(&[0u8; 20]);
        let ok = write(
            d.path(),
            "ok4.cram",
            &[c4.clone(), CRAM3_EOF.to_vec()].concat(),
        );
        require_complete(&ok, "--bam").unwrap();
        let e = require_complete(&write(d.path(), "bad4.cram", &c4), "--bam")
            .unwrap_err()
            .to_string();
        assert!(e.contains("truncated") && e.contains("CRAM"), "{e}");
        let v1 = write(d.path(), "v1.cram", b"CRAM\x01\x00 and no marker");
        require_complete(&v1, "--bam").unwrap();
    }

    /// A path that is not a regular file is not checked (a pipe's end cannot be read without
    /// consuming it); the reader reports whatever is wrong with it.
    #[test]
    fn a_path_that_is_not_a_regular_file_is_not_checked() {
        let d = tempfile::tempdir().unwrap();
        require_complete(d.path(), "--bam").unwrap();
    }

    /// Formats that define no end-of-file marker are not refused: there is nothing to check.
    #[test]
    fn unmarked_formats_pass() {
        let d = tempfile::tempdir().unwrap();
        let fq = write(d.path(), "r.fastq", b"@r\nACGT\n+\nIIII\n");
        require_complete(&fq, "--fastq").unwrap();
        let sam = write(d.path(), "r.sam", b"@HD\tVN:1.6\n");
        require_complete(&sam, "--bam").unwrap();
        // Plain gzip (no BC subfield): its own CRC guards a cut inside a member.
        let gz = write(
            d.path(),
            "r.fastq.gz",
            &[
                0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff, 0x03, 0x00, 0, 0, 0, 0, 0, 0, 0, 0,
            ],
        );
        require_complete(&gz, "--fastq").unwrap();
        let old = write(d.path(), "old.cram", b"CRAM\x02\x00 and no marker");
        require_complete(&old, "--bam").unwrap();
    }

    #[test]
    fn a_missing_input_is_an_error_naming_the_flag() {
        let e = require_complete(Path::new("/nonexistent/x.bam"), "--bam")
            .unwrap_err()
            .to_string();
        assert!(e.contains("--bam"), "{e}");
    }
}
