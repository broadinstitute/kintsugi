//! FASTQ input. `genotype` scans it directly (its scan never consults an alignment);
//! `fusions` imports it to a temporary unaligned BAM at entry and runs unchanged — the
//! documented `samtools import` path, made internal.
//!
//! One or two files (R1, or R1 + R2 in lockstep). Compression is htslib's problem:
//! `bgzf::Reader` transparently reads plain text, standard gzip, and bgzf, so
//! `.fastq` and `.fastq.gz` both work with no flag.
//!
//! Paired files are read record-by-record in step, and the names must agree after
//! normalisation (everything from the first whitespace dropped, then a trailing `/1` or
//! `/2` dropped) — a mismatch means the files are not each other's mates, which is an
//! error, not a warning: every downstream fragment count would be silently wrong.

use anyhow::{bail, Context, Result};
use rust_htslib::bgzf;
use std::io::BufRead;
use std::path::{Path, PathBuf};

/// Strip the pair suffix and comment: `@NAME/1 comment` and `@NAME/2` both -> `NAME`.
fn normalize(qname: &str) -> &str {
    let name = qname.split_whitespace().next().unwrap_or(qname);
    name.strip_suffix("/1")
        .or_else(|| name.strip_suffix("/2"))
        .unwrap_or(name)
}

struct FastqFile {
    reader: std::io::BufReader<bgzf::Reader>,
    path: PathBuf,
    record: u64,
    line: String,
}

impl FastqFile {
    fn open(path: &Path) -> Result<Self> {
        // A bgzipped FASTQ cut at a block boundary would otherwise read as a shorter whole file.
        crate::input_check::require_complete(path, "--fastq")?;
        let reader = bgzf::Reader::from_path(path)
            .with_context(|| format!("failed to open FASTQ {}", path.display()))?;
        Ok(FastqFile {
            reader: std::io::BufReader::new(reader),
            path: path.to_path_buf(),
            record: 0,
            line: String::new(),
        })
    }

    /// The next record as (normalised name, sequence, quality), or `None` at clean EOF.
    fn next(&mut self) -> Result<Option<(String, Vec<u8>, Vec<u8>)>> {
        self.line.clear();
        if self
            .reader
            .read_line(&mut self.line)
            .with_context(|| format!("read error in {}", self.path.display()))?
            == 0
        {
            return Ok(None);
        }
        self.record += 1;
        let at = self.line.trim_end();
        if !at.starts_with('@') {
            bail!(
                "{} record {}: expected a header line starting with '@', got {:?}",
                self.path.display(),
                self.record,
                at
            );
        }
        let name = normalize(&at[1..]).to_string();
        let mut want = |what: &str| -> Result<String> {
            self.line.clear();
            if self.reader.read_line(&mut self.line)? == 0 {
                bail!(
                    "{} record {}: truncated ({what} line missing)",
                    self.path.display(),
                    self.record
                );
            }
            Ok(self.line.trim_end().to_string())
        };
        let seq = want("sequence")?;
        let plus = want("separator")?;
        if !plus.starts_with('+') {
            bail!(
                "{} record {}: expected '+' separator, got {:?}",
                self.path.display(),
                self.record,
                plus
            );
        }
        let qual = want("quality")?;
        if qual.len() != seq.len() {
            bail!(
                "{} record {}: quality length {} != sequence length {}",
                self.path.display(),
                self.record,
                qual.len(),
                seq.len()
            );
        }
        // FASTQ quality is Phred+33; BAM wants raw Phred.
        let qual: Vec<u8> = qual.bytes().map(|b| b.saturating_sub(33)).collect();
        Ok(Some((name, seq.into_bytes(), qual)))
    }
}

/// One or two FASTQ files as a read stream: (name, sequence, quality, mate 1/2).
pub struct FastqSource {
    r1: FastqFile,
    r2: Option<FastqFile>,
    /// R2's record, held back so the pair is emitted one read at a time.
    pending: Option<(String, Vec<u8>, Vec<u8>, u8)>,
}

impl FastqSource {
    pub fn open(files: &[PathBuf]) -> Result<Self> {
        match files {
            [r1] => Ok(FastqSource {
                r1: FastqFile::open(r1)?,
                r2: None,
                pending: None,
            }),
            [r1, r2] => Ok(FastqSource {
                r1: FastqFile::open(r1)?,
                r2: Some(FastqFile::open(r2)?),
                pending: None,
            }),
            _ => bail!("--fastq takes one file (single-end) or two (R1 R2)"),
        }
    }

    pub fn paired(&self) -> bool {
        self.r2.is_some()
    }

    pub fn next_read(&mut self) -> Result<Option<(String, Vec<u8>, Vec<u8>, u8)>> {
        if let Some(held) = self.pending.take() {
            return Ok(Some(held));
        }
        let Some((name1, seq1, qual1)) = self.r1.next()? else {
            // R1 exhausted: R2 must be too, or the files were never mates.
            if let Some(r2) = &mut self.r2 {
                if r2.next()?.is_some() {
                    bail!(
                        "{} has more records than {} — not an R1/R2 pair",
                        r2.path.display(),
                        self.r1.path.display()
                    );
                }
            }
            return Ok(None);
        };
        if let Some(r2) = &mut self.r2 {
            let Some((name2, seq2, qual2)) = r2.next()? else {
                bail!(
                    "{} ended at record {} while {} continues — not an R1/R2 pair",
                    r2.path.display(),
                    r2.record,
                    self.r1.path.display()
                );
            };
            if name1 != name2 {
                bail!(
                    "record {}: R1 name {:?} != R2 name {:?} — the files are out of step",
                    self.r1.record,
                    name1,
                    name2
                );
            }
            self.pending = Some((name2, seq2, qual2, 2));
        }
        Ok(Some((name1, seq1, qual1, 1)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn write_fq(dir: &Path, name: &str, records: &[(&str, &str)]) -> PathBuf {
        let p = dir.join(name);
        let mut f = std::fs::File::create(&p).unwrap();
        for (n, s) in records {
            writeln!(f, "@{n}\n{s}\n+\n{}", "I".repeat(s.len())).unwrap();
        }
        p
    }

    /// Names normalise (`/1`, `/2`, comments) and pairs interleave R1-then-R2.
    #[test]
    fn pairs_interleave_and_names_normalise() {
        let dir = tempfile::tempdir().unwrap();
        let r1 = write_fq(
            dir.path(),
            "r1.fq",
            &[("frag1/1 x=y", "ACGT"), ("frag2/1", "GGGG")],
        );
        let r2 = write_fq(
            dir.path(),
            "r2.fq",
            &[("frag1/2", "TTTT"), ("frag2/2", "CCCC")],
        );
        let mut src = FastqSource::open(&[r1, r2]).unwrap();
        let mut got = Vec::new();
        while let Some((n, s, _q, m)) = src.next_read().unwrap() {
            got.push((n, String::from_utf8(s).unwrap(), m));
        }
        assert_eq!(
            got,
            vec![
                ("frag1".into(), "ACGT".into(), 1),
                ("frag1".into(), "TTTT".into(), 2),
                ("frag2".into(), "GGGG".into(), 1),
                ("frag2".into(), "CCCC".into(), 2),
            ]
        );
    }

    /// Out-of-step pairs are an error, not a silent mis-pairing.
    #[test]
    fn mismatched_names_and_lengths_are_refused() {
        let dir = tempfile::tempdir().unwrap();
        let r1 = write_fq(dir.path(), "r1.fq", &[("a/1", "ACGT"), ("b/1", "ACGT")]);
        let r2 = write_fq(dir.path(), "r2.fq", &[("a/2", "ACGT")]);
        let mut src = FastqSource::open(&[r1.clone(), r2]).unwrap();
        src.next_read().unwrap();
        src.next_read().unwrap();
        assert!(src.next_read().is_err(), "short R2 must be refused");
        let r2b = write_fq(dir.path(), "r2b.fq", &[("WRONG/2", "ACGT")]);
        let mut src2 = FastqSource::open(&[r1, r2b]).unwrap();
        assert!(src2.next_read().is_err(), "name mismatch must be refused");
    }
}
