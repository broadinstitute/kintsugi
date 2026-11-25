//! The reads input (BAM or CRAM), opened one way at every place a command reads it.
//!
//! A CRAM stores most bases as differences from a reference, so whoever decodes it supplies one.
//! When a reader does not, htslib finds one by itself: `REF_PATH` / `REF_CACHE`, the `@SQ UR:`
//! field, and with `REF_PATH` unset a network service keyed by each contig's `M5`. Bases from a
//! file nobody named are not evidence, and a default run must not reach the network.
//!
//! *Change after v0.1.26 (audit 6 C6-029):* the main scan decoded a CRAM with `--reference`, but
//! the named-breakend pass, `genotype` and both passes of `experimental sv` opened the input
//! with no reference, so htslib looked one up by itself (or failed late). Every reader of the
//! input now opens it here:
//!
//! - [`require_reference`] runs before any work: a CRAM without `--reference` is refused, and
//!   so is a CRAM whose header names a contig `--reference` does not hold (htslib would look
//!   that contig up by itself when it decoded a record on it).
//! - [`open`] / [`open_indexed`] set the run's reference on every reader, and refuse to open a
//!   CRAM without one, so no read site can decode a CRAM any other way.
//! - [`header`] reads the header alone (no record is decoded, so no reference is needed).
//! - [`disable_htslib_reference_lookup`], called first thing in `main`, points htslib's own
//!   lookup at a path that cannot exist, so even an input the checks above cannot see into (a
//!   pipe) never fetches a reference from anywhere.
//!
//! A BAM needs no reference; one given is set anyway (htslib ignores it for BAM), as before.

use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};

use anyhow::{bail, Context, Result};
use rust_htslib::bam::{self, Read as _};

/// What htslib's `REF_PATH` is set to for the whole process: a template under `/dev/null`, which
/// is not a directory, so no file can match it. With `REF_PATH` set (and `REF_CACHE` unset)
/// htslib never falls back to its default network service, and a lookup fails instead.
const NO_LOOKUP: &str = "/dev/null/kintsugi-sets-every-cram-reference-explicitly/%s";

/// Make htslib's own reference lookup find nothing: `REF_PATH` to [`NO_LOOKUP`], `REF_CACHE`
/// removed. Called first thing in `main`, before any thread exists. Every CRAM the run decodes
/// gets its reference set explicitly ([`open`]), so this changes nothing a run reads; it only
/// turns a lookup that would otherwise reach a cache, a local path or the network into an error.
pub(crate) fn disable_htslib_reference_lookup() {
    std::env::set_var("REF_PATH", NO_LOOKUP);
    std::env::remove_var("REF_CACHE");
}

/// Whether `path` is a CRAM, by its magic bytes. A path that is not a regular file (a pipe) is
/// not read here, as reading would consume it: `false`, and [`open`]'s explicit reference plus
/// [`disable_htslib_reference_lookup`] cover it.
pub(crate) fn is_cram(path: &Path) -> bool {
    use std::io::Read;
    if !std::fs::metadata(path).is_ok_and(|m| m.file_type().is_file()) {
        return false;
    }
    let mut magic = [0u8; 4];
    std::fs::File::open(path)
        .and_then(|mut f| f.read_exact(&mut magic))
        .is_ok()
        && &magic == b"CRAM"
}

fn needs_reference(path: &Path, what: &str) -> anyhow::Error {
    anyhow::anyhow!(
        "{what} {} is CRAM, which needs --reference <the FASTA it was written against>: a CRAM \
         is decoded against a reference, and without one the decoder would look it up on its own \
         (REF_PATH, REF_CACHE, the header's UR: field, or a network service), which is not a \
         reference anyone chose. Kintsugi never lets it.",
        path.display()
    )
}

/// The contig names of `fasta`'s `.fai`.
fn fai_names(fasta: &Path) -> Result<std::collections::HashSet<String>> {
    let fai = format!("{}.fai", fasta.display());
    let text = std::fs::read_to_string(&fai).with_context(|| {
        format!(
            "--reference {} has no readable .fai index ({fai}); index it with `samtools faidx`",
            fasta.display()
        )
    })?;
    Ok(text
        .lines()
        .filter_map(|l| l.split('\t').next())
        .filter(|n| !n.is_empty())
        .map(str::to_string)
        .collect())
}

/// Refuse, before any work, a CRAM input (`what`, e.g. `--bam`) the run could not decode with
/// its own reference: none given, or a header `@SQ` contig the reference's `.fai` does not list.
/// Anything that is not a CRAM passes.
pub(crate) fn require_reference(path: &Path, what: &str, reference: Option<&Path>) -> Result<()> {
    if !is_cram(path) {
        return Ok(());
    }
    let Some(fa) = reference else {
        return Err(needs_reference(path, what));
    };
    let have = fai_names(fa)?;
    let h = header(path)?;
    let missing: Vec<String> = (0..h.target_count())
        .map(|t| String::from_utf8_lossy(h.tid2name(t)).into_owned())
        .filter(|n| !have.contains(n))
        .collect();
    if !missing.is_empty() {
        let shown: Vec<&str> = missing.iter().take(5).map(String::as_str).collect();
        bail!(
            "{what} {} is CRAM and its header names {} contig{} that --reference {} does not \
             hold ({}{}). A record on one could only be decoded with a reference the decoder \
             looked up on its own, which Kintsugi never lets it do. Supply the FASTA the CRAM was \
             written against.",
            path.display(),
            missing.len(),
            if missing.len() == 1 { "" } else { "s" },
            fa.display(),
            shown.join(", "),
            if missing.len() > shown.len() {
                ", ..."
            } else {
                ""
            },
        );
    }
    Ok(())
}

/// Open the reads input for streaming, with the run's reference set. A CRAM without one is
/// refused (see the module doc).
pub(crate) fn open(path: &Path, reference: Option<&Path>) -> Result<bam::Reader> {
    let mut r = bam::Reader::from_path(path)
        .with_context(|| format!("failed to open BAM/CRAM: {}", path.display()))?;
    match reference {
        Some(fa) => r.set_reference(fa).with_context(|| {
            format!("failed to set reference {} for CRAM decoding", fa.display())
        })?,
        None if is_cram(path) => return Err(needs_reference(path, "the input")),
        None => {}
    }
    Ok(r)
}

/// Extra BGZF decompression threads for [`open_serial`] (0 = decompress on the calling thread).
static SERIAL_DECODE_THREADS: AtomicUsize = AtomicUsize::new(0);

/// Set the run's BGZF thread-pool size for readers that stream the input on one thread: the
/// run's `--threads` (0 = all CPUs; 1 = none), at most the available parallelism and 4.
pub(crate) fn set_serial_decode_threads(threads: usize) {
    let avail = std::thread::available_parallelism().map_or(1, |n| n.get());
    let want = if threads == 0 { avail } else { threads };
    let n = if want <= 1 { 0 } else { want.min(avail).min(4) };
    SERIAL_DECODE_THREADS.store(n, Ordering::Relaxed);
}

/// [`open`] for a reader walked start to end on one thread: its BGZF blocks are inflated on
/// the pool sized by [`set_serial_decode_threads`]. Records come back in file order.
pub(crate) fn open_serial(path: &Path, reference: Option<&Path>) -> Result<bam::Reader> {
    let mut r = open(path, reference)?;
    add_serial_decode_threads(&mut r, path)?;
    Ok(r)
}

/// Give an already-open streaming reader the BGZF pool of [`open_serial`]. Only how blocks are
/// inflated changes; records come back in file order, as before.
pub(crate) fn add_serial_decode_threads(r: &mut bam::Reader, path: &Path) -> Result<()> {
    let n = SERIAL_DECODE_THREADS.load(Ordering::Relaxed);
    if n > 0 {
        r.set_threads(n).with_context(|| {
            format!(
                "failed to start decompression threads for {}",
                path.display()
            )
        })?;
    }
    Ok(())
}

/// Compress a BAM writer's BGZF blocks on the same pool size as [`open_serial`]'s inflate. Each
/// block is compressed on its own, so the file is the same bytes whatever the pool size; only
/// how long it takes changes.
pub(crate) fn add_write_threads(w: &mut bam::Writer, path: &Path) -> Result<()> {
    let n = SERIAL_DECODE_THREADS.load(Ordering::Relaxed);
    if n > 0 {
        w.set_threads(n).with_context(|| {
            format!("failed to start compression threads for {}", path.display())
        })?;
    }
    Ok(())
}

/// [`open`] for an indexed (region-fetching) reader.
pub(crate) fn open_indexed(path: &Path, reference: Option<&Path>) -> Result<bam::IndexedReader> {
    let mut r = bam::IndexedReader::from_path(path)
        .with_context(|| format!("failed to open indexed BAM/CRAM: {}", path.display()))?;
    match reference {
        Some(fa) => r.set_reference(fa).with_context(|| {
            format!("failed to set reference {} for CRAM decoding", fa.display())
        })?,
        None if is_cram(path) => return Err(needs_reference(path, "the input")),
        None => {}
    }
    Ok(r)
}

/// The input's header alone. No record is decoded, so a CRAM needs no reference here.
pub(crate) fn header(path: &Path) -> Result<bam::HeaderView> {
    use rust_htslib::bam::Read as _;
    let r = bam::Reader::from_path(path)
        .with_context(|| format!("failed to open BAM/CRAM: {}", path.display()))?;
    Ok(r.header().clone())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dna(seed: u64, n: usize) -> String {
        let mut x = seed | 1;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x & 3) as usize] as char
            })
            .collect()
    }

    fn write_fasta(path: &Path, contigs: &[(&str, &str)]) {
        let mut body = String::new();
        let mut fai = String::new();
        for (name, seq) in contigs {
            let hdr = format!(">{name}\n");
            let offset = body.len() + hdr.len();
            body.push_str(&hdr);
            body.push_str(seq);
            body.push('\n');
            fai.push_str(&format!(
                "{name}\t{}\t{offset}\t{}\t{}\n",
                seq.len(),
                seq.len(),
                seq.len() + 1
            ));
        }
        std::fs::write(path, body).unwrap();
        std::fs::write(format!("{}.fai", path.display()), fai).unwrap();
    }

    /// A BAM and a CRAM of the same aligned records on chr1 and chr2 of `full.fa`; also
    /// `chr1_only.fa`, the same chr1 alone.
    fn fixture(dir: &Path) -> (std::path::PathBuf, std::path::PathBuf) {
        use bam::record::{Cigar, CigarString};
        let (c1, c2) = (dna(5, 1_000), dna(7, 800));
        write_fasta(&dir.join("full.fa"), &[("chr1", &c1), ("chr2", &c2)]);
        write_fasta(&dir.join("chr1_only.fa"), &[("chr1", &c1)]);
        let mut header = bam::Header::new();
        for (n, l) in [("chr1", c1.len()), ("chr2", c2.len())] {
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", n);
            sq.push_tag(b"LN", l as i64);
            header.push_record(&sq);
        }
        let bam_path = dir.join("r.bam");
        let cram_path = dir.join("r.cram");
        let mut recs = Vec::new();
        for (tid, seq) in [(0i32, &c1), (1, &c2)] {
            let mut r = bam::Record::new();
            r.set(
                format!("r{tid}").as_bytes(),
                Some(&CigarString(vec![Cigar::Match(100)])),
                &seq.as_bytes()[100..200],
                &[30u8; 100],
            );
            r.set_tid(tid);
            r.set_pos(100);
            r.set_mtid(-1);
            r.set_mpos(-1);
            recs.push(r);
        }
        {
            let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
            for r in &recs {
                w.write(r).unwrap();
            }
        }
        {
            let mut w = bam::Writer::from_path(&cram_path, &header, bam::Format::Cram).unwrap();
            w.set_reference(dir.join("full.fa")).unwrap();
            for r in &recs {
                w.write(r).unwrap();
            }
        }
        (bam_path, cram_path)
    }

    fn seqs(mut r: bam::Reader) -> Vec<Vec<u8>> {
        r.records().map(|x| x.unwrap().seq().as_bytes()).collect()
    }

    /// Audit 6 C6-029: a CRAM needs the run's reference. Without one it is refused, by the
    /// up-front check and by the opener itself (so no read site can decode a CRAM any other way);
    /// a BAM needs none.
    #[test]
    fn a_cram_without_a_reference_is_refused_and_a_bam_is_not() {
        let d = tempfile::tempdir().unwrap();
        let (bam_path, cram_path) = fixture(d.path());
        let e = require_reference(&cram_path, "--bam", None)
            .expect_err("CRAM without a reference")
            .to_string();
        assert!(e.contains("is CRAM") && e.contains("--reference"), "{e}");
        let Err(e) = open(&cram_path, None) else {
            panic!("the opener refuses too");
        };
        let e = e.to_string();
        assert!(e.contains("is CRAM"), "{e}");
        require_reference(&bam_path, "--bam", None).unwrap();
        assert_eq!(seqs(open(&bam_path, None).unwrap()).len(), 2);
    }

    /// With the reference, the CRAM decodes to the BAM's bases. A CRAM whose header names a
    /// contig the reference lacks is refused, naming it: htslib would look that contig up by
    /// itself when it decoded a record on it.
    #[test]
    fn a_cram_decodes_with_the_reference_and_needs_every_header_contig() {
        let d = tempfile::tempdir().unwrap();
        let (bam_path, cram_path) = fixture(d.path());
        let full = d.path().join("full.fa");
        require_reference(&cram_path, "--bam", Some(&full)).unwrap();
        assert_eq!(
            seqs(open(&cram_path, Some(&full)).unwrap()),
            seqs(open(&bam_path, None).unwrap())
        );
        let part = d.path().join("chr1_only.fa");
        let e = require_reference(&cram_path, "--bam", Some(&part))
            .expect_err("chr2 is missing from the reference")
            .to_string();
        assert!(e.contains("chr2"), "{e}");
        // A BAM is not decoded against the reference, so its header is not checked against it.
        require_reference(&bam_path, "--bam", Some(&part)).unwrap();
    }
}
