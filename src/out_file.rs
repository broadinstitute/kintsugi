//! Output files that are either complete or absent.
//!
//! Every output of every command goes through this module: text through [`OutFile`] (or
//! [`write_atomic`]; [`ToFileOrStdout`] for a command whose output may be stdout), and DuckDB
//! artifacts and BAMs through [`OutPath`]'s staging path (`tests/atomic_outputs.rs` holds the
//! text side for the source). For [`OutFile`], the bytes go to a temporary file in the
//! destination's own directory. [`OutFile::commit`] flushes the buffer, syncs the file to
//! disk and only then renames it onto the final path. Every error on that route (a short write,
//! a failed flush, a failed sync, a failed rename) is returned to the caller, so the run fails.
//!
//! Why: a `BufWriter` dropped without an explicit `flush()` flushes in `Drop` and discards the
//! error. A full disk at that moment would leave a calls table missing its last rows while the
//! process exits 0. With the rename, a crash or an error at any point leaves the final path
//! either absent or holding the previous complete file; it never holds a partial one.
//!
//! An `OutFile` dropped without `commit` removes its temporary file. The rename is atomic
//! because the temporary file lives in the same directory as the destination.
//!
//! A destination that already exists and is not a regular file (`/dev/stdout`, a FIFO) cannot be
//! renamed onto. Such a path is written in place, and the flush and sync errors still propagate.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};

enum Sink {
    /// Temporary file beside the destination; renamed into place on commit.
    Temp(BufWriter<tempfile::NamedTempFile>),
    /// A special file (device, FIFO) written in place.
    Direct(BufWriter<File>),
}

/// A buffered writer for one output file. Call [`OutFile::commit`] when the content is complete.
pub struct OutFile {
    sink: Sink,
    dest: PathBuf,
}

impl OutFile {
    /// Start writing `dest`. Nothing appears at `dest` until [`OutFile::commit`] succeeds.
    pub fn create(dest: &Path) -> Result<Self> {
        let special = std::fs::metadata(dest)
            .map(|m| !m.file_type().is_file())
            .unwrap_or(false);
        let sink = if special {
            Sink::Direct(BufWriter::new(
                File::create(dest).with_context(|| format!("cannot create {}", dest.display()))?,
            ))
        } else {
            let dir = match dest.parent() {
                Some(p) if !p.as_os_str().is_empty() => p.to_path_buf(),
                _ => PathBuf::from("."),
            };
            let name = dest
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_default();
            let prefix = format!(".{name}.");
            let mut b = tempfile::Builder::new();
            b.prefix(&prefix).suffix(".tmp");
            // The same mode `File::create` gives (0666 less the umask), not tempfile's 0600: a
            // pipeline step running as another user must still be able to read the output.
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                b.permissions(std::fs::Permissions::from_mode(0o666));
            }
            let tmp = b.tempfile_in(&dir).with_context(|| {
                format!(
                    "cannot create a temporary file in {} for {}",
                    dir.display(),
                    dest.display()
                )
            })?;
            Sink::Temp(BufWriter::new(tmp))
        };
        Ok(Self {
            sink,
            dest: dest.to_path_buf(),
        })
    }

    /// Flush, sync and move the file into place. Any failure is returned and leaves the
    /// destination untouched (absent, or holding its previous content).
    pub fn commit(self) -> Result<()> {
        let dest = self.dest;
        match self.sink {
            Sink::Temp(w) => {
                let tmp = w
                    .into_inner()
                    .map_err(|e| e.into_error())
                    .with_context(|| format!("failed to write {}", dest.display()))?;
                tmp.as_file()
                    .sync_all()
                    .with_context(|| format!("failed to sync {}", dest.display()))?;
                tmp.persist(&dest)
                    .map_err(|e| e.error)
                    .with_context(|| format!("failed to move {} into place", dest.display()))?;
            }
            Sink::Direct(w) => {
                let f = w
                    .into_inner()
                    .map_err(|e| e.into_error())
                    .with_context(|| format!("failed to write {}", dest.display()))?;
                // A device or FIFO may not support fsync; the flush above is what matters.
                let _ = f.sync_all();
            }
        }
        Ok(())
    }

    fn inner(&mut self) -> &mut dyn Write {
        match &mut self.sink {
            Sink::Temp(w) => w,
            Sink::Direct(w) => w,
        }
    }
}

impl Write for OutFile {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.inner().write(buf)
    }
    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        self.inner().write_all(buf)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.inner().flush()
    }
}

/// A report that goes to a file when one is named, else to stdout: the file through an
/// [`OutFile`] (complete or absent), stdout as it is written. Call [`ToFileOrStdout::commit`] when
/// the content is complete.
pub enum ToFileOrStdout {
    File(OutFile),
    Stdout(BufWriter<std::io::Stdout>),
}

impl ToFileOrStdout {
    /// `Some(path)` writes that file through an [`OutFile`]; `None` writes stdout.
    pub fn create(dest: Option<&Path>) -> Result<Self> {
        Ok(match dest {
            Some(p) => Self::File(OutFile::create(p)?),
            None => Self::Stdout(BufWriter::new(std::io::stdout())),
        })
    }

    /// Finish: rename the file into place, or flush stdout.
    pub fn commit(self) -> Result<()> {
        match self {
            Self::File(f) => f.commit(),
            Self::Stdout(mut w) => Ok(w.flush()?),
        }
    }
}

impl Write for ToFileOrStdout {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match self {
            Self::File(f) => f.write(buf),
            Self::Stdout(w) => w.write(buf),
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            Self::File(f) => f.flush(),
            Self::Stdout(w) => w.flush(),
        }
    }
}

/// Write `bytes` to `dest` through an [`OutFile`]: complete or absent.
pub fn write_atomic(dest: &Path, bytes: impl AsRef<[u8]>) -> Result<()> {
    let mut w = OutFile::create(dest)?;
    w.write_all(bytes.as_ref())
        .with_context(|| format!("failed to write {}", dest.display()))?;
    w.commit()
}

/// Write `vcf` (a VCF whose records are sorted by contig, in header order, then position)
/// BGZF-compressed at `dest`, with its tabix index at `<dest>.tbi`. Both are complete or both
/// absent: they are built in a staging directory and moved into place together, an old index
/// first removed (see [`OutPath::commit_bam`]). Decompressed, `dest` holds `vcf` byte for byte.
///
/// rust-htslib's `bgzf::Writer` drops the error of its close, as its BAM writer does, so a
/// failed close is caught the same way: by the missing BGZF end-of-file block. Its constructor
/// does not check that htslib opened the file either, so the staging file is first created
/// here, where a failure is an error and not a write through a null handle. A destination that
/// is not a regular file is refused: it cannot be indexed.
pub fn write_bgzf_vcf_indexed(dest: &Path, vcf: &[u8]) -> Result<()> {
    use rust_htslib::bcf::index;
    let out = OutPath::create(dest)?;
    if out.dir.is_none() {
        bail!(
            "{} is not a regular file: a bgzipped VCF is written with a tabix index, which needs \
             one (name a .vcf path to write plain text)",
            dest.display()
        );
    }
    let path = out.path().to_path_buf();
    File::create(&path).with_context(|| format!("cannot create {}", dest.display()))?;
    let mut w = rust_htslib::bgzf::Writer::from_path(&path)
        .with_context(|| format!("cannot create {}", dest.display()))?;
    w.write_all(vcf)
        .and_then(|()| w.flush())
        .with_context(|| format!("failed to write {}", dest.display()))?;
    drop(w);
    if !ends_with_bgzf_eof(&path)? {
        bail!(
            "{} is incomplete (no BGZF end-of-file block): the BGZF writer failed while closing \
             it (a full disk?)",
            dest.display()
        );
    }
    let tbi = with_suffix(&path, ".tbi");
    index::build(&path, Some(&tbi), 1, index::Type::Tbx).map_err(|e| {
        anyhow::anyhow!(
            "failed to build the tabix index of {}: {} (are its records sorted?)",
            dest.display(),
            e.msg
        )
    })?;
    out.commit_bgzf(&[".tbi"], "BGZF")
}

/// `p` with `suffix` appended to its file name (`x.vcf.gz` → `x.vcf.gz.tbi`).
fn with_suffix(p: &Path, suffix: &str) -> PathBuf {
    let mut s = p.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}

/// An output a library writes by path (a DuckDB database, a BAM written by htslib): complete or
/// absent, like [`OutFile`].
///
/// The library writes [`OutPath::path`], a file of the destination's name inside a fresh
/// temporary directory beside the destination. [`OutPath::commit`] (or
/// [`OutPath::commit_bam`]) checks the file is complete, syncs it and renames it onto the
/// destination; the rename is atomic because both are in the same directory's filesystem. An
/// `OutPath` dropped without a commit removes the directory and whatever the library left in
/// it, and the destination keeps its previous content. The library's handle must be closed
/// before the commit: a DuckDB connection still open would leave its write-ahead log behind
/// (refused, since renaming the database without it would lose data), and an htslib writer
/// only writes the BGZF end-of-file block when it closes.
///
/// A destination that exists and is not a regular file (`/dev/stdout`) is written in place.
pub struct OutPath {
    dir: Option<tempfile::TempDir>,
    path: PathBuf,
    dest: PathBuf,
}

/// The 28-byte empty BGZF block htslib writes when it closes a BAM (SAM spec §4.1.2).
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Whether the file at `path` ends with the BGZF end-of-file block.
pub(crate) fn ends_with_bgzf_eof(path: &Path) -> Result<bool> {
    use std::io::{Read, Seek, SeekFrom};
    let mut f = File::open(path)?;
    if f.metadata()?.len() < BGZF_EOF.len() as u64 {
        return Ok(false);
    }
    let mut tail = [0u8; 28];
    f.seek(SeekFrom::End(-(BGZF_EOF.len() as i64)))?;
    f.read_exact(&mut tail)?;
    Ok(tail == BGZF_EOF)
}

/// Close an htslib BAM writer and fail unless the file it wrote is complete.
///
/// rust-htslib closes a `bam::Writer` only in `Drop`, which discards `hts_close`'s return, and
/// offers no close or flush that reports one. The last BGZF block and the end-of-file block are
/// written at that close, so a full disk or a failed write there used to drop up to a block of
/// records silently; a reader then warns about the missing end-of-file block and reads a clean
/// prefix. The end-of-file block is written last, only after every earlier block went out, so
/// its absence is the observable trace of a failed close, and that is what this checks.
///
/// What it cannot see: an error the kernel reports only at `close(2)` with the bytes already
/// readable locally (deferred write-back on a network filesystem). A path that is not a regular
/// file (a device or FIFO) is not checked.
pub(crate) fn close_bam(writer: rust_htslib::bam::Writer, path: &Path, what: &str) -> Result<()> {
    drop(writer);
    let regular = std::fs::metadata(path)
        .map(|m| m.file_type().is_file())
        .unwrap_or(true);
    if regular
        && !ends_with_bgzf_eof(path)
            .with_context(|| format!("{what} {} was not written", path.display()))?
    {
        bail!(
            "{what} {} is incomplete (no BGZF end-of-file block): the BAM writer failed while \
             closing it (a full disk?)",
            path.display()
        );
    }
    Ok(())
}

impl OutPath {
    /// Reserve a staging path for `dest`. Nothing appears at `dest` until a commit succeeds.
    pub fn create(dest: &Path) -> Result<Self> {
        let special = std::fs::metadata(dest)
            .map(|m| !m.file_type().is_file())
            .unwrap_or(false);
        if special {
            return Ok(Self {
                dir: None,
                path: dest.to_path_buf(),
                dest: dest.to_path_buf(),
            });
        }
        let parent = match dest.parent() {
            Some(p) if !p.as_os_str().is_empty() => p.to_path_buf(),
            _ => PathBuf::from("."),
        };
        let name = dest
            .file_name()
            .with_context(|| format!("{} names no file", dest.display()))?;
        let dir = tempfile::Builder::new()
            .prefix(&format!(".{}.", name.to_string_lossy()))
            .suffix(".tmp")
            .tempdir_in(&parent)
            .with_context(|| {
                format!(
                    "cannot create a staging directory in {} for {}",
                    parent.display(),
                    dest.display()
                )
            })?;
        let path = dir.path().join(name);
        Ok(Self {
            dir: Some(dir),
            path,
            dest: dest.to_path_buf(),
        })
    }

    /// Where the library writes. Its sidecars (a BAM's `.bai`) go beside it.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Move the finished file (a closed DuckDB database, say) into place.
    pub fn commit(self) -> Result<()> {
        self.commit_with(&[])
    }

    /// [`Self::commit`] for a BAM: refuse one without the BGZF end-of-file block (its writer
    /// failed while closing, and rust-htslib drops that error), and move each sidecar in
    /// `sidecar_suffixes` (`".bai"`) along with it.
    pub fn commit_bam(self, sidecar_suffixes: &[&str]) -> Result<()> {
        self.commit_bgzf(sidecar_suffixes, "BAM")
    }

    /// [`Self::commit_bam`] for any BGZF file; `writer` names its writer in the error.
    fn commit_bgzf(self, sidecar_suffixes: &[&str], writer: &str) -> Result<()> {
        let complete = ends_with_bgzf_eof(&self.path)
            .with_context(|| format!("{} was not written", self.dest.display()))?;
        if !complete && self.dir.is_some() {
            bail!(
                "{} is incomplete (no BGZF end-of-file block): the {writer} writer failed while \
                 closing it",
                self.dest.display()
            );
        }
        self.commit_with(sidecar_suffixes)
    }

    fn commit_with(self, sidecar_suffixes: &[&str]) -> Result<()> {
        let Some(dir) = self.dir else {
            return Ok(());
        };
        let with = with_suffix;
        let wal = with(&self.path, ".wal");
        if wal.exists() {
            bail!(
                "{} still has a write-ahead log: its database was not closed before the commit",
                self.dest.display()
            );
        }
        let f = File::open(&self.path)
            .with_context(|| format!("{} was not written", self.dest.display()))?;
        f.sync_all()
            .with_context(|| format!("failed to sync {}", self.dest.display()))?;
        drop(f);
        // A sidecar of the previous destination (an old `.bai`) must not sit beside the new
        // file: remove it first, so a crash between the renames leaves a file without an index,
        // never one with the wrong index.
        for sfx in sidecar_suffixes {
            let old = with(&self.dest, sfx);
            if old.exists() {
                std::fs::remove_file(&old)
                    .with_context(|| format!("failed to replace {}", old.display()))?;
            }
        }
        std::fs::rename(&self.path, &self.dest)
            .with_context(|| format!("failed to move {} into place", self.dest.display()))?;
        for sfx in sidecar_suffixes {
            let from = with(&self.path, sfx);
            let to = with(&self.dest, sfx);
            std::fs::rename(&from, &to)
                .with_context(|| format!("failed to move {} into place", to.display()))?;
        }
        dir.close().with_context(|| {
            format!(
                "failed to remove the staging directory of {}",
                self.dest.display()
            )
        })?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nothing_at_dest_until_commit() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("calls.tsv");
        let mut w = OutFile::create(&dest).unwrap();
        writeln!(w, "a\tb").unwrap();
        w.flush().unwrap();
        assert!(!dest.exists(), "partial output must not be visible");
        w.commit().unwrap();
        assert_eq!(std::fs::read_to_string(&dest).unwrap(), "a\tb\n");
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            let plain = dir.path().join("plain");
            File::create(&plain).unwrap();
            let mode = |p: &Path| std::fs::metadata(p).unwrap().permissions().mode() & 0o777;
            assert_eq!(mode(&dest), mode(&plain), "same mode as File::create");
            std::fs::remove_file(&plain).unwrap();
        }
        // No temporary file is left behind.
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 1);
    }

    #[test]
    fn dropped_without_commit_leaves_previous_file() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("calls.tsv");
        std::fs::write(&dest, "previous complete file\n").unwrap();
        {
            let mut w = OutFile::create(&dest).unwrap();
            writeln!(w, "half a row").unwrap();
            // An error elsewhere in the run: the writer is dropped, never committed.
        }
        assert_eq!(
            std::fs::read_to_string(&dest).unwrap(),
            "previous complete file\n"
        );
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 1);
    }

    #[test]
    fn missing_directory_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("no_such_dir").join("calls.tsv");
        assert!(OutFile::create(&dest).is_err());
        assert!(write_atomic(&dest, b"x").is_err());
    }

    #[cfg(unix)]
    #[test]
    fn read_only_directory_fails_and_leaves_previous_file() {
        use std::os::unix::fs::PermissionsExt;
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("calls.tsv");
        std::fs::write(&dest, "previous\n").unwrap();
        std::fs::set_permissions(dir.path(), std::fs::Permissions::from_mode(0o555)).unwrap();
        let r = write_atomic(&dest, b"new content\n");
        std::fs::set_permissions(dir.path(), std::fs::Permissions::from_mode(0o755)).unwrap();
        // Root ignores directory permissions; the assertion only holds for an ordinary user.
        if r.is_err() {
            assert_eq!(std::fs::read_to_string(&dest).unwrap(), "previous\n");
        }
    }

    /// `/dev/full` (Linux) accepts the open and fails every write with ENOSPC: the error must
    /// reach the caller instead of vanishing in a `Drop`.
    #[cfg(target_os = "linux")]
    #[test]
    fn full_device_write_error_propagates() {
        let dest = Path::new("/dev/full");
        let mut w = OutFile::create(dest).unwrap();
        // The buffer absorbs the write; the error surfaces at commit.
        let _ = w.write_all(b"row\n");
        assert!(w.commit().is_err());
    }

    #[test]
    fn out_path_is_absent_until_commit_and_cleans_up_when_dropped() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("index.duckdb");
        std::fs::write(&dest, "previous").unwrap();
        {
            let o = OutPath::create(&dest).unwrap();
            assert_eq!(o.path().file_name(), dest.file_name());
            assert_ne!(o.path(), dest.as_path());
            std::fs::write(o.path(), "half a database").unwrap();
            // The run fails here: dropped without a commit.
        }
        assert_eq!(std::fs::read_to_string(&dest).unwrap(), "previous");
        assert_eq!(
            std::fs::read_dir(dir.path()).unwrap().count(),
            1,
            "no staging left"
        );

        let o = OutPath::create(&dest).unwrap();
        std::fs::write(o.path(), "complete").unwrap();
        o.commit().unwrap();
        assert_eq!(std::fs::read_to_string(&dest).unwrap(), "complete");
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 1);

        // Nothing written: the commit fails and the destination keeps its content.
        let o = OutPath::create(&dest).unwrap();
        assert!(o.commit().is_err());
        assert_eq!(std::fs::read_to_string(&dest).unwrap(), "complete");
    }

    #[test]
    fn out_path_refuses_a_database_with_its_log_left_behind() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("f.duckdb");
        // A database whose log was not checkpointed: renaming the main file alone would lose
        // the logged writes.
        let o = OutPath::create(&dest).unwrap();
        std::fs::write(o.path(), b"db").unwrap();
        let mut wal = o.path().as_os_str().to_owned();
        wal.push(".wal");
        std::fs::write(&wal, b"log").unwrap();
        let e = o.commit().unwrap_err().to_string();
        assert!(e.contains("write-ahead log"), "{e}");
        assert!(!dest.exists());
        // A real database, closed before the commit, arrives whole.
        let o = OutPath::create(&dest).unwrap();
        {
            let conn = duckdb::Connection::open(o.path()).unwrap();
            conn.execute_batch("CREATE TABLE t (x INTEGER); INSERT INTO t VALUES (7);")
                .unwrap();
        }
        o.commit().unwrap();
        let c = duckdb::Connection::open(&dest).unwrap();
        let x: i32 = c.query_row("SELECT x FROM t", [], |r| r.get(0)).unwrap();
        assert_eq!(x, 7);
    }

    #[test]
    fn out_path_refuses_a_bam_without_its_end_of_file_block() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("reads.bam");
        let o = OutPath::create(&dest).unwrap();
        std::fs::write(o.path(), b"not a closed bgzf stream").unwrap();
        let e = o.commit_bam(&[".bai"]).unwrap_err().to_string();
        assert!(e.contains("end-of-file"), "{e}");
        assert!(!dest.exists());

        std::fs::write(dir.path().join("reads.bam.bai"), b"stale index").unwrap();
        let o = OutPath::create(&dest).unwrap();
        let mut body = b"records".to_vec();
        body.extend_from_slice(&BGZF_EOF);
        std::fs::write(o.path(), &body).unwrap();
        let mut bai = o.path().as_os_str().to_owned();
        bai.push(".bai");
        std::fs::write(&bai, b"new index").unwrap();
        o.commit_bam(&[".bai"]).unwrap();
        assert_eq!(std::fs::read(&dest).unwrap(), body);
        assert_eq!(
            std::fs::read(dir.path().join("reads.bam.bai")).unwrap(),
            b"new index"
        );
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 2);
    }

    /// A BAM closed cleanly passes; the same BAM without its end-of-file block — what a
    /// failed final flush leaves, and what a reader takes for a complete file after a warning —
    /// is recognised as incomplete.
    #[test]
    fn close_bam_accepts_a_complete_bam_and_the_check_spots_a_missing_end() {
        use rust_htslib::bam;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("t.bam");
        let mut header = bam::Header::new();
        header.push_comment(b"close_bam test");
        let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
        let mut rec = bam::Record::new();
        rec.set(b"r1", None, b"ACGT", &[30; 4]);
        rec.set_tid(-1);
        rec.set_pos(-1);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(4);
        w.write(&rec).unwrap();
        close_bam(w, &path, "test BAM").unwrap();
        assert!(ends_with_bgzf_eof(&path).unwrap());

        let bytes = std::fs::read(&path).unwrap();
        let cut = dir.path().join("cut.bam");
        std::fs::write(&cut, &bytes[..bytes.len() - BGZF_EOF.len()]).unwrap();
        assert!(!ends_with_bgzf_eof(&cut).unwrap());
        std::fs::write(&cut, b"").unwrap();
        assert!(!ends_with_bgzf_eof(&cut).unwrap());
    }

    #[cfg(unix)]
    #[test]
    fn special_file_is_written_in_place() {
        let dest = Path::new("/dev/null");
        let mut w = OutFile::create(dest).unwrap();
        writeln!(w, "discarded").unwrap();
        w.commit().unwrap();
    }
}
