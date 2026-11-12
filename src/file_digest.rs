//! SHA-256 of whole files, for the run record (decisions 2, 7 and 10, v0.1.31): the input's
//! identity as Kintsugi measured it, and every output's in the record's manifest.
//!
//! A digest is of the file's bytes as stored (a BAM's compressed bytes, not its records), so it
//! matches `sha256sum` and any store that records SHA-256. The input is hashed on its own thread
//! while pass 1 reads it ([`InputDigest::spawn`]), so the cost is a second sequential read of the
//! file beside a run that is not limited by it.

use std::io::Read;
use std::path::{Path, PathBuf};
use std::thread::JoinHandle;

use anyhow::{Context, Result};
use sha2::{Digest, Sha256};

/// One file's identity: its path as given, its size in bytes and the SHA-256 of its bytes.
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub(crate) struct FileDigest {
    pub(crate) path: String,
    pub(crate) bytes: u64,
    pub(crate) sha256: String,
}

/// The SHA-256 (lowercase hex) and byte count of a file, read once from start to end.
pub(crate) fn sha256_file(path: &Path) -> Result<FileDigest> {
    let mut f = std::fs::File::open(path)
        .with_context(|| format!("failed to open {} to digest it", path.display()))?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut bytes = 0u64;
    loop {
        let n = f
            .read(&mut buf)
            .with_context(|| format!("failed to read {} to digest it", path.display()))?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
        bytes += n as u64;
    }
    Ok(FileDigest {
        path: path.display().to_string(),
        bytes,
        sha256: hex(&h.finalize()),
    })
}

fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

/// The run's input files digested on a thread of their own, started before pass 1 and joined
/// when the run record is written.
pub(crate) struct InputDigest(JoinHandle<Result<Vec<FileDigest>>>);

impl InputDigest {
    pub(crate) fn spawn(paths: Vec<PathBuf>) -> Self {
        InputDigest(std::thread::spawn(move || {
            paths.iter().map(|p| sha256_file(p)).collect()
        }))
    }

    /// The digests, in the order the paths were given. A read error is the run's error: the
    /// record would otherwise vouch for an input it could not measure.
    pub(crate) fn join(self) -> Result<Vec<FileDigest>> {
        self.0
            .join()
            .map_err(|_| anyhow::anyhow!("the input digest thread panicked"))?
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// FIPS 180-4 test vectors, through the same path a file takes.
    #[test]
    fn sha256_matches_the_fips_180_4_vectors() {
        let dir = tempfile::TempDir::new().unwrap();
        for (input, want) in [
            (
                "",
                "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
            ),
            (
                "abc",
                "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
            ),
            (
                "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq",
                "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
            ),
        ] {
            let p = dir.path().join("f");
            std::fs::write(&p, input).unwrap();
            let d = sha256_file(&p).unwrap();
            assert_eq!(d.sha256, want, "{input:?}");
            assert_eq!(d.bytes, input.len() as u64);
        }
    }

    /// A file larger than the read buffer is digested whole: one million `a`s (FIPS 180-4).
    #[test]
    fn a_file_larger_than_the_buffer_is_digested_whole() {
        let dir = tempfile::TempDir::new().unwrap();
        let p = dir.path().join("a");
        std::fs::write(&p, vec![b'a'; 1_000_000]).unwrap();
        let d = sha256_file(&p).unwrap();
        assert_eq!(
            d.sha256,
            "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"
        );
        assert_eq!(d.bytes, 1_000_000);
        let joined = InputDigest::spawn(vec![p.clone(), p]).join().unwrap();
        assert_eq!(joined.len(), 2);
        assert_eq!(joined[0], d);
    }

    /// A missing input is an error naming the file, not an empty digest.
    #[test]
    fn a_missing_file_is_an_error_naming_it() {
        let e = InputDigest::spawn(vec![PathBuf::from("/nonexistent/x.bam")])
            .join()
            .unwrap_err()
            .to_string();
        assert!(e.contains("/nonexistent/x.bam"), "{e}");
    }
}
