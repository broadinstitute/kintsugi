//! Shared inputs for the indexing tests: sequences, a FASTA writer and a string-based canonical
//! k-mer encoder that does not use the crate's own iterator.

use std::path::{Path, PathBuf};

/// A deterministic pseudo-random ACGT sequence.
pub fn dna(seed: u64, n: usize) -> Vec<u8> {
    let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x >> 33) as usize % 4]
        })
        .collect()
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            o => *o,
        })
        .collect()
}

/// 2-bit encoding with A=0 C=1 G=2 T=3, leftmost base most significant.
pub fn encode(s: &[u8]) -> u64 {
    s.iter().fold(0u64, |acc, b| {
        (acc << 2)
            | match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => panic!("not ACGT"),
            }
    })
}

/// The canonical (smaller of forward and reverse-complement) encoding of one window.
pub fn canon(s: &[u8]) -> u64 {
    encode(s).min(encode(&revcomp(s)))
}

/// `(canonical k-mer, start)` of every window of `seq` made only of A, C, G and T.
pub fn windows(seq: &[u8], k: usize) -> Vec<(u64, usize)> {
    if seq.len() < k {
        return Vec::new();
    }
    (0..=seq.len() - k)
        .filter(|&i| seq[i..i + k].iter().all(|b| b"ACGT".contains(b)))
        .map(|i| (canon(&seq[i..i + k]), i))
        .collect()
}

/// Write a FASTA with `width` bases per line and the matching `.fai` (name, length, offset,
/// line bases, line width). Returns the FASTA path (`<dir>/<file>`).
pub fn write_fasta(dir: &Path, file: &str, seqs: &[(&str, &[u8])], width: usize) -> PathBuf {
    let fa = dir.join(file);
    let mut text: Vec<u8> = Vec::new();
    let mut fai = String::new();
    for (name, seq) in seqs {
        text.extend_from_slice(format!(">{name}\n").as_bytes());
        let offset = text.len();
        for chunk in seq.chunks(width) {
            text.extend_from_slice(chunk);
            text.push(b'\n');
        }
        fai.push_str(&format!(
            "{name}\t{}\t{offset}\t{width}\t{}\n",
            seq.len(),
            width + 1
        ));
    }
    std::fs::write(&fa, text).unwrap();
    std::fs::write(format!("{}.fai", fa.display()), fai).unwrap();
    fa
}
