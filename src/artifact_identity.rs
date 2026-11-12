//! Build fingerprints for the artifacts `kintsugi` builds (the fusion index, the reference k-mer
//! filter and the reference positions sidecar), and the load-time check that a run's artifacts,
//! its `--reference` and its BAM header describe one assembly.
//!
//! # Why
//!
//! The k-mer size and the index's builder version were the only identity a run checked. Nothing
//! tied the index, the filter, the sidecar, the reference and the reads to one genome, and the
//! index recorded only some of the parameters it was built with. An index built with other
//! uniqueness settings, or a filter built from another assembly, loaded and ran cleanly with
//! changed calls and no message. A run that leaves the default configuration must say so.
//!
//! # What is stamped
//!
//! Every artifact written by a builder carries, in its `meta` table:
//!
//! - `build_params`: every build parameter that shapes the artifact, and the builder version, as
//!   a JSON object with sorted keys (inputs that are files are recorded by content digest and
//!   never by path, since a path says where a file was, not what it held);
//! - `assembly_digest`: SHA-256 over every contig of the source FASTA's `.fai`, in order, as its
//!   name, length and SAM `M5` (the MD5 of its uppercased sequence), so the digest names the
//!   bases and not only the contig list; the list itself, with each contig's `M5`, is in an
//!   `assembly_contigs` table;
//! - `build_fingerprint`: SHA-256 over the fingerprint schema, the artifact kind, the assembly
//!   digest and the build parameters, which identifies one build configuration on one assembly;
//! - `fingerprint_schema`: `2` for everything the current builders write. Schema 1 (before
//!   per-contig `M5`) took the assembly digest over names and lengths alone; such an artifact
//!   still loads, its names and lengths checked and its bases `unverified`. A newer schema is
//!   refused rather than checked by the wrong rules;
//! - `builder_commit` and `builder_dirty`: the git commit and dirty flag of the binary that built
//!   it (`kintsugi --version`). Disclosed at load, in provenance, and deliberately OUTSIDE the
//!   fingerprint: the fingerprint names a build configuration on an assembly, and two commits of
//!   one version building the same configuration would otherwise read as different artifacts.
//!   No load is refused for having been built by another commit; an artifact stamped before
//!   these rows existed reads `unrecorded`.
//!
//! At load the assembly digest and the fingerprint are recomputed from the stored contigs and
//! parameters. One that does not match its file's own contents means an edited or damaged file,
//! and is refused; so is a free `meta` row the loader configures itself from that disagrees with
//! the fingerprinted build parameter of the same name (`check_meta_rows_match_build_params`).
//! `--reference` is digested the same way (per-contig `M5`) on every run.
//!
//! # Assembly checks
//!
//! Contig lists are compared contig by contig, not by digest equality: a primary-only FASTA and
//! the full assembly it came from are the same genome, and a BAM header routinely lists more
//! contigs than an artifact was built from. The definite mismatch is a contig that both sides
//! name with different lengths (hg19 against hg38, say), or with equal lengths and different
//! `M5` where both sides carry one (another FASTA of the same assembly: an analysis set, a
//! hard-masked or edited copy). A BAM header carries `M5` only where its `@SQ` lines do; a
//! malformed one is not compared, with a warning. When the two sides share no name, the names
//! are compared again with a leading `chr` removed, which catches the other common pairing (b37
//! `1` against hg38 `chr1`). The mitochondrion is left out of that second
//! pass: it is irrelevant to fusion calling, and hg19 and b37 share every nuclear length and
//! differ only there. Sides that agree only under that second pass are the same genome under two
//! naming conventions, and a run refuses them too: everything downstream joins on the name, so
//! the gene chromosomes would be missing from the BAM and the reference, and the named class,
//! the VAF and the reference rescue would be silently empty. Sides that share no contig under
//! either rule cannot be compared. Where the run joins the two by contig name — the positions
//! sidecar against any other input (the BAM header included), any artifact against
//! `--reference` — that is refused too (*change after v0.1.26, audit 7 D4-2:* it was a warning,
//! which let a sidecar built from a differently named FASTA through). The remaining pairs (the
//! BAM header against the index or the filter, the index against the filter) only warn.
//!
//! Separately, every chromosome the index's gene table names must be present, under that name,
//! in the BAM header and in `--reference` when they have contig lists. This also covers an index
//! built before contig lists were recorded.
//!
//! # Artifacts built before fingerprints
//!
//! They load. Each one gets one warning naming what cannot be checked, and the provenance record
//! says `unverified`. A legacy positions sidecar still carries its primary contigs with lengths,
//! so its assembly is compared even though its build parameters cannot be verified.
//!
//! # `--require-artifact-fingerprints`
//!
//! Refuses, where a run without it only warns: an artifact with no build fingerprint; one
//! fingerprinted under schema 1 (no per-contig `M5`); a positions sidecar whose recorded
//! `sample_mod` (sampling stride) is not the default, or is unrecorded (audit 7
//! C7-005); and a reference k-mer filter too small for its consumers (one whose estimated
//! false-positive rate puts a clean junction's intact novel run over its miss budget, i.e. built
//! at too few `--bits-per-kmer`; audit 8 G4-1). The first three are checked here (`check_run`);
//! the filter's size is checked where the filter loads (`fusions::detect_fusions`).

use std::collections::BTreeMap;
use std::io::Read;
use std::path::Path;

use anyhow::{bail, Context, Result};
use duckdb::Connection;

/// The version of the fingerprint material. A file stamped under a newer schema is refused
/// rather than checked against the wrong rules.
/// Schema 2 (X-3) adds each contig's sequence digest (SAM `M5`) to the material; schema-1
/// artifacts stay readable, with their content `unverified`.
pub(crate) const FINGERPRINT_SCHEMA: &str = "2";
const FINGERPRINT_SCHEMA_NAMES_ONLY: &str = "1";
const CONTIG_TABLE: &str = "assembly_contigs";

pub(crate) const KIND_INDEX: &str = "fusion_index";
pub(crate) const KIND_REFERENCE_KMERS: &str = "reference_kmers";
pub(crate) const KIND_REFERENCE_POSITIONS: &str = "reference_positions";

// ---------------------------------------------------------------------------------------------
// SHA-256 (FIPS 180-4). Implemented here rather than taken as a dependency: it is ~60 lines,
// checked against the standard test vectors below, and the build keeps its dependency
// set small and pinned.
// ---------------------------------------------------------------------------------------------

const K256: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

pub(crate) struct Sha256 {
    h: [u32; 8],
    buf: [u8; 64],
    n_buf: usize,
    n_bytes: u64,
}

impl Sha256 {
    pub(crate) fn new() -> Self {
        Sha256 {
            h: [
                0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
                0x5be0cd19,
            ],
            buf: [0; 64],
            n_buf: 0,
            n_bytes: 0,
        }
    }

    fn block(&mut self, b: &[u8; 64]) {
        let mut w = [0u32; 64];
        for (i, c) in b.as_chunks::<4>().0.iter().enumerate() {
            w[i] = u32::from_be_bytes(*c);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let [mut a, mut bb, mut c, mut d, mut e, mut f, mut g, mut h] = self.h;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ (!e & g);
            let t1 = h
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K256[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & bb) ^ (a & c) ^ (bb & c);
            let t2 = s0.wrapping_add(maj);
            h = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = bb;
            bb = a;
            a = t1.wrapping_add(t2);
        }
        for (s, v) in self.h.iter_mut().zip([a, bb, c, d, e, f, g, h]) {
            *s = s.wrapping_add(v);
        }
    }

    pub(crate) fn update(&mut self, mut data: &[u8]) {
        self.n_bytes += data.len() as u64;
        if self.n_buf > 0 {
            let take = (64 - self.n_buf).min(data.len());
            self.buf[self.n_buf..self.n_buf + take].copy_from_slice(&data[..take]);
            self.n_buf += take;
            data = &data[take..];
            if self.n_buf == 64 {
                let b = self.buf;
                self.block(&b);
                self.n_buf = 0;
            }
        }
        while data.len() >= 64 {
            let mut b = [0u8; 64];
            b.copy_from_slice(&data[..64]);
            self.block(&b);
            data = &data[64..];
        }
        self.buf[..data.len()].copy_from_slice(data);
        self.n_buf += data.len();
    }

    /// The digest as lowercase hex.
    pub(crate) fn hex(mut self) -> String {
        let bits = self.n_bytes.wrapping_mul(8);
        let mut pad = vec![0x80u8];
        while (self.n_bytes as usize + pad.len()) % 64 != 56 {
            pad.push(0);
        }
        pad.extend_from_slice(&bits.to_be_bytes());
        let n = self.n_bytes;
        self.update(&pad);
        self.n_bytes = n;
        self.h.iter().map(|w| format!("{w:08x}")).collect()
    }
}

/// `sha256:<hex>` of a byte string.
pub(crate) fn sha256_tagged(data: &[u8]) -> String {
    let mut s = Sha256::new();
    s.update(data);
    format!("sha256:{}", s.hex())
}

/// `sha256:<hex>` of a file's bytes, streamed.
pub(crate) fn file_sha256(path: &Path) -> Result<String> {
    let mut f =
        std::fs::File::open(path).with_context(|| format!("cannot read {}", path.display()))?;
    let mut s = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        s.update(&buf[..n]);
    }
    Ok(format!("sha256:{}", s.hex()))
}

// ---------------------------------------------------------------------------------------------
// MD5 (RFC 1321), for the SAM `M5` per-contig digest. In-crate for the same reason as SHA-256.
// MD5 is the digest the rest of the ecosystem records for a contig (SAM/CRAM `@SQ M5`, Picard
// `.dict`); the threat model is an accidental mismatch, not an adversary.
// ---------------------------------------------------------------------------------------------

const MD5_S: [u32; 64] = [
    7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 5, 9, 14, 20, 5, 9, 14, 20, 5, 9,
    14, 20, 5, 9, 14, 20, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 6, 10, 15,
    21, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21,
];

const MD5_K: [u32; 64] = [
    0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee, 0xf57c0faf, 0x4787c62a, 0xa8304613, 0xfd469501,
    0x698098d8, 0x8b44f7af, 0xffff5bb1, 0x895cd7be, 0x6b901122, 0xfd987193, 0xa679438e, 0x49b40821,
    0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa, 0xd62f105d, 0x02441453, 0xd8a1e681, 0xe7d3fbc8,
    0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed, 0xa9e3e905, 0xfcefa3f8, 0x676f02d9, 0x8d2a4c8a,
    0xfffa3942, 0x8771f681, 0x6d9d6122, 0xfde5380c, 0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70,
    0x289b7ec6, 0xeaa127fa, 0xd4ef3085, 0x04881d05, 0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665,
    0xf4292244, 0x432aff97, 0xab9423a7, 0xfc93a039, 0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1,
    0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1, 0xf7537e82, 0xbd3af235, 0x2ad7d2bb, 0xeb86d391,
];

pub(crate) struct Md5 {
    h: [u32; 4],
    buf: [u8; 64],
    n_buf: usize,
    n_bytes: u64,
}

impl Md5 {
    pub(crate) fn new() -> Self {
        Md5 {
            h: [0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476],
            buf: [0; 64],
            n_buf: 0,
            n_bytes: 0,
        }
    }

    fn block(h: &mut [u32; 4], b: &[u8]) {
        let mut m = [0u32; 16];
        for (i, c) in b.as_chunks::<4>().0.iter().enumerate() {
            m[i] = u32::from_le_bytes(*c);
        }
        let [mut a, mut bb, mut c, mut d] = *h;
        // One loop per round (no per-step branch on the round), as RFC 1321 writes it.
        macro_rules! step {
            ($f:expr, $i:expr, $g:expr) => {{
                let f = $f
                    .wrapping_add(a)
                    .wrapping_add(MD5_K[$i])
                    .wrapping_add(m[$g]);
                a = d;
                d = c;
                c = bb;
                bb = bb.wrapping_add(f.rotate_left(MD5_S[$i]));
            }};
        }
        for i in 0..16 {
            step!((bb & c) | (!bb & d), i, i);
        }
        for i in 16..32 {
            step!((d & bb) | (!d & c), i, (5 * i + 1) % 16);
        }
        for i in 32..48 {
            step!(bb ^ c ^ d, i, (3 * i + 5) % 16);
        }
        for i in 48..64 {
            step!(c ^ (bb | !d), i, (7 * i) % 16);
        }
        for (s, v) in h.iter_mut().zip([a, bb, c, d]) {
            *s = s.wrapping_add(v);
        }
    }

    pub(crate) fn update(&mut self, mut data: &[u8]) {
        self.n_bytes += data.len() as u64;
        if self.n_buf > 0 {
            let take = (64 - self.n_buf).min(data.len());
            self.buf[self.n_buf..self.n_buf + take].copy_from_slice(&data[..take]);
            self.n_buf += take;
            data = &data[take..];
            if self.n_buf == 64 {
                let b = self.buf;
                Self::block(&mut self.h, &b);
                self.n_buf = 0;
            }
        }
        let (blocks, rest) = data.as_chunks::<64>();
        for b in blocks {
            Self::block(&mut self.h, b);
        }
        self.buf[self.n_buf..self.n_buf + rest.len()].copy_from_slice(rest);
        self.n_buf += rest.len();
    }

    /// The digest as lowercase hex (32 characters), as SAM `M5` writes it.
    pub(crate) fn hex(mut self) -> String {
        let bits = self.n_bytes.wrapping_mul(8);
        let mut pad = vec![0x80u8];
        while (self.n_bytes as usize + pad.len()) % 64 != 56 {
            pad.push(0);
        }
        pad.extend_from_slice(&bits.to_le_bytes());
        self.update(&pad);
        self.h
            .iter()
            .flat_map(|w| w.to_le_bytes())
            .map(|b| format!("{b:02x}"))
            .collect()
    }
}

/// A SAM `M5` value: 32 lowercase hex digits.
fn is_m5(s: &str) -> bool {
    s.len() == 32 && s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
}

/// The SAM `M5` of one contig of an indexed FASTA: MD5 of its sequence uppercased, with all
/// whitespace (line breaks included) removed and every other character kept as it is (N and the
/// other IUPAC codes are content). The bytes are the ones the `.fai` addresses, i.e. exactly the
/// bases every reader of the FASTA in this crate is served (`IndexedFasta`). A `.fai` that does
/// not describe the file (a contig holding another number of bases, a header inside the span,
/// sequence after it) is refused: the FASTA was changed after it was indexed.
fn contig_md5(fasta: &Path, name: &str, len: u64, span: (u64, u64)) -> Result<String> {
    use std::io::{Seek, SeekFrom};
    let stale = || {
        format!(
            "{}: contig {name} does not match its .fai (the FASTA was changed after it was \
             indexed); re-index it with `samtools faidx`",
            fasta.display()
        )
    };
    let mut f =
        std::fs::File::open(fasta).with_context(|| format!("cannot read {}", fasta.display()))?;
    f.seek(SeekFrom::Start(span.0))
        .with_context(|| format!("seek failed in {} for {name}", fasta.display()))?;
    let mut md5 = Md5::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut clean: Vec<u8> = Vec::with_capacity(1 << 20);
    let mut remaining = span.1 - span.0;
    let mut n = 0u64;
    while remaining > 0 {
        let want = remaining.min(buf.len() as u64) as usize;
        f.read_exact(&mut buf[..want]).with_context(stale)?;
        clean.clear();
        for &b in &buf[..want] {
            if b.is_ascii_whitespace() {
                continue;
            }
            if b == b'>' {
                bail!("{}", stale());
            }
            clean.push(b.to_ascii_uppercase());
        }
        n += clean.len() as u64;
        md5.update(&clean);
        remaining -= want as u64;
    }
    if n != len {
        bail!("{} ({n} bases where the .fai says {len})", stale());
    }
    // After the contig: only whitespace, then the next header or the end of the file.
    let mut tail = [0u8; 4096];
    loop {
        let k = f
            .read(&mut tail)
            .with_context(|| format!("cannot read {}", fasta.display()))?;
        if k == 0 {
            break;
        }
        match tail[..k].iter().find(|b| !b.is_ascii_whitespace()) {
            Some(b'>') => break,
            Some(_) => bail!("{} (more bases follow the span it records)", stale()),
            None => continue,
        }
    }
    Ok(md5.hex())
}

// ---------------------------------------------------------------------------------------------
// Assemblies
// ---------------------------------------------------------------------------------------------

/// A contig list, in its source's order, with the per-contig sequence digests the source records.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Assembly {
    pub(crate) contigs: Vec<(String, u64)>,
    /// SAM `M5` per contig (lowercase hex), by name: every contig of a digested FASTA and of an
    /// artifact stamped under fingerprint schema 2; the `@SQ` lines that carry one for a BAM
    /// header; none for an artifact stamped under schema 1 or before fingerprints.
    pub(crate) md5: BTreeMap<String, String>,
    /// For a BAM header: the `@SQ` lines whose `M5` is not a 32-hex digest, so not in `md5` and
    /// not compared (`sq_m5_and_malformed`). Provenance names them (fix review F4-5).
    pub(crate) md5_malformed: Vec<String>,
}

impl Assembly {
    /// Names and lengths only, no digests.
    pub(crate) fn names_lengths(contigs: Vec<(String, u64)>) -> Self {
        Assembly {
            contigs,
            md5: BTreeMap::new(),
            md5_malformed: Vec::new(),
        }
    }

    /// Every contig of a FASTA's `.fai`, in order, each with the SAM `M5` of its sequence
    /// (`contig_md5`), digested in parallel per contig on the current rayon pool. The FASTA is
    /// read once; hg38 is a few seconds.
    pub(crate) fn from_fasta(fasta: &Path) -> Result<Self> {
        use rayon::prelude::*;
        let fai = crate::build_fusion_index::IndexedFasta::open(fasta)?;
        let contigs: Vec<(String, u64)> = fai
            .contigs()
            .into_iter()
            .map(|(n, l)| (n, l as u64))
            .collect();
        let spans: Vec<(u64, u64)> = contigs
            .iter()
            .map(|(n, _)| {
                fai.byte_span(n)
                    .with_context(|| format!("contig {n} has no .fai entry"))
            })
            .collect::<Result<_>>()?;
        let md5: Vec<String> = contigs
            .par_iter()
            .zip(spans.par_iter())
            .with_max_len(1)
            .map(|((n, l), s)| contig_md5(fasta, n, *l, *s))
            .collect::<Result<_>>()?;
        Ok(Assembly {
            md5: contigs.iter().map(|(n, _)| n.clone()).zip(md5).collect(),
            contigs,
            md5_malformed: Vec::new(),
        })
    }

    /// `sha256:` over `name\tlength\n` per contig, in order: the assembly by names and lengths
    /// (fingerprint schema 1's material, and every `*_assembly` provenance value).
    pub(crate) fn digest(&self) -> String {
        let mut s = Sha256::new();
        for (n, l) in &self.contigs {
            s.update(format!("{n}\t{l}\n").as_bytes());
        }
        format!("sha256:{}", s.hex())
    }

    /// `sha256:` over `name\tlength\tmd5\n` per contig, in order: the assembly by content
    /// (fingerprint schema 2's material). `None` unless every contig carries a digest.
    pub(crate) fn content_digest(&self) -> Option<String> {
        let mut s = Sha256::new();
        for (n, l) in &self.contigs {
            let m = self.md5.get(n)?;
            s.update(format!("{n}\t{l}\t{m}\n").as_bytes());
        }
        Some(format!("sha256:{}", s.hex()))
    }

    /// `sha256:… (N contigs)` over the content, for provenance; `None` without digests.
    pub(crate) fn describe_content(&self) -> Option<String> {
        self.content_digest()
            .map(|d| format!("{d} ({} contigs)", self.contigs.len()))
    }

    /// Every contig is a primary chromosome (1-22, X, Y, M/MT, with or without `chr`): what a
    /// FASTA filtered by `filter-primary-contigs` looks like (the same predicate).
    pub(crate) fn primary_only(&self) -> bool {
        self.contigs
            .iter()
            .all(|(n, _)| crate::filter_primary_contigs::is_primary_contig(n))
    }

    /// `sha256:… (N contigs)`, for provenance.
    pub(crate) fn describe(&self) -> String {
        format!("{} ({} contigs)", self.digest(), self.contigs.len())
    }
}

/// How two contig lists relate.
#[derive(Debug, PartialEq, Eq)]
pub(crate) enum Compat {
    /// Every contig both name has the same length.
    Consistent { shared: usize },
    /// No shared name; with `chr` removed they agree. The same genome under two naming
    /// conventions, which a run refuses: every lookup downstream joins on the contig name.
    /// `example` is one contig as each side names it.
    ConsistentOtherNaming {
        shared: usize,
        example: (String, String),
    },
    /// No contig in common under either rule: nothing to compare.
    Disjoint,
}

pub(crate) fn normalized(name: &str) -> Option<String> {
    let c = name.strip_prefix("chr").unwrap_or(name);
    // The mitochondrion is excluded from the cross-naming pass (module docs).
    if matches!(c, "M" | "MT") {
        return None;
    }
    Some(c.to_string())
}

/// The sequence-content conflict between two contigs the sides pair up (same length), if both
/// carry a digest and the digests differ.
fn content_conflict(a: &Assembly, na: &str, b: &Assembly, nb: &str, len: u64) -> Option<String> {
    let (ma, mb) = (a.md5.get(na)?, b.md5.get(nb)?);
    (ma != mb).then(|| {
        let name = if na == nb {
            format!("contig {na}")
        } else {
            format!("contig {na} (named {nb} in the other)")
        };
        format!(
            "{name} is {len} bp in both but holds different bases: M5 {ma} in one and {mb} in \
             the other"
        )
    })
}

/// Compare two contig lists. `Err` names the first conflicting contig: a definite mismatch, by
/// length, or by sequence content where both sides carry the contig's `M5`.
pub(crate) fn compare(a: &Assembly, b: &Assembly) -> std::result::Result<Compat, String> {
    let bmap: BTreeMap<&str, u64> = b.contigs.iter().map(|(n, l)| (n.as_str(), *l)).collect();
    let mut shared = 0usize;
    for (n, la) in &a.contigs {
        if let Some(lb) = bmap.get(n.as_str()) {
            if la != lb {
                return Err(format!(
                    "contig {n} is {la} bp in one and {lb} bp in the other"
                ));
            }
            if let Some(why) = content_conflict(a, n, b, n, *la) {
                return Err(why);
            }
            shared += 1;
        }
    }
    if shared > 0 {
        return Ok(Compat::Consistent { shared });
    }
    let mut example: Option<(String, String)> = None;
    let bnorm: BTreeMap<String, (&str, u64)> = b
        .contigs
        .iter()
        .filter_map(|(n, l)| normalized(n).map(|k| (k, (n.as_str(), *l))))
        .collect();
    for (n, la) in &a.contigs {
        let Some(k) = normalized(n) else { continue };
        if let Some((nb, lb)) = bnorm.get(&k) {
            if la != lb {
                return Err(format!(
                    "contig {n} is {la} bp in one and {nb} is {lb} bp in the other"
                ));
            }
            if let Some(why) = content_conflict(a, n, b, nb, *la) {
                return Err(why);
            }
            shared += 1;
            example.get_or_insert_with(|| (n.clone(), nb.to_string()));
        }
    }
    Ok(match example {
        Some(example) if shared > 0 => Compat::ConsistentOtherNaming { shared, example },
        _ => Compat::Disjoint,
    })
}

// ---------------------------------------------------------------------------------------------
// Stamping and reading
// ---------------------------------------------------------------------------------------------

/// The fingerprint material under `schema`. Schema 1's assembly digest is over names and
/// lengths (`Assembly::digest`); schema 2's over names, lengths and per-contig `M5`
/// (`Assembly::content_digest`), so a schema-2 fingerprint binds the build to the bases.
fn fingerprint_material(
    schema: &str,
    kind: &str,
    assembly_digest: &str,
    params_json: &str,
) -> String {
    format!(
        "kintsugi artifact fingerprint v{schema}\nartifact={kind}\n\
         assembly={assembly_digest}\nparams={params_json}\n"
    )
}

/// Write the fingerprint rows into `conn`'s existing `meta` table and the contig list, with each
/// contig's `M5`, into a new `assembly_contigs` table. `assembly` must carry a digest for every
/// contig (`Assembly::from_fasta`). `params` gains `builder_version`. Returns the fingerprint.
pub(crate) fn stamp(
    conn: &Connection,
    kind: &str,
    assembly: &Assembly,
    params: &BTreeMap<String, String>,
) -> Result<String> {
    let mut params = params.clone();
    params.insert(
        "builder_version".into(),
        env!("CARGO_PKG_VERSION").to_string(),
    );
    let params_json = serde_json::to_string(&params)?;
    let digest = assembly
        .content_digest()
        .context("cannot stamp an artifact whose contigs carry no sequence digest")?;
    let fp = sha256_tagged(
        fingerprint_material(FINGERPRINT_SCHEMA, kind, &digest, &params_json).as_bytes(),
    );
    conn.execute_batch(&format!(
        "CREATE TABLE {CONTIG_TABLE} (ord INTEGER, name VARCHAR, length UBIGINT, md5 VARCHAR);"
    ))?;
    {
        let mut app = conn.appender(CONTIG_TABLE)?;
        for (i, (n, l)) in assembly.contigs.iter().enumerate() {
            app.append_row(duckdb::params![i as i32, n, *l, assembly.md5[n]])?;
        }
        app.flush()?;
    }
    for (k, v) in [
        ("fingerprint_schema", FINGERPRINT_SCHEMA.to_string()),
        ("assembly_digest", digest),
        ("build_params", params_json),
        ("build_fingerprint", fp.clone()),
        // Disclosure only, outside the fingerprint material (module docs).
        (
            "builder_commit",
            crate::fusion_report::BUILD_COMMIT.to_string(),
        ),
        (
            "builder_dirty",
            crate::fusion_report::BUILD_DIRTY.to_string(),
        ),
    ] {
        conn.execute(
            "INSERT INTO meta (key, value) VALUES (?, ?)",
            duckdb::params![k, v],
        )?;
    }
    Ok(fp)
}

/// Refuse an artifact whose free `meta` row `key` (read by the loader to configure itself) differs
/// from the fingerprinted build parameter of the same name, for every key in `keys` that the
/// build parameters record. The fingerprint covers `build_params`, not these rows, so an edited
/// row used to pass the identity check and change every answer (audit 7 C7-080). An artifact
/// with no `build_params` (built before fingerprints) has nothing to compare against and passes
/// here; `--require-artifact-fingerprints` refuses it.
pub(crate) fn check_meta_rows_match_build_params(
    conn: &Connection,
    path: &Path,
    keys: &[&str],
) -> Result<()> {
    let row = |key: &str| -> Result<Option<String>> {
        let mut st = conn.prepare("SELECT value FROM meta WHERE key = ?")?;
        let mut rows = st.query([key])?;
        Ok(match rows.next()? {
            Some(r) => Some(r.get(0)?),
            None => None,
        })
    };
    let Some(json) = row("build_params")? else {
        return Ok(());
    };
    let params: BTreeMap<String, String> = serde_json::from_str(&json)
        .with_context(|| format!("{}: its build_params are not a JSON object", path.display()))?;
    for key in keys {
        let (Some(want), Some(got)) = (params.get(*key), row(key)?) else {
            continue;
        };
        if &got != want {
            anyhow::bail!(
                "{}: its meta row {key} = {got} disagrees with the fingerprinted build parameter \
                 {key} = {want}. The file was edited after it was built; rebuild it.",
                path.display()
            );
        }
    }
    Ok(())
}

/// Stamp an artifact a builder has just written and closed: `stamp` on a fresh connection.
pub(crate) fn stamp_file(
    path: &Path,
    kind: &str,
    assembly: &Assembly,
    params: &BTreeMap<String, String>,
) -> Result<String> {
    let conn = Connection::open(path)
        .with_context(|| format!("failed to reopen {} to stamp it", path.display()))?;
    let fp = stamp(&conn, kind, assembly, params)
        .with_context(|| format!("failed to stamp {}", path.display()))?;
    conn.close()
        .map_err(|(_, e)| e)
        .with_context(|| format!("failed to close {} after stamping it", path.display()))?;
    tracing::info!(artifact = kind, fingerprint = %fp, assembly = %assembly.describe(), "build fingerprint stamped");
    Ok(fp)
}

/// A `BTreeMap<String, String>` from `(key, value)` pairs.
pub(crate) fn params<const N: usize>(kv: [(&str, String); N]) -> BTreeMap<String, String> {
    kv.into_iter().map(|(k, v)| (k.to_string(), v)).collect()
}

/// What an artifact says about itself.
#[derive(Clone, Debug)]
pub(crate) struct ArtifactIdentity {
    pub(crate) kind: &'static str,
    pub(crate) builder_version: Option<String>,
    /// The building binary's git commit and dirty flag (`builder_commit`, `builder_dirty` in
    /// `meta`): disclosed, never checked. `None` for an artifact stamped before they existed.
    pub(crate) builder_commit: Option<(String, String)>,
    /// The verified build fingerprint; `None` for an artifact built before fingerprints.
    pub(crate) fingerprint: Option<String>,
    /// The contig list the artifact was built on, when it records one.
    pub(crate) assembly: Option<Assembly>,
    /// The fingerprinted build parameters, or for a legacy artifact every `meta` row it has.
    pub(crate) params: BTreeMap<String, String>,
}

impl ArtifactIdentity {
    fn label(&self) -> &'static str {
        match self.kind {
            KIND_INDEX => "fusion index",
            KIND_REFERENCE_KMERS => "reference k-mer filter",
            _ => "reference positions sidecar",
        }
    }

    /// The artifact's recorded sequence content (`sha256:… (N contigs)` over its contigs' names,
    /// lengths and `M5`), or `None` for one stamped under schema 1 or before fingerprints.
    pub(crate) fn content(&self) -> Option<String> {
        self.assembly.as_ref().and_then(Assembly::describe_content)
    }

    /// Provenance values: builder version, builder commit, builder dirty flag, fingerprint,
    /// assembly, content, build parameters.
    pub(crate) fn provenance_values(&self) -> [String; 7] {
        let (commit, dirty) = self
            .builder_commit
            .clone()
            .unwrap_or_else(|| ("unrecorded".into(), "unrecorded".into()));
        [
            self.builder_version
                .clone()
                .unwrap_or_else(|| "unrecorded".into()),
            commit,
            dirty,
            self.fingerprint
                .clone()
                .unwrap_or_else(|| "unverified".into()),
            self.assembly
                .as_ref()
                .map(Assembly::describe)
                .unwrap_or_else(|| "unrecorded".into()),
            self.content().unwrap_or_else(|| "unverified".into()),
            serde_json::to_string(&self.params).unwrap_or_default(),
        ]
    }
}

fn has_table(conn: &Connection, name: &str) -> bool {
    conn.query_row(
        "SELECT count(*) FROM duckdb_tables() WHERE table_name = ?",
        duckdb::params![name],
        |r| r.get::<_, i64>(0),
    )
    .map(|n| n > 0)
    .unwrap_or(false)
}

fn meta_rows(conn: &Connection) -> Result<BTreeMap<String, String>> {
    let mut out = BTreeMap::new();
    if !has_table(conn, "meta") {
        return Ok(out);
    }
    let mut st = conn.prepare("SELECT key, value FROM meta")?;
    let mut rows = st.query([])?;
    while let Some(r) = rows.next()? {
        let k: String = r.get(0)?;
        let v: Option<String> = r.get(1)?;
        // First row wins, matching the loaders' `SELECT value ... WHERE key = ?`.
        out.entry(k).or_insert(v.unwrap_or_default());
    }
    Ok(out)
}

/// A contig list from `sql`'s `name, length` rows, plus `md5` as a third column when `with_md5`.
fn contig_table(conn: &Connection, sql: &str, with_md5: bool) -> Result<Assembly> {
    let mut st = conn.prepare(sql)?;
    let mut rows = st.query([])?;
    let mut asm = Assembly::names_lengths(Vec::new());
    while let Some(r) = rows.next()? {
        let name = r.get::<_, String>(0)?;
        if with_md5 {
            let m: Option<String> = r.get(2)?;
            match m {
                Some(m) if is_m5(&m) => {
                    asm.md5.insert(name.clone(), m);
                }
                _ => bail!(
                    "its {CONTIG_TABLE} table has no valid md5 for contig {name}: the file was \
                     edited or damaged after it was built; rebuild it"
                ),
            }
        }
        asm.contigs.push((name, r.get::<_, u64>(1)?));
    }
    Ok(asm)
}

/// Read and verify an artifact's identity from an open connection.
pub(crate) fn read_identity(conn: &Connection, kind: &'static str) -> Result<ArtifactIdentity> {
    let meta = meta_rows(conn)?;
    let builder_version = meta
        .get("kintsugi_version")
        .or_else(|| meta.get("geac_version"))
        .cloned();
    let builder_commit = meta.get("builder_commit").map(|c| {
        (
            c.clone(),
            meta.get("builder_dirty")
                .cloned()
                .unwrap_or_else(|| "unrecorded".into()),
        )
    });
    let Some(stored_fp) = meta.get("build_fingerprint") else {
        // Built before fingerprints. A positions sidecar still carries its contigs with lengths.
        let assembly = if kind == KIND_REFERENCE_POSITIONS && has_table(conn, "contigs") {
            Some(contig_table(
                conn,
                "SELECT name, length FROM contigs ORDER BY chrom_id",
                false,
            )?)
        } else {
            None
        };
        return Ok(ArtifactIdentity {
            kind,
            builder_version,
            builder_commit,
            fingerprint: None,
            assembly,
            params: meta,
        });
    };
    // Schema 2 carries per-contig digests; schema 1 (names and lengths only) still reads, with
    // its content unverified. A newer schema is refused rather than checked by the wrong rules.
    let schema = match meta.get("fingerprint_schema").map(String::as_str) {
        Some(s @ (FINGERPRINT_SCHEMA | FINGERPRINT_SCHEMA_NAMES_ONLY)) => s,
        other => bail!(
            "its build fingerprint uses schema {:?}; this kintsugi reads schemas \
             {FINGERPRINT_SCHEMA_NAMES_ONLY} and {FINGERPRINT_SCHEMA}",
            other.unwrap_or("(none)")
        ),
    };
    let with_md5 = schema == FINGERPRINT_SCHEMA;
    let params_json = meta
        .get("build_params")
        .context("it has a build_fingerprint but no build_params")?;
    let params: BTreeMap<String, String> =
        serde_json::from_str(params_json).context("its build_params are not a JSON object")?;
    anyhow::ensure!(
        has_table(conn, CONTIG_TABLE),
        "it has a build_fingerprint but no {CONTIG_TABLE} table"
    );
    let assembly = contig_table(
        conn,
        &format!(
            "SELECT name, length{} FROM {CONTIG_TABLE} ORDER BY ord",
            if with_md5 { ", md5" } else { "" }
        ),
        with_md5,
    )?;
    let digest = if with_md5 {
        assembly
            .content_digest()
            .context("a contig of its assembly_contigs table has no md5")?
    } else {
        assembly.digest()
    };
    if meta.get("assembly_digest") != Some(&digest) {
        bail!(
            "its assembly_digest does not match its {CONTIG_TABLE} table: the file was edited or \
             damaged after it was built; rebuild it"
        );
    }
    // Recompute from the canonical re-serialization, so key order in the stored text is moot.
    let canon = serde_json::to_string(&params)?;
    let fp = sha256_tagged(fingerprint_material(schema, kind, &digest, &canon).as_bytes());
    if &fp != stored_fp {
        bail!(
            "its build_fingerprint does not match its recorded build: the file was edited or \
             damaged after it was built; rebuild it"
        );
    }
    Ok(ArtifactIdentity {
        kind,
        builder_version,
        builder_commit,
        fingerprint: Some(fp),
        assembly: Some(assembly),
        params,
    })
}

/// Read an artifact's identity from its file, on a read-only connection of its own.
pub(crate) fn read_identity_at(path: &Path, kind: &'static str) -> Result<ArtifactIdentity> {
    let conn = Connection::open_with_flags(
        path,
        duckdb::Config::default().access_mode(duckdb::AccessMode::ReadOnly)?,
    )
    .with_context(|| format!("failed to open {} read-only", path.display()))?;
    read_identity(&conn, kind).with_context(|| format!("{} ({kind})", path.display()))
}

// ---------------------------------------------------------------------------------------------
// The run-time check
// ---------------------------------------------------------------------------------------------

/// What a `fusions` run established about its inputs' identity, for provenance.
#[derive(Clone, Debug)]
pub(crate) struct RunIdentity {
    pub(crate) index: ArtifactIdentity,
    pub(crate) reference_kmers: Option<ArtifactIdentity>,
    pub(crate) reference_positions: Option<ArtifactIdentity>,
    /// `--reference`'s `.fai` contigs, or why they are absent.
    pub(crate) reference: std::result::Result<Assembly, String>,
    /// The BAM header's `@SQ` contigs, or why they are absent.
    pub(crate) bam: std::result::Result<Assembly, String>,
    /// One line: which sides were compared, and which could not be.
    pub(crate) assembly_check: String,
    /// The sequence-content side of the check (`ContentCheck`).
    pub(crate) content: ContentCheck,
}

impl RunIdentity {
    pub(crate) fn artifact_values(a: Option<&ArtifactIdentity>) -> [String; 7] {
        a.map(ArtifactIdentity::provenance_values)
            .unwrap_or_else(|| std::array::from_fn(|_| "none".into()))
    }

    pub(crate) fn side_value(s: &std::result::Result<Assembly, String>) -> String {
        match s {
            Ok(a) => a.describe(),
            Err(why) => why.clone(),
        }
    }

    /// `--reference`'s content (`sha256:… (N contigs)`), or why there is none.
    pub(crate) fn reference_content(&self) -> String {
        match &self.reference {
            Ok(a) => a
                .describe_content()
                .unwrap_or_else(|| "not digested".into()),
            Err(why) => why.clone(),
        }
    }

    /// What the BAM header's `@SQ M5` tags give: `sha256:… (N contigs)` when every `@SQ` line
    /// carries one, how many do otherwise, or why there is nothing to compare.
    pub(crate) fn bam_content(&self) -> String {
        bam_content_value(&self.bam)
    }
}

fn bam_content_value(bam: &std::result::Result<Assembly, String>) -> String {
    // The @SQ lines whose M5 was not a digest (fix review F4-5: provenance said no line carried
    // one, naming the dropped tags only in the log).
    let malformed = |a: &Assembly| {
        let shown: Vec<&str> = a.md5_malformed.iter().take(5).map(String::as_str).collect();
        format!(
            "{} malformed @SQ M5 tag{} (not 32 hex digits) not compared: {}{}",
            a.md5_malformed.len(),
            if a.md5_malformed.len() == 1 { "" } else { "s" },
            shown.join(", "),
            if a.md5_malformed.len() > shown.len() {
                ", ..."
            } else {
                ""
            }
        )
    };
    match bam {
        Err(why) => why.clone(),
        Ok(a) if a.md5.is_empty() && a.md5_malformed.is_empty() => {
            "not compared: no @SQ line carries M5".into()
        }
        Ok(a) if a.md5.is_empty() => format!("not compared: {}", malformed(a)),
        Ok(a) => {
            let base = a.describe_content().unwrap_or_else(|| {
                format!(
                    "M5 on {} of {} @SQ lines; those are compared",
                    a.md5.len(),
                    a.contigs.len()
                )
            });
            if a.md5_malformed.is_empty() {
                base
            } else {
                format!("{base}; {}", malformed(a))
            }
        }
    }
}

/// The sequence-content outcome of a run's identity check, for provenance.
#[derive(Clone, Debug)]
pub(crate) struct ContentCheck {
    /// One line: the sides whose per-contig digests were compared and agreed, the artifacts
    /// whose content is unverified (no digests), and the sides with nothing to compare.
    pub(crate) check: String,
    /// `sha256:… (N contigs)` over `name\tlength\tmd5\n` of every contig whose digest was
    /// compared between at least two sides (one string per run, comparable across samples), or
    /// `none` when no digest was compared.
    pub(crate) digest: String,
}

/// Summarize the content comparison over sides that already passed `compare` pairwise (so every
/// digest two sides share agrees). `missing` names the sides with no digest to compare, each with
/// its reason.
fn content_check(sides: &[(&str, &Assembly)], missing: &[String]) -> ContentCheck {
    let digested: Vec<(&str, &Assembly)> = sides
        .iter()
        .copied()
        .filter(|(_, a)| !a.md5.is_empty())
        .collect();
    let mut n_sides: BTreeMap<&str, usize> = BTreeMap::new();
    for (_, a) in &digested {
        for n in a.md5.keys() {
            *n_sides.entry(n.as_str()).or_default() += 1;
        }
    }
    let mut seen = std::collections::BTreeSet::new();
    let mut compared: Vec<(&str, u64, &str)> = Vec::new();
    let mut verified: Vec<&str> = Vec::new();
    let mut unshared: Vec<&str> = Vec::new();
    for (label, a) in &digested {
        let mut any = false;
        for (n, l) in &a.contigs {
            let Some(m) = a.md5.get(n) else { continue };
            if n_sides[n.as_str()] < 2 {
                continue;
            }
            any = true;
            if seen.insert(n.as_str()) {
                compared.push((n.as_str(), *l, m.as_str()));
            }
        }
        if any {
            verified.push(label);
        } else {
            unshared.push(label);
        }
    }
    let mut check = if verified.is_empty() {
        "no sequence content compared".to_string()
    } else {
        format!(
            "verified: {} ({} contigs compared)",
            verified.join(", "),
            compared.len()
        )
    };
    let mut not: Vec<String> = missing.to_vec();
    not.extend(
        unshared
            .iter()
            .map(|l| format!("{l} (shares no digested contig with another side)")),
    );
    if !not.is_empty() {
        check.push_str(&format!("; not compared: {}", not.join(", ")));
    }
    let digest = if compared.is_empty() {
        "none".to_string()
    } else {
        let mut s = Sha256::new();
        for (n, l, m) in &compared {
            s.update(format!("{n}\t{l}\t{m}\n").as_bytes());
        }
        format!("sha256:{} ({} contigs)", s.hex(), compared.len())
    };
    ContentCheck { check, digest }
}

/// The BAM/CRAM header's `@SQ` names and lengths, with the `M5` tags of the lines that carry
/// one (header text only: identity, never alignment). `Err` says why there are none to compare.
fn bam_assembly(bam: &Path) -> std::result::Result<Assembly, String> {
    let h = match crate::reads_input::header(bam) {
        Ok(h) => h,
        Err(_) => return Err("unreadable here (the scan reports it)".into()),
    };
    let contigs: Vec<(String, u64)> = (0..h.target_count())
        .map(|t| {
            (
                String::from_utf8_lossy(h.tid2name(t)).into_owned(),
                h.target_len(t).unwrap_or(0),
            )
        })
        .collect();
    if contigs.is_empty() {
        return Err("no @SQ lines (unaligned input or FASTQ)".into());
    }
    let mut asm = Assembly::names_lengths(contigs);
    (asm.md5, asm.md5_malformed) = sq_m5_and_malformed(&String::from_utf8_lossy(h.as_bytes()));
    Ok(asm)
}

/// `SN -> M5` (lowercased) for every `@SQ` line of a SAM header text that carries a well-formed
/// `M5` (32 hex digits). A malformed `M5` is not a digest of anything: that contig's content is
/// not compared, with a warning naming the tag (audit 7 C7-082; it used to be compared as a digest
/// and the run refused with "holds different bases", blaming the reference).
/// Also returns the `@SQ` names whose `M5` was malformed, in header order (provenance names them:
/// fix review F4-5).
fn sq_m5_and_malformed(header: &str) -> (BTreeMap<String, String>, Vec<String>) {
    let mut out = BTreeMap::new();
    let mut malformed = Vec::new();
    for line in header.lines().filter(|l| l.starts_with("@SQ\t")) {
        let tag = |t: &str| line.split('\t').find_map(|f| f.strip_prefix(t));
        if let (Some(sn), Some(m5)) = (tag("SN:"), tag("M5:")) {
            let m5 = m5.trim().to_ascii_lowercase();
            if is_m5(&m5) {
                out.insert(sn.to_string(), m5);
            } else {
                malformed.push(sn.to_string());
                tracing::warn!(
                    contig = sn,
                    m5 = %m5,
                    "input @SQ M5 tag is not a 32-hex-digit digest; this contig's sequence content \
                     is not compared"
                );
            }
        }
    }
    (out, malformed)
}

/// The index's gene table names each gene's chromosome, and the run looks every one of those
/// names up in the BAM header (VAF) and in `--reference` (named breakends, anatomy, VCF REF).
/// Refuse a run where one is missing. This holds for an index built before contig lists were
/// recorded as well, which the pairwise comparison cannot check. A primary-only index against a
/// full header passes: only the index's names must be present. A side without a contig list
/// (FASTQ or unaligned input, no `.fai`) is not checked.
fn gene_chroms_present(
    index: &Path,
    reference: &std::result::Result<Assembly, String>,
    bam: &std::result::Result<Assembly, String>,
) -> Result<()> {
    let conn = Connection::open_with_flags(
        index,
        duckdb::Config::default().access_mode(duckdb::AccessMode::ReadOnly)?,
    )
    .with_context(|| format!("failed to open {} read-only", index.display()))?;
    let mut st = conn
        .prepare("SELECT DISTINCT chrom FROM genes ORDER BY chrom")
        .with_context(|| format!("{}: cannot read the gene table", index.display()))?;
    let chroms: Vec<String> = st
        .query_map([], |r| r.get::<_, String>(0))?
        .collect::<duckdb::Result<_>>()?;
    let mut problems = Vec::new();
    for (label, side) in [("BAM header", bam), ("--reference", reference)] {
        let Ok(asm) = side else { continue };
        let names: std::collections::BTreeSet<&str> =
            asm.contigs.iter().map(|(n, _)| n.as_str()).collect();
        let missing: Vec<&str> = chroms
            .iter()
            .map(String::as_str)
            .filter(|c| !names.contains(c))
            .collect();
        if missing.is_empty() {
            continue;
        }
        let shown = missing
            .iter()
            .take(5)
            .copied()
            .collect::<Vec<_>>()
            .join(", ");
        let more = if missing.len() > 5 {
            format!(" and {} more", missing.len() - 5)
        } else {
            String::new()
        };
        // Name the likely cause when the names match with `chr` added or removed.
        let normalized_names: std::collections::BTreeSet<String> = asm
            .contigs
            .iter()
            .filter_map(|(n, _)| normalized(n))
            .collect();
        let other_naming = missing
            .iter()
            .all(|c| normalized(c).is_some_and(|k| normalized_names.contains(&k)));
        problems.push(format!(
            "{label} lacks {} of the index's gene chromosome{} ({shown}{more}){}",
            missing.len(),
            if chroms.len() == 1 { "" } else { "s" },
            if other_naming {
                "; it names them with a different `chr` convention"
            } else {
                ""
            }
        ));
    }
    if !problems.is_empty() {
        bail!(
            "the fusion index's genes sit on contigs the run's inputs do not name:\n  {}\nEvery \
             lookup joins on the contig name, so these genes would silently lose their VAF, \
             named breakends and reference rescue. Use an index, BAM and reference that name \
             contigs the same way.",
            problems.join("\n  ")
        );
    }
    Ok(())
}

/// Read every artifact's identity, refuse definite assembly mismatches between any two of the
/// index, the filter, the positions sidecar, `--reference` and the BAM header, refuse
/// unfingerprinted artifacts under `--require-artifact-fingerprints`, and warn once per
/// artifact that cannot be verified. Cheap: `meta` rows, contig lists and one header.
pub(crate) fn check_run(args: &crate::cli::FusionsArgs) -> Result<RunIdentity> {
    let index = read_identity_at(&args.index, KIND_INDEX)
        .context("cannot read the fusion index's identity")?;
    let reference_kmers = args
        .reference_kmers
        .as_deref()
        .filter(|p| p.exists())
        .map(|p| read_identity_at(p, KIND_REFERENCE_KMERS))
        .transpose()
        .context("cannot read the reference k-mer filter's identity")?;
    let reference_positions = args
        .reference_positions
        .as_deref()
        .filter(|p| p.exists())
        .map(|p| read_identity_at(p, KIND_REFERENCE_POSITIONS))
        .transpose()
        .context("cannot read the reference positions sidecar's identity")?;
    // `--reference` is digested on every run (no `.dict`, no cache): the point is to verify the
    // bases this run reads. Parallel per contig over --threads (0: every logical CPU).
    let reference = match args.reference.as_deref() {
        None => Err("none".to_string()),
        Some(fa) if crate::build_fusion_index::IndexedFasta::open(fa).is_err() => {
            Err("no readable .fai beside --reference; not compared".to_string())
        }
        Some(fa) => Ok(digest_reference(fa, args.threads as usize)?),
    };
    // FASTQ input is checked before its import (audit 8 G4-5): it has no header to compare, as
    // the imported uBAM would say.
    let bam = match args.bam.as_deref() {
        Some(p) => bam_assembly(p),
        None => Err("no @SQ lines (unaligned input or FASTQ)".into()),
    };

    let artifacts: Vec<&ArtifactIdentity> = std::iter::once(&index)
        .chain(reference_kmers.iter())
        .chain(reference_positions.iter())
        .collect();
    let unverified: Vec<&ArtifactIdentity> = artifacts
        .iter()
        .copied()
        .filter(|a| a.fingerprint.is_none())
        .collect();
    // Fingerprinted under schema 1: build parameters and contig lengths verify, the bases do not.
    let no_content: Vec<&ArtifactIdentity> = artifacts
        .iter()
        .copied()
        .filter(|a| a.fingerprint.is_some() && a.content().is_none())
        .collect();
    if args.require_artifact_fingerprints && !(unverified.is_empty() && no_content.is_empty()) {
        let labels =
            |v: &[&ArtifactIdentity]| v.iter().map(|a| a.label()).collect::<Vec<_>>().join(", ");
        let mut what = Vec::new();
        if !unverified.is_empty() {
            what.push(format!(
                "the {} {} no build fingerprint",
                labels(&unverified),
                if unverified.len() == 1 { "has" } else { "have" },
            ));
        }
        if !no_content.is_empty() {
            what.push(format!(
                "the {} {} no per-contig sequence digests (fingerprint schema 1)",
                labels(&no_content),
                if no_content.len() == 1 {
                    "carries"
                } else {
                    "carry"
                },
            ));
        }
        let n = unverified.len() + no_content.len();
        bail!(
            "--require-artifact-fingerprints: {}, so {} identity (assembly, sequence content and \
             build parameters) cannot be checked. Rebuild with the current `kintsugi build-*` \
             commands, or pass `--require-artifact-fingerprints false` to run unverified.",
            what.join("; "),
            if n == 1 { "its" } else { "their" },
        );
    }
    for a in &unverified {
        tracing::warn!(
            "{} has no build fingerprint; identity cannot be checked (built by {}{}). Its \
             build parameters and sequence content are recorded as `unverified` in provenance. \
             the default --require-artifact-fingerprints refuses such artifacts.",
            a.label(),
            a.builder_version
                .as_deref()
                .map(|v| format!("v{v}"))
                .unwrap_or_else(|| "an unrecorded version".into()),
            if a.assembly.is_some() {
                "; its contig list is still compared"
            } else {
                ""
            },
        );
    }
    for a in &no_content {
        tracing::warn!(
            "{} carries no per-contig sequence digests (fingerprint schema 1, built by {}); its \
             contig names and lengths are compared, its bases cannot be, and provenance records \
             its content as `unverified`. Rebuild it with the current `kintsugi build-*` \
             commands; the default --require-artifact-fingerprints refuses such artifacts.",
            a.label(),
            a.builder_version
                .as_deref()
                .map(|v| format!("v{v}"))
                .unwrap_or_else(|| "an unrecorded version".into()),
        );
    }

    // The sidecar's sampling stride decides which short foreign arms can place (audit 7 C7-005):
    // the default configuration uses one stride, and a sidecar built at another is a different caller.
    if let Some(rp) = &reference_positions {
        let default = crate::reference_positions::DEFAULT_SAMPLE_MOD.to_string();
        let stride = rp
            .params
            .get("sample_mod")
            .map_or("unrecorded", String::as_str);
        if stride != default {
            if args.require_artifact_fingerprints {
                bail!(
                    "--require-artifact-fingerprints: the reference positions sidecar was built at \
                     sampling stride {stride}, and this release's default is stride {default}: \
                     the stride decides which short foreign arms place. Rebuild it with \
                     `kintsugi build-reference-positions` at its default, or pass \
                     `--require-artifact-fingerprints false` to run outside the default configuration."
                );
            }
            tracing::warn!(
                "the reference positions sidecar was built at sampling stride {stride}, not the \
                 default {default}: which short foreign arms place differs from the default \
                 caller. The default --require-artifact-fingerprints refuses it."
            );
        }
    }

    let mut sides: Vec<(&str, &Assembly)> = Vec::new();
    let mut unchecked: Vec<&str> = Vec::new();
    for a in &artifacts {
        match &a.assembly {
            Some(x) => sides.push((a.label(), x)),
            None => unchecked.push(a.label()),
        }
    }
    match &reference {
        Ok(x) => sides.push(("--reference", x)),
        Err(_) if args.reference.is_some() => unchecked.push("--reference"),
        Err(_) => {}
    }
    match &bam {
        Ok(x) => sides.push(("BAM header", x)),
        Err(_) => unchecked.push("BAM header"),
    }
    let mut conflicts = Vec::new();
    let mut naming = Vec::new();
    let mut disjoint = Vec::new();
    for i in 0..sides.len() {
        for j in i + 1..sides.len() {
            match compare(sides[i].1, sides[j].1) {
                Err(why) => conflicts.push(format!("{} vs {}: {why}", sides[i].0, sides[j].0)),
                Ok(Compat::ConsistentOtherNaming {
                    example: (na, nb), ..
                }) => naming.push(format!(
                    "{} names a contig `{na}` where {} names it `{nb}`",
                    sides[i].0, sides[j].0
                )),
                Ok(Compat::Disjoint) => disjoint.push((sides[i].0, sides[j].0)),
                Ok(Compat::Consistent { .. }) => {}
            }
        }
    }
    if !conflicts.is_empty() {
        bail!(
            "the run's inputs are not built on one assembly:\n  {}\nEvery artifact, --reference \
             and the BAM must describe the same genome, base for base: equal names and lengths \
             with different bases are another FASTA (an analysis set against a full set, a \
             hard-masked or edited copy). Rebuild the mismatched artifact or supply the \
             matching one.",
            conflicts.join("\n  ")
        );
    }
    if !naming.is_empty() {
        bail!(
            "the run's inputs name their contigs differently:\n  {}\nThe lengths agree once \
             `chr` is removed, so this is one genome under two naming conventions. Every \
             lookup joins on the contig name (named breakends, VAF, the reference rescue, VCF \
             REF bases), so a mismatch would silently drop them. Use inputs that all name \
             contigs the same way (rebuild the artifact, or use the matching reference).",
            naming.join("\n  ")
        );
    }
    // Sides that share no contig name even with `chr` removed cannot be compared. Where a run
    // joins one of them to another by contig name, that is not a warning: the positions sidecar
    // (its placements name contigs the certificate and the walls then fetch from --reference;
    // a sidecar of another naming places into nothing, or certifies against nothing) and any
    // artifact against --reference (every artifact's contigs are looked up there). *Change after
    // v0.1.26 (audit 7 D4-2):* a sidecar borrowed from a differently named FASTA was only warned
    // about. The sidecar against ANY other input is refused, the BAM header included. A BAM
    // header disjoint from the fusion index or the k-mer filter, and the index against the
    // filter, stay warnings (--reference, when given, is compared with each of them too); the
    // index's gene chromosomes must still be in the BAM header (`gene_chroms_present`).
    let joined = |a: &str, b: &str| {
        let artifact = |s: &str| s != "--reference" && s != "BAM header";
        a == "reference positions sidecar"
            || b == "reference positions sidecar"
            || (a == "--reference" && artifact(b))
            || (b == "--reference" && artifact(a))
    };
    let (refused, disjoint): (Vec<(&str, &str)>, Vec<(&str, &str)>) =
        disjoint.into_iter().partition(|(a, b)| joined(a, b));
    if !refused.is_empty() {
        bail!(
            "the run's inputs share no contig name:\n  {}\nEven with `chr` removed these name no \
             contig in common, so nothing ties them to one assembly, and the run joins them by \
             contig name: the positions sidecar's placements are fetched from --reference (named \
             breakends, their certificate, the breakend walls), and every artifact's contigs are \
             looked up there. Built from a differently named FASTA, they would silently place \
             nothing, or certify a tail against nothing. Use artifacts built from the run's \
             --reference (or a FASTA naming its contigs the same way).",
            refused
                .iter()
                .map(|(a, b)| format!("{a} / {b}"))
                .collect::<Vec<_>>()
                .join("\n  ")
        );
    }
    let disjoint: Vec<String> = disjoint
        .into_iter()
        .map(|(a, b)| format!("{a} / {b}"))
        .collect();
    gene_chroms_present(&args.index, &reference, &bam)?;
    for d in &disjoint {
        tracing::warn!(
            "{d} share no contig name, even with `chr` removed; their assemblies cannot be \
             compared"
        );
    }
    let mut check = if sides.len() >= 2 {
        format!(
            "consistent: {}",
            sides.iter().map(|s| s.0).collect::<Vec<_>>().join(", ")
        )
    } else {
        "nothing to compare".to_string()
    };
    if !disjoint.is_empty() {
        check.push_str(&format!("; not comparable: {}", disjoint.join(", ")));
    }
    if !unchecked.is_empty() {
        check.push_str(&format!("; no contig list: {}", unchecked.join(", ")));
    }
    // Sequence content: every pair of sides was compared digest for digest above; record which.
    let mut missing: Vec<String> = artifacts
        .iter()
        .filter(|a| a.content().is_none())
        .map(|a| format!("{} (content unverified: no per-contig digests)", a.label()))
        .collect();
    match &reference {
        Ok(_) => {}
        Err(why) => missing.push(format!("--reference ({why})")),
    }
    match &bam {
        Ok(a) if a.md5.is_empty() => missing.push("BAM header (no @SQ M5)".into()),
        Ok(_) => {}
        Err(why) => missing.push(format!("BAM header ({why})")),
    }
    let content = content_check(&sides, &missing);
    // A VCF record needs its chromosome's reference base, and the positions sidecar places
    // foreign tails on any of its chromosomes: the nuclear primary contigs of the FASTA it was
    // built from (`fusions::is_primary_contig`, the builder's own filter; its stamped assembly
    // lists every contig of that FASTA). With --vcf-output every one of them must be in
    // --reference, refused here, a second in. *Change after the first C7-073 fix (fix review
    // F4-1):* the whole stamped assembly was compared, so a sidecar built from a FASTA with
    // unplaced or decoy contigs was refused beside a primary-only --reference, for contigs no tail
    // can be placed on. *Change after v0.1.27 (audit 7 C7-073):* a sidecar
    // sharing only some chromosomes with --reference (a full-genome sidecar beside a panel-only
    // reference) passed, and a tail placed outside the reference stopped the VCF writer after the
    // other outputs were written, discarding the staged evidence BAM.
    if args.vcf_output.is_some() {
        if let (Some(pos), Ok(refasm)) = (reference_positions.as_ref(), &reference) {
            if let Some(posasm) = &pos.assembly {
                let have: std::collections::HashSet<&str> =
                    refasm.contigs.iter().map(|(n, _)| n.as_str()).collect();
                let missing: Vec<&str> = posasm
                    .contigs
                    .iter()
                    .map(|(n, _)| n.as_str())
                    .filter(|n| crate::fusions::is_primary_contig(n) && !have.contains(n))
                    .collect();
                if !missing.is_empty() {
                    let shown: Vec<&str> = missing.iter().take(5).copied().collect();
                    bail!(
                        "--vcf-output: the positions sidecar can place breakend tails on {} \
                         chromosome{} --reference does not hold ({}{}), and a VCF record needs its \
                         chromosome's reference base. Use the --reference the sidecar was built \
                         from, or a sidecar built from this --reference.",
                        missing.len(),
                        if missing.len() == 1 { "" } else { "s" },
                        shown.join(", "),
                        if missing.len() > shown.len() {
                            ", ..."
                        } else {
                            ""
                        }
                    );
                }
            }
        }
    }
    Ok(RunIdentity {
        index,
        reference_kmers,
        reference_positions,
        reference,
        bam,
        assembly_check: check,
        content,
    })
}

/// Digest every contig of `--reference` (`Assembly::from_fasta`) on a pool of `threads` threads
/// (0: every logical CPU), and log what it cost.
pub(crate) fn digest_reference(fasta: &Path, threads: usize) -> Result<Assembly> {
    let t0 = std::time::Instant::now();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .context("cannot start the threads that digest --reference")?;
    let asm = pool
        .install(|| Assembly::from_fasta(fasta))
        .with_context(|| format!("cannot digest --reference {}", fasta.display()))?;
    tracing::info!(
        contigs = asm.contigs.len(),
        threads = pool.current_num_threads(),
        seconds = format!("{:.2}", t0.elapsed().as_secs_f64()),
        content = %asm.describe_content().unwrap_or_default(),
        "--reference digested (per-contig M5)"
    );
    Ok(asm)
}

/// `genotype --reference`: digest the reference and compare it with the BAM header's `@SQ`
/// lines (lengths, and `M5` where they carry it). A definite mismatch is refused, as in
/// `fusions`; other outcomes (FASTQ input, no `@SQ`, no `M5`, another naming) are recorded.
/// Returns the TSV header lines' values: the reference's content and the check.
pub(crate) fn check_genotype_reference(
    reference: &Path,
    bam: Option<&Path>,
) -> Result<(String, String)> {
    let asm = digest_reference(reference, 0)?;
    let content = asm
        .describe_content()
        .unwrap_or_else(|| "not digested".into());
    let check = match bam.map(bam_assembly) {
        None => "not compared: FASTQ input has no header".to_string(),
        Some(Err(why)) => format!("not compared: BAM header: {why}"),
        Some(Ok(b)) => match compare(&asm, &b) {
            Err(why) => bail!(
                "--reference and the BAM header are not one assembly: {why}. The reads' header \
                 and the reference must describe the same genome, base for base; supply the \
                 matching reference."
            ),
            Ok(Compat::Consistent { .. }) => {
                let shared = b
                    .md5
                    .keys()
                    .filter(|n| asm.md5.contains_key(n.as_str()))
                    .count();
                if shared == 0 {
                    "BAM header lengths consistent; content not compared: no @SQ M5".to_string()
                } else {
                    format!("verified against the BAM header's @SQ M5 ({shared} contigs compared)")
                }
            }
            Ok(Compat::ConsistentOtherNaming { .. }) => {
                "not compared: the BAM header names contigs another way".to_string()
            }
            Ok(Compat::Disjoint) => {
                "not compared: the BAM header shares no contig name".to_string()
            }
        },
    };
    Ok((content, check))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn asm(c: &[(&str, u64)]) -> Assembly {
        Assembly::names_lengths(c.iter().map(|(n, l)| (n.to_string(), *l)).collect())
    }

    /// `asm` with a digest per contig (the MD5 of its name: stands in for its sequence).
    fn asm_md5(c: &[(&str, u64)]) -> Assembly {
        let mut a = asm(c);
        for (n, _) in c {
            let mut m = Md5::new();
            m.update(n.as_bytes());
            a.md5.insert(n.to_string(), m.hex());
        }
        a
    }

    fn md5_hex(s: &[u8]) -> String {
        let mut m = Md5::new();
        m.update(s);
        m.hex()
    }

    #[test]
    fn md5_matches_the_rfc_1321_vectors() {
        for (input, want) in [
            ("", "d41d8cd98f00b204e9800998ecf8427e"),
            ("a", "0cc175b9c0f1b6a831c399e269772661"),
            ("abc", "900150983cd24fb0d6963f7d28e17f72"),
            ("message digest", "f96b697d7cb7938d525a2f31aaf161d0"),
            (
                "abcdefghijklmnopqrstuvwxyz",
                "c3fcd3d76192e4007dfb496cca67e13b",
            ),
            (
                "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789",
                "d174ab98d277d9f5a5611c2c9f419d9f",
            ),
            (
                "12345678901234567890123456789012345678901234567890123456789012345678901234567890",
                "57edf4a22be3c955ac49da2e2107b67a",
            ),
        ] {
            assert_eq!(md5_hex(input.as_bytes()), want, "{input:?}");
        }
        // Fed in uneven pieces, the same digest as in one piece.
        let data: Vec<u8> = (0..10_000u32).map(|i| (i * 7 % 251) as u8).collect();
        let mut x = Md5::new();
        let mut off = 0;
        for step in [1usize, 63, 64, 65, 1000].iter().cycle() {
            if off >= data.len() {
                break;
            }
            let e = (off + step).min(data.len());
            x.update(&data[off..e]);
            off = e;
        }
        assert_eq!(x.hex(), md5_hex(&data));
    }

    /// Write `text` as a FASTA with a `.fai` computed from it (every sequence wrapped at the
    /// width of its first line), the way `samtools faidx` indexes it.
    fn fasta_with_fai(dir: &Path, name: &str, text: &str) -> std::path::PathBuf {
        let fa = dir.join(name);
        std::fs::write(&fa, text).unwrap();
        let mut fai = String::new();
        let mut off = 0usize;
        let lines: Vec<&str> = text.split_inclusive('\n').collect();
        let mut i = 0;
        while i < lines.len() {
            let h = lines[i];
            off += h.len();
            i += 1;
            let contig = h[1..].split_whitespace().next().unwrap().to_string();
            let start = off;
            let (mut len, mut lb, mut lw) = (0usize, 0usize, 0usize);
            while i < lines.len() && !lines[i].starts_with('>') {
                let l = lines[i];
                let bases = l.trim_end_matches(['\n', '\r']).len();
                if lb == 0 {
                    (lb, lw) = (bases, l.len());
                }
                len += bases;
                off += l.len();
                i += 1;
            }
            fai.push_str(&format!(
                "{contig}\t{len}\t{start}\t{}\t{}\n",
                lb.max(1),
                lw.max(2)
            ));
        }
        std::fs::write(dir.join(format!("{name}.fai")), fai).unwrap();
        fa
    }

    fn wrap(seq: &str, w: usize) -> String {
        seq.as_bytes()
            .chunks(w)
            .map(|c| format!("{}\n", std::str::from_utf8(c).unwrap()))
            .collect()
    }

    /// The per-contig digest is SAM `M5`: case-folded (soft-masking is annotation), N kept (a
    /// hard-masked copy is another sequence), line wrapping and header text after the name
    /// ignored, and per contig, so a primary-only FASTA agrees with the full one on every
    /// contig they share.
    #[test]
    fn the_contig_digest_is_sam_m5() {
        let dir = tempfile::TempDir::new().unwrap();
        let d = dir.path();
        let chr1 = "ACGTTGCAACGTNNNNACGTRYACGTACGGTACCATGACGATCAGCATCAGCAGGACTAGCATCAGCAGCGACT";
        let chr2 = "TTTTGGGGCCCCAAAATGCATGCATGCATGCAACGTCGATCGATCAGCTAGC";
        let alt = "GATTACAGATTACA";
        let get =
            |name: &str, text: &str| Assembly::from_fasta(&fasta_with_fai(d, name, text)).unwrap();
        let base = get(
            "a.fa",
            &format!(">chr1\n{}>chr2\n{}", wrap(chr1, 60), wrap(chr2, 60)),
        );
        // The standard M5 of the uppercased bases.
        assert_eq!(base.md5["chr1"], md5_hex(chr1.as_bytes()));
        assert_eq!(base.md5["chr2"], md5_hex(chr2.as_bytes()));
        // Soft-masked (lowercase) == uppercase.
        let soft = get(
            "soft.fa",
            &format!(
                ">chr1\n{}>chr2\n{}",
                wrap(&chr1.to_ascii_lowercase(), 60),
                wrap(chr2, 60)
            ),
        );
        assert_eq!(soft.md5, base.md5);
        assert_eq!(soft.content_digest(), base.content_digest());
        // Re-wrapped at another width, CRLF line ends, header text after the name: the same.
        let rewrapped = get(
            "rewrap.fa",
            &format!(
                ">chr1 some description\r\n{}>chr2\n{}",
                wrap(chr1, 7).replace('\n', "\r\n"),
                wrap(chr2, 13)
            ),
        );
        assert_eq!(rewrapped.md5, base.md5);
        // N-masking a stretch is another sequence.
        let masked: String = chr1
            .char_indices()
            .map(|(i, c)| if (20..30).contains(&i) { 'N' } else { c })
            .collect();
        let nmask = get(
            "nmask.fa",
            &format!(">chr1\n{}>chr2\n{}", wrap(&masked, 60), wrap(chr2, 60)),
        );
        assert_ne!(nmask.md5["chr1"], base.md5["chr1"]);
        assert_eq!(nmask.md5["chr2"], base.md5["chr2"]);
        let e = compare(&base, &nmask).unwrap_err();
        assert!(
            e.contains("contig chr1") && e.contains("different bases"),
            "{e}"
        );
        // A primary-only FASTA against the full one it came from: consistent.
        let full = get(
            "full.fa",
            &format!(
                ">chr1\n{}>chr2\n{}>chr1_alt\n{}",
                wrap(chr1, 60),
                wrap(chr2, 60),
                wrap(alt, 60)
            ),
        );
        assert_eq!(compare(&base, &full), Ok(Compat::Consistent { shared: 2 }));
        assert_eq!(full.md5["chr1_alt"], md5_hex(alt.as_bytes()));
    }

    /// A `.fai` that does not describe its FASTA (the file changed after indexing) is refused
    /// rather than digested: the digest must be of the bases readers are served.
    #[test]
    fn a_stale_fai_is_refused() {
        let dir = tempfile::TempDir::new().unwrap();
        let d = dir.path();
        let fa = fasta_with_fai(d, "a.fa", ">chr1\nACGTACGTAC\nACG\n>chr2\nTTTT\n");
        assert!(Assembly::from_fasta(&fa).is_ok());
        // Bases appended to chr1 after indexing.
        std::fs::write(&fa, ">chr1\nACGTACGTAC\nACGTT\n>chr2\nTTTT\n").unwrap();
        let e = format!("{:#}", Assembly::from_fasta(&fa).unwrap_err());
        assert!(e.contains("does not match its .fai"), "{e}");
        // chr1 shortened: the span now reaches into chr2's header.
        std::fs::write(&fa, ">chr1\nACGTACGTAC\nA\n>chr2\nTTTT\n").unwrap();
        assert!(Assembly::from_fasta(&fa).is_err());
    }

    /// Provenance's `bam_content` names malformed `M5` tags instead of saying no `@SQ` line
    /// carries one (fix review F4-5: the dropped tag was named only in the log).
    #[test]
    fn bam_content_names_malformed_m5_tags() {
        let mut a = asm(&[("chr1", 100), ("chr2", 50)]);
        a.md5_malformed = vec!["chr1".into(), "chr2".into()];
        let v = bam_content_value(&Ok(a));
        assert!(
            v.contains("malformed") && v.contains("chr1") && v.contains("chr2"),
            "{v}"
        );
        assert!(!v.contains("no @SQ line carries M5"), "{v}");
        let mut b = asm_md5(&[("chr1", 100), ("chr2", 50)]);
        b.md5.remove("chr2");
        b.md5_malformed = vec!["chr2".into()];
        let v = bam_content_value(&Ok(b));
        assert!(v.contains("malformed") && v.contains("chr2"), "{v}");
        assert_eq!(
            bam_content_value(&Ok(asm(&[("chr1", 100)]))),
            "not compared: no @SQ line carries M5"
        );
    }

    #[test]
    fn sq_m5_tags_are_read_from_the_header_text() {
        let h = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\tM5:0123456789ABCDEF0123456789abcdef\n                 @SQ\tSN:chr2\tLN:50\n@SQ\tM5:ffffffffffffffffffffffffffffffff\tSN:chr3\tLN:7\n";
        let (m, bad) = sq_m5_and_malformed(h);
        assert!(bad.is_empty(), "{bad:?}");
        assert_eq!(m.len(), 2);
        assert_eq!(m["chr1"], "0123456789abcdef0123456789abcdef");
        assert_eq!(m["chr3"], "ffffffffffffffffffffffffffffffff");
    }

    /// An `M5` that is not a 32-hex digest is not compared as one (audit 7 C7-082): `M5:unknown`
    /// used to be compared with the reference's digest and the run refused with "holds different
    /// bases", blaming the reference for a malformed header tag.
    #[test]
    fn a_malformed_m5_tag_is_not_compared() {
        let h = "@SQ\tSN:chr1\tLN:100\tM5:unknown\n\
                 @SQ\tSN:chr2\tLN:50\tM5:0123456789abcdef\n\
                 @SQ\tSN:chr3\tLN:7\tM5:ffffffffffffffffffffffffffffffff\n";
        let (m, bad) = sq_m5_and_malformed(h);
        assert_eq!(
            m.keys().map(String::as_str).collect::<Vec<_>>(),
            vec!["chr3"],
            "only the well-formed digest is kept: {m:?}"
        );
        assert_eq!(bad, ["chr1", "chr2"], "the malformed ones are recorded");
    }

    #[test]
    fn the_content_check_names_what_was_compared() {
        let full = asm_md5(&[("chr1", 10), ("chr2", 5), ("chrUn", 3)]);
        let primary = asm_md5(&[("chr1", 10), ("chr2", 5)]);
        let bam = asm(&[("chr1", 10), ("chr2", 5)]);
        let c = content_check(
            &[
                ("fusion index", &primary),
                ("--reference", &full),
                ("BAM header", &bam),
            ],
            &["BAM header (no @SQ M5)".to_string()],
        );
        assert_eq!(
            c.check,
            "verified: fusion index, --reference (2 contigs compared); not compared: BAM header \
             (no @SQ M5)"
        );
        assert!(
            c.digest.starts_with("sha256:") && c.digest.ends_with("(2 contigs)"),
            "{}",
            c.digest
        );
        // The run digest depends only on what was compared, not on which side carried it.
        let c2 = content_check(&[("--reference", &primary), ("x", &full)], &[]);
        assert_eq!(c2.digest, c.digest);
        let none = content_check(&[("--reference", &full), ("BAM header", &bam)], &[]);
        assert_eq!(none.digest, "none");
        assert!(
            none.check.starts_with("no sequence content compared"),
            "{}",
            none.check
        );
    }

    #[test]
    fn sha256_matches_the_standard_vectors() {
        let h = |s: &[u8]| {
            let mut x = Sha256::new();
            x.update(s);
            x.hex()
        };
        assert_eq!(
            h(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            h(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        assert_eq!(
            h(b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
            "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
        );
        // One million 'a', fed in uneven pieces to exercise the buffer.
        let mut x = Sha256::new();
        let a = vec![b'a'; 1_000_000];
        let mut off = 0;
        for step in [1usize, 63, 64, 65, 1000].iter().cycle() {
            if off >= a.len() {
                break;
            }
            let e = (off + step).min(a.len());
            x.update(&a[off..e]);
            off = e;
        }
        assert_eq!(
            x.hex(),
            "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"
        );
    }

    #[test]
    fn assembly_comparison_refuses_only_definite_mismatches() {
        let hg38 = asm(&[
            ("chr1", 248_956_422),
            ("chr2", 242_193_529),
            ("chrM", 16_569),
        ]);
        let hg38_full = asm(&[
            ("chr1", 248_956_422),
            ("chr2", 242_193_529),
            ("chrM", 16_569),
            ("chr1_KI270706v1_random", 175_055),
        ]);
        let hg19 = asm(&[
            ("chr1", 249_250_621),
            ("chr2", 243_199_373),
            ("chrM", 16_571),
        ]);
        let b37 = asm(&[("1", 249_250_621), ("2", 243_199_373), ("MT", 16_569)]);
        let t2t_ensembl = asm(&[("1", 248_387_328)]);
        // A primary subset of the same assembly is consistent.
        assert_eq!(
            compare(&hg38, &hg38_full),
            Ok(Compat::Consistent { shared: 3 })
        );
        // Same names, other lengths: refused.
        assert!(compare(&hg38, &hg19).unwrap_err().contains("chr1"));
        // Other naming, other lengths: refused through the `chr`-stripped pass.
        assert!(compare(&b37, &hg38).is_err());
        assert!(compare(&t2t_ensembl, &hg38).is_err());
        // hg19 and b37 share every nuclear length and differ only in the mitochondrion, which
        // the cross-naming pass leaves out.
        assert_eq!(
            compare(&hg19, &b37),
            Ok(Compat::ConsistentOtherNaming {
                shared: 2,
                example: ("chr1".into(), "1".into())
            })
        );
        // Nothing in common: not comparable, not refused.
        assert_eq!(
            compare(&asm(&[("contigA", 5)]), &hg38),
            Ok(Compat::Disjoint)
        );
        assert!(hg38.primary_only());
        assert!(!hg38_full.primary_only());
    }

    fn meta_conn() -> Connection {
        let c = Connection::open_in_memory().unwrap();
        c.execute_batch(
            "CREATE TABLE meta (key VARCHAR, value VARCHAR);
             INSERT INTO meta VALUES ('kmer_size','23'),('kintsugi_version','0.0.0');",
        )
        .unwrap();
        c
    }

    #[test]
    fn a_fingerprint_round_trips_and_detects_edits() {
        let c = meta_conn();
        let a = asm_md5(&[("chr1", 1000), ("chr2", 500)]);
        let p: BTreeMap<String, String> = [("kmer_size", "23"), ("edit_distance_filter", "1")]
            .into_iter()
            .map(|(k, v)| (k.to_string(), v.to_string()))
            .collect();
        let fp = stamp(&c, KIND_INDEX, &a, &p).unwrap();
        let id = read_identity(&c, KIND_INDEX).unwrap();
        assert_eq!(id.fingerprint.as_deref(), Some(fp.as_str()));
        assert_eq!(id.assembly.as_ref(), Some(&a));
        assert_eq!(id.params.get("edit_distance_filter").unwrap(), "1");
        assert_eq!(
            id.params.get("builder_version").unwrap(),
            env!("CARGO_PKG_VERSION")
        );
        // The same material under another artifact kind is another fingerprint.
        assert!(read_identity(&c, KIND_REFERENCE_KMERS).is_err());
        // An edited parameter no longer matches the fingerprint.
        c.execute_batch(
            "UPDATE meta SET value = replace(value, '\"edit_distance_filter\":\"1\"', \
             '\"edit_distance_filter\":\"0\"') WHERE key = 'build_params';",
        )
        .unwrap();
        let e = read_identity(&c, KIND_INDEX).unwrap_err().to_string();
        assert!(e.contains("does not match"), "{e}");
    }

    /// F-005 / O-2: the building binary's commit and dirty flag are stamped and read back, and
    /// they are disclosure only: they sit outside the fingerprint, so an artifact built by another
    /// commit (here, the rows rewritten) still verifies, and the fingerprint of one build
    /// configuration does not depend on which commit built it. An artifact stamped before the
    /// rows existed reads as unrecorded.
    #[test]
    fn the_builder_commit_is_disclosed_outside_the_fingerprint() {
        let c = meta_conn();
        let a = asm_md5(&[("chr1", 1000)]);
        let fp = stamp(&c, KIND_INDEX, &a, &BTreeMap::new()).unwrap();
        let id = read_identity(&c, KIND_INDEX).unwrap();
        assert_eq!(
            id.builder_commit,
            Some((
                crate::fusion_report::BUILD_COMMIT.to_string(),
                crate::fusion_report::BUILD_DIRTY.to_string()
            ))
        );
        let [_, commit, dirty, ..] = id.provenance_values();
        assert_eq!(commit, crate::fusion_report::BUILD_COMMIT);
        assert_eq!(dirty, crate::fusion_report::BUILD_DIRTY);
        assert!(!id.params.contains_key("builder_commit"), "{:?}", id.params);
        c.execute_batch(
            "UPDATE meta SET value = 'another' WHERE key = 'builder_commit';
             UPDATE meta SET value = 'yes' WHERE key = 'builder_dirty';",
        )
        .unwrap();
        let id = read_identity(&c, KIND_INDEX).unwrap();
        assert_eq!(id.fingerprint.as_deref(), Some(fp.as_str()));
        assert_eq!(id.builder_commit, Some(("another".into(), "yes".into())));
        c.execute_batch("DELETE FROM meta WHERE key IN ('builder_commit', 'builder_dirty');")
            .unwrap();
        let id = read_identity(&c, KIND_INDEX).unwrap();
        assert_eq!(id.builder_commit, None);
        let [_, commit, dirty, ..] = id.provenance_values();
        assert_eq!(
            (commit.as_str(), dirty.as_str()),
            ("unrecorded", "unrecorded")
        );
    }

    #[test]
    fn an_edited_contig_list_is_refused() {
        let c = meta_conn();
        stamp(
            &c,
            KIND_INDEX,
            &asm_md5(&[("chr1", 1000)]),
            &BTreeMap::new(),
        )
        .unwrap();
        c.execute_batch("UPDATE assembly_contigs SET length = 999;")
            .unwrap();
        let e = read_identity(&c, KIND_INDEX).unwrap_err().to_string();
        assert!(e.contains("assembly_digest"), "{e}");
    }

    #[test]
    fn a_legacy_artifact_reads_as_unverified() {
        let c = meta_conn();
        let id = read_identity(&c, KIND_INDEX).unwrap();
        assert!(id.fingerprint.is_none() && id.assembly.is_none());
        assert_eq!(id.builder_version.as_deref(), Some("0.0.0"));
        assert_eq!(id.provenance_values()[3], "unverified");
        assert_eq!(id.provenance_values()[1], "unrecorded", "no builder commit");
        // A legacy positions sidecar's contigs table still gives its assembly.
        c.execute_batch(
            "CREATE TABLE contigs (chrom_id USMALLINT, name VARCHAR, length UBIGINT);
             INSERT INTO contigs VALUES (1,'chr2',500),(0,'chr1',1000);",
        )
        .unwrap();
        let id = read_identity(&c, KIND_REFERENCE_POSITIONS).unwrap();
        assert_eq!(id.assembly, Some(asm(&[("chr1", 1000), ("chr2", 500)])));
        assert!(id.fingerprint.is_none());
    }

    #[test]
    fn a_newer_fingerprint_schema_is_refused() {
        let c = meta_conn();
        stamp(
            &c,
            KIND_INDEX,
            &asm_md5(&[("chr1", 1000)]),
            &BTreeMap::new(),
        )
        .unwrap();
        c.execute_batch("UPDATE meta SET value = '3' WHERE key = 'fingerprint_schema';")
            .unwrap();
        assert!(read_identity(&c, KIND_INDEX)
            .unwrap_err()
            .to_string()
            .contains("schema"));
    }

    /// An edited per-contig digest no longer matches the assembly digest, and is refused.
    #[test]
    fn an_edited_contig_digest_is_refused() {
        let c = meta_conn();
        stamp(
            &c,
            KIND_INDEX,
            &asm_md5(&[("chr1", 1000)]),
            &BTreeMap::new(),
        )
        .unwrap();
        assert_eq!(
            meta_rows(&c).unwrap()["fingerprint_schema"],
            FINGERPRINT_SCHEMA
        );
        c.execute_batch("UPDATE assembly_contigs SET md5 = 'ffffffffffffffffffffffffffffffff';")
            .unwrap();
        let e = read_identity(&c, KIND_INDEX).unwrap_err().to_string();
        assert!(e.contains("assembly_digest"), "{e}");
        c.execute_batch("UPDATE assembly_contigs SET md5 = NULL;")
            .unwrap();
        let e = read_identity(&c, KIND_INDEX).unwrap_err().to_string();
        assert!(e.contains("no valid md5"), "{e}");
    }

    /// A schema-1 artifact (stamped before per-contig digests) still verifies by names, lengths
    /// and build parameters, and reads with its content `unverified`.
    #[test]
    fn a_schema_1_artifact_reads_with_its_content_unverified() {
        let c = meta_conn();
        let a = asm(&[("chr1", 1000), ("chr2", 500)]);
        let params_json = serde_json::to_string(&BTreeMap::from([(
            "builder_version".to_string(),
            "0.1.23".to_string(),
        )]))
        .unwrap();
        let digest = a.digest();
        let fp = sha256_tagged(
            fingerprint_material(
                FINGERPRINT_SCHEMA_NAMES_ONLY,
                KIND_INDEX,
                &digest,
                &params_json,
            )
            .as_bytes(),
        );
        c.execute_batch(
            "CREATE TABLE assembly_contigs (ord INTEGER, name VARCHAR, length UBIGINT);
             INSERT INTO assembly_contigs VALUES (0,'chr1',1000),(1,'chr2',500);",
        )
        .unwrap();
        for (k, v) in [
            ("fingerprint_schema", "1".to_string()),
            ("assembly_digest", digest),
            ("build_params", params_json),
            ("build_fingerprint", fp.clone()),
        ] {
            c.execute("INSERT INTO meta VALUES (?, ?)", duckdb::params![k, v])
                .unwrap();
        }
        let id = read_identity(&c, KIND_INDEX).unwrap();
        assert_eq!(id.fingerprint.as_deref(), Some(fp.as_str()));
        assert_eq!(id.assembly, Some(a));
        assert_eq!(id.content(), None);
        assert_eq!(id.provenance_values()[5], "unverified");
        // A schema-2 artifact's content reads back.
        let c2 = meta_conn();
        let a2 = asm_md5(&[("chr1", 1000)]);
        stamp(&c2, KIND_INDEX, &a2, &BTreeMap::new()).unwrap();
        let id2 = read_identity(&c2, KIND_INDEX).unwrap();
        assert_eq!(id2.assembly, Some(a2.clone()));
        assert_eq!(id2.content(), a2.describe_content());
        assert!(id2.provenance_values()[5].starts_with("sha256:"));
    }
}
