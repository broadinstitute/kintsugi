//! Membership test for "does this k-mer occur anywhere in the reference genome".
//!
//! # Why this is a separate file from the fusion index
//!
//! The answer depends only on `(reference FASTA, k)`. It has nothing to do with a panel, a gene
//! set, or the edit-distance settings an index was built with. Storing it inside the fusion
//! index would bind a property of the GENOME to an artifact of the PANEL: every index rebuild
//! would recompute the same 3 Gb scan, and every existing index would be stale the moment this
//! shipped. As a sidecar it is built once per genome and reused across every panel and every
//! index version, and an older index keeps working with it.
//!
//! Under the `fusions` defaults it is a REQUIRED input: the default-on `--seed-novel-first`,
//! `--marker-metrics` and `--marker-support` each refuse to run without it, and giving it turns
//! on the second pass, breakend chaining and breakend naming (call classes, so the run then also
//! needs `--reference-positions` and `--reference`; `fusions/mod.rs`). Only a run that passes all
//! three of those flags `false` runs without it, and that run has no novelty: no second pass, no
//! breakends, no named tails, and `n_novel` / `novel_run` read `NA`.
//!
//! # Why a Bloom filter, and how big
//!
//! An exact set of ~2.9e9 64-bit hashes is ~23 GB. A Bloom filter answers the only question
//! being asked — "definitely absent" vs "probably present" — at a few bits each.
//!
//! The error direction is one-sided. A false positive says a k-mer IS in the reference when it
//! is not, so novelty is UNDER-called: the filter can hide novel sequence but can never invent
//! it. Hiding is not free, though, and what it costs depends on how the consumer reads novelty.
//!
//! - **Run consumers** — the second pass, the breakend straddle and the named route — read
//!   novelty as a RUN of consecutive absent k-mers ([`RUN_FLOOR`], 8), and one false positive
//!   anywhere in a run breaks it.
//! - **Per-k-mer consumers** read each absent k-mer on its own: markers (`--marker-metrics`,
//!   `--marker-support`; `fusion_markers.rs`), the `--seed-novel-first` seed order, and the
//!   `n_novel` / `novel_run` columns (a count of absent k-mers, and the longest stretch of them).
//!   Here a false positive removes that one k-mer: one marker fewer, one novel seed demoted to
//!   coverage order, a count one lower or a stretch split in two.
//!
//! The filter is sized for the run consumers. A clean junction's straddle is `k - 1` novel
//! k-mers (22 at k = 23); at a per-k-mer rate `f` it holds no intact run of 8 with probability
//! [`run_miss`]`(f, 22, 8)`: about 24% at 4 bits per k-mer (planned `f` ~15%), so a quarter of
//! clean junctions would lose the run that seeds a recruit, a breakend or a named tail. (The
//! chance that every k-mer of a stretch is a false positive, `f^L`, is tiny, and is the wrong
//! event.) [`DEFAULT_BITS_PER_KMER`] is the smallest size that keeps `run_miss` under
//! [`RUN_MISS_BUDGET`] (0.1%); a run warns when its filter's estimated rate does not.

use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

use anyhow::{bail, Context, Result};
use duckdb::Connection;

/// Bumped only if the layout changes incompatibly. Checked on load, so an old file fails with
/// a sentence rather than by being read as garbage.
const FORMAT_VERSION: u32 = 1;

/// Bytes of bit table per `bits` row. The payload is one array of 1.5 GB or more, and storing
/// it as a single BLOB would sit against DuckDB's per-value limits and force the whole thing
/// through one allocation on both write and read, so it is split into rows.
///
/// The row size is bounded by how DuckDB hands a result to this crate: as Arrow arrays of up to
/// [`RESULT_CHUNK_ROWS`] rows whose BLOB data is addressed by 32-bit offsets. One result chunk
/// must therefore hold under 2 GiB. Builds before this bound used 8 MiB rows, which put a filter
/// over 2 GiB (hg38 at 6 or more bits per k-mer) into one chunk of up to 16 GiB, and the load
/// aborted inside DuckDB. At 512 KiB a full chunk is 1 GiB, whatever the filter's size. The row
/// size does not change the bits or the format: every build reads back the same table.
const CHUNK_BYTES: usize = 512 * 1024;

/// Rows per result chunk DuckDB returns (its vector size).
const RESULT_CHUNK_ROWS: u64 = 2048;

/// The most BLOB bytes one Arrow result chunk can carry: its offsets are `i32`.
const MAX_RESULT_BYTES: u64 = i32::MAX as u64;

/// Mixing constant from splitmix64 — used to derive two independent hashes from one k-mer.
const MIX_A: u64 = 0xff51_afd7_ed55_8ccd;
const MIX_B: u64 = 0xc4ce_b9fe_1a85_ec53;

#[inline]
pub(crate) fn mix(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(MIX_A);
    x ^= x >> 33;
    x = x.wrapping_mul(MIX_B);
    x ^ (x >> 33)
}

/// The two base hashes for double hashing. `h2` is forced odd so that `h1 + i*h2` walks the
/// whole table for any table size rather than cycling through a subset.
#[inline]
fn hashes(kmer: u64) -> (u64, u64) {
    let h1 = mix(kmer);
    let h2 = mix(kmer ^ 0x9E37_79B9_7F4A_7C15) | 1;
    (h1, h2)
}

/// Bits per k-mer, if the caller does not choose: the smallest size whose planned rate keeps a
/// clean junction's run within [`RUN_MISS_BUDGET`] (see the module note). For hg38, ~3.6 GB at a
/// planned ~1.3% false-positive rate; a clean junction then lacks an intact run of
/// [`RUN_FLOOR`] with probability ~0.08%.
pub const DEFAULT_BITS_PER_KMER: u32 = 9;

/// Number of hash probes for a given bits-per-element, i.e. the classic `(m/n) ln 2`.
pub fn optimal_hashes(bits_per_kmer: u32) -> u32 {
    ((bits_per_kmer as f64 * std::f64::consts::LN_2).round() as u32).clamp(1, 8)
}

/// The longest run of consecutive absent k-mers a consumer requires before it reads novelty: the
/// second pass's block (`--second-pass-min-block`), the breakend straddle block
/// (`--breakend-min-straddle-block`) and the named route's block all default to 8.
pub const RUN_FLOOR: usize = 8;

/// The chance, at most, that a clean junction loses its intact run to the filter's false
/// positives: the filter is sized so that this holds (audit F-001, C7-025).
pub const RUN_MISS_BUDGET: f64 = 1e-3;

/// Novel k-mers a clean junction's straddle carries: every window crossing the join, `k - 1`
/// (no microhomology; each base of microhomology removes one).
pub fn clean_straddle_kmers(k: usize) -> usize {
    k.saturating_sub(1)
}

/// The planned false-positive rate at `bits_per_kmer` bits per inserted k-mer and
/// [`optimal_hashes`] probes: `(1 - e^(-h/b))^h`. The builder sizes on k-mer POSITIONS, and the
/// distinct k-mers that set bits are fewer, so the built filter's rate ([`ReferenceKmers::est_fpr`])
/// comes in at or under this.
pub fn planned_fpr(bits_per_kmer: u32) -> f64 {
    let b = f64::from(bits_per_kmer.max(1));
    let h = f64::from(optimal_hashes(bits_per_kmer));
    (1.0 - (-h / b).exp()).powf(h)
}

/// The chance that `n` truly novel consecutive k-mers hold no run of `run` absent ones when each
/// reads present (a false positive) with probability `fpr`, independently: exact, by the
/// distribution of the current run's length. One false positive anywhere in a run breaks it, so
/// this, not `fpr^run` (the chance that EVERY k-mer of a stretch is a false positive), is what a
/// run-reading consumer loses.
pub fn run_miss(fpr: f64, n: usize, run: usize) -> f64 {
    if run == 0 {
        return 0.0;
    }
    if n < run {
        return 1.0; // too few k-mers to hold the run at all
    }
    let (f, q) = (fpr.clamp(0.0, 1.0), 1.0 - fpr.clamp(0.0, 1.0));
    // by_len[r]: probability that no run of `run` has occurred and the current run is `r` long.
    let mut by_len = vec![0.0f64; run];
    by_len[0] = 1.0;
    for _ in 0..n {
        let mut next = vec![0.0f64; run];
        for (r, &p) in by_len.iter().enumerate() {
            next[0] += p * f;
            if r + 1 < run {
                next[r + 1] += p * q;
            }
        }
        by_len = next;
    }
    by_len.iter().sum::<f64>().clamp(0.0, 1.0)
}

pub struct ReferenceKmers {
    /// Atomic words on the READ side too, which is about memory rather than concurrency: it lets
    /// `Builder::finish` hand its table over by move. Converting to a `Vec<u64>` had to allocate
    /// the whole second table before the first was dropped, so a 1.5 GB hg38 filter peaked at
    /// ~3 GB at the one moment the genome scan had just finished. A relaxed load compiles to a
    /// plain load on x86-64 and aarch64, so `contains` is unchanged.
    bits: Vec<AtomicU64>,
    /// Table size in BITS. Not derived from `bits.len()` at query time: the stored value is what
    /// the writer hashed against, and a mismatch would silently change every answer.
    m_bits: u64,
    n_hash: u32,
    /// The k this was built with. A filter queried at the wrong k answers confidently and
    /// wrongly, so the loader refuses rather than trusting the caller to remember.
    pub k: u8,
    /// K-mer occurrences inserted (positions, not distinct values — the writer does not
    /// deduplicate). Reported so the file can be sanity-checked against a genome size.
    pub n_inserted: u64,
}

/// The write side, separated from the read side so the genome scan can fill ONE table from
/// every thread at once. `insert` takes `&self` and the words are atomic, which is what makes
/// `&Builder` shareable across rayon workers — the alternative, a table per thread, is 1.5 GB
/// each. The crate denies `unsafe`, so this is a genuine `Vec<AtomicU64>` rather than a
/// reinterpretation of a `Vec<u64>`; `finish` hands it to the reader by move, since converting
/// it back would have had to hold both tables at once.
pub struct Builder {
    bits: Vec<AtomicU64>,
    m_bits: u64,
    n_hash: u32,
    k: u8,
}

impl Builder {
    pub fn new(k: u8, expected: u64, bits_per_kmer: u32) -> Self {
        let m_bits = (expected.max(1))
            .saturating_mul(bits_per_kmer.max(1) as u64)
            .max(64);
        let words = m_bits.div_ceil(64) as usize;
        Builder {
            bits: (0..words).map(|_| AtomicU64::new(0)).collect(),
            m_bits: words as u64 * 64,
            n_hash: optimal_hashes(bits_per_kmer),
            k,
        }
    }

    pub fn table_bytes(&self) -> u64 {
        self.m_bits / 8
    }

    pub fn n_hash(&self) -> u32 {
        self.n_hash
    }

    #[inline]
    pub fn insert(&self, kmer: u64) {
        let (h1, h2) = hashes(kmer);
        for i in 0..self.n_hash as u64 {
            let b = h1.wrapping_add(i.wrapping_mul(h2)) % self.m_bits;
            self.bits[(b / 64) as usize].fetch_or(1u64 << (b % 64), Ordering::Relaxed);
        }
    }

    /// A MOVE of the bit table, not a conversion of it. See `ReferenceKmers::bits`.
    pub fn finish(self, n_inserted: u64) -> ReferenceKmers {
        ReferenceKmers {
            m_bits: self.m_bits,
            n_hash: self.n_hash,
            k: self.k,
            n_inserted,
            bits: self.bits,
        }
    }
}

/// Hand-written, not derived: the table is ~1.5 GB and a derived `Debug` would print all of it
/// the first time anyone put this in a `{:?}` or an `unwrap()` message.
impl std::fmt::Debug for ReferenceKmers {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ReferenceKmers")
            .field("k", &self.k)
            .field("m_bits", &self.m_bits)
            .field("n_hash", &self.n_hash)
            .field("n_inserted", &self.n_inserted)
            .finish_non_exhaustive()
    }
}

impl ReferenceKmers {
    #[inline]
    fn probes(&self, kmer: u64) -> impl Iterator<Item = u64> + '_ {
        let (h1, h2) = hashes(kmer);
        (0..self.n_hash as u64).map(move |i| h1.wrapping_add(i.wrapping_mul(h2)) % self.m_bits)
    }

    /// True when the k-mer may be in the reference; false when it is DEFINITELY not.
    #[inline]
    pub fn contains(&self, kmer: u64) -> bool {
        self.probes(kmer)
            .all(|b| self.bits[(b / 64) as usize].load(Ordering::Relaxed) & (1u64 << (b % 64)) != 0)
    }

    /// Fraction of table bits set — the honest measure of how loaded the filter is, and the
    /// number to look at if the false-positive rate matters more than the estimate suggested.
    pub fn fill_ratio(&self) -> f64 {
        let set: u64 = self
            .bits
            .iter()
            .map(|w| w.load(Ordering::Relaxed).count_ones() as u64)
            .sum();
        set as f64 / self.m_bits as f64
    }

    /// Estimated false-positive rate from the ACTUAL fill, not from the planned sizing — if the
    /// genome turned out bigger than the estimate, this is what says so.
    pub fn est_fpr(&self) -> f64 {
        self.fill_ratio().powi(self.n_hash as i32)
    }

    /// The chance a clean junction (no microhomology) loses its intact run at this filter's
    /// estimated rate. Microhomology shortens the straddle's novel run, so the chance is higher
    /// there (audit 8 G4-2: about 0.13% to over 1% at 1 to 7 shared bases at the default size);
    /// the budget is set at the clean junction.
    pub fn clean_junction_run_miss(&self) -> f64 {
        run_miss(
            self.est_fpr(),
            clean_straddle_kmers(usize::from(self.k)),
            RUN_FLOOR,
        )
    }

    /// [`Self::clean_junction_run_miss`] when it exceeds [`RUN_MISS_BUDGET`]; `None` within it.
    pub fn run_miss_over_budget(&self) -> Option<f64> {
        let m = self.clean_junction_run_miss();
        (m > RUN_MISS_BUDGET).then_some(m)
    }

    /// Write as a DuckDB database — same container as the fusion index, so one file type and
    /// one `meta` convention across the project, and the parameters are inspectable with a
    /// `SELECT` instead of a hex dump.
    ///
    /// `source` is the FASTA this was built from. Recorded because `k` is not the only thing
    /// that can be wrong: a filter built from a DIFFERENT reference silently changes what
    /// "novel" means, and unlike a k mismatch nothing else would ever reveal it.
    pub fn write(&self, path: &Path, source: Option<&Path>) -> Result<()> {
        self.write_rows(path, source, CHUNK_BYTES)
    }

    /// [`Self::write`] with `chunk_bytes` of bit table per `bits` row (a multiple of 8). Tests
    /// pass small values to exercise multi-row and multi-chunk layouts on a small filter.
    fn write_rows(&self, path: &Path, source: Option<&Path>, chunk_bytes: usize) -> Result<()> {
        anyhow::ensure!(
            chunk_bytes >= 8 && chunk_bytes.is_multiple_of(8),
            "chunk_bytes must be a positive multiple of 8"
        );
        if path.exists() {
            std::fs::remove_file(path)
                .with_context(|| format!("failed to replace {}", path.display()))?;
        }
        let conn = Connection::open(path)
            .with_context(|| format!("failed to create DuckDB: {}", path.display()))?;
        conn.execute_batch(
            "CREATE TABLE meta (key VARCHAR, value VARCHAR);
             CREATE TABLE bits (chunk_id INTEGER, data BLOB);",
        )?;
        let put = |k: &str, v: String| -> Result<()> {
            conn.execute(
                "INSERT INTO meta (key, value) VALUES (?, ?)",
                duckdb::params![k, v],
            )?;
            Ok(())
        };
        put("format", "reference_kmers".to_string())?;
        put("format_version", FORMAT_VERSION.to_string())?;
        put("kmer_size", self.k.to_string())?;
        put("n_hash", self.n_hash.to_string())?;
        put("m_bits", self.m_bits.to_string())?;
        put("n_inserted", self.n_inserted.to_string())?;
        // The builder version: never gated (filters built by earlier versions, under the old
        // `geac_version` key too, keep loading). Identity is the build fingerprint `build`
        // stamps after this, checked at load when present (`artifact_identity`).
        put("kintsugi_version", env!("CARGO_PKG_VERSION").to_string())?;
        if let Some(src) = source {
            put(
                "source_fasta",
                src.file_name().unwrap_or_default().to_string_lossy().into(),
            )?;
            if let Ok(md) = std::fs::metadata(src) {
                put("source_fasta_bytes", md.len().to_string())?;
            }
        }

        // Little-endian on the wire regardless of host, so a filter built on one machine reads
        // correctly on another.
        {
            let mut app = conn
                .appender("bits")
                .context("failed to create bits appender")?;
            let words_per_chunk = chunk_bytes / 8;
            for (i, chunk) in self.bits.chunks(words_per_chunk).enumerate() {
                let mut buf = Vec::with_capacity(chunk.len() * 8);
                for w in chunk {
                    buf.extend_from_slice(&w.load(Ordering::Relaxed).to_le_bytes());
                }
                app.append_row(duckdb::params![i as i32, buf])?;
            }
            app.flush()?;
        }
        // Close explicitly: a failed checkpoint on close is an error, not a dropped one.
        conn.close()
            .map_err(|(_, e)| e)
            .with_context(|| format!("failed to close {}", path.display()))?;
        Ok(())
    }

    /// Load, and refuse a file built at a different `k` than the caller is about to query with.
    pub fn open(path: &Path, expect_k: u8) -> Result<Self> {
        Self::open_with(path, expect_k, MAX_RESULT_BYTES)
    }

    /// [`Self::open`] with `max_result_bytes` as the most BLOB bytes one query result chunk may
    /// carry. Tests pass a small value to force the ranged read on a small filter.
    fn open_with(path: &Path, expect_k: u8, max_result_bytes: u64) -> Result<Self> {
        let rk = Self::open_unchecked(path, expect_k, max_result_bytes)?;
        if let Some(m) = rk.run_miss_over_budget() {
            tracing::warn!(
                path = %path.display(),
                est_false_positive = format!("{:.1}%", rk.est_fpr() * 100.0),
                clean_junction_run_miss = format!("{:.2}%", m * 100.0),
                budget = format!("{:.2}%", RUN_MISS_BUDGET * 100.0),
                "reference k-mer filter is too small for its consumers: a clean junction lacks \
                 an intact novel run this often, which hides recruit, breakend and named \
                 evidence; rebuild it with build-reference-kmers at the default --bits-per-kmer"
            );
        }
        Ok(rk)
    }

    fn open_unchecked(path: &Path, expect_k: u8, max_result_bytes: u64) -> Result<Self> {
        if !path.exists() {
            bail!("no reference k-mer file at {}", path.display());
        }
        // READ-ONLY, and that is load-bearing rather than tidiness. DuckDB takes an EXCLUSIVE
        // lock on a database opened read-write, so the benchmark harness — which runs several
        // samples at once, every one naming the same filter — had all but the first fail to
        // open it. Read-only permits concurrent readers. (The fusion index is opened read-write
        // and the harness works around exactly this by copying it per slot; that is not an
        // option here, where the file is ~1.5 GB.)
        let conn = Connection::open_with_flags(
            path,
            duckdb::Config::default().access_mode(duckdb::AccessMode::ReadOnly)?,
        )
        .with_context(|| {
            format!(
                "failed to open {} read-only (if this reports a lock, another process has it \
                 open read-write)",
                path.display()
            )
        })?;
        let meta = |key: &str| -> Result<Option<String>> {
            let mut st = conn.prepare("SELECT value FROM meta WHERE key = ?")?;
            let mut rows = st.query(duckdb::params![key])?;
            Ok(match rows.next()? {
                Some(r) => Some(r.get(0)?),
                None => None,
            })
        };
        // A DuckDB file that is not one of ours — a fusion index, say — has a `meta` table but
        // no `format` row. Naming what it looks like beats "column not found".
        match meta("format") {
            Ok(Some(f)) if f == "reference_kmers" => {}
            _ => bail!(
                "{} is not a kintsugi reference k-mer file. Build one with \
                 `kintsugi build-reference-kmers`.",
                path.display()
            ),
        }
        let need = |key: &str| -> Result<String> {
            meta(key)?.ok_or_else(|| anyhow::anyhow!("{} has no {key}", path.display()))
        };
        let version: u32 = need("format_version")?.parse().unwrap_or(0);
        if version != FORMAT_VERSION {
            bail!(
                "{} is format version {version}, this kintsugi reads {FORMAT_VERSION} — rebuild it.",
                path.display()
            );
        }
        crate::artifact_identity::check_meta_rows_match_build_params(
            &conn,
            path,
            &["kmer_size", "n_hash", "m_bits"],
        )?;
        let k: u8 = need("kmer_size")?.parse().context("bad kmer_size")?;
        if k != expect_k {
            bail!(
                "{} was built with k={k}, but this run uses k={expect_k}. A filter queried at \
                 the wrong k answers confidently and wrongly — rebuild it with --kmer-size \
                 {expect_k}.",
                path.display()
            );
        }
        let n_hash: u32 = need("n_hash")?.parse().context("bad n_hash")?;
        let m_bits: u64 = need("m_bits")?.parse().context("bad m_bits")?;
        if m_bits == 0 || !m_bits.is_multiple_of(64) {
            bail!(
                "{}: m_bits = {m_bits} is not a positive whole number of 64-bit words; the file is \
                 damaged or was edited — rebuild it.",
                path.display()
            );
        }
        let n_inserted: u64 = need("n_inserted")?.parse().unwrap_or(0);

        let words = (m_bits / 64) as usize;
        // No `mut`: `store` takes `&self`, which is the one ergonomic gain of the atomic table.
        let bits: Vec<AtomicU64> = (0..words).map(|_| AtomicU64::new(0)).collect();
        let mut filled = 0usize;

        // The rows are read in chunk_id order. Every layout a build has written reads back the
        // same way: 8 MiB rows (earlier builds), 512 KiB rows (this one), or any other row size.
        // What differs is how many rows one query may return (see CHUNK_BYTES): a result chunk
        // holds up to RESULT_CHUNK_ROWS rows and must stay under max_result_bytes. The id column
        // alone is cheap to read; it gives the row count, and a duplicate id (which would make
        // the order ambiguous) is refused.
        let ids: Vec<i32> = {
            let mut st = conn.prepare("SELECT chunk_id FROM bits ORDER BY chunk_id")?;
            let v = st
                .query_map([], |r| r.get::<_, i32>(0))?
                .collect::<duckdb::Result<Vec<i32>>>()?;
            v
        };
        if let Some(w) = ids.windows(2).find(|w| w[0] == w[1]) {
            bail!(
                "{} has two bits rows with chunk_id {} — the file is inconsistent",
                path.display(),
                w[0]
            );
        }
        for (a, b) in read_plan(ids.len(), words as u64 * 8, max_result_bytes) {
            let mut st = conn.prepare(
                "SELECT data FROM bits WHERE chunk_id >= ? AND chunk_id <= ? ORDER BY chunk_id",
            )?;
            let mut rows = st.query(duckdb::params![ids[a], ids[b - 1]])?;
            let mut n_rows = 0usize;
            while let Some(row) = rows.next()? {
                n_rows += 1;
                let blob: Vec<u8> = row.get(0)?;
                if !blob.len().is_multiple_of(8) {
                    bail!(
                        "{} has a bits row of {} bytes, not a whole number of 64-bit words — \
                         the file is inconsistent",
                        path.display(),
                        blob.len()
                    );
                }
                fill(&bits, &mut filled, &blob, words, path)?;
            }
            if n_rows != b - a {
                bail!(
                    "{}: read {n_rows} bits rows where {} were listed — the file changed while \
                     it was read",
                    path.display(),
                    b - a
                );
            }
        }
        // A short read here means a truncated or partially-written build. Answering with a
        // half-zeroed table would report most of the genome as novel, which is a confident
        // wrong answer rather than a failure.
        if filled != words {
            bail!(
                "{} holds {filled} of {words} bit words — the file is incomplete, rebuild it",
                path.display()
            );
        }
        Ok(ReferenceKmers {
            bits,
            m_bits,
            n_hash,
            k,
            n_inserted,
        })
    }
}

/// The `bits` rows to fetch per query, as `[a, b)` ranges of the rows in chunk_id order, so that
/// no DuckDB result chunk carries more than `max_result_bytes`.
///
/// One query when the whole table fits under the bound (every filter that loaded before rows
/// were bounded), or when a full result chunk of rows of the mean size stays under half of it
/// (bounded rows, whatever the table's size). Otherwise (large rows in a large table: an
/// unbounded build over 2 GiB) ranged queries of as many rows as fit in half the bound. The
/// half is headroom for rows of uneven size; every build writes equal rows but the last.
fn read_plan(n_rows: usize, total_bytes: u64, max_result_bytes: u64) -> Vec<(usize, usize)> {
    if n_rows == 0 {
        return Vec::new();
    }
    let mean_row = total_bytes.div_ceil(n_rows as u64).max(1);
    let budget = max_result_bytes.div_ceil(2);
    if total_bytes <= max_result_bytes || RESULT_CHUNK_ROWS * mean_row <= budget {
        return vec![(0, n_rows)];
    }
    let per = (budget / mean_row).max(1) as usize;
    (0..n_rows)
        .step_by(per)
        .map(|a| (a, (a + per).min(n_rows)))
        .collect()
}

/// Store one row's little-endian words at `bits[*filled..]`, refusing more words than `m_bits`
/// declares.
fn fill(
    bits: &[AtomicU64],
    filled: &mut usize,
    blob: &[u8],
    words: usize,
    path: &Path,
) -> Result<()> {
    for b in blob.as_chunks::<8>().0 {
        if *filled >= words {
            bail!(
                "{} holds more bit data than its m_bits declares — the file is inconsistent",
                path.display()
            );
        }
        bits[*filled].store(u64::from_le_bytes(*b), Ordering::Relaxed);
        *filled += 1;
    }
    Ok(())
}

/// How much of a contig is sequence the reference does not contain.
#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub struct Novelty {
    /// Contig k-mers absent from the reference.
    pub n_novel: usize,
    /// Longest run of CONSECUTIVE absent k-mers. The run is the number that matters: single
    /// absent k-mers are what a sequencing error in one read produces, while an insertion or a
    /// mis-assembly produces a contiguous stretch of them.
    pub novel_run: usize,
    /// Contig k-mers tested, so `n_novel` has a denominator.
    pub n_kmers: usize,
}

/// A contiguous stretch of contig sequence that occurs in no reference locus.
///
/// The unit is the RUN, not the k-mer, because consecutive novel k-mers overlap by `k-1`: a
/// 22-k-mer junction carries 44 bases of information, and emitting it k-mer by k-mer spent
/// ~500 characters of sequence saying so. The k-mers are a sliding window over `seq`, so
/// nothing is lost and the file is an order of magnitude smaller — which matters when it is
/// produced for every contig of every sample of a large cohort.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NovelRun {
    /// 0-based start of the run's FIRST k-mer in the contig.
    pub offset: usize,
    /// Novel k-mers in the run. The span is `n_kmers + k - 1` bases, i.e. `seq.len()`.
    pub n_kmers: usize,
    /// The run as spelled in the CONTIG (forward) — what a human reads and what a primer would
    /// be designed from. Slide a k-wide window over it to recover the individual k-mers, whose
    /// canonical hashes a screen matches against.
    pub seq: String,
}

/// The novel runs of a contig, in contig order, and how many k-mer windows were tested.
///
/// ONE walk, feeding both [`novel_runs`] and [`contig_novelty`] — they answer the same question
/// at different resolutions, and two walks would be two chances to disagree about it.
///
/// Canonical throughout, matching `kmer_iter`: the filter was built from canonical k-mers, so
/// testing a forward-only encoding would report every reverse-strand contig as entirely novel.
fn scan(seq: &[u8], k: usize, rk: &ReferenceKmers) -> (usize, Vec<NovelRun>) {
    scan_skipping(seq, k, rk, None)
}

/// [`scan`], except that k-mers at offsets strictly inside `skip` are not probed and count as
/// not novel.
fn scan_skipping(
    seq: &[u8],
    k: usize,
    rk: &ReferenceKmers,
    skip: Option<(usize, usize)>,
) -> (usize, Vec<NovelRun>) {
    let mut runs: Vec<NovelRun> = Vec::new();
    let mut tested = 0usize;
    let mut open: Option<usize> = None; // offset of the first k-mer of the run in progress
    let mut prev = 0usize;
    for (kmer, pos) in crate::kmer::kmer_iter(seq, k) {
        tested += 1;
        let novel = match skip {
            Some((lo, hi)) if pos > lo && pos < hi => false,
            _ => !rk.contains(kmer),
        };
        // A run also breaks on a POSITION gap, not only on a present k-mer: `kmer_iter` skips
        // windows carrying a non-ACGT base, so consecutive yields are not necessarily
        // consecutive offsets. A Bloom false positive splits a genuinely contiguous run too,
        // which is why `n_kmers` is a lower bound on the true stretch.
        let broken = open.is_some() && (!novel || pos != prev + 1);
        if broken {
            let st = open.take().expect("checked");
            runs.push(NovelRun {
                offset: st,
                n_kmers: prev - st + 1,
                seq: String::from_utf8_lossy(&seq[st..prev + k]).into_owned(),
            });
        }
        if novel {
            open.get_or_insert(pos);
            prev = pos;
        }
    }
    if let Some(st) = open {
        runs.push(NovelRun {
            offset: st,
            n_kmers: prev - st + 1,
            seq: String::from_utf8_lossy(&seq[st..prev + k]).into_owned(),
        });
    }
    (tested, runs)
}

/// Every contiguous stretch of this contig that the reference does not contain.
pub fn novel_runs(seq: &[u8], k: usize, rk: &ReferenceKmers) -> Vec<NovelRun> {
    scan(seq, k, rk).1
}

/// [`novel_runs`] for a caller that only reads runs lying wholly above `g_max` or wholly below
/// `g_min`: k-mers at offsets strictly between the two are not probed and count as not novel, so
/// a run crossing the gene block comes back cut at `g_min` and `g_max`, where it qualifies on
/// neither side either way. Every other run is unchanged.
pub fn novel_runs_outside(
    seq: &[u8],
    k: usize,
    rk: &ReferenceKmers,
    g_min: usize,
    g_max: usize,
) -> Vec<NovelRun> {
    scan_skipping(seq, k, rk, Some((g_min, g_max))).1
}

/// The same measurement as counts, for the per-contig `n_novel` / `novel_run` fields.
pub fn contig_novelty(seq: &[u8], k: usize, rk: &ReferenceKmers) -> Novelty {
    let (tested, runs) = scan(seq, k, rk);
    Novelty {
        n_novel: runs.iter().map(|r| r.n_kmers).sum(),
        novel_run: runs.iter().map(|r| r.n_kmers).max().unwrap_or(0),
        n_kmers: tested,
    }
}

/// Scan a reference FASTA into a filter and write it out.
///
/// One contig per rayon job (`with_max_len(1)`), for the reason `build_fusion_index` documents:
/// rayon's count-based split otherwise bundles all the large chromosomes into one leaf and
/// strands them on a single thread while the other workers race through thousands of tiny ALT
/// contigs and sit idle.
pub fn build(args: &crate::cli::BuildReferenceKmersArgs) -> Result<()> {
    use rayon::prelude::*;
    use std::sync::atomic::AtomicU64;

    let k = args.kmer_size as usize;
    if !(1..=31).contains(&k) {
        bail!("--kmer-size must be 1..=31 (got {k})");
    }
    let fai = crate::build_fusion_index::IndexedFasta::open(&args.fasta)
        .with_context(|| format!("failed to open {}", args.fasta.display()))?;
    let mut seqs = fai.sequences();
    if seqs.is_empty() {
        bail!("{} lists no sequences", args.fasta.display());
    }
    // Longest first, so the big chromosomes are handed out before the small ones.
    seqs.sort_by_key(|(_, len)| std::cmp::Reverse(*len));

    // Sized from k-mer POSITIONS, not distinct k-mers — an over-estimate, which errs toward a
    // larger table and a lower false-positive rate.
    let expected: u64 = seqs
        .iter()
        .map(|(_, len)| (*len as u64).saturating_sub(k as u64 - 1))
        .sum();
    let builder = Builder::new(args.kmer_size, expected, args.bits_per_kmer);
    tracing::info!(
        sequences = seqs.len(),
        kmer_positions = expected,
        bits_per_kmer = args.bits_per_kmer,
        table_mb = builder.table_bytes() / 1_048_576,
        hashes = builder.n_hash(),
        planned_false_positive = format!("{:.2}%", planned_fpr(args.bits_per_kmer) * 100.0),
        "scanning reference into a k-mer filter"
    );
    let planned_miss = run_miss(
        planned_fpr(args.bits_per_kmer),
        clean_straddle_kmers(k),
        RUN_FLOOR,
    );
    if planned_miss > RUN_MISS_BUDGET {
        tracing::warn!(
            bits_per_kmer = args.bits_per_kmer,
            clean_junction_run_miss = format!("{:.2}%", planned_miss * 100.0),
            budget = format!("{:.2}%", RUN_MISS_BUDGET * 100.0),
            "this filter will be too small for its consumers: a clean junction will lack an \
             intact novel run this often; the default --bits-per-kmer keeps it within budget"
        );
    }

    if args.threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()
            .ok();
    }

    let fasta = args.fasta.clone();
    let done = AtomicU64::new(0);
    // A worker that cannot read its contig FAILS the build. Skipping it (the old behaviour: a
    // warning and no k-mers) left that contig's k-mers out of the filter, so its sequence would
    // read as genome-novel in every sample: false novelty, which the filter otherwise never
    // produces.
    let inserted: u64 = seqs
        .par_iter()
        .with_max_len(1)
        .map(|(name, len)| -> Result<u64> {
            let mut local = crate::build_fusion_index::IndexedFasta::open(&fasta)
                .with_context(|| format!("failed to open the FASTA to scan {name}"))?;
            let seq = local
                .fetch(name, 0, len.saturating_sub(1))
                .with_context(|| format!("failed to fetch sequence {name} from the FASTA"))?;
            let mut n = 0u64;
            for (kmer, _) in crate::kmer::kmer_iter(&seq, k) {
                builder.insert(kmer);
                n += 1;
            }
            let seen = done.fetch_add(1, Ordering::Relaxed) + 1;
            if seen.is_multiple_of(200) {
                tracing::info!(sequences_done = seen, total = seqs.len(), "scanning...");
            }
            Ok(n)
        })
        .collect::<Result<Vec<u64>>>()?
        .into_iter()
        .sum();
    let rk = builder.finish(inserted);

    // Written and stamped at a staging path, then moved into place: a failed build never leaves
    // a partial or unstamped filter at --output.
    let out = crate::out_file::OutPath::create(&args.output)?;
    rk.write(out.path(), Some(&args.fasta))?;
    // The build fingerprint: the FASTA's contig list and the parameters that shape the filter.
    // Checked at load against the index, the positions sidecar, --reference and the BAM header,
    // so a filter built from another assembly is refused rather than silently mislabelling
    // novelty.
    {
        use crate::artifact_identity as ai;
        let params = ai::params([
            ("kmer_size", k.to_string()),
            ("bits_per_kmer", args.bits_per_kmer.to_string()),
            ("n_hash", rk.n_hash.to_string()),
            ("m_bits", rk.m_bits.to_string()),
            ("out_n_inserted", rk.n_inserted.to_string()),
        ]);
        ai::stamp_file(
            out.path(),
            ai::KIND_REFERENCE_KMERS,
            &ai::Assembly::from_fasta(&args.fasta)?,
            &params,
        )?;
    }
    out.commit()?;
    // The estimate is from the ACTUAL fill, so an under-sized table says so here rather than
    // quietly returning "present" for everything.
    tracing::info!(
        output = %args.output.display(),
        kmers_inserted = rk.n_inserted,
        fill = format!("{:.1}%", rk.fill_ratio() * 100.0),
        est_false_positive = format!("{:.2}%", rk.est_fpr() * 100.0),
        "reference k-mer filter written"
    );
    // The same budget the loader and `--require-artifact-fingerprints` read (audit 8 G4-4: this
    // warned at a 35% false-positive rate, unrelated to the budget, with the rationale C7-025
    // rejected, that single absent k-mers are what matters).
    if let Some(m) = rk.run_miss_over_budget() {
        tracing::warn!(
            est_false_positive = format!("{:.1}%", rk.est_fpr() * 100.0),
            clean_junction_run_miss = format!("{:.2}%", m * 100.0),
            budget = format!("{:.2}%", RUN_MISS_BUDGET * 100.0),
            "the reference k-mer filter is too small for its consumers: a clean junction lacks \
             an intact novel run this often, which hides recruit, breakend and named evidence, \
             and --require-artifact-fingerprints refuses it; rebuild at the default \
             --bits-per-kmer"
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kmer::kmer_iter;

    fn dna(seed: u64, n: usize) -> Vec<u8> {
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

    fn build(seqs: &[Vec<u8>], k: usize) -> ReferenceKmers {
        let total: u64 = seqs.iter().map(|s| (s.len() - k + 1) as u64).sum();
        // 16 bits/k-mer: these tests assert exact novelty counts, so the filter must not throw
        // a false positive at this size. Production sizing is deliberately far leaner.
        let b = Builder::new(k as u8, total, 16);
        let mut n = 0u64;
        for s in seqs {
            for (kmer, _) in kmer_iter(s, k) {
                b.insert(kmer);
                n += 1;
            }
        }
        b.finish(n)
    }

    /// The run recursion against every pattern of present / absent k-mers (n = 12, run = 4), and
    /// the points the audit computed for the v0.1.27 filter (f = 0.131 measured, 0.147 planned).
    #[test]
    fn run_miss_is_the_exact_chance_a_clean_junction_has_no_intact_run() {
        let (n, run, f) = (12usize, 4usize, 0.2f64);
        let mut brute = 0.0;
        for pat in 0u32..(1 << n) {
            // Bit set: the k-mer reads present (a false positive).
            let (mut best, mut cur) = (0, 0);
            for i in 0..n {
                if pat >> i & 1 == 1 {
                    cur = 0;
                } else {
                    cur += 1;
                    best = best.max(cur);
                }
            }
            if best < run {
                let ones = pat.count_ones() as i32;
                brute += f.powi(ones) * (1.0 - f).powi(n as i32 - ones);
            }
        }
        assert!((run_miss(f, n, run) - brute).abs() < 1e-12, "{brute}");
        assert_eq!(run_miss(0.0, 22, 8), 0.0);
        assert_eq!(run_miss(1.0, 22, 8), 1.0);
        assert_eq!(run_miss(0.01, 7, 8), 1.0, "fewer k-mers than the run");
        assert!((run_miss(0.131, 22, 8) - 0.1887).abs() < 1e-3);
        assert!((run_miss(0.147, 22, 8) - 0.2377).abs() < 1e-3);
    }

    /// The default is derived, not chosen: the smallest size whose planned rate keeps a clean
    /// junction's run within the budget at the default k.
    #[test]
    fn the_default_size_is_the_smallest_that_keeps_a_clean_junction_run_within_budget() {
        let n = clean_straddle_kmers(23);
        let smallest = (1..=32)
            .find(|&b| run_miss(planned_fpr(b), n, RUN_FLOOR) < RUN_MISS_BUDGET)
            .unwrap();
        assert_eq!(DEFAULT_BITS_PER_KMER, smallest);
        // The planned rate is the classic one at optimal hashes.
        let h = f64::from(optimal_hashes(9));
        assert!((planned_fpr(9) - (1.0 - (-h / 9.0).exp()).powf(h)).abs() < 1e-12);
    }

    /// RUN_FLOOR is the consumers' block: the CLI defaults it stands for.
    #[test]
    fn the_run_floor_is_the_consumers_block() {
        use clap::CommandFactory;
        let cmd = crate::cli::Cli::command();
        let fusions = cmd.find_subcommand("fusions").unwrap();
        for flag in ["second_pass_min_block", "breakend_min_straddle_block"] {
            let a = fusions
                .get_arguments()
                .find(|a| a.get_id() == flag)
                .unwrap();
            let d: Vec<String> = a
                .get_default_values()
                .iter()
                .map(|v| v.to_string_lossy().into_owned())
                .collect();
            assert_eq!(d, vec![RUN_FLOOR.to_string()], "{flag}");
        }
    }

    /// `--bits-per-kmer`'s help states the chance the code computes for the default, not the
    /// chance that every k-mer of a short stretch is a false positive (audit 7 C7-025).
    #[test]
    fn the_help_states_the_run_miss_the_code_computes() {
        use clap::CommandFactory;
        let cmd = crate::cli::Cli::command();
        let sub = cmd.find_subcommand("build-reference-kmers").unwrap();
        let a = sub
            .get_arguments()
            .find(|a| a.get_id() == "bits_per_kmer")
            .unwrap();
        let help = a
            .get_long_help()
            .or(a.get_help())
            .map(|h| h.to_string())
            .unwrap_or_default();
        let miss = run_miss(
            planned_fpr(DEFAULT_BITS_PER_KMER),
            clean_straddle_kmers(23),
            RUN_FLOOR,
        );
        assert!(
            help.contains(&format!("{:.2}%", miss * 100.0)),
            "{miss}\n{help}"
        );
        assert!(!help.contains("0.008%"), "{help}");
    }

    /// A loaded filter over the budget says so; one within it does not.
    #[test]
    fn a_filter_over_the_run_budget_says_so() {
        let k = 23usize;
        let g = dna(5, 20_000);
        let n = (g.len() - k + 1) as u64;
        let dense = Builder::new(k as u8, n, 1);
        for (kmer, _) in kmer_iter(&g, k) {
            dense.insert(kmer);
        }
        let dense = dense.finish(n);
        let m = dense
            .run_miss_over_budget()
            .expect("a 1-bit filter is over budget");
        assert!(m > RUN_MISS_BUDGET && m <= 1.0, "{m}");
        let sparse = build(std::slice::from_ref(&g), k);
        assert_eq!(sparse.run_miss_over_budget(), None);
    }

    fn words(rk: &ReferenceKmers) -> Vec<u64> {
        rk.bits.iter().map(|w| w.load(Ordering::Relaxed)).collect()
    }

    /// The bit table reads back word for word whatever the row size it was written in (the 8 MiB
    /// rows of earlier builds, the bounded rows of this one, rows so small the table spans several
    /// DuckDB result chunks) and whichever read path the size bound selects (one query, or
    /// ranged queries of a few rows each). The filter here is ~40 KiB, so the row sizes and the
    /// result bound are scaled down from production by the same factors.
    #[test]
    fn the_bit_table_reads_back_identically_in_every_row_layout() {
        let k = 23;
        let rk = build(&[dna(11, 20_000)], k);
        let want = words(&rk);
        let table = want.len() * 8;
        assert!(table > 16 * 1024, "the table spans many small rows");
        let dir = tempfile::tempdir().unwrap();
        // (row bytes, result bound, rows per query the plan must choose (0: all in one), what)
        let cases: [(usize, u64, usize, &str); 6] = [
            (
                8 * 1024 * 1024,
                MAX_RESULT_BYTES,
                0,
                "legacy 8 MiB rows: one row, one query",
            ),
            (
                CHUNK_BYTES,
                MAX_RESULT_BYTES,
                0,
                "production rows: one query",
            ),
            (
                8,
                64 * 1024,
                0,
                "one word per row: several result chunks, one query",
            ),
            (
                1024,
                2 * 1024,
                1,
                "1 KiB rows over a 2 KiB bound: one row per ranged query",
            ),
            (
                256,
                16 * 1024,
                32,
                "256 B rows over a 16 KiB bound: 32 rows per query",
            ),
            (
                8,
                table as u64 - 8,
                0,
                "a table over the bound in bounded rows: one query",
            ),
        ];
        for (i, (row, bound, per, what)) in cases.iter().enumerate() {
            let n = table.div_ceil(*row);
            let plan = read_plan(n, table as u64, *bound);
            if *per == 0 {
                assert_eq!(plan, vec![(0, n)], "{what}");
            } else {
                assert!(plan.len() > 1, "{what}");
                assert!(plan.iter().all(|(a, b)| b - a <= *per), "{what}");
                assert_eq!(plan[0], (0, *per), "{what}");
                assert_eq!(plan.last().unwrap().1, n, "{what}");
            }
            let p = dir.path().join(format!("f{i}.duckdb"));
            rk.write_rows(&p, None, *row).unwrap();
            let n_rows: i64 = Connection::open(&p)
                .unwrap()
                .query_row("SELECT count(*) FROM bits", [], |r| r.get(0))
                .unwrap();
            assert_eq!(n_rows as usize, table.div_ceil(*row), "{what}");
            let back = ReferenceKmers::open_with(&p, k as u8, *bound).unwrap();
            assert_eq!(words(&back), want, "{what}");
            assert_eq!(back.m_bits, rk.m_bits, "{what}");
            assert_eq!(back.n_hash, rk.n_hash, "{what}");
        }
        // The one-word rows really do exceed one DuckDB result chunk.
        assert!(table / 8 > RESULT_CHUNK_ROWS as usize);
        // The default write bounds a full result chunk at half the Arrow limit, so a bounded
        // build of any size reads in one query.
        assert!(RESULT_CHUNK_ROWS * CHUNK_BYTES as u64 <= MAX_RESULT_BYTES.div_ceil(2));
        let n = 8usize << 30;
        assert_eq!(
            read_plan(n / CHUNK_BYTES, n as u64, MAX_RESULT_BYTES).len(),
            1
        );
        // An unbounded (8 MiB-row) build over 2 GiB reads in ranged queries under the limit.
        let plan = read_plan(n / (8 << 20), n as u64, MAX_RESULT_BYTES);
        assert!(plan.len() > 1);
        assert!(plan
            .iter()
            .all(|(a, b)| ((b - a) as u64) * (8 << 20) <= MAX_RESULT_BYTES));
    }

    /// A free `meta` row the loader reads (`kmer_size`, `n_hash`, `m_bits`) must equal the
    /// fingerprinted build parameter of the same name, and `m_bits` must be whole 64-bit words
    /// (audit 7 C7-080): an edited row used to pass the identity check and change every answer.
    #[test]
    fn an_edited_meta_row_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("ref.fa");
        let seq = String::from_utf8(dna(9, 4_000)).unwrap();
        std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
        std::fs::write(
            dir.path().join("ref.fa.fai"),
            format!("chr1\t{}\t6\t{}\t{}\n", seq.len(), seq.len(), seq.len() + 1),
        )
        .unwrap();
        for (key, val, k) in [
            ("n_hash", "1", 23u8),
            ("kmer_size", "21", 21u8),
            ("m_bits", "100", 23u8),
        ] {
            let out = dir.path().join(format!("f_{key}.duckdb"));
            super::build(&crate::cli::BuildReferenceKmersArgs {
                fasta: fa.clone(),
                output: out.clone(),
                kmer_size: 23,
                bits_per_kmer: 8,
                threads: 1,
            })
            .unwrap();
            {
                let c = Connection::open(&out).unwrap();
                c.execute("UPDATE meta SET value = ? WHERE key = ?", [val, key])
                    .unwrap();
            }
            let Err(e) = ReferenceKmers::open(&out, k) else {
                panic!("an edited {key} row must be refused");
            };
            let e = e.to_string();
            assert!(e.contains(key), "{key}: {e}");
        }
    }

    /// `m_bits` must be a whole number of 64-bit words even when the row and the fingerprinted
    /// build parameter agree (fix review F4-6: the edited-row test's `m_bits` leg was refused by
    /// the row-versus-parameter check alone, so it passed with this refusal removed).
    #[test]
    fn m_bits_must_be_whole_64_bit_words() {
        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("ref.fa");
        let seq = String::from_utf8(dna(9, 4_000)).unwrap();
        std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
        std::fs::write(
            dir.path().join("ref.fa.fai"),
            format!("chr1\t{}\t6\t{}\t{}\n", seq.len(), seq.len(), seq.len() + 1),
        )
        .unwrap();
        let out = dir.path().join("f.duckdb");
        super::build(&crate::cli::BuildReferenceKmersArgs {
            fasta: fa.clone(),
            output: out.clone(),
            kmer_size: 23,
            bits_per_kmer: 8,
            threads: 1,
        })
        .unwrap();
        {
            let c = Connection::open(&out).unwrap();
            let m: String = c
                .query_row("SELECT value FROM meta WHERE key = 'm_bits'", [], |r| {
                    r.get(0)
                })
                .unwrap();
            let params: String = c
                .query_row(
                    "SELECT value FROM meta WHERE key = 'build_params'",
                    [],
                    |r| r.get(0),
                )
                .unwrap();
            let edited = params.replace(&format!("\"m_bits\":\"{m}\""), "\"m_bits\":\"100\"");
            assert_ne!(edited, params, "build_params carries m_bits: {params}");
            c.execute("UPDATE meta SET value = '100' WHERE key = 'm_bits'", [])
                .unwrap();
            c.execute(
                "UPDATE meta SET value = ? WHERE key = 'build_params'",
                [edited],
            )
            .unwrap();
        }
        let Err(e) = ReferenceKmers::open(&out, 23) else {
            panic!("m_bits = 100 must be refused");
        };
        assert!(e.to_string().contains("64-bit words"), "{e}");
    }

    #[test]
    fn a_malformed_bit_table_is_refused() {
        let k = 23;
        let rk = build(&[dna(12, 3_000)], k);
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("f.duckdb");
        rk.write_rows(&p, None, 64).unwrap();
        {
            let c = Connection::open(&p).unwrap();
            c.execute("UPDATE bits SET chunk_id = 0 WHERE chunk_id = 1", [])
                .unwrap();
        }
        let e = ReferenceKmers::open(&p, k as u8).unwrap_err().to_string();
        assert!(e.contains("two bits rows"), "{e}");
        rk.write_rows(&p, None, 64).unwrap();
        {
            let c = Connection::open(&p).unwrap();
            c.execute("UPDATE bits SET data = 'abc'::BLOB WHERE chunk_id = 2", [])
                .unwrap();
        }
        let e = ReferenceKmers::open(&p, k as u8).unwrap_err().to_string();
        assert!(e.contains("whole number"), "{e}");
    }

    #[test]
    fn every_inserted_kmer_is_found_again() {
        let k = 23;
        let genome = dna(1, 5_000);
        let rk = build(std::slice::from_ref(&genome), k);
        // A Bloom filter has no false NEGATIVES: this must hold exactly, not approximately.
        for (kmer, _) in kmer_iter(&genome, k) {
            assert!(rk.contains(kmer), "a k-mer that was inserted must be found");
        }
    }

    #[test]
    fn sequence_the_genome_does_not_have_reads_as_novel() {
        let k = 23;
        let rk = build(&[dna(2, 5_000)], k);
        let elsewhere = dna(999, 400);
        let nov = contig_novelty(&elsewhere, k, &rk);
        assert_eq!(nov.n_kmers, 400 - k + 1);
        assert_eq!(
            nov.n_novel, nov.n_kmers,
            "no k-mer of an unrelated sequence should be in the filter"
        );
        assert_eq!(nov.novel_run, nov.n_kmers, "and they are all consecutive");
    }

    /// The shape that matters: reference sequence either side of an inserted stretch. The run
    /// length must report the INSERT, not the whole contig.
    #[test]
    fn an_insertion_shows_up_as_a_run_bounded_by_reference_sequence() {
        let k = 23;
        let genome = dna(3, 5_000);
        let rk = build(std::slice::from_ref(&genome), k);
        let ins = dna(4, 30);
        let mut contig = genome[100..300].to_vec();
        contig.splice(100..100, ins.iter().copied());

        let nov = contig_novelty(&contig, k, &rk);
        assert!(nov.n_novel > 0, "the inserted bases are not in the genome");
        // A 30 bp insert makes every k-mer overlapping it novel: the insert's own (30-k+1) plus
        // the k-1 windows straddling each boundary.
        assert_eq!(nov.novel_run, 30 + k - 1);
        assert!(
            nov.n_novel < nov.n_kmers,
            "the flanks are reference sequence and must not be counted novel"
        );
    }

    /// The emitted unit is the contiguous RUN, and its `seq` must be the whole stretch: the
    /// k-mers are recovered by sliding a window over it, so a wrong span loses or invents them.
    #[test]
    fn novel_runs_span_the_whole_stretch_and_separate_at_gaps() {
        let k = 23;
        let genome = dna(51, 4_000);
        let rk = build(std::slice::from_ref(&genome), k);
        // Two inserted stretches separated by reference sequence, so the grouping has something
        // to get wrong in both directions.
        let mut contig = genome[0..200].to_vec();
        contig.splice(150..150, dna(52, 30));
        contig.extend_from_slice(&dna(53, 40));
        contig.extend_from_slice(&genome[200..300]);

        let runs = novel_runs(&contig, k, &rk);
        assert_eq!(runs.len(), 2, "two inserts, two runs: {runs:?}");
        for r in &runs {
            // The span is exactly n_kmers + k - 1 bases, and it is the CONTIG's own sequence.
            assert_eq!(r.seq.len(), r.n_kmers + k - 1);
            assert_eq!(r.seq.as_bytes(), &contig[r.offset..r.offset + r.seq.len()]);
            // Every k-mer of the run really is absent, and sliding the window recovers exactly
            // n_kmers of them — the property a consumer relies on.
            let recovered: Vec<_> = crate::kmer::kmer_iter(r.seq.as_bytes(), k).collect();
            assert_eq!(recovered.len(), r.n_kmers);
            for (km, _) in recovered {
                assert!(!rk.contains(km), "a run member is not actually novel");
            }
        }
        // The two resolutions agree, because they come from one walk.
        let nov = contig_novelty(&contig, k, &rk);
        assert_eq!(nov.n_novel, runs.iter().map(|r| r.n_kmers).sum::<usize>());
        assert_eq!(nov.novel_run, runs.iter().map(|r| r.n_kmers).max().unwrap());
    }

    /// A run must break where `kmer_iter` skips a window, not only where a k-mer is present.
    /// Otherwise an N inside novel sequence merges two runs and the emitted `seq` spans a gap
    /// it never covered.
    #[test]
    fn a_no_call_inside_novel_sequence_breaks_the_run() {
        let k = 23;
        let genome = dna(71, 3_000);
        let rk = build(std::slice::from_ref(&genome), k);
        let mut contig = genome[0..60].to_vec();
        let mut ins = dna(72, 80);
        ins[40] = b'N'; // a no-call in the middle of sequence the genome does not have
        contig.extend_from_slice(&ins);
        contig.extend_from_slice(&genome[60..120]);

        let runs = novel_runs(&contig, k, &rk);
        assert!(
            runs.len() >= 2,
            "the N must split the novel stretch: {runs:?}"
        );
        for r in &runs {
            assert!(
                !r.seq.contains('N'),
                "a run's span must not cross a no-call: {}",
                r.seq
            );
            assert_eq!(r.seq.len(), r.n_kmers + k - 1);
        }
    }

    #[test]
    fn a_contig_that_is_entirely_reference_has_no_novelty() {
        let k = 23;
        let genome = dna(5, 5_000);
        let rk = build(std::slice::from_ref(&genome), k);
        let nov = contig_novelty(&genome[500..900], k, &rk);
        assert_eq!(nov.n_novel, 0);
        assert_eq!(nov.novel_run, 0);
    }

    /// Both strands, because the caller has no idea which strand a contig was assembled on.
    #[test]
    fn the_reverse_complement_of_reference_sequence_is_not_novel() {
        let k = 23;
        let genome = dna(6, 5_000);
        let rk = build(std::slice::from_ref(&genome), k);
        let rc = crate::fusions::revcomp(&genome[200..600]);
        assert_eq!(contig_novelty(&rc, k, &rk).n_novel, 0);
    }

    #[test]
    fn a_round_trip_through_a_file_answers_identically() {
        let k = 23;
        let genome = dna(7, 3_000);
        let rk = build(std::slice::from_ref(&genome), k);
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("ref.duckdb");
        rk.write(&p, None).unwrap();
        let back = ReferenceKmers::open(&p, k as u8).unwrap();
        assert_eq!(back.k, k as u8);
        assert_eq!(back.n_inserted, rk.n_inserted);
        for (kmer, _) in kmer_iter(&genome, k) {
            assert_eq!(rk.contains(kmer), back.contains(kmer));
        }
        assert_eq!(
            contig_novelty(&dna(998, 300), k, &rk),
            contig_novelty(&dna(998, 300), k, &back)
        );
    }

    /// Querying at the wrong k must fail loudly. It would otherwise answer — confidently, and
    /// wrongly, because a 25-mer's hash has nothing to do with a 23-mer's.
    #[test]
    fn opening_at_the_wrong_k_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("ref.duckdb");
        build(&[dna(8, 2_000)], 23).write(&p, None).unwrap();
        let err = ReferenceKmers::open(&p, 25).unwrap_err().to_string();
        assert!(
            err.contains("k=23"),
            "the error must name both k values: {err}"
        );
        assert!(err.contains("k=25"), "{err}");
    }

    /// A DuckDB file that IS valid DuckDB but is a different kintsugi artifact — a fusion index has
    /// a `meta` table too, so "is this DuckDB" is not the question. Passing one by mistake is
    /// the realistic error now that both are .duckdb files.
    #[test]
    fn a_fusion_index_passed_as_a_reference_filter_is_rejected_by_name() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("looks_like_an_index.duckdb");
        {
            let conn = Connection::open(&p).unwrap();
            conn.execute_batch(
                "CREATE TABLE meta (key VARCHAR, value VARCHAR);
                 CREATE TABLE kmers (kmer_hash BIGINT, gene_index UINTEGER);
                 INSERT INTO meta VALUES ('kmer_size','23'),('geac_version','0.5.13');",
            )
            .unwrap();
        }
        let err = ReferenceKmers::open(&p, 23).unwrap_err().to_string();
        assert!(
            err.contains("not a kintsugi reference k-mer file"),
            "the error must say WHAT it is not, since the file is perfectly good DuckDB: {err}"
        );
    }

    /// A build that died partway leaves a readable database with a short `bits` table. Reading
    /// it as a half-zeroed filter would report most of the genome as novel — a confident wrong
    /// answer, which is worse than refusing.
    #[test]
    fn an_incomplete_bit_table_is_refused_rather_than_read_as_zeros() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("truncated.duckdb");
        build(&[dna(31, 4_000)], 23).write(&p, None).unwrap();
        {
            let conn = Connection::open(&p).unwrap();
            conn.execute_batch(
                "DELETE FROM bits WHERE chunk_id = (SELECT max(chunk_id) FROM bits)",
            )
            .unwrap();
        }
        let err = ReferenceKmers::open(&p, 23).unwrap_err().to_string();
        assert!(
            err.contains("incomplete"),
            "a short bit table must be named as incomplete: {err}"
        );
    }

    #[test]
    fn the_source_fasta_is_recorded_when_it_is_known() {
        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("GRCh38_test.fa");
        std::fs::write(&fa, b">chr1\nACGT\n").unwrap();
        let p = dir.path().join("ref.duckdb");
        build(&[dna(41, 3_000)], 23).write(&p, Some(&fa)).unwrap();
        let conn = Connection::open(&p).unwrap();
        let name: String = conn
            .query_row(
                "SELECT value FROM meta WHERE key = 'source_fasta'",
                [],
                |r| r.get(0),
            )
            .unwrap();
        // The NAME, not the path: which genome this describes is the useful fact, and an
        // absolute path from someone's laptop is not.
        assert_eq!(name, "GRCh38_test.fa");
        let bytes: String = conn
            .query_row(
                "SELECT value FROM meta WHERE key = 'source_fasta_bytes'",
                [],
                |r| r.get(0),
            )
            .unwrap();
        assert_eq!(bytes, "11");
    }

    #[test]
    fn a_file_that_is_not_one_of_ours_is_rejected() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("nope.duckdb");
        std::fs::write(&p, b"this is not a bloom filter at all").unwrap();
        assert!(ReferenceKmers::open(&p, 23).is_err());
    }
}
