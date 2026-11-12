//! Where every genome-unique k-mer sits: the positional sidecar behind alignment-free
//! breakend placement (docs/ALIGNMENT_FREE_BREAKENDS.md).
//!
//! The reference k-mer FILTER (`reference_kmers.rs`) answers "is this k-mer anywhere in the
//! genome". This file answers "where", for k-mers that occur exactly once on the primary
//! contigs. A sequence carrying one such k-mer is placed by it — no scoring, no gapped
//! extension, no MAPQ; uniqueness IS the confidence. That is the seed stage of an aligner and
//! nothing else, deterministic and reproducible from FASTQ.
//!
//! Like the filter it depends only on `(reference FASTA, k)`, so it is a separate file built
//! once per genome and shared across every panel and index version.
//!
//! It is required whenever breakend chaining or breakend naming is on, and both are on whenever
//! `--reference-kmers` is given, which the `fusions` defaults require: under the defaults it is
//! a required input (`fusions/mod.rs` refuses the run without it). It is optional only with
//! `--breakends false --breakend-names false`, or in a run without the filter; such a run has
//! no bridged or named-breakend calls, and the report leaves the inner pieces' uniqueness
//! unchecked.
//!
//! # Sampling
//!
//! hg38 has ~2.2 G unique 23-mers; all of them with positions is ~25 GB. A k-mer is stored iff
//! `mix(hash) % sample_mod == 0` — the same `mix` the filter hashes with — and the query side
//! applies the same test, so a lookup never asks for a k-mer that could not be there. The
//! default, 4, is the stride of the default configuration (audit 7 C7-005): which short foreign arms
//! place depends on it, so `--require-artifact-fingerprints` refuses a sidecar built at any
//! other, and provenance names the stride a run used. hg38's primary contigs at 4 make a file
//! of ~9.7 GB, and a 40 bp foreign consensus carries ~4.5 sampled k-mers on average.
//!
//! # Layout
//!
//! `positions(kmer_hash, chrom_id, pos, fwd)` sorted by hash, `contigs(chrom_id, name, length)`
//! in `.fai` order, and `meta`. `pos` is the 0-based start of the k-mer on the forward strand;
//! `fwd` says whether the canonical form IS the forward form there — the strand a placement
//! needs to say which way the foreign segment extends.

use std::collections::HashMap;
use std::path::Path;

use anyhow::{bail, Context, Result};
use duckdb::Connection;

use crate::reference_kmers::mix;

/// Bumped only if the layout changes incompatibly; checked on load.
const FORMAT_VERSION: u32 = 1;
/// The default sampling stride (module doc).
pub const DEFAULT_SAMPLE_MOD: u32 = 4;
/// Rows per appender flush / per channel message during the build.
const CHUNK_ROWS: usize = 1 << 20;

/// Is this k-mer one the sidecar could hold? Applied identically at build and query time.
#[inline]
pub fn sampled(kmer_hash: u64, sample_mod: u32) -> bool {
    sample_mod <= 1 || mix(kmer_hash).is_multiple_of(sample_mod as u64)
}

/// One unique k-mer's place in the genome.
// Consumed by cluster placement (docs/ALIGNMENT_FREE_BREAKENDS.md, phase B); until then the
// loader is exercised by its tests only.
#[allow(dead_code)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Hit {
    pub chrom_id: u16,
    /// 0-based start of the k-mer on the forward strand.
    pub pos: u32,
    /// The canonical form is the forward-strand spelling at this position.
    pub fwd: bool,
}

pub struct ReferencePositions {
    conn: Connection,
    pub k: u8,
    pub sample_mod: u32,
    /// `chrom_id` → name, in the reference's own order.
    contigs: Vec<String>,
    pub n_unique: u64,
}

impl std::fmt::Debug for ReferencePositions {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ReferencePositions")
            .field("k", &self.k)
            .field("sample_mod", &self.sample_mod)
            .field("contigs", &self.contigs.len())
            .field("n_unique", &self.n_unique)
            .finish_non_exhaustive()
    }
}

impl ReferencePositions {
    /// Load, refusing a file built at a different `k` than the caller will query with.
    pub fn open(path: &Path, expect_k: u8) -> Result<Self> {
        if !path.exists() {
            bail!("no reference positions file at {}", path.display());
        }
        // Read-only: DuckDB's read-write open takes an exclusive lock, and parallel harness
        // slots all name the same file (see reference_kmers::open).
        let conn = Connection::open_with_flags(
            path,
            duckdb::Config::default().access_mode(duckdb::AccessMode::ReadOnly)?,
        )
        .with_context(|| format!("failed to open {} read-only", path.display()))?;
        let meta = |key: &str| -> Result<Option<String>> {
            let mut st = conn.prepare("SELECT value FROM meta WHERE key = ?")?;
            let mut rows = st.query(duckdb::params![key])?;
            Ok(match rows.next()? {
                Some(r) => Some(r.get(0)?),
                None => None,
            })
        };
        match meta("format") {
            Ok(Some(f)) if f == "reference_positions" => {}
            _ => bail!(
                "{} is not a kintsugi reference positions file. Build one with \
                 `kintsugi build-reference-positions`.",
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
            &["kmer_size", "sample_mod"],
        )?;
        let k: u8 = need("kmer_size")?.parse().context("bad kmer_size")?;
        if k != expect_k {
            bail!(
                "{} was built with k={k}, but this run uses k={expect_k} — rebuild it with \
                 --kmer-size {expect_k}.",
                path.display()
            );
        }
        let sample_mod: u32 = need("sample_mod")?.parse().context("bad sample_mod")?;
        let n_unique: u64 = need("n_unique")?.parse().unwrap_or(0);
        let mut contigs = Vec::new();
        {
            let mut st = conn.prepare("SELECT chrom_id, name FROM contigs ORDER BY chrom_id")?;
            let mut rows = st.query([])?;
            while let Some(r) = rows.next()? {
                let id: u16 = r.get(0)?;
                let name: String = r.get(1)?;
                if id as usize != contigs.len() {
                    bail!("{} has a gap in its contigs table", path.display());
                }
                contigs.push(name);
            }
        }
        // The builder refuses a genome with no primary contig, so an empty table is a damaged or
        // foreign file: it places no k-mer and names no contig the named-tail certificate could
        // scan. *Change after v0.1.26 (audit 7 D4-2):* it loaded, logging `contigs=none`.
        if contigs.is_empty() {
            bail!(
                "{} has no contigs: it places no k-mer and names no contig to scan. Rebuild it \
                 with `kintsugi build-reference-positions` from the run's reference.",
                path.display()
            );
        }
        Ok(ReferencePositions {
            conn,
            k,
            sample_mod,
            contigs,
            n_unique,
        })
    }

    pub fn contig_name(&self, id: u16) -> Option<&str> {
        self.contigs.get(id as usize).map(|s| s.as_str())
    }

    /// Positions for every queried k-mer the sidecar holds.
    #[allow(dead_code)] // phase B consumer, see `Hit` One batched join per call — the
    /// intended use is one call per sample over every cluster's foreign k-mers, not one per
    /// k-mer. Hashes the sampling rule excludes are skipped without touching the table.
    pub fn lookup(&self, hashes: &[u64]) -> Result<HashMap<u64, Hit>> {
        let mut out = HashMap::new();
        let mut wanted: Vec<i64> = hashes
            .iter()
            .filter(|&&h| sampled(h, self.sample_mod))
            .map(|&h| h as i64)
            .collect();
        wanted.sort_unstable();
        wanted.dedup();
        if wanted.is_empty() {
            return Ok(out);
        }
        // The connection is read-only, which forbids appending even to a temp table, so the
        // query list travels inline as an unnest'd array literal, in batches that keep each
        // statement a few hundred KB. DuckDB turns the join into one hash-probe scan per batch.
        for batch in wanted.chunks(20_000) {
            let list: Vec<String> = batch.iter().map(|h| h.to_string()).collect();
            let sql = format!(
                "SELECT p.kmer_hash, p.chrom_id, p.pos, p.fwd FROM positions p \
                 JOIN (SELECT unnest([{}]::BIGINT[]) AS kmer_hash) q USING (kmer_hash)",
                list.join(",")
            );
            let mut st = self.conn.prepare(&sql)?;
            let mut rows = st.query([])?;
            while let Some(r) = rows.next()? {
                let h: i64 = r.get(0)?;
                let chrom_id: u16 = r.get(1)?;
                let pos: u32 = r.get(2)?;
                let fwd: bool = r.get(3)?;
                out.insert(h as u64, Hit { chrom_id, pos, fwd });
            }
        }
        Ok(out)
    }
}

/// Build the sidecar: one parallel scan of the nuclear primary contigs (1-22, X, Y; not chrM:
/// `fusions::is_primary_contig`), sampled k-mers appended to a
/// staging table as they stream in, then the unique ones kept.
pub fn build(args: &crate::cli::BuildReferencePositionsArgs) -> Result<()> {
    use rayon::prelude::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    let k = args.kmer_size as usize;
    if !(1..=31).contains(&k) {
        bail!("--kmer-size must be 1..=31 (got {k})");
    }
    if k.is_multiple_of(2) {
        bail!("--kmer-size must be odd so no k-mer is its own reverse complement (got {k})");
    }
    if args.sample_mod == 0 {
        bail!("--sample-mod must be >= 1");
    }
    let fai = crate::build_fusion_index::IndexedFasta::open(&args.fasta)
        .with_context(|| format!("failed to open {}", args.fasta.display()))?;
    // Nuclear primary contigs only (no chrM; `fusions::is_primary_contig`), in .fai order —
    // chrom_id is the position in this list.
    let contigs: Vec<(String, usize)> = fai
        .sequences()
        .into_iter()
        .filter(|(n, _)| crate::fusions::is_primary_contig(n))
        .collect();
    if contigs.is_empty() {
        bail!(
            "{} has no primary contigs (chr1-22, X, Y or 1-22, X, Y)",
            args.fasta.display()
        );
    }
    if contigs.len() > u16::MAX as usize {
        bail!("too many contigs for a u16 chrom_id");
    }
    // Written at a staging path beside --output and moved into place once complete, stamped and
    // closed: a failed build never leaves a partial sidecar (and a previous one survives it).
    let out = crate::out_file::OutPath::create(&args.output)?;
    let conn = Connection::open(out.path())
        .with_context(|| format!("failed to create DuckDB: {}", args.output.display()))?;
    conn.execute_batch(
        "CREATE TABLE meta (key VARCHAR, value VARCHAR);
         CREATE TABLE contigs (chrom_id USMALLINT, name VARCHAR, length UBIGINT);
         CREATE TABLE staging (kmer_hash BIGINT, chrom_id USMALLINT, pos UINTEGER, fwd BOOLEAN);",
    )?;
    {
        let mut app = conn.appender("contigs")?;
        for (i, (name, len)) in contigs.iter().enumerate() {
            app.append_row(duckdb::params![i as u16, name, *len as u64])?;
        }
        app.flush()?;
    }
    if args.threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()
            .ok();
    }
    tracing::info!(
        contigs = contigs.len(),
        bases = contigs.iter().map(|(_, l)| *l as u64).sum::<u64>(),
        sample_mod = args.sample_mod,
        "scanning primary contigs for sampled k-mer positions"
    );

    // Workers scan one contig each (longest first) and stream sampled k-mers in fixed-size
    // chunks over a bounded channel; a single consumer owns the connection and appends. Peak
    // memory is a handful of chunks in flight, not the genome.
    type Row = (u64, u16, u32, bool);
    let (tx, rx) = std::sync::mpsc::sync_channel::<Vec<Row>>(16);
    let fasta = args.fasta.clone();
    let sample_mod = args.sample_mod;
    let n_positions = AtomicU64::new(0);
    let mut order: Vec<(usize, &(String, usize))> = contigs.iter().enumerate().collect();
    order.sort_by_key(|(_, (_, len))| std::cmp::Reverse(*len));

    let consumer = std::thread::spawn(move || -> Result<(Connection, u64)> {
        let mut n_rows = 0u64;
        {
            let mut app = conn.appender("staging").context("staging appender")?;
            for chunk in rx {
                for (h, c, p, f) in &chunk {
                    app.append_row(duckdb::params![*h as i64, *c, *p, *f])?;
                }
                n_rows += chunk.len() as u64;
            }
            app.flush()?;
        }
        Ok((conn, n_rows))
    });
    let scan: Result<()> =
        order
            .par_iter()
            .with_max_len(1)
            .try_for_each(|&(id, (name, len))| -> Result<()> {
                let mut local = crate::build_fusion_index::IndexedFasta::open(&fasta)?;
                let seq = local.fetch(name, 0, len.saturating_sub(1))?;
                let mut buf: Vec<Row> = Vec::with_capacity(CHUNK_ROWS);
                for (kmer, pos, fwd) in crate::kmer::kmer_iter_stranded(&seq, k) {
                    if !sampled(kmer, sample_mod) {
                        continue;
                    }
                    buf.push((kmer, id as u16, pos as u32, fwd));
                    if buf.len() >= CHUNK_ROWS {
                        n_positions.fetch_add(buf.len() as u64, Ordering::Relaxed);
                        tx.send(std::mem::replace(&mut buf, Vec::with_capacity(CHUNK_ROWS)))
                            .map_err(|_| anyhow::anyhow!("consumer thread stopped"))?;
                    }
                }
                if !buf.is_empty() {
                    n_positions.fetch_add(buf.len() as u64, Ordering::Relaxed);
                    tx.send(buf)
                        .map_err(|_| anyhow::anyhow!("consumer thread stopped"))?;
                }
                tracing::info!(contig = %name, "scanned");
                Ok(())
            });
    drop(tx);
    let (conn, n_rows) = consumer
        .join()
        .map_err(|_| anyhow::anyhow!("consumer thread panicked"))??;
    scan?;
    tracing::info!(sampled_positions = n_rows, "reducing to unique k-mers...");

    // Keep k-mers seen exactly once. any_value is exact here: a single row per group.
    conn.execute_batch(
        "CREATE TABLE positions AS
           SELECT kmer_hash, any_value(chrom_id) AS chrom_id, any_value(pos) AS pos,
                  any_value(fwd) AS fwd
           FROM staging GROUP BY kmer_hash HAVING count(*) = 1
           ORDER BY kmer_hash;
         DROP TABLE staging;",
    )?;
    let n_unique: u64 = conn.query_row("SELECT count(*) FROM positions", [], |r| r.get(0))?;
    let put = |key: &str, v: String| -> Result<()> {
        conn.execute(
            "INSERT INTO meta (key, value) VALUES (?, ?)",
            duckdb::params![key, v],
        )?;
        Ok(())
    };
    put("format", "reference_positions".into())?;
    put("format_version", FORMAT_VERSION.to_string())?;
    put("kmer_size", args.kmer_size.to_string())?;
    put("sample_mod", args.sample_mod.to_string())?;
    put("n_sampled", n_rows.to_string())?;
    put("n_unique", n_unique.to_string())?;
    put("contigs", "primary".into())?;
    put("kintsugi_version", env!("CARGO_PKG_VERSION").into())?;
    put(
        "source_fasta",
        args.fasta
            .file_name()
            .unwrap_or_default()
            .to_string_lossy()
            .into(),
    )?;
    if let Ok(md) = std::fs::metadata(&args.fasta) {
        put("source_fasta_bytes", md.len().to_string())?;
    }
    // The build fingerprint: the FASTA's full contig list (the `contigs` table above keeps only
    // the primary ones, for chrom_id) and the parameters that shape the sidecar.
    {
        use crate::artifact_identity as ai;
        let assembly = ai::Assembly::from_fasta(&args.fasta)?;
        let params = ai::params([
            ("kmer_size", args.kmer_size.to_string()),
            ("sample_mod", args.sample_mod.to_string()),
            ("contigs", "primary".to_string()),
            ("out_n_unique", n_unique.to_string()),
        ]);
        let fp = ai::stamp(&conn, ai::KIND_REFERENCE_POSITIONS, &assembly, &params)?;
        tracing::info!(fingerprint = %fp, assembly = %assembly.describe(), "build fingerprint stamped");
    }
    conn.execute_batch("CHECKPOINT;")?;
    conn.close()
        .map_err(|(_, e)| e)
        .with_context(|| format!("failed to close {}", args.output.display()))?;
    out.commit()?;
    tracing::info!(
        output = %args.output.display(),
        sampled_positions = n_rows,
        unique_kmers = n_unique,
        "reference k-mer positions written"
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kmer::kmer_iter_stranded;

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

    fn revcomp(s: &[u8]) -> Vec<u8> {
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

    /// Write a FASTA + .fai for the given (name, seq) pairs, one sequence per line.
    fn write_fasta(dir: &Path, seqs: &[(&str, &[u8])]) -> std::path::PathBuf {
        let fa = dir.join("ref.fa");
        let mut text = Vec::new();
        let mut fai = String::new();
        for (name, seq) in seqs {
            let header = format!(">{name}\n");
            let offset = text.len() + header.len();
            text.extend_from_slice(header.as_bytes());
            text.extend_from_slice(seq);
            text.push(b'\n');
            fai.push_str(&format!(
                "{name}\t{}\t{offset}\t{}\t{}\n",
                seq.len(),
                seq.len(),
                seq.len() + 1
            ));
        }
        std::fs::write(&fa, text).unwrap();
        std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
        fa
    }

    fn build_to(dir: &Path, fa: &Path, k: u8, sample_mod: u32) -> std::path::PathBuf {
        let out = dir.join("pos.duckdb");
        build(&crate::cli::BuildReferencePositionsArgs {
            fasta: fa.to_path_buf(),
            output: out.clone(),
            kmer_size: k,
            sample_mod,
            threads: 1,
        })
        .unwrap();
        out
    }

    /// A free `meta` row the loader reads (`kmer_size`, `sample_mod`) must equal the fingerprinted
    /// build parameter of the same name (audit 7 C7-080): an edited row used to pass the identity
    /// check, which covers `build_params` but not these rows, and change every placement.
    #[test]
    fn an_edited_meta_row_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let fa = write_fasta(dir.path(), &[("chr1", &dna(7, 4_000))]);
        for (key, val, k) in [("sample_mod", "8", 23u8), ("kmer_size", "21", 21u8)] {
            let out = build_to(dir.path(), &fa, 23, 4);
            {
                let c = Connection::open(&out).unwrap();
                c.execute("UPDATE meta SET value = ? WHERE key = ?", [val, key])
                    .unwrap();
            }
            let Err(e) = ReferencePositions::open(&out, k) else {
                panic!("an edited {key} row must be refused");
            };
            let e = e.to_string();
            assert!(e.contains(key) && e.contains("fingerprinted"), "{key}: {e}");
            std::fs::remove_file(&out).unwrap();
        }
    }

    #[test]
    fn stranded_iterator_agrees_with_canonical_and_reports_strand() {
        let s = dna(1, 200);
        let rc = revcomp(&s);
        let a: Vec<(u64, usize)> = crate::kmer::kmer_iter(&s, 23).collect();
        let b: Vec<(u64, usize, bool)> = kmer_iter_stranded(&s, 23).collect();
        assert_eq!(a.len(), b.len());
        for ((k1, p1), (k2, p2, _)) in a.iter().zip(&b) {
            assert_eq!((k1, p1), (k2, p2));
        }
        // The same k-mer read on the other strand flips the flag.
        let n = s.len() - 23 + 1;
        let brc: Vec<(u64, usize, bool)> = kmer_iter_stranded(&rc, 23).collect();
        for (i, (k, _, f)) in b.iter().enumerate() {
            let (k2, _, f2) = brc[n - 1 - i];
            assert_eq!(*k, k2);
            assert_ne!(*f, f2, "strand flag must flip on the reverse complement");
        }
    }

    #[test]
    fn unique_kmers_are_placed_and_repeated_ones_are_not() {
        let dir = tempfile::TempDir::new().unwrap();
        let uniq = dna(7, 300);
        let rep = dna(8, 60); // planted twice: once on chr1, once reverse-complemented on chr2
        let chr1: Vec<u8> = [uniq.as_slice(), rep.as_slice(), dna(9, 100).as_slice()].concat();
        let chr2: Vec<u8> = [dna(10, 80).as_slice(), revcomp(&rep).as_slice()].concat();
        let fa = write_fasta(
            dir.path(),
            &[("chr1", &chr1), ("chr2", &chr2), ("chrM", &dna(11, 100))],
        );
        let out = build_to(dir.path(), &fa, 23, 1);
        let rp = ReferencePositions::open(&out, 23).unwrap();
        assert_eq!(rp.contig_name(0), Some("chr1"));
        assert_eq!(rp.contig_name(1), Some("chr2"));
        assert_eq!(rp.contig_name(2), None, "chrM is not a primary contig");
        // Every k-mer of the unique block places to chr1 at its offset, forward.
        let hashes: Vec<u64> = crate::kmer::kmer_iter(&uniq, 23).map(|(h, _)| h).collect();
        let hits = rp.lookup(&hashes).unwrap();
        for (h, off, fwd) in kmer_iter_stranded(&uniq, 23) {
            let hit = hits.get(&h).expect("unique k-mer placed");
            assert_eq!((hit.chrom_id, hit.pos as usize, hit.fwd), (0, off, fwd));
        }
        // The repeated block places nowhere — neither copy.
        let rh: Vec<u64> = crate::kmer::kmer_iter(&rep, 23).map(|(h, _)| h).collect();
        assert!(
            rp.lookup(&rh).unwrap().is_empty(),
            "a k-mer seen twice is not unique"
        );
        // Strand: the reverse complement of a chr1 k-mer looks up to the SAME hit — the
        // position and its fwd flag are properties of the reference, not of the query's
        // orientation — and the query's own flag is the opposite of the reference's.
        let (_, _, f_ref) = kmer_iter_stranded(&uniq[10..33], 23).next().unwrap();
        let q = revcomp(&uniq[10..33]);
        let (h, _, f_q) = kmer_iter_stranded(&q, 23).next().unwrap();
        assert_eq!(f_q, !f_ref, "the query spells it on the other strand");
        assert_eq!(hits[&h].pos, 10);
        assert_eq!(
            hits[&h].fwd, f_ref,
            "the hit carries the reference's strand, not the query's"
        );
    }

    #[test]
    fn sampling_is_applied_identically_at_build_and_query() {
        let dir = tempfile::TempDir::new().unwrap();
        let s = dna(21, 2000);
        let fa = write_fasta(dir.path(), &[("chr1", &s)]);
        let out = build_to(dir.path(), &fa, 23, 4);
        let rp = ReferencePositions::open(&out, 23).unwrap();
        assert_eq!(rp.sample_mod, 4);
        let all: Vec<u64> = crate::kmer::kmer_iter(&s, 23).map(|(h, _)| h).collect();
        let hits = rp.lookup(&all).unwrap();
        let expect: usize = all.iter().filter(|&&h| sampled(h, 4)).count();
        assert_eq!(hits.len(), expect, "exactly the sampled k-mers are stored");
        assert!(expect > 300 && expect < 700, "roughly a quarter: {expect}");
        for h in &all {
            assert_eq!(hits.contains_key(h), sampled(*h, 4));
        }
    }

    #[test]
    fn wrong_k_and_wrong_file_are_refused() {
        let dir = tempfile::TempDir::new().unwrap();
        let fa = write_fasta(dir.path(), &[("chr1", &dna(3, 500))]);
        let out = build_to(dir.path(), &fa, 23, 1);
        let e = ReferencePositions::open(&out, 21).unwrap_err().to_string();
        assert!(e.contains("k=23") && e.contains("k=21"), "{e}");
        let e = ReferencePositions::open(&dir.path().join("missing.duckdb"), 23)
            .unwrap_err()
            .to_string();
        assert!(e.contains("no reference positions file"), "{e}");
    }

    /// The builder refuses a genome with no nuclear primary contig: a sidecar of nothing would
    /// let the named-tail certificate scan nothing (audit 7 D4-2 keeps this pinned).
    #[test]
    fn a_genome_without_primary_contigs_is_refused_at_build() {
        let dir = tempfile::TempDir::new().unwrap();
        let fa = write_fasta(
            dir.path(),
            &[("scaffold_1", &dna(3, 500)), ("chrM", &dna(4, 200))],
        );
        let e = build(&crate::cli::BuildReferencePositionsArgs {
            fasta: fa,
            output: dir.path().join("x.duckdb"),
            kmer_size: 23,
            sample_mod: 1,
            threads: 1,
        })
        .unwrap_err()
        .to_string();
        assert!(e.contains("has no primary contigs"), "{e}");
        assert!(!dir.path().join("x.duckdb").exists());
    }

    /// Audit 7 D4-2: a sidecar whose `contigs` table is empty places nothing and names no contig
    /// a certificate could scan; it is refused at open (it used to load, logging `contigs=none`).
    #[test]
    fn a_sidecar_with_no_contigs_is_refused_at_open() {
        let dir = tempfile::TempDir::new().unwrap();
        let fa = write_fasta(dir.path(), &[("chr1", &dna(3, 500))]);
        let out = build_to(dir.path(), &fa, 23, 1);
        {
            let conn = Connection::open(&out).unwrap();
            conn.execute("DELETE FROM contigs", []).unwrap();
        }
        let Err(e) = ReferencePositions::open(&out, 23) else {
            panic!("an empty contigs table must be refused");
        };
        let e = e.to_string();
        assert!(e.contains("no contigs"), "{e}");
    }

    #[test]
    fn even_k_is_refused() {
        let dir = tempfile::TempDir::new().unwrap();
        let fa = write_fasta(dir.path(), &[("chr1", &dna(3, 500))]);
        let e = build(&crate::cli::BuildReferencePositionsArgs {
            fasta: fa,
            output: dir.path().join("x.duckdb"),
            kmer_size: 22,
            sample_mod: 1,
            threads: 1,
        })
        .unwrap_err()
        .to_string();
        assert!(e.contains("odd"), "{e}");
    }
}
