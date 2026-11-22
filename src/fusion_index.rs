//! The fusion k-mer index layer: `FusionIndex` (the in-memory k-mer -> gene map plus per-gene
//! metadata) and `load_index`, which builds one from the on-disk DuckDB index produced by
//! `kintsugi build-fusion-index`. Split out of `fusions.rs` (the productionization audit's item 4)
//! purely as code movement — every symbol here keeps its prior behavior verbatim.

use std::collections::{HashMap, HashSet};
use std::collections::hash_map::RandomState;
use std::hash::{BuildHasher, BuildHasherDefault, Hasher};
use std::path::Path;

use anyhow::{Context, Result};
use duckdb::Connection;
use tracing::info;

/// Hasher for keys that are already canonical 2-bit k-mer values: one multiply and an xor-shift.
#[derive(Default, Clone, Copy)]
pub struct KmerHasher(u64);

impl Hasher for KmerHasher {
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 ^ u64::from(b)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        }
    }
    fn write_u64(&mut self, x: u64) {
        let m = (self.0 ^ x).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        self.0 = m ^ (m >> 32);
    }
    fn finish(&self) -> u64 {
        self.0
    }
}

pub type KmerBuild = BuildHasherDefault<KmerHasher>;

/// `S` is the tables' hasher: the production index uses `KmerBuild`, and `RandomState` (std's
/// default) lets a table built with `HashMap::new()` be used as is.
pub(crate) struct FusionIndex<S = RandomState> {
    pub(crate) kmer_to_gene: HashMap<u64, u32, S>,
    pub(crate) gene_names: Vec<String>,
    pub(crate) gene_chroms: Vec<String>,
    /// Per-gene transcription strand ('+'/'-'/'.'); all '.' when `has_strand` is false.
    pub(crate) gene_strands: Vec<char>,
    /// Per-gene 0-based half-open transcript body bounds (0 when `has_strand` is false).
    pub(crate) gene_tx_start: Vec<i64>,
    pub(crate) gene_tx_end: Vec<i64>,
    /// True when the index carries strand + tx coords (meta `gene_strand=1`), enabling
    /// biological 5'->3' fusion-partner ordering. Legacy indexes are false → the scanner
    /// falls back to gene-index-order labels.
    pub(crate) has_strand: bool,
    /// Genome-unique (genome_copies==1) k-mer hashes, populated only when the unique-anchor
    /// filter is active (`--min-unique-anchor-reads > 0`) and the index carries copy counts.
    /// Used to tell a genuine "this read is from gene X" anchor from a multi-copy repeat hit.
    /// `None` when the filter is disabled, so the default hot path is unchanged.
    pub(crate) unique_kmers: Option<HashSet<u64, S>>,
    /// Per-gene count of genome-unique k-mers (parallel to `gene_names`); used to pick the
    /// higher-uniqueness partner of a pair as the side that must be unique-anchored. Populated
    /// alongside `unique_kmers`.
    pub(crate) gene_unique_total: Option<Vec<u32>>,
    /// The index's k-mers that occur more than once in the genome (`genome_copies > 1`): only a
    /// gene exempted from the genome-uniqueness filter (`--panel-unique-genes`) has any in an
    /// index built at `--max-genome-copies 1`, so the set is small. Read for the
    /// `panel_unique_arm` disclosure ([`crate::fusion_junctions::panel_unique_arms`]); `None` when
    /// the index records no copy counts (built without `--check-genome-uniqueness`).
    pub(crate) multi_copy_kmers: Option<HashSet<u64, S>>,
}

/// Read a value from the index `meta` table by key.
///
/// Returns `None` if the `meta` table does not exist or the key is absent. The identity keys
/// are required by `check_index_identity`; optional keys (e.g. `gene_strand`) default.
fn index_meta_value(conn: &Connection, key: &str) -> Result<Option<String>> {
    let has_meta: bool = conn
        .query_row(
            "SELECT count(*) FROM sqlite_master WHERE type='table' AND name='meta'",
            [],
            |r| r.get::<_, i64>(0),
        )
        .or_else(|_| {
            conn.query_row(
                "SELECT count(*) FROM duckdb_tables() WHERE table_name='meta'",
                [],
                |r| r.get::<_, i64>(0),
            )
        })
        .map(|n| n > 0)
        .unwrap_or(false);
    if !has_meta {
        return Ok(None);
    }
    Ok(conn
        .query_row(
            "SELECT value FROM meta WHERE key=?",
            duckdb::params![key],
            |r| r.get(0),
        )
        .ok())
}

fn index_kmer_size(conn: &Connection) -> Result<Option<usize>> {
    match index_meta_value(conn, "kmer_size")? {
        Some(s) => Ok(Some(s.parse::<usize>().with_context(|| {
            format!("index meta kmer_size is not an integer: {s:?}")
        })?)),
        None => Ok(None),
    }
}

/// The version of the tool that BUILT this index. The meta key was `geac_version` before
/// the caller was extracted into kintsugi and is `kintsugi_version` since; artifacts
/// built by either tool keep loading, and the new key wins if both are present.
fn index_tool_version(conn: &Connection) -> Result<Option<String>> {
    Ok(match index_meta_value(conn, "kintsugi_version")? {
        Some(v) => Some(v),
        None => index_meta_value(conn, "geac_version")?,
    })
}

/// Open the fusion index at `index_path` READ-ONLY. The index is an input: no command writes to it.
/// *Change after v0.1.27 (audit 7 C7-084):* `fusions` and the diagnostic commands opened it
/// read-write, so a read-only index (a locked, shared copy) was refused, a mistyped `--index`
/// created an empty DuckDB file before being refused for having no `meta` table, and two runs on one
/// index conflicted on DuckDB's write lock. A path that names no file is refused here, by name.
pub(crate) fn open_index_read_only(index_path: &Path) -> Result<Connection> {
    if !index_path.is_file() {
        anyhow::bail!(
            "fusion index not found: {} (build one with `kintsugi build-fusion-index`)",
            index_path.display()
        );
    }
    let config = duckdb::Config::default().access_mode(duckdb::AccessMode::ReadOnly)?;
    Connection::open_with_flags(index_path, config)
        .with_context(|| format!("failed to open fusion index: {}", index_path.display()))
}

/// Refuse an index not built at `k`, or one that records no k at all. An index queried at the
/// wrong k answers confidently and wrongly: nearly every k-mer misses and the few that hit are
/// chance. `k_from` names where the command's k came from — a flag such as `--kmer-size`, or a
/// phrase such as "the k-mer's length" — for the message. Every command that opens a fusion
/// index runs this check; `fusions` runs it as part of [`check_index_identity`].
pub(crate) fn check_index_kmer_size(conn: &Connection, k: usize, k_from: &str) -> Result<()> {
    let Some(index_k) = index_kmer_size(conn)? else {
        anyhow::bail!(
            "the fusion index has no `kmer_size` in a `meta` table, so its k-mer size cannot be \
             checked against {k_from} {k}; rebuild it with `kintsugi build-fusion-index`"
        );
    };
    if index_k != k {
        let remedy = if k_from.starts_with("--") {
            format!("pass {k_from} {index_k} or rebuild the index with k={k}")
        } else {
            format!("use a {index_k}-base k-mer, or an index built with k={k}")
        };
        anyhow::bail!("{k_from} {k} does not match the index (built with k={index_k}); {remedy}");
    }
    Ok(())
}

/// Open the fusion index at `index_path` and refuse it unless it was built at `k`
/// ([`check_index_kmer_size`]). For the diagnostic commands, which read the index directly.
pub(crate) fn open_index_at_k(index_path: &Path, k: usize, k_from: &str) -> Result<Connection> {
    let conn = open_index_read_only(index_path)?;
    check_index_kmer_size(&conn, k, k_from)
        .with_context(|| format!("fusion index {}", index_path.display()))?;
    Ok(conn)
}

/// Refuse an index whose identity cannot be checked. The k-mer size is ALWAYS required and must
/// match: an index queried at the wrong k answers confidently and wrongly. The building tool's
/// version is required too, and must match unless `--skip-version-check`, which bypasses the
/// version gate only (with a warning), never the k check. An index with no `meta` table, or
/// without these keys, used to skip both checks silently.
///
/// The building binary's commit (`builder_commit`, `builder_dirty`) is disclosed here and in the
/// run's provenance, never gated: refusing an index built by another commit of the same version
/// would refuse every index built before the commit at hand, and the fingerprint, not the
/// commit, is what names the index's build configuration (`artifact_identity`).
fn check_index_identity(conn: &Connection, k: usize, skip_version_check: bool) -> Result<()> {
    check_index_kmer_size(conn, k, "--kmer-size")?;
    let built_commit = index_meta_value(conn, "builder_commit")?;
    let built_dirty = index_meta_value(conn, "builder_dirty")?;
    tracing::info!(
        index_builder_commit = built_commit.as_deref().unwrap_or("unrecorded"),
        index_builder_dirty = built_dirty.as_deref().unwrap_or("unrecorded"),
        running_commit = crate::fusion_report::BUILD_COMMIT,
        running_dirty = crate::fusion_report::BUILD_DIRTY,
        same_commit = built_commit.as_deref() == Some(crate::fusion_report::BUILD_COMMIT),
        "fusion index build commit (disclosed in provenance; not checked)"
    );
    let running = env!("CARGO_PKG_VERSION");
    let msg = match index_tool_version(conn)? {
        Some(v) if v == running => return Ok(()),
        Some(v) => format!(
            "fusion index was built by v{v} but this binary is v{running}; \
             rebuild the index with the current version or pass --skip-version-check to run anyway"
        ),
        None => format!(
            "the fusion index records no building version (`kintsugi_version` in its `meta` \
             table), so it cannot be checked against this binary (v{running}); rebuild the index \
             with the current version or pass --skip-version-check to run anyway"
        ),
    };
    if skip_version_check {
        tracing::warn!("{msg}");
        Ok(())
    } else {
        anyhow::bail!("{msg}")
    }
}

/// Return true if the `kmers` table has a `genome_copies` column.
fn kmers_has_copies_column(conn: &Connection) -> Result<bool> {
    let mut stmt = conn.prepare("PRAGMA table_info('kmers')")?;
    let mut rows = stmt.query([])?;
    while let Some(row) = rows.next()? {
        // PRAGMA table_info columns: cid, name, type, notnull, dflt_value, pk
        let name: String = row.get(1)?;
        if name == "genome_copies" {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `load_index_with` for std's default hasher, the form the unit tests call.
#[cfg(test)]
#[allow(dead_code)]
pub(crate) fn load_index(
    index_path: &Path,
    k: usize,
    max_kmer_copies: Option<u32>,
    track_unique: bool,
    unique_explicit: bool,
    skip_version_check: bool,
) -> Result<FusionIndex> {
    load_index_with(
        index_path,
        k,
        max_kmer_copies,
        track_unique,
        unique_explicit,
        skip_version_check,
    )
}

pub(crate) fn load_index_with<S: BuildHasher + Default>(
    index_path: &Path,
    k: usize,
    max_kmer_copies: Option<u32>,
    track_unique: bool,
    // True when uniqueness data was requested EXPLICITLY (--max-kmer-copies /
    // --min-unique-anchor-reads / --emit-unique-anchor) rather than merely implied by the
    // default rescue tiers. Explicit requests hard-error on an index that cannot serve them;
    // implied ones degrade with a warning.
    unique_explicit: bool,
    skip_version_check: bool,
) -> Result<FusionIndex<S>> {
    let conn = open_index_read_only(index_path)?;

    check_index_identity(&conn, k, skip_version_check)?;

    // Indexes built with strand support carry a `gene_strand=1` meta flag and the
    // extra genes-table columns. Legacy indexes lack both — load chrom/name only and
    // leave strand unknown so the scanner falls back to gene-index-order labels.
    let has_strand = index_meta_value(&conn, "gene_strand")?.as_deref() == Some("1");
    let mut gene_names: Vec<String> = Vec::new();
    let mut gene_chroms: Vec<String> = Vec::new();
    let mut gene_strands: Vec<char> = Vec::new();
    let mut gene_tx_start: Vec<i64> = Vec::new();
    let mut gene_tx_end: Vec<i64> = Vec::new();

    if has_strand {
        let mut stmt = conn.prepare(
            "SELECT gene_index, gene_name, chrom, strand, tx_start, tx_end \
             FROM genes ORDER BY gene_index",
        )?;
        let mut rows = stmt.query([])?;
        while let Some(row) = rows.next()? {
            let idx: u32 = row.get(0)?;
            anyhow::ensure!(
                idx as usize == gene_names.len(),
                "genes table in {} is not densely 0-based (expected gene_index {}, got {}); \
                 rebuild the fusion index",
                index_path.display(),
                gene_names.len(),
                idx
            );
            gene_names.push(row.get(1)?);
            gene_chroms.push(row.get(2)?);
            let s: String = row.get(3)?;
            gene_strands.push(s.chars().next().unwrap_or('.'));
            gene_tx_start.push(row.get::<_, u64>(4)? as i64);
            gene_tx_end.push(row.get::<_, u64>(5)? as i64);
        }
    } else {
        let mut stmt =
            conn.prepare("SELECT gene_index, gene_name, chrom FROM genes ORDER BY gene_index")?;
        let mut rows = stmt.query([])?;
        while let Some(row) = rows.next()? {
            let idx: u32 = row.get(0)?;
            anyhow::ensure!(
                idx as usize == gene_names.len(),
                "genes table in {} is not densely 0-based (expected gene_index {}, got {}); \
                 rebuild the fusion index",
                index_path.display(),
                gene_names.len(),
                idx
            );
            gene_names.push(row.get(1)?);
            gene_chroms.push(row.get(2)?);
            gene_strands.push('.');
            gene_tx_start.push(0);
            gene_tx_end.push(0);
        }
    }
    info!(
        n_genes = gene_names.len(),
        has_strand, "loaded genes from index"
    );
    if !has_strand {
        // A legacy index (built before gene_strand was recorded) leaves the junction
        // contigs' sense undecidable (`fusions::orientation`), so `partner_order` is `index`
        // on every sample. That silently reads downstream as "orientation is broken"
        // rather than "the index predates orientation support" — call it out once.
        tracing::warn!(
            "fusion index has no gene strand (gene_strand meta absent); 5'->3' \
             orientation is disabled and every partner_order will be `index`, and breakend \
             chaining and naming refuse it (they need gene spans) — rebuild the index with a \
             current kintsugi"
        );
    }

    // The k-mer table dominates memory on large indexes (tens-to-hundreds of
    // millions of entries). Reserve up front from the row count so the map is
    // allocated once instead of repeatedly doubling — each doubling holds the old
    // and new buffers simultaneously, briefly spiking peak RSS to ~1.7x the final
    // size, which is enough to OOM a job that otherwise fits.
    let n_total: i64 = conn.query_row("SELECT count(*) FROM kmers", [], |r| r.get(0))?;

    // Read genome_copies when either a copy filter (--max-kmer-copies) or the
    // unique-anchor filter (--min-unique-anchor-reads) is active. Both need per-k-mer
    // copy counts; without one of them the default path stays identical (and compatible
    // with indexes built before the column existed).
    // The genome-unique-anchor rescue tiers are ON by default, so a missing/empty
    // `genome_copies` column must NOT be fatal — otherwise every index built without
    // --check-genome-uniqueness (including older ones) would stop working out of the box.
    // Hard-error only when uniqueness was asked for EXPLICITLY (--max-kmer-copies /
    // --min-unique-anchor-reads / --emit-unique-anchor): the user requested something the
    // index cannot provide. When it was merely implied by the defaults, warn loudly and
    // degrade — the uniqueness-gated tiers simply do not fire.
    let mut track_unique = track_unique;
    let mut max_kmer_copies = max_kmer_copies;
    if max_kmer_copies.is_some() || track_unique {
        let usable = kmers_has_copies_column(&conn)? && {
            // Column present but all-NULL (the genome pass never ran) is equally unusable;
            // check before loading the whole kmers table into RAM.
            let n_with_copies: i64 =
                conn.query_row("SELECT count(genome_copies) FROM kmers", [], |r| r.get(0))?;
            n_total == 0 || n_with_copies > 0
        };
        if !usable {
            anyhow::ensure!(
                !unique_explicit,
                "this run explicitly needs per-k-mer genome copy counts \
                 (--max-kmer-copies / --min-unique-anchor-reads / --emit-unique-anchor), \
                 but the index at {} has no usable genome_copies; rebuild it with \
                 --check-genome-uniqueness or drop those flags",
                index_path.display()
            );
            tracing::warn!(
                "index has no usable genome_copies column — the genome-unique-anchor rescue \
                 tiers (--asym-anchor-reads / --dominant-junction-reads) are DISABLED for \
                 this run, so borderline single-anchor calls will be tagged chimera instead \
                 of rescued. Rebuild the index with --check-genome-uniqueness to enable them."
            );
            track_unique = false;
            max_kmer_copies = None;
        }
    }
    // Recomputed AFTER any degradation above, so a downgraded run takes the cheaper
    // no-copies load path instead of querying a column it cannot use.
    let need_copies = max_kmer_copies.is_some() || track_unique;

    let mut kmer_to_gene: HashMap<u64, u32, S> = HashMap::default();
    // Genome-unique k-mer set + per-gene unique totals, built only for the unique-anchor
    // filter. `unique_kmers` lets a per-read scan tell a genuine anchor from a repeat hit;
    // `gene_unique_total` picks the higher-uniqueness partner of a pair.
    let mut unique_kmers: Option<HashSet<u64, S>> = track_unique.then(HashSet::default);
    let mut gene_unique_total: Option<Vec<u32>> =
        track_unique.then(|| vec![0u32; gene_names.len()]);

    if need_copies {
        // Apply the optional copy filter at load time and store only k-mers that pass.
        // Excluded k-mers (copies > max, or NULL/unknown) never enter the map. When the
        // unique-anchor filter is on, also record which kept k-mers are genome-unique.
        let mut stmt = conn.prepare("SELECT kmer_hash, gene_index, genome_copies FROM kmers")?;
        let mut rows = stmt.query([])?;
        let mut n_excluded: u64 = 0;
        while let Some(row) = rows.next()? {
            let kmer_i64: i64 = row.get(0)?;
            let gene_idx: u32 = row.get(1)?;
            anyhow::ensure!(
                (gene_idx as usize) < gene_names.len(),
                "kmers.gene_index {} out of range ({} genes) in {} — corrupt index or built by \
                 a different tool",
                gene_idx,
                gene_names.len(),
                index_path.display()
            );
            let copies: Option<i32> = row.get(2)?;
            // Keep the k-mer unless a max-copies filter excludes it (copies above the
            // ceiling, or copy count unknown when a ceiling is set).
            let keep = match (max_kmer_copies, copies) {
                (Some(max), Some(c)) => c >= 0 && (c as u32) <= max,
                (Some(_), None) => false,
                (None, _) => true,
            };
            if !keep {
                n_excluded += 1;
                continue;
            }
            let kmer = kmer_i64 as u64;
            kmer_to_gene.insert(kmer, gene_idx);
            if track_unique && copies == Some(1) {
                unique_kmers.as_mut().unwrap().insert(kmer);
                if let Some(v) = gene_unique_total.as_mut() {
                    if let Some(slot) = v.get_mut(gene_idx as usize) {
                        *slot += 1;
                    }
                }
            }
        }
        if n_excluded > 0 {
            info!(
                n_excluded,
                ?max_kmer_copies,
                "k-mers excluded by the genome-copy filter (too common or copy count unknown)"
            );
        }
    } else {
        kmer_to_gene.reserve(n_total.max(0) as usize);
        let mut stmt = conn.prepare("SELECT kmer_hash, gene_index FROM kmers")?;
        let mut rows = stmt.query([])?;
        while let Some(row) = rows.next()? {
            let kmer_i64: i64 = row.get(0)?;
            let gene_idx: u32 = row.get(1)?;
            anyhow::ensure!(
                (gene_idx as usize) < gene_names.len(),
                "kmers.gene_index {} out of range ({} genes) in {} — corrupt index or built by \
                 a different tool",
                gene_idx,
                gene_names.len(),
                index_path.display()
            );
            kmer_to_gene.insert(kmer_i64 as u64, gene_idx);
        }
    }
    // Loaded whatever the run's flags: a small query, and the disclosure it feeds is not optional.
    let multi_copy_kmers: Option<HashSet<u64, S>> = if kmers_has_copies_column(&conn)? && {
        let n_with_copies: i64 =
            conn.query_row("SELECT count(genome_copies) FROM kmers", [], |r| r.get(0))?;
        n_total == 0 || n_with_copies > 0
    } {
        let mut stmt = conn.prepare("SELECT kmer_hash FROM kmers WHERE genome_copies > 1")?;
        let mut rows = stmt.query([])?;
        let mut set = HashSet::default();
        while let Some(row) = rows.next()? {
            let h: i64 = row.get(0)?;
            set.insert(h as u64);
        }
        Some(set)
    } else {
        None
    };
    if let Some(uk) = unique_kmers.as_ref() {
        info!(
            n_kmers = kmer_to_gene.len(),
            n_unique_kmers = uk.len(),
            "loaded k-mer index (unique-anchor tracking on)"
        );
    } else {
        info!(n_kmers = kmer_to_gene.len(), "loaded k-mer index");
    }

    Ok(FusionIndex {
        kmer_to_gene,
        gene_names,
        gene_chroms,
        gene_strands,
        gene_tx_start,
        gene_tx_end,
        has_strand,
        unique_kmers,
        gene_unique_total,
        multi_copy_kmers,
    })
}

/// Decode a canonical 2-bit-packed k-mer hash back to its ACGT sequence (the forward encoding
/// that produced it — see `fusions::assign_gene`/`kmer::kmer_iter`). Used by the kmer-hits TSV
/// (`--kmer-hits-output`) to render each hit's k-mer as text.
pub(crate) fn decode_kmer(hash: u64, k: usize) -> String {
    const BASES: [u8; 4] = *b"ACGT";
    (0..k)
        .rev()
        .map(|i| BASES[((hash >> (2 * i)) & 3) as usize] as char)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decode_kmer_roundtrips_known_values() {
        assert_eq!(decode_kmer(0, 4), "AAAA");
        assert_eq!(decode_kmer(255, 4), "TTTT");
        // Forward encoding of ACGT (A=0,C=1,G=2,T=3) = 0b00_01_10_11 = 27.
        assert_eq!(decode_kmer(27, 4), "ACGT");
    }

    /// The tool-version key was renamed at extraction. BOTH spellings must be read:
    /// an index built before the rename carries `geac_version`, a current one carries
    /// `kintsugi_version`, and the new key wins when both exist (a rebuilt index that
    /// inherited the old row must report the tool that built it).
    #[test]
    fn tool_version_reads_both_key_spellings() {
        let mk = |rows: &str| {
            let conn = Connection::open_in_memory().unwrap();
            conn.execute_batch(&format!(
                "CREATE TABLE meta (key TEXT, value TEXT); INSERT INTO meta VALUES {rows};"
            ))
            .unwrap();
            index_tool_version(&conn).unwrap()
        };
        assert_eq!(mk("('geac_version','0.5.17')"), Some("0.5.17".to_string()));
        assert_eq!(
            mk("('kintsugi_version','0.1.4')"),
            Some("0.1.4".to_string())
        );
        assert_eq!(
            mk("('geac_version','0.5.17'),('kintsugi_version','0.1.4')"),
            Some("0.1.4".to_string())
        );
        assert_eq!(mk("('kmer_size','23')"), None);
    }

    /// An index whose k or version cannot be read is refused; `--skip-version-check` bypasses
    /// the version gate only, never the k check.
    #[test]
    fn index_identity_is_required() {
        let v = env!("CARGO_PKG_VERSION");
        let conn_with = |sql: &str| {
            let c = Connection::open_in_memory().unwrap();
            c.execute_batch(sql).unwrap();
            c
        };
        let meta = |rows: &str| {
            conn_with(&format!(
                "CREATE TABLE meta (key TEXT, value TEXT); INSERT INTO meta VALUES {rows};"
            ))
        };
        let good = format!("('kmer_size','23'),('kintsugi_version','{v}')");
        assert!(check_index_identity(&meta(&good), 23, false).is_ok());
        // No meta table at all: refused, whatever the skip flag says.
        let bare = conn_with("CREATE TABLE kmers (kmer_hash UBIGINT);");
        for skip in [false, true] {
            let e = check_index_identity(&bare, 23, skip)
                .unwrap_err()
                .to_string();
            assert!(e.contains("kmer_size"), "{e}");
        }
        // No k: refused even with the skip flag.
        let no_k = meta(&format!("('kintsugi_version','{v}')"));
        assert!(check_index_identity(&no_k, 23, true).is_err());
        // Wrong k: refused even with the skip flag.
        assert!(check_index_identity(&meta(&good), 21, true).is_err());
        // No version: refused, unless skipped.
        let no_v = meta("('kmer_size','23')");
        assert!(check_index_identity(&no_v, 23, false).is_err());
        assert!(check_index_identity(&no_v, 23, true).is_ok());
        // Other version: refused, unless skipped.
        let old = meta("('kmer_size','23'),('kintsugi_version','0.0.1')");
        assert!(check_index_identity(&old, 23, false).is_err());
        assert!(check_index_identity(&old, 23, true).is_ok());
    }
}
