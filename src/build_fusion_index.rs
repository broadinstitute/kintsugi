use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use duckdb::Connection;
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use tracing::info;

use crate::cli::BuildFusionIndexArgs;
use crate::kmer::kmer_iter;

// ─── Edit-distance helpers ────────────────────────────────────────────────────

/// Compute the reverse complement of a 2-bit encoded k-mer.
///
/// Encoding matches `kmer_iter`: A=0 C=1 G=2 T=3, most-significant 2 bits are
/// the leftmost base. Complement flips bits 1 and 0 independently: A↔T (0↔3),
/// C↔G (1↔2), which is `3 ^ base`. Reversing is done by popping bases from the
/// LSB and pushing them onto the MSB of `rc`.
pub(crate) fn reverse_complement(kmer: u64, klen: usize) -> u64 {
    let mut rc = 0u64;
    let mut tmp = kmer;
    for _ in 0..klen {
        rc = (rc << 2) | (3 ^ (tmp & 3));
        tmp >>= 2;
    }
    rc & ((1u64 << (2 * klen)) - 1)
}

/// Call `f` with the canonical form of every k-mer exactly one substitution away from `kmer`.
///
/// Gives the same set of canonical neighbours as substituting on both `kmer` and its reverse
/// complement: a substitution on the reverse strand is the reverse complement of the matching
/// substitution on the forward strand, and both have one canonical form. So one strand is
/// enumerated, and each neighbour's reverse complement is made by editing `rc(kmer)` at the
/// mirrored position instead of reversing the whole neighbour.
#[inline]
pub(crate) fn for_each_ed1_neighbor_canonical(kmer: u64, k: usize, mut f: impl FnMut(u64)) {
    let rc = reverse_complement(kmer, k);
    for pos_k in 0..k {
        let shift = 2 * (k - 1 - pos_k);
        let rc_shift = 2 * pos_k;
        let orig = (kmer >> shift) & 3;
        let fwd_clear = kmer & !(3u64 << shift);
        let rc_clear = rc & !(3u64 << rc_shift);
        for delta in [1u64, 2, 3] {
            let base = orig ^ delta;
            let nbr_fwd = fwd_clear | (base << shift);
            let nbr_rc = rc_clear | ((3 ^ base) << rc_shift);
            f(nbr_fwd.min(nbr_rc));
        }
    }
}

/// Return all canonical k-mers reachable from `kmer` by exactly 1..=`max_dist`
/// single-base substitutions (in DNA space), excluding `kmer` itself.
///
/// Enumerates changes on both the canonical k-mer and its reverse complement so
/// that all DNA-space neighbors are captured. Uses BFS to avoid re-visiting
/// k-mers already found at a shorter distance.
pub(crate) fn hamming_neighbors_canonical(kmer: u64, klen: usize, max_dist: u32) -> Vec<u64> {
    if max_dist == 0 {
        return Vec::new();
    }
    let mut seen: HashSet<u64> = HashSet::new();
    seen.insert(kmer);
    let mut frontier = vec![kmer];

    for _ in 0..max_dist {
        let mut next: Vec<u64> = Vec::new();
        for base in frontier {
            let rc = reverse_complement(base, klen);
            for &strand in &[base, rc] {
                for pos in 0..klen {
                    let shift = 2 * (klen - 1 - pos);
                    let orig = (strand >> shift) & 3;
                    for delta in [1u64, 2, 3] {
                        let nbr_fwd = (strand & !(3u64 << shift)) | ((orig ^ delta) << shift);
                        let nbr_rc = reverse_complement(nbr_fwd, klen);
                        let canonical = nbr_fwd.min(nbr_rc);
                        if seen.insert(canonical) {
                            next.push(canonical);
                        }
                    }
                }
            }
        }
        frontier = next;
    }

    seen.remove(&kmer);
    seen.into_iter().collect()
}

// ─── Gene body ────────────────────────────────────────────────────────────────

pub(crate) struct GeneBody {
    pub(crate) gene_name: String,
    pub(crate) chrom: String,
    pub(crate) start: usize, // 0-based inclusive
    pub(crate) end: usize,   // 0-based exclusive (half-open)
    /// Transcription strand: '+' or '-' (from the annotation), or '.' when unknown.
    /// Persisted to the index `genes` table so the scanner can report fusion partners
    /// in biological 5'->3' order.
    pub(crate) strand: char,
}

/// Dispatch to the correct parser based on file extension.
///
/// Supported formats:
/// - GTF (`.gtf`, `.gtf.gz`): standard GENCODE / NCBI / UCSC GTF with `gene` rows.
/// - GenePred / refFlat (everything else, e.g. `.txt`, `.txt.gz`): UCSC table-browser
///   format. Three common variants are detected per-line from column layout:
///   * genePredExt + bin (ncbiRefSeq.txt.gz): 16+ cols, col[0] is an integer bin,
///     gene name at col[12], coords at col[4]/col[5].
///   * genePredExt, no bin: 15+ cols, col[0] is a transcript accession (NM_/NR_/…),
///     gene name at col[11], coords at col[3]/col[4].
///   * refFlat: 11 cols, col[0] is the gene name, coords at col[4]/col[5].
///
/// GenePred input has one row per transcript; transcripts are merged into a single
/// gene body (min txStart … max txEnd) per (gene_name, chrom) pair so that k-mers
/// shared between transcripts of the same gene are not discarded as cross-gene.
pub(crate) fn parse_gene_bodies(path: &Path) -> Result<Vec<GeneBody>> {
    if annotation_is_gtf(path) {
        parse_gtf_gene_bodies(path)
    } else {
        parse_genepred_gene_bodies(path)
    }
}

/// Whether [`parse_gene_bodies`] reads `path` as GTF: its name ends in `.gtf` or `.gtf.gz` (any
/// case). Every other name is read as a genePred-family table. `filter-primary-contigs` uses the
/// same test, so it and the index builder always agree on an annotation's format.
pub(crate) fn annotation_is_gtf(path: &Path) -> bool {
    let stem = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("")
        .to_lowercase();
    // Strip one level of .gz if present to inspect the underlying extension.
    let inner = stem.strip_suffix(".gz").unwrap_or(&stem);
    inner.ends_with(".gtf")
}

/// The chromosome column of one GTF row (split on tabs), or `None` for a row
/// [`parse_gtf_gene_bodies`] skips for having too few columns.
pub(crate) fn gtf_row_chrom<'a>(fields: &[&'a str]) -> Option<&'a str> {
    (fields.len() >= 9).then(|| fields[0])
}

/// The columns of one genePred-family row (split on tabs): `(gene name, chrom, strand, txStart,
/// txEnd)`, or `None` for a row too short for its layout. The layout is detected per row:
///   * col[0] parses as an integer: genePredExt + bin (bin name chrom strand txStart txEnd … name2);
///   * col[0] is a transcript accession and there are 15+ columns: genePredExt without bin;
///   * otherwise refFlat (geneName name chrom strand txStart txEnd …).
///
/// The one definition of the layout for the index builder and `filter-primary-contigs`: if the
/// two picked different chromosome columns, they would disagree on which genes exist.
pub(crate) fn genepred_row_columns<'a>(
    fields: &[&'a str],
) -> Option<(&'a str, &'a str, &'a str, &'a str, &'a str)> {
    let (g, b) = genepred_layout(fields)?;
    Some((
        fields[g],
        fields[b + 1],
        fields[b + 2],
        fields[b + 3],
        fields[b + 4],
    ))
}

/// The layout [`genepred_row_columns`] detects, as (gene-name column, transcript-name column);
/// the genePred columns follow the transcript name in their fixed order (chrom, strand,
/// txStart, txEnd, cdsStart, cdsEnd, exonCount, exonStarts, exonEnds). `None` for a row too
/// short for its layout.
fn genepred_layout(fields: &[&str]) -> Option<(usize, usize)> {
    if fields[0].parse::<u32>().is_ok() {
        (fields.len() >= 13).then_some((12, 1))
    } else if fields.len() >= 15
        && (fields[0].starts_with("NM_")
            || fields[0].starts_with("NR_")
            || fields[0].starts_with("XM_")
            || fields[0].starts_with("XR_")
            || fields[0].starts_with("ENST"))
    {
        Some((11, 0))
    } else {
        (fields.len() >= 6).then_some((0, 1))
    }
}

/// One annotated transcript with its exons: what the report's gene models draw. Display only.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Transcript {
    pub(crate) name: String,
    pub(crate) gene: String,
    pub(crate) chrom: String,
    pub(crate) strand: char,
    /// 0-based half-open, like [`GeneBody`].
    pub(crate) start: usize,
    pub(crate) end: usize,
    /// Coding bounds (0-based half-open); `None` for a non-coding transcript.
    pub(crate) cds: Option<(usize, usize)>,
    /// Exons, 0-based half-open, ascending.
    pub(crate) exons: Vec<(usize, usize)>,
    /// The annotation tags it MANE Select (GTF `tag "MANE_Select"` or `tag "MANE Select"`;
    /// genePred carries no tags).
    pub(crate) mane: bool,
}

/// Every transcript of a gene annotation (the formats [`parse_gene_bodies`] reads) for which
/// `keep(gene, chrom, start, end)` holds (0-based half-open bounds), with its exons. The same
/// layout detection as the gene bodies, so both read one file the same way.
pub(crate) fn parse_transcripts(
    path: &Path,
    keep: &dyn Fn(&str, &str, usize, usize) -> bool,
) -> Result<Vec<Transcript>> {
    let file = std::fs::File::open(path)
        .with_context(|| format!("cannot open annotation file: {}", path.display()))?;
    let reader: Box<dyn BufRead> = if path.extension().and_then(|e| e.to_str()) == Some("gz") {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };
    let strand_of = |s: &str| {
        s.chars()
            .next()
            .filter(|c| *c == '+' || *c == '-')
            .unwrap_or('.')
    };
    let mut out: Vec<Transcript> = Vec::new();
    if annotation_is_gtf(path) {
        // Exon and CDS rows grouped by transcript_id, in order of first appearance.
        let mut at: HashMap<String, usize> = HashMap::new();
        for line in reader.lines() {
            let line = line?;
            if line.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = line.splitn(9, '\t').collect();
            if gtf_row_chrom(&f).is_none() || (f[2] != "exon" && f[2] != "CDS") {
                continue;
            }
            let (Ok(a), Ok(b)) = (f[3].parse::<usize>(), f[4].parse::<usize>()) else {
                continue;
            };
            // Filtered per TRANSCRIPT below, not per row: a transcript reaching into the region
            // needs all its exons, or its exon numbers are wrong.
            let (a, b) = (a.saturating_sub(1), b);
            if b <= a {
                continue;
            }
            let Some(tx) = gtf_attr(f[8], "transcript_id") else {
                continue;
            };
            let i = *at.entry(tx.clone()).or_insert_with(|| {
                out.push(Transcript {
                    name: tx,
                    gene: extract_gtf_gene_name(f[8]).unwrap_or_default(),
                    chrom: f[0].to_string(),
                    strand: strand_of(f[6]),
                    start: a,
                    end: b,
                    cds: None,
                    exons: Vec::new(),
                    mane: false,
                });
                out.len() - 1
            });
            let t = &mut out[i];
            // GENCODE writes `tag "MANE_Select"`, NCBI RefSeq's GTF `tag "MANE Select"`.
            t.mane |= f[8].contains("\"MANE_Select\"") || f[8].contains("\"MANE Select\"");
            if f[2] == "exon" {
                t.exons.push((a, b));
                t.start = t.start.min(a);
                t.end = t.end.max(b);
            } else {
                t.cds = Some(t.cds.map_or((a, b), |(s, e)| (s.min(a), e.max(b))));
            }
        }
        out.retain(|t| !t.exons.is_empty() && keep(&t.gene, &t.chrom, t.start, t.end));
        for t in &mut out {
            t.exons.sort_unstable();
        }
        return Ok(out);
    }
    for line in reader.lines() {
        let line = line?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let Some((g, b)) = genepred_layout(&f) else {
            continue;
        };
        if f.len() <= b + 9 {
            continue;
        }
        let num = |i: usize| f[i].parse::<usize>().ok();
        let (Some(ts), Some(te)) = (num(b + 3), num(b + 4)) else {
            continue;
        };
        if te <= ts || f[g].is_empty() || !keep(f[g], f[b + 1], ts, te) {
            continue;
        }
        let list = |i: usize| -> Vec<usize> {
            f[i].split(',')
                .filter(|x| !x.is_empty())
                .filter_map(|x| x.parse().ok())
                .collect()
        };
        let mut exons: Vec<(usize, usize)> = list(b + 8)
            .into_iter()
            .zip(list(b + 9))
            .filter(|(a, z)| z > a)
            .collect();
        if exons.is_empty() {
            continue;
        }
        exons.sort_unstable();
        let cds = match (num(b + 5), num(b + 6)) {
            (Some(cs), Some(ce)) if ce > cs => Some((cs, ce)),
            _ => None,
        };
        out.push(Transcript {
            name: f[b].to_string(),
            gene: f[g].to_string(),
            chrom: f[b + 1].to_string(),
            strand: strand_of(f[b + 2]),
            start: ts,
            end: te,
            cds,
            exons,
            mane: false,
        });
    }
    Ok(out)
}

/// A GTF attribute's quoted value.
fn gtf_attr(attrs: &str, key: &str) -> Option<String> {
    let needle = format!("{key} \"");
    let pos = attrs.find(&needle)?;
    let rest = &attrs[pos + needle.len()..];
    rest.find('"').map(|end| rest[..end].to_string())
}

fn parse_gtf_gene_bodies(gtf_path: &Path) -> Result<Vec<GeneBody>> {
    let file = std::fs::File::open(gtf_path)
        .with_context(|| format!("cannot open GTF: {}", gtf_path.display()))?;
    let reader: Box<dyn BufRead> = if gtf_path.extension().and_then(|e| e.to_str()) == Some("gz") {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };

    let mut genes: Vec<GeneBody> = Vec::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.splitn(9, '\t').collect();
        if gtf_row_chrom(&fields).is_none() || fields[2] != "gene" {
            continue;
        }
        // GTF is 1-based inclusive → 0-based half-open
        let start: usize = match fields[3].parse::<usize>() {
            Ok(v) => v.saturating_sub(1),
            Err(_) => continue,
        };
        let end: usize = match fields[4].parse::<usize>() {
            Ok(v) => v,
            Err(_) => continue,
        };
        if end <= start {
            continue;
        }
        let attrs = fields[8];
        let gene_name = match extract_gtf_gene_name(attrs) {
            Some(g) => g,
            None => continue,
        };
        // GTF column 7 (0-based index 6) is the strand.
        let strand = fields[6]
            .chars()
            .next()
            .filter(|c| *c == '+' || *c == '-')
            .unwrap_or('.');
        genes.push(GeneBody {
            gene_name,
            chrom: fields[0].to_string(),
            start,
            end,
            strand,
        });
    }
    Ok(merge_duplicate_gene_bodies(genes))
}

/// Collapse repeated `(gene_name, chrom)` gene bodies into one spanning interval.
///
/// A GTF may carry more than one `gene` row for the same gene on the same contig (split
/// annotations, PAR/readthrough records, or simply a merged annotation set). Left separate,
/// they are handed to the extractor as DISTINCT gene indices covering overlapping sequence,
/// so every k-mer they share is marked `MULTI_GENE` and pruned — the gene annihilates its
/// own k-mers against itself, and a gene annotated twice can end up with none at all. The
/// GenePred/refFlat path has always merged per `(gene_name, chrom)`
/// (see [`parse_genepred_gene_bodies`]); this brings the GTF path in line.
///
/// A gene name appearing on SEVERAL contigs is left as separate bodies: that is legitimate
/// for PAR genes annotated on both X and Y, and merging across contigs is meaningless.
/// Downstream code that keys on the bare gene NAME still cannot tell those apart — that is a
/// separate, wider issue than this function's remit.
fn merge_duplicate_gene_bodies(genes: Vec<GeneBody>) -> Vec<GeneBody> {
    let mut order: Vec<(String, String)> = Vec::new();
    let mut merged: HashMap<(String, String), GeneBody> = HashMap::new();
    for g in genes {
        let key = (g.gene_name.clone(), g.chrom.clone());
        match merged.entry(key.clone()) {
            std::collections::hash_map::Entry::Occupied(mut e) => {
                let cur = e.get_mut();
                cur.start = cur.start.min(g.start);
                cur.end = cur.end.max(g.end);
                // Keep the first non-'.' strand seen; a contradictory one is annotation noise.
                if cur.strand == '.' {
                    cur.strand = g.strand;
                }
            }
            std::collections::hash_map::Entry::Vacant(e) => {
                order.push(key);
                e.insert(g);
            }
        }
    }
    let n_merged = order.len();
    let out: Vec<GeneBody> = order
        .into_iter()
        .filter_map(|k| merged.remove(&k))
        .collect();
    debug_assert_eq!(out.len(), n_merged);
    out
}

/// A chromosome's place in the index's fixed chromosome order: 1-22 by number, then X, Y and M
/// (MT), then every other name by name; an optional `chr` prefix is ignored. A function of the
/// name alone, not of where the FASTA lists the chromosome (audit 7 C7-062).
fn chrom_rank(name: &str) -> (u8, u64) {
    let n = name.strip_prefix("chr").unwrap_or(name);
    match n {
        "X" => (1, 0),
        "Y" => (1, 1),
        "M" | "MT" => (1, 2),
        _ => match n.parse::<u64>() {
            Ok(i) if !n.starts_with('0') => (0, i),
            _ => (2, 0),
        },
    }
}

/// Put gene bodies in the index's canonical order: chromosome in the fixed order of
/// [`chrom_rank`] (then by name), then start, end, gene name, strand.
///
/// The gene index is the tie-breaker the caller uses wherever two genes score equally, a junction
/// contig is stored with its lower-numbered gene first, and the index's `out_genes_sha256` hashes
/// the gene table in index order. So the order must be a function of the gene set alone: not of
/// hash-map iteration order (which is seeded per process), not of the order rows happen to appear
/// in the annotation file, and not of the order the FASTA lists its chromosomes in. *Change after
/// v0.1.27 (audit 7 C7-062):* chromosomes ranked in FASTA order, so the same genome with its
/// chromosomes reordered built an index that wrote the same junction on the other strand. For a
/// FASTA already in 1-22, X, Y, M order (GRCh38 as distributed) the order is unchanged.
fn canonical_gene_order(genes: &mut [GeneBody]) {
    genes.sort_by(|a, b| {
        (
            chrom_rank(&a.chrom),
            &a.chrom,
            a.start,
            a.end,
            &a.gene_name,
            a.strand,
        )
            .cmp(&(
                chrom_rank(&b.chrom),
                &b.chrom,
                b.start,
                b.end,
                &b.gene_name,
                b.strand,
            ))
    });
}

/// Parse UCSC GenePred / refFlat annotation into gene bodies.
///
/// Transcripts are merged per (gene_name, chrom) into a single body so that
/// cross-transcript k-mers within the same gene are not discarded.
fn parse_genepred_gene_bodies(path: &Path) -> Result<Vec<GeneBody>> {
    let file = std::fs::File::open(path)
        .with_context(|| format!("cannot open annotation file: {}", path.display()))?;
    let reader: Box<dyn BufRead> = if path.extension().and_then(|e| e.to_str()) == Some("gz") {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };

    // Accumulate per (gene_name, chrom) → (min_start, max_end, strand). `order` keeps each key's
    // first appearance, so the output does not depend on the map's (per-process) hash order.
    let mut gene_map: HashMap<(String, String), (usize, usize, char)> = HashMap::new();
    let mut order: Vec<(String, String)> = Vec::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();

        // Detect the variant by column layout (genePredExt with or without bin, or refFlat).
        let Some((gene_name, chrom, strand_str, start_str, end_str)) =
            genepred_row_columns(&fields)
        else {
            continue;
        };
        let strand = strand_str
            .chars()
            .next()
            .filter(|c| *c == '+' || *c == '-')
            .unwrap_or('.');

        // txStart / txEnd are already 0-based half-open in GenePred.
        let start: usize = match start_str.parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let end: usize = match end_str.parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        if end <= start || gene_name.is_empty() {
            continue;
        }

        let key = (gene_name.to_string(), chrom.to_string());
        if !gene_map.contains_key(&key) {
            order.push(key.clone());
        }
        let entry = gene_map.entry(key).or_insert((start, end, strand));
        entry.0 = entry.0.min(start);
        entry.1 = entry.1.max(end);
        // Strand is consistent across transcripts of a gene; keep the first
        // definite strand seen, only upgrading away from unknown ('.').
        if entry.2 == '.' {
            entry.2 = strand;
        }
    }

    let genes = order
        .into_iter()
        .filter_map(|key| {
            let (start, end, strand) = gene_map.remove(&key)?;
            let (gene_name, chrom) = key;
            Some(GeneBody {
                gene_name,
                chrom,
                start,
                end,
                strand,
            })
        })
        .collect();
    Ok(genes)
}

fn extract_gtf_gene_name(attrs: &str) -> Option<String> {
    for key in &["gene_name", "gene_id"] {
        let needle = format!("{} \"", key);
        if let Some(pos) = attrs.find(&needle) {
            let rest = &attrs[pos + needle.len()..];
            if let Some(end) = rest.find('"') {
                return Some(rest[..end].to_string());
            }
        }
    }
    None
}

// ─── Gene list filter ─────────────────────────────────────────────────────────

/// A sorted name list for the build parameters, comma-joined, or `none`.
fn list_or_none<'a>(names: impl Iterator<Item = &'a String>) -> String {
    let mut v: Vec<&str> = names.map(String::as_str).collect();
    v.sort_unstable();
    v.dedup();
    if v.is_empty() {
        "none".into()
    } else {
        v.join(",")
    }
}

/// Read the `--genes` panel: one symbol per line, blank lines and `#` comments skipped.
///
/// Every line must be read and decoded. A read error or a line that is not UTF-8 (a Latin-1
/// byte in a comment, say) is an error naming the file and line: stopping there instead would
/// drop every later gene from the index while `genes_file_sha256` still certifies the whole file.
fn load_gene_list(path: &Path) -> Result<HashSet<String>> {
    let file = std::fs::File::open(path)
        .with_context(|| format!("cannot open gene list: {}", path.display()))?;
    let mut genes = HashSet::new();
    for (i, line) in BufReader::new(file).lines().enumerate() {
        let line = line.with_context(|| {
            format!(
                "gene list {}: cannot read line {} (a read error, or the line is not valid \
                 UTF-8); refusing to build from a partial panel",
                path.display(),
                i + 1
            )
        })?;
        // A UTF-8 byte-order mark (written by Excel and Notepad) is not part of the first gene's
        // name (audit 7 C7-083): it used to make that gene match nothing.
        let line = if i == 0 {
            match line.strip_prefix('\u{feff}') {
                Some(rest) => {
                    tracing::warn!(
                        path = %path.display(),
                        "gene list starts with a UTF-8 byte-order mark; it is ignored"
                    );
                    rest.to_string()
                }
                None => line,
            }
        } else {
            line
        };
        let l = line.trim();
        if !l.is_empty() && !l.starts_with('#') {
            genes.insert(l.to_string());
        }
    }
    Ok(genes)
}

/// Gene names for a message, comma-joined, each quoted and escaped (`{:?}`) so a name carrying an
/// invisible character (a byte-order mark, a non-breaking space) does not print exactly like the
/// annotated gene it failed to match (audit 7 C7-083).
fn shown_names(names: &[&str]) -> String {
    names
        .iter()
        .map(|n| format!("{n:?}"))
        .collect::<Vec<_>>()
        .join(",")
}

// ─── FASTA index parsing ──────────────────────────────────────────────────────

/// One `.fai` record: where a sequence lives in the FASTA and how its lines are wrapped.
#[derive(Clone, Copy, Debug)]
struct FaiEntry {
    len: usize,
    /// Byte offset of the sequence's first base.
    offset: u64,
    /// Bases per line. The final line of a sequence may be shorter.
    line_bases: usize,
    /// Bytes per line, including the terminator (so `line_width - line_bases` is 1 for
    /// `\n`-terminated files and 2 for `\r\n`).
    line_width: usize,
}

/// A random-access FASTA reader driven purely by the `.fai`.
///
/// This exists instead of `rust_htslib::faidx::Reader` because that type's `fetch_seq` has
/// two defects, both invisible at the call site:
///
/// 1. **A missing sequence name is a SIGSEGV, not an `Err`.** It hands the raw
///    `faidx_fetch_seq64` return straight to `CStr::from_ptr`, and htslib returns NULL for a
///    name absent from the index — so the null is dereferenced before any `Result` exists.
///    Every `Err(e) => warn!(..)` arm written around such a call is dead code for the failure
///    that actually happens in practice: a reference whose contig naming disagrees with the
///    annotation (Ensembl `1` vs UCSC `chr1`).
/// 2. **The returned buffer leaks.** htslib mallocs it and specifies it as the caller's to
///    free; `CStr::from_ptr` only borrows, and nothing in the crate releases it. Each
///    full-FASTA pass leaked roughly one genome, which made this file's own "peak RAM is
///    `n_threads × largest_contig`" claim false. Freeing it would need `libc::free`, and this
///    crate is `#![deny(unsafe_code)]` — hence reading the file ourselves instead.
///
/// Coordinates are 0-based with an INCLUSIVE end, matching the `fetch_seq` call signature
/// this replaced. Lookups of an unknown name return `Err`, as they always should have.
pub struct IndexedFasta {
    file: std::fs::File,
    entries: HashMap<String, FaiEntry>,
    /// Sequence names in `.fai` order, so callers keep the reference's own contig ordering.
    order: Vec<String>,
}

impl IndexedFasta {
    /// Every sequence with its length, in `.fai` order — the reference's own contig
    /// ordering, which is what a VCF's `##contig` lines and record sort must follow.
    pub fn contigs(&self) -> Vec<(String, usize)> {
        self.order
            .iter()
            .map(|n| (n.clone(), self.entries[n].len))
            .collect()
    }

    /// Whether the `.fai` names this sequence.
    pub fn has(&self, name: &str) -> bool {
        self.entries.contains_key(name)
    }

    pub fn open(fasta: &Path) -> Result<Self> {
        let fai_path = std::path::PathBuf::from(format!("{}.fai", fasta.to_string_lossy()));
        let fai_file = std::fs::File::open(&fai_path).with_context(|| {
            format!(
                "cannot open FASTA index {}; run 'samtools faidx' first",
                fai_path.display()
            )
        })?;
        let mut entries = HashMap::new();
        let mut order = Vec::new();
        for (lineno, line) in BufReader::new(fai_file).lines().enumerate() {
            let line = line?;
            if line.trim().is_empty() {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            // NAME, LENGTH, OFFSET, LINEBASES, LINEWIDTH
            if f.len() < 5 {
                anyhow::bail!(
                    "malformed .fai at {}:{}: expected 5 tab-separated fields, got {}",
                    fai_path.display(),
                    lineno + 1,
                    f.len()
                );
            }
            let parse = |i: usize, what: &str| -> Result<u64> {
                f[i].parse::<u64>().with_context(|| {
                    format!(
                        "malformed .fai at {}:{}: bad {what} {:?}",
                        fai_path.display(),
                        lineno + 1,
                        f[i]
                    )
                })
            };
            let name = f[0].to_string();
            let e = FaiEntry {
                len: parse(1, "length")? as usize,
                offset: parse(2, "offset")?,
                line_bases: parse(3, "linebases")? as usize,
                line_width: parse(4, "linewidth")? as usize,
            };
            if e.line_bases == 0 || e.line_width < e.line_bases {
                anyhow::bail!(
                    "malformed .fai at {}:{}: linebases={} linewidth={} are not a valid wrap",
                    fai_path.display(),
                    lineno + 1,
                    e.line_bases,
                    e.line_width
                );
            }
            if entries.insert(name.clone(), e).is_none() {
                order.push(name);
            }
        }
        let mut file = std::fs::File::open(fasta)
            .with_context(|| format!("cannot open FASTA {}", fasta.display()))?;
        Self::refuse_compressed(&mut file, fasta)?;
        Ok(Self {
            file,
            entries,
            order,
        })
    }

    /// Refuse a gzip- or bgzip-compressed FASTA. This reader seeks to the `.fai`'s offsets in
    /// the file as it lies on disk; in a BGZF file those offsets address the uncompressed
    /// stream (through the `.gzi`), so every fetch would return compressed bytes as bases or
    /// a short read, and a caller that tolerates a failed fetch would carry on without its
    /// reference. Both gzip flavours start with the same magic bytes.
    fn refuse_compressed(file: &mut std::fs::File, fasta: &Path) -> Result<()> {
        use std::io::{Read, Seek, SeekFrom};
        let mut magic = [0u8; 2];
        let n = file
            .read(&mut magic)
            .with_context(|| format!("cannot read FASTA {}", fasta.display()))?;
        if n == 2 && magic == [0x1f, 0x8b] {
            anyhow::bail!(
                "FASTA {} is gzip/bgzip-compressed, which this reader cannot read; decompress \
                 it (`bgzip -d` or `gunzip`), index the plain file with `samtools faidx`, and \
                 pass that",
                fasta.display()
            );
        }
        file.seek(SeekFrom::Start(0))
            .with_context(|| format!("cannot seek FASTA {}", fasta.display()))?;
        Ok(())
    }

    /// Sequence names and lengths, in `.fai` order.
    pub fn sequences(&self) -> Vec<(String, usize)> {
        self.order
            .iter()
            .filter_map(|n| self.entries.get(n).map(|e| (n.clone(), e.len)))
            .filter(|(_, len)| *len > 0)
            .collect()
    }

    /// The bytes of the file a contig's bases occupy, `[start, end)`, line breaks included, as
    /// the `.fai` records them; `None` for a name not in the index.
    pub(crate) fn byte_span(&self, name: &str) -> Option<(u64, u64)> {
        let e = self.entries.get(name)?;
        if e.len == 0 {
            return Some((e.offset, e.offset));
        }
        Some((e.offset, Self::byte_of(e, e.len - 1) + 1))
    }

    /// Byte offset of base `i` within the FASTA, accounting for line wrapping.
    fn byte_of(e: &FaiEntry, i: usize) -> u64 {
        e.offset + (i / e.line_bases) as u64 * e.line_width as u64 + (i % e.line_bases) as u64
    }

    /// Read `name[begin..=end]`, with line terminators stripped.
    pub fn fetch(&mut self, name: &str, begin: usize, end: usize) -> Result<Vec<u8>> {
        use std::io::{Read, Seek, SeekFrom};
        let e = *self
            .entries
            .get(name)
            .with_context(|| format!("sequence {name:?} is not in the FASTA index"))?;
        if e.len == 0 || begin >= e.len {
            return Ok(Vec::new());
        }
        let last = end.min(e.len - 1);
        if begin > last {
            return Ok(Vec::new());
        }
        let start_byte = Self::byte_of(&e, begin);
        // One past the last base's byte, so the slice covers `last` itself.
        let end_byte = Self::byte_of(&e, last) + 1;
        let mut raw = vec![0u8; (end_byte - start_byte) as usize];
        self.file
            .seek(SeekFrom::Start(start_byte))
            .with_context(|| format!("seek failed in FASTA for {name}"))?;
        self.file
            .read_exact(&mut raw)
            .with_context(|| format!("short read in FASTA for {name}:{begin}-{last}"))?;
        // The span may straddle line breaks; those bytes are not sequence.
        raw.retain(|b| *b != b'\n' && *b != b'\r');
        Ok(raw)
    }
}

/// Sequence names and lengths from a FASTA's `.fai`, in file order.
pub fn read_fai_sequences(fasta: &Path) -> Result<Vec<(String, usize)>> {
    Ok(IndexedFasta::open(fasta)?.sequences())
}

// ─── DuckDB output ────────────────────────────────────────────────────────────

/// Symmetric `--gene-padding` extraction window for a gene body `[start, end)`.
/// The lower bound is clamped to 0 here; the upper bound is clamped to the contig
/// length later, at fetch time (`end.min(chrom_seq.len())`), since the contig length
/// isn't known at this point. `pad == 0` returns the interval unchanged.
fn padded_extraction_interval(start: usize, end: usize, pad: usize) -> (usize, usize) {
    (start.saturating_sub(pad), end + pad)
}

/// A panel gene's `--gene-padding` window after clipping (audit 7 C7-022): the extraction bounds,
/// the pad kept on each side, and the annotated genes whose bodies stopped it.
#[derive(Clone, Debug, Default, PartialEq)]
struct PadWindow {
    start: usize,
    end: usize,
    left: usize,
    right: usize,
    clipped_by: Vec<String>,
}

/// The `--gene-padding` window of the gene `name` with body `[start, end)`, stopped at every other
/// annotated gene body on its chromosome (`others`: `(start, end, name)` over the FULL annotation,
/// panel or not). A pad covers a gene's OWN flanks, where a breakpoint just past its annotated
/// ends still reads as that gene; it never annexes another gene's body. A neighbour that reaches
/// into a flank stops that side's pad at its body (at the gene's own end when it overlaps the gene
/// itself); records of the same name are the gene's own. The upper bound is clamped to the contig
/// at fetch time, as before.
fn clipped_pad_window(
    name: &str,
    start: usize,
    end: usize,
    pad: usize,
    others: &[(usize, usize, &str)],
) -> PadWindow {
    let (mut lo, mut hi) = padded_extraction_interval(start, end, pad);
    let mut by: BTreeSet<String> = BTreeSet::new();
    for &(s, e, n) in others {
        if n == name {
            continue;
        }
        if s < start && e > lo {
            lo = lo.max(e.min(start));
            by.insert(n.to_string());
        }
        if e > end && s < hi {
            hi = hi.min(s.max(end));
            by.insert(n.to_string());
        }
    }
    PadWindow {
        start: lo,
        end: hi,
        left: start - lo,
        right: hi - end,
        clipped_by: by.into_iter().collect(),
    }
}

fn write_index(
    kmer_to_gene: &HashMap<u64, u32>,
    kmer_to_pos: &HashMap<u64, (String, u32)>,
    genes: &[GeneBody],
    genome_counts: Option<&HashMap<u64, u8>>,
    k: usize,
    gene_padding: u64,
    edit_distance_filter: u32,
    check_genome_uniqueness: bool,
    max_genome_copies: u32,
    output: &Path,
) -> Result<()> {
    if output.exists() {
        std::fs::remove_file(output)
            .with_context(|| format!("failed to remove existing output: {}", output.display()))?;
    }

    let conn = Connection::open(output)
        .with_context(|| format!("failed to open DuckDB: {}", output.display()))?;

    // genome_copies is the genome-wide occurrence count of each k-mer, populated
    // only when --check-genome-uniqueness ran; NULL otherwise (count unknown).
    conn.execute_batch(
        "CREATE TABLE meta (key VARCHAR, value VARCHAR);
         CREATE TABLE genes (gene_index UINTEGER, gene_name VARCHAR, chrom VARCHAR, strand VARCHAR, tx_start UBIGINT, tx_end UBIGINT);
         CREATE TABLE kmers (kmer_hash BIGINT, gene_index UINTEGER, genome_copies INTEGER);
         CREATE TABLE kmer_positions (kmer_hash BIGINT, chrom VARCHAR, pos INTEGER);",
    )?;

    conn.execute(
        "INSERT INTO meta (key, value) VALUES ('kmer_size', ?)",
        duckdb::params![k.to_string()],
    )?;
    conn.execute(
        "INSERT INTO meta (key, value) VALUES ('kintsugi_version', ?)",
        duckdb::params![env!("CARGO_PKG_VERSION")],
    )?;
    // Signals that the genes table carries strand + tx coordinates, so the scanner
    // can report fusion partners in biological 5'->3' order. Absent on legacy indexes.
    conn.execute(
        "INSERT INTO meta (key, value) VALUES ('gene_strand', '1')",
        [],
    )?;
    // Provenance: bp each gene body was symmetrically padded by for k-mer extraction
    // (0 = none). The genes table still records the true, unpadded transcript bounds.
    conn.execute(
        "INSERT INTO meta (key, value) VALUES ('gene_padding', ?)",
        duckdb::params![gene_padding.to_string()],
    )?;
    // Provenance for the three k-mer-removal passes. max_genome_copies only bites when
    // check_genome_uniqueness ran.
    //
    // These rows predate the build fingerprint and stay for older readers. The complete record
    // of the build (every parameter, the panel and annotation by digest, the assembly) is the
    // fingerprint `build_fusion_index` stamps after this (`artifact_identity`).
    conn.execute(
        "INSERT INTO meta (key, value) VALUES ('edit_distance_filter', ?)",
        duckdb::params![edit_distance_filter.to_string()],
    )?;
    conn.execute(
        "INSERT INTO meta (key, value) VALUES ('check_genome_uniqueness', ?)",
        duckdb::params![if check_genome_uniqueness { "1" } else { "0" }],
    )?;
    conn.execute(
        "INSERT INTO meta (key, value) VALUES ('max_genome_copies', ?)",
        duckdb::params![max_genome_copies.to_string()],
    )?;

    {
        let mut app = conn
            .appender("genes")
            .context("failed to create genes appender")?;
        for (i, gene) in genes.iter().enumerate() {
            app.append_row(duckdb::params![
                i as u32,
                &gene.gene_name,
                &gene.chrom,
                gene.strand.to_string(),
                gene.start as u64,
                gene.end as u64
            ])?;
        }
        app.flush()?;
    }

    {
        let mut app = conn
            .appender("kmers")
            .context("failed to create kmers appender")?;
        // Rows in k-mer order, not hash-map order, so two builds of one input write one table.
        let mut rows: Vec<(u64, u32)> = kmer_to_gene.iter().map(|(&h, &g)| (h, g)).collect();
        rows.sort_unstable();
        for (kmer_hash, gene_idx) in rows {
            let copies: Option<i32> = genome_counts
                .and_then(|gc| gc.get(&kmer_hash))
                .map(|&c| c as i32);
            app.append_row(duckdb::params![kmer_hash as i64, gene_idx, copies])?;
        }
        app.flush()?;
    }

    {
        let mut app = conn
            .appender("kmer_positions")
            .context("failed to create kmer_positions appender")?;
        let mut rows: Vec<(u64, &str, u32)> = kmer_to_pos
            .iter()
            .map(|(&h, (c, p))| (h, c.as_str(), *p))
            .collect();
        rows.sort_unstable();
        for (kmer_hash, chrom, pos) in rows {
            app.append_row(duckdb::params![kmer_hash as i64, chrom, pos as i32])?;
        }
        app.flush()?;
    }

    conn.execute_batch(
        "CREATE INDEX kmers_hash_idx ON kmers(kmer_hash);
         CREATE INDEX kmer_positions_chrom_pos_idx ON kmer_positions(chrom, pos);",
    )?;
    // Close explicitly: a failed checkpoint on close is an error, not a dropped one.
    conn.close()
        .map_err(|(_, e)| e)
        .with_context(|| format!("failed to close {}", output.display()))?;

    info!(
        n_genes = genes.len(),
        n_kmers = kmer_to_gene.len(),
        "index written"
    );
    Ok(())
}

// ─── BED output ───────────────────────────────────────────────────────────────

/// Merge per-chromosome k-mer start positions into intervals [pos, pos+k) and
/// write them as BED rows, in `chrom_order` (FASTA index order) so the file is
/// already sorted for bedtools / IGV. Returns the number of intervals written.
fn write_merged_bed_intervals<W: std::io::Write>(
    w: &mut W,
    pos_by_chrom: &HashMap<String, Vec<u32>>,
    chrom_order: &[(String, usize)],
    k: usize,
) -> Result<usize> {
    let mut n_intervals: usize = 0;
    for (chrom_name, _) in chrom_order {
        let Some(positions) = pos_by_chrom.get(chrom_name.as_str()) else {
            continue;
        };

        let mut sorted = positions.clone();
        sorted.sort_unstable();

        // Merge: extend the current interval while the next k-mer starts before
        // the current interval ends (i.e. they are adjacent or overlapping).
        let mut iter = sorted.into_iter();
        let Some(first) = iter.next() else { continue };
        let mut interval_start = first;
        let mut interval_end = first + k as u32;

        for pos in iter {
            if pos <= interval_end {
                // Extend: this k-mer overlaps or is immediately adjacent.
                interval_end = interval_end.max(pos + k as u32);
            } else {
                writeln!(w, "{}\t{}\t{}", chrom_name, interval_start, interval_end)?;
                n_intervals += 1;
                interval_start = pos;
                interval_end = pos + k as u32;
            }
        }
        // Flush the last interval.
        writeln!(w, "{}\t{}\t{}", chrom_name, interval_start, interval_end)?;
        n_intervals += 1;
    }
    Ok(n_intervals)
}

/// Write a BED file of merged intervals covering all retained k-mer start positions.
fn write_kmer_bed(
    kmer_to_pos: &HashMap<u64, (String, u32)>,
    chrom_order: &[(String, usize)],
    k: usize,
    output: &Path,
) -> Result<()> {
    // Group positions by chromosome.
    let mut pos_by_chrom: HashMap<String, Vec<u32>> = HashMap::new();
    for (chrom, pos) in kmer_to_pos.values() {
        pos_by_chrom.entry(chrom.clone()).or_default().push(*pos);
    }

    let mut w = crate::out_file::OutFile::create(output)
        .with_context(|| format!("failed to create BED: {}", output.display()))?;

    let n_intervals = write_merged_bed_intervals(&mut w, &pos_by_chrom, chrom_order, k)?;
    w.commit()?;

    info!(
        n_intervals,
        output = %output.display(),
        "unique k-mer BED written"
    );
    Ok(())
}

/// Per-chromosome gene intervals over the *full* GTF (not just the panel), used to
/// annotate where a k-mer's genome occurrences fall. Intervals are sorted by start;
/// `max_len` bounds the backward scan during lookup.
struct ChromIntervals {
    intervals: Vec<(usize, usize, u32)>, // (start, end exclusive, name_idx), sorted by start
    max_len: usize,
}

struct GeneIntervals {
    by_chrom: HashMap<String, ChromIntervals>,
    names: Vec<String>,
}

impl GeneIntervals {
    fn build(genes: &[GeneBody]) -> Self {
        let mut name_to_idx: HashMap<&str, u32> = HashMap::new();
        let mut names: Vec<String> = Vec::new();
        let mut by_chrom: HashMap<String, Vec<(usize, usize, u32)>> = HashMap::new();
        for gene in genes {
            let idx = *name_to_idx
                .entry(gene.gene_name.as_str())
                .or_insert_with(|| {
                    names.push(gene.gene_name.clone());
                    (names.len() - 1) as u32
                });
            by_chrom
                .entry(gene.chrom.clone())
                .or_default()
                .push((gene.start, gene.end, idx));
        }
        let by_chrom = by_chrom
            .into_iter()
            .map(|(chrom, mut ivs)| {
                ivs.sort_unstable_by_key(|&(s, _, _)| s);
                let max_len = ivs
                    .iter()
                    .map(|&(s, e, _)| e.saturating_sub(s))
                    .max()
                    .unwrap_or(0);
                (
                    chrom,
                    ChromIntervals {
                        intervals: ivs,
                        max_len,
                    },
                )
            })
            .collect();
        GeneIntervals { by_chrom, names }
    }

    /// Gene name indices of every gene whose body covers `pos` on `chrom`.
    fn genes_at(&self, chrom: &str, pos: usize) -> Vec<u32> {
        let Some(ci) = self.by_chrom.get(chrom) else {
            return Vec::new();
        };
        // All intervals with start <= pos; scan backward bounded by max_len.
        let upper = ci.intervals.partition_point(|&(s, _, _)| s <= pos);
        let lower = pos.saturating_sub(ci.max_len);
        let mut out = Vec::new();
        for &(s, e, idx) in ci.intervals[..upper].iter().rev() {
            if s < lower {
                break;
            }
            if pos < e {
                out.push(idx);
            }
        }
        out
    }
}

/// Per-k-mer annotation: the set of full-GTF genes its genome occurrences fall in,
/// plus whether any occurrence is intergenic (outside every gene).
#[derive(Default)]
struct GeneAnnot {
    genes: BTreeSet<u32>,
    intergenic: bool,
}

/// Format the BED column-4 label for a merged interval: a comma-separated, sorted
/// list of gene names (plus "intergenic" if any occurrence was outside a gene), or
/// just "intergenic" when no occurrence fell in a gene.
fn format_gene_label(genes: &BTreeSet<u32>, intergenic: bool, names: &[String]) -> String {
    let mut parts: Vec<&str> = genes.iter().map(|&i| names[i as usize].as_str()).collect();
    parts.sort_unstable();
    if intergenic {
        parts.push("intergenic");
    }
    if parts.is_empty() {
        "intergenic".to_string()
    } else {
        parts.join(",")
    }
}

/// Write one BED per genome-wide copy tier: `<prefix>.copies1.bed`,
/// `<prefix>.copies2.bed`, … up to `max_copies` (the retained range). Each file
/// holds intervals merged only among k-mers sharing that exact copy number, so the
/// strictly-unique (1×) and near-unique (2×, …) regions can be loaded and colored
/// separately in IGV, or used directly as target BEDs. Empty tiers are skipped.
///
/// For tiers ≥ 2, when `kmer_annot` is supplied a 4th column lists every full-GTF
/// gene the interval's k-mers occur in (or "intergenic"). The 1× tier is left as
/// plain 3-column BED — its only "match" is the k-mer's own gene.
fn write_kmer_bed_by_copies(
    kmer_to_pos: &HashMap<u64, (String, u32)>,
    genome_counts: &HashMap<u64, u8>,
    chrom_order: &[(String, usize)],
    k: usize,
    max_copies: u32,
    prefix: &Path,
    kmer_annot: Option<&HashMap<u64, GeneAnnot>>,
    gene_names: &[String],
) -> Result<()> {
    use std::io::Write;

    // Group retained k-mers by (copy number → chromosome → [(pos, kmer_hash)]).
    // The k-mer hash is kept so the gene annotation can be looked up during merge.
    let mut by_copy: HashMap<u32, HashMap<String, Vec<(u32, u64)>>> = HashMap::new();
    for (kmer, (chrom, pos)) in kmer_to_pos {
        let copies = genome_counts.get(kmer).copied().unwrap_or(0) as u32;
        if copies >= 1 {
            by_copy
                .entry(copies)
                .or_default()
                .entry(chrom.clone())
                .or_default()
                .push((*pos, *kmer));
        }
    }

    for copies in 1..=max_copies {
        let Some(pos_by_chrom) = by_copy.get(&copies) else {
            continue;
        };
        let path = PathBuf::from(format!("{}.copies{}.bed", prefix.display(), copies));
        let mut w = crate::out_file::OutFile::create(&path)
            .with_context(|| format!("failed to create BED: {}", path.display()))?;

        // Annotate the gene column only for the multi-copy tiers.
        let annot = if copies >= 2 { kmer_annot } else { None };

        let mut n_intervals: usize = 0;
        for (chrom_name, _) in chrom_order {
            let Some(entries) = pos_by_chrom.get(chrom_name.as_str()) else {
                continue;
            };
            let mut sorted = entries.clone();
            sorted.sort_unstable_by_key(|&(p, _)| p);

            let mut iter = sorted.into_iter();
            let Some((first_pos, first_kmer)) = iter.next() else {
                continue;
            };
            let mut interval_start = first_pos;
            let mut interval_end = first_pos + k as u32;
            let mut cur_genes: BTreeSet<u32> = BTreeSet::new();
            let mut cur_intergenic = false;
            let accumulate = |kmer: u64, genes: &mut BTreeSet<u32>, inter: &mut bool| {
                if let Some(a) = annot.and_then(|m| m.get(&kmer)) {
                    genes.extend(a.genes.iter().copied());
                    *inter |= a.intergenic;
                }
            };
            accumulate(first_kmer, &mut cur_genes, &mut cur_intergenic);

            let flush = |w: &mut crate::out_file::OutFile,
                         start: u32,
                         end: u32,
                         genes: &BTreeSet<u32>,
                         inter: bool|
             -> Result<()> {
                if annot.is_some() {
                    let label = format_gene_label(genes, inter, gene_names);
                    writeln!(w, "{}\t{}\t{}\t{}", chrom_name, start, end, label)?;
                } else {
                    writeln!(w, "{}\t{}\t{}", chrom_name, start, end)?;
                }
                Ok(())
            };

            for (pos, kmer) in iter {
                if pos <= interval_end {
                    interval_end = interval_end.max(pos + k as u32);
                    accumulate(kmer, &mut cur_genes, &mut cur_intergenic);
                } else {
                    flush(
                        &mut w,
                        interval_start,
                        interval_end,
                        &cur_genes,
                        cur_intergenic,
                    )?;
                    n_intervals += 1;
                    interval_start = pos;
                    interval_end = pos + k as u32;
                    cur_genes.clear();
                    cur_intergenic = false;
                    accumulate(kmer, &mut cur_genes, &mut cur_intergenic);
                }
            }
            flush(
                &mut w,
                interval_start,
                interval_end,
                &cur_genes,
                cur_intergenic,
            )?;
            n_intervals += 1;
        }
        w.commit()?;
        info!(
            copies,
            n_intervals,
            output = %path.display(),
            "per-copy-tier k-mer BED written"
        );
    }
    Ok(())
}

/// Merge k-mer start positions into intervals [pos, pos+k) and return total
/// covered bases. Adjacent/overlapping windows collapse, matching `write_kmer_bed`.
fn covered_bases_from_positions(positions: &[u32], k: usize) -> usize {
    if positions.is_empty() {
        return 0;
    }
    let mut sorted = positions.to_vec();
    sorted.sort_unstable();
    let mut total = 0usize;
    let mut iter = sorted.into_iter();
    let first = iter.next().unwrap();
    let mut cur_start = first;
    let mut cur_end = first + k as u32;
    for pos in iter {
        if pos <= cur_end {
            cur_end = cur_end.max(pos + k as u32);
        } else {
            total += (cur_end - cur_start) as usize;
            cur_start = pos;
            cur_end = pos + k as u32;
        }
    }
    total += (cur_end - cur_start) as usize;
    total
}

/// Write a per-gene uniqueness TSV.
///
/// Always reports the panel-wide tier (uniqueness among the indexed gene bodies,
/// i.e. what survives cross-gene dedup): `panel_unique_kmers`, `pct_unique_windows`
/// (panel-unique k-mers / k-mer windows) and `pct_unique_bases` (gene-body bases
/// covered by a panel-unique k-mer / body_len).
///
/// When `genome_counts` is provided (i.e. --check-genome-uniqueness ran), also
/// reports genome-wide copy-number buckets over the gene's panel-unique k-mers and
/// base coverage at the strict (==1) and relaxed (<= max_genome_copies) tiers.
///
/// Called before the genome-copy retain and the --min-gene-kmers prune so the maps
/// still hold the full panel-unique survivor set and every gene reports real values.
fn write_gene_stats(
    genes: &[GeneBody],
    // Each gene's clipped `--gene-padding` window, parallel to `genes`.
    pads: &[PadWindow],
    kmer_to_gene: &HashMap<u64, u32>,
    kmer_to_pos: &HashMap<u64, (String, u32)>,
    k: usize,
    genome_counts: Option<&HashMap<u64, u8>>,
    max_genome_copies: u32,
    output: &Path,
) -> Result<()> {
    use std::io::Write;

    // Group each gene's panel-unique k-mers as (position, genome_copies). When the
    // genome pass didn't run, copies is recorded as 0 (unknown) and unused.
    let mut by_gene: HashMap<u32, Vec<(u32, u8)>> = HashMap::new();
    for (kmer, &gene_idx) in kmer_to_gene {
        if let Some((_, pos)) = kmer_to_pos.get(kmer) {
            let copies = genome_counts
                .and_then(|gc| gc.get(kmer))
                .copied()
                .unwrap_or(0);
            by_gene.entry(gene_idx).or_default().push((*pos, copies));
        }
    }

    let mut w = crate::out_file::OutFile::create(output)
        .with_context(|| format!("failed to create gene-stats TSV: {}", output.display()))?;

    let have_genome = genome_counts.is_some();
    if have_genome {
        writeln!(
            w,
            "gene\tchrom\tstart\tend\tbody_len\tpanel_unique_kmers\tkmer_windows\t\
             pct_unique_windows\tcovered_bases\tpct_unique_bases\t\
             n_copies_1\tn_copies_2\tn_copies_3_10\tn_copies_gt10\t\
             genome_unique_pct_bases\trelaxed_pct_bases\tpad_left_bp\tpad_right_bp\tpad_clipped_by"
        )?;
    } else {
        writeln!(
            w,
            "gene\tchrom\tstart\tend\tbody_len\tpanel_unique_kmers\tkmer_windows\t\
             pct_unique_windows\tcovered_bases\tpct_unique_bases\tpad_left_bp\tpad_right_bp\t\
             pad_clipped_by"
        )?;
    }

    for (gene_idx, gene) in genes.iter().enumerate() {
        let body_len = gene.end.saturating_sub(gene.start);
        // Number of k-mer windows in the body; 0 if the body is shorter than k.
        let kmer_windows = body_len.saturating_sub(k.saturating_sub(1));

        let entries = by_gene.get(&(gene_idx as u32));
        let panel_unique_kmers = entries.map_or(0, |e| e.len());

        let all_positions: Vec<u32> =
            entries.map_or_else(Vec::new, |e| e.iter().map(|(p, _)| *p).collect());
        let covered_bases = covered_bases_from_positions(&all_positions, k);

        let pct = |num: usize, den: usize| -> f64 {
            if den > 0 {
                num as f64 / den as f64 * 100.0
            } else {
                0.0
            }
        };
        let pct_windows = pct(panel_unique_kmers, kmer_windows);
        let pct_bases = pct(covered_bases, body_len);

        write!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{:.2}",
            gene.gene_name,
            gene.chrom,
            gene.start,
            gene.end,
            body_len,
            panel_unique_kmers,
            kmer_windows,
            pct_windows,
            covered_bases,
            pct_bases,
        )?;

        if have_genome {
            let mut n1 = 0usize;
            let mut n2 = 0usize;
            let mut n3_10 = 0usize;
            let mut ngt10 = 0usize;
            let mut pos_eq1: Vec<u32> = Vec::new();
            let mut pos_le_max: Vec<u32> = Vec::new();
            if let Some(e) = entries {
                for &(pos, copies) in e {
                    match copies {
                        1 => n1 += 1,
                        2 => n2 += 1,
                        3..=10 => n3_10 += 1,
                        _ => ngt10 += 1,
                    }
                    if copies == 1 {
                        pos_eq1.push(pos);
                    }
                    if copies as u32 <= max_genome_copies {
                        pos_le_max.push(pos);
                    }
                }
            }
            let genome_unique_pct = pct(covered_bases_from_positions(&pos_eq1, k), body_len);
            let relaxed_pct = pct(covered_bases_from_positions(&pos_le_max, k), body_len);
            write!(
                w,
                "\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}",
                n1, n2, n3_10, ngt10, genome_unique_pct, relaxed_pct
            )?;
        }
        // The pad kept on each side and the annotated genes that stopped it (audit 7 C7-022).
        let pw = pads.get(gene_idx).cloned().unwrap_or_default();
        writeln!(
            w,
            "\t{}\t{}\t{}",
            pw.left,
            pw.right,
            if pw.clipped_by.is_empty() {
                "none".to_string()
            } else {
                pw.clipped_by.join(",")
            }
        )?;
    }
    w.commit()?;

    info!(
        n_genes = genes.len(),
        output = %output.display(),
        "per-gene uniqueness TSV written"
    );
    Ok(())
}

/// Write a global histogram of genome-wide k-mer copy number over the whole
/// candidate set: two columns `copies` and `n_kmers`, sorted ascending by copies.
/// Copy counts saturate at 255 (the genome pass uses u8), so the last row is a
/// ">=255" bucket in practice.
fn write_copy_histogram(genome_counts: &HashMap<u64, u8>, output: &Path) -> Result<()> {
    use std::io::Write;

    let mut hist: HashMap<u8, u64> = HashMap::new();
    for &c in genome_counts.values() {
        *hist.entry(c).or_insert(0) += 1;
    }
    let mut rows: Vec<(u8, u64)> = hist.into_iter().collect();
    rows.sort_unstable_by_key(|&(c, _)| c);

    let mut w = crate::out_file::OutFile::create(output)
        .with_context(|| format!("failed to create copy-histogram TSV: {}", output.display()))?;
    writeln!(w, "copies\tn_kmers")?;
    for (copies, n) in rows {
        writeln!(w, "{}\t{}", copies, n)?;
    }
    w.commit()?;

    info!(output = %output.display(), "copy-number histogram written");
    Ok(())
}

// ─── Main entry point ─────────────────────────────────────────────────────────

const MULTI_GENE: u32 = u32::MAX;

/// Resolve gene symbols to their `gene_index` (position in `genes`). Backs
/// `--panel-unique-genes`: the returned indices are exempt from the genome-uniqueness
/// filters. Names absent from `genes` are simply not represented (the caller warns).
fn resolve_gene_indices(genes: &[GeneBody], names: &[String]) -> HashSet<u32> {
    if names.is_empty() {
        return HashSet::new();
    }
    let wanted: HashSet<&str> = names.iter().map(String::as_str).collect();
    genes
        .iter()
        .enumerate()
        .filter(|(_, g)| wanted.contains(g.gene_name.as_str()))
        .map(|(i, _)| i as u32)
        .collect()
}

/// Whether a candidate k-mer survives a genome-based filter (the copy-number cap or
/// the edit-distance filter). A k-mer whose gene is exempt via `--panel-unique-genes`
/// always survives; otherwise it survives iff it passes the filter. Cross-gene dedup
/// (panel-uniqueness) is applied earlier and is never bypassed by exemption.
#[inline]
fn survives_genome_filter(gene_idx: u32, exempt: &HashSet<u32>, passes_filter: bool) -> bool {
    exempt.contains(&gene_idx) || passes_filter
}

pub fn build_fusion_index(args: &BuildFusionIndexArgs) -> Result<()> {
    let k = args.kmer_size as usize;
    anyhow::ensure!(k > 0 && k <= 31, "--kmer-size must be between 1 and 31");

    if args.threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads as usize)
            .build_global()
            .unwrap_or_else(|e| tracing::warn!("could not set rayon thread count: {e}"));
    }
    info!(
        threads = if args.threads == 0 {
            rayon::current_num_threads()
        } else {
            args.threads as usize
        },
        "thread pool ready"
    );

    // --max-genome-copies and --copy-histogram-output both depend on the
    // genome-wide copy counts, which only exist when the genome pass runs.
    anyhow::ensure!(
        args.max_genome_copies >= 1,
        "--max-genome-copies must be >= 1"
    );
    if !args.check_genome_uniqueness {
        anyhow::ensure!(
            args.max_genome_copies == 1,
            "--max-genome-copies > 1 requires --check-genome-uniqueness (no genome-wide counts otherwise)"
        );
        anyhow::ensure!(
            args.copy_histogram_output.is_none(),
            "--copy-histogram-output requires --check-genome-uniqueness (the copy counts come from that pass)"
        );
        anyhow::ensure!(
            args.bed_output_by_copies.is_none(),
            "--bed-output-by-copies requires --check-genome-uniqueness (the copy counts come from that pass)"
        );
    }

    info!(path = %args.gene_annotation.display(), "parsing gene annotation...");
    let mut genes = parse_gene_bodies(&args.gene_annotation)?;
    anyhow::ensure!(
        !genes.is_empty(),
        "no gene records found in {}. Supported formats: GTF (.gtf/.gtf.gz) with \
         'gene' feature rows, or GenePred/refFlat (.txt/.txt.gz). Check that the \
         file is not empty and that gene names are present (name2 column for \
         genePredExt, geneName column for refFlat).",
        args.gene_annotation.display()
    );
    info!(n_genes = genes.len(), "gene bodies loaded");

    // FASTA contig order, read from the `.fai`: it drives extraction. The gene order is the
    // fixed chromosome order, whatever the FASTA's (`canonical_gene_order`).
    let seq_list_for_genes = read_fai_sequences(&args.fasta)?;
    canonical_gene_order(&mut genes);

    // Build the gene-annotation index from the full annotation (before the panel filter)
    // so per-copy BEDs can name paralogs that fall outside the --genes panel.
    let gene_annot: Option<GeneIntervals> = if args.bed_output_by_copies.is_some() {
        info!("building gene annotation index for per-copy BED labels...");
        Some(GeneIntervals::build(&genes))
    } else {
        None
    };

    // Every annotated gene body, before the panel filter: a panel gene's pad stops at any of them
    // (`clipped_pad_window`, audit 7 C7-022).
    let mut all_bodies: HashMap<String, Vec<(usize, usize, String)>> = HashMap::new();
    for g in &genes {
        all_bodies
            .entry(g.chrom.clone())
            .or_default()
            .push((g.start, g.end, g.gene_name.clone()));
    }

    // --allow-empty-genes: panel genes waived from the rule that every panel gene keeps a k-mer.
    // A panel gene with no k-mers is uncallable, and nothing downstream can tell it apart from a
    // gene with no supporting reads.
    let waived: BTreeSet<String> = args.allow_empty_genes.iter().cloned().collect();
    let panel: Option<HashSet<String>> = args.genes.as_deref().map(load_gene_list).transpose()?;
    if !waived.is_empty() && panel.is_none() {
        tracing::warn!("--allow-empty-genes has no effect without --genes");
    }
    if let Some(ref allowed) = panel {
        let before = genes.len();
        genes.retain(|g| allowed.contains(g.gene_name.as_str()));
        // A requested gene that matches no annotation record is silently uncallable: it never
        // reaches the index, and nothing downstream can tell it apart from a gene with no
        // supporting reads. Name the offenders — they are usually stale symbol aliases, typos,
        // or identifiers that are not gene symbols at all (e.g. a miRNA cluster).
        let present: HashSet<&str> = genes.iter().map(|g| g.gene_name.as_str()).collect();
        let mut unmatched: Vec<&str> = allowed
            .iter()
            .map(String::as_str)
            .filter(|name| !present.contains(name))
            .collect();
        if !unmatched.is_empty() {
            unmatched.sort_unstable();
            // Fatal before the genome scan, unless waived: the final zero-k-mer check below
            // would refuse these anyway, hours later.
            let refused: Vec<&str> = unmatched
                .iter()
                .copied()
                .filter(|g| !waived.contains(*g))
                .collect();
            if !refused.is_empty() {
                anyhow::bail!(
                    "{} --genes entr{} matched no gene_name in the annotation and would be \
                     ABSENT from the index, so uncallable: {}. These are usually stale symbol \
                     aliases or typos. Fix the gene list, or list them in --allow-empty-genes \
                     to build without them.",
                    refused.len(),
                    if refused.len() == 1 { "y" } else { "ies" },
                    shown_names(&refused)
                );
            }
            tracing::warn!(
                n = unmatched.len(),
                genes = %shown_names(&unmatched),
                "--genes entries matched no gene_name in the annotation; they are ABSENT from \
                 the index (allowed by --allow-empty-genes)"
            );
        }
        info!(
            requested = allowed.len(),
            matched = genes.len(),
            skipped = before - genes.len(),
            "filtered to gene list"
        );
        if genes.is_empty() {
            anyhow::bail!(
                "no genes from --genes matched any gene_name in the annotation; \
                 check that names match exactly (e.g. 'BCR' not 'BCR-ABL1')"
            );
        }
    }

    // Genes exempt from the genome-uniqueness filters via --panel-unique-genes.
    // Their k-mers are retained on panel-uniqueness (cross-gene dedup) alone: the
    // --max-genome-copies cap and --edit-distance-filter are skipped for them, so a
    // repeat-embedded driver (e.g. DUX4 in the D4Z4 macrosatellite) stays callable
    // while the rest of the panel runs at full genome-uniqueness. Resolved against
    // the post-panel gene set so indices line up with the gene_idx values stored in
    // kmer_to_gene (assigned by the enumerate() over `genes` during extraction).
    let panel_unique_idx = resolve_gene_indices(&genes, &args.panel_unique_genes);
    if !args.panel_unique_genes.is_empty() {
        let present: HashSet<&str> = genes.iter().map(|g| g.gene_name.as_str()).collect();
        let mut unmatched: Vec<&str> = args
            .panel_unique_genes
            .iter()
            .map(String::as_str)
            .filter(|name| !present.contains(name))
            .collect();
        // An exemption that names no gene is a mistake in the command (a misspelling, or a space
        // after a comma, which quoting keeps in the name): refused, so a repeat-embedded gene
        // never loses its exemption, and so its k-mers, to one log line (audit 8 G4-3; Mark:
        // an error).
        if !unmatched.is_empty() {
            unmatched.sort_unstable();
            anyhow::bail!(
                "--panel-unique-genes names {} not in the index gene set: {} (names are matched \
                 exactly, spaces included); correct the list",
                if unmatched.len() == 1 {
                    "an entry"
                } else {
                    "entries"
                },
                shown_names(&unmatched)
            );
        }
        if !args.check_genome_uniqueness && args.edit_distance_filter == 0 {
            tracing::warn!(
                "--panel-unique-genes has no effect without --check-genome-uniqueness or \
                 --edit-distance-filter (there is no genome-uniqueness filter to exempt from)"
            );
        }
        info!(
            n_panel_unique_genes = panel_unique_idx.len(),
            "genes exempt from genome-uniqueness filters (kept on panel-uniqueness only)"
        );
    }

    let mut fai = IndexedFasta::open(&args.fasta)
        .with_context(|| format!("failed to open FASTA: {}", args.fasta.display()))?;

    // Step 1 — extract gene-body k-mers and track which gene each belongs to.
    // k-mers found in 2+ gene bodies are marked MULTI_GENE and discarded.
    //
    // We group genes by chromosome and fetch each chromosome sequence once,
    // then slice gene bodies from the in-memory sequence. This avoids 78K
    // individual faidx seeks (one per gene) and replaces them with ~25
    // sequential chromosome reads.
    info!("extracting gene-body k-mers (one chromosome fetch per sequence)...");

    // Build a per-chromosome index: chrom → [(start, end, gene_idx)]
    //
    // --gene-padding symmetrically widens the *extraction* window: the lower bound is
    // clamped to 0 here, and the upper bound is clamped to the contig length at fetch
    // time (`end.min(chrom_seq.len())`). The genes table keeps the true transcript
    // bounds (gene.start/end) — only the k-mers pulled here come from the padded region.
    let pad = args.gene_padding as usize;
    if pad > 0 {
        info!(
            gene_padding = pad,
            "padding gene bodies for k-mer extraction"
        );
    }
    let pads: Vec<PadWindow> = genes
        .iter()
        .map(|gene| {
            let others: Vec<(usize, usize, &str)> = all_bodies
                .get(&gene.chrom)
                .map(|v| v.iter().map(|(s, e, n)| (*s, *e, n.as_str())).collect())
                .unwrap_or_default();
            clipped_pad_window(&gene.gene_name, gene.start, gene.end, pad, &others)
        })
        .collect();
    if pad > 0 {
        let clipped: Vec<&str> = genes
            .iter()
            .zip(&pads)
            .filter(|(_, w)| !w.clipped_by.is_empty())
            .map(|(g, _)| g.gene_name.as_str())
            .collect();
        info!(
            n_genes_pad_clipped = clipped.len(),
            "gene padding stopped at neighbouring annotated gene bodies (gene-stats pad_* columns)"
        );
    }
    let mut genes_by_chrom: HashMap<String, Vec<(usize, usize, u32)>> = HashMap::new();
    for (gene_idx, (gene, w)) in genes.iter().zip(&pads).enumerate() {
        genes_by_chrom.entry(gene.chrom.clone()).or_default().push((
            w.start,
            w.end,
            gene_idx as u32,
        ));
    }

    // Chromosomes are processed in the order they appear in the FASTA index (read above) so
    // that progress is predictable and the standard chroms come first.

    // The extraction loop below is driven by FASTA contigs and skips any that carry no
    // genes, so an annotation whose contig naming disagrees with the reference (Ensembl
    // "1" vs UCSC "chr1" is the usual case) matches NOTHING and silently produces a
    // structurally valid index containing zero k-mers. Nothing downstream catches that:
    // the annotation parses, gene names resolve, `load_index` has no emptiness guard, and
    // `fusions` just reports zero calls on a green run. Fail loudly here instead, and name
    // both sides so the mismatch is obvious.
    let fasta_names: std::collections::HashSet<&str> =
        seq_list_for_genes.iter().map(|(n, _)| n.as_str()).collect();
    let matched_chroms = genes_by_chrom
        .keys()
        .filter(|c| fasta_names.contains(c.as_str()))
        .count();
    if matched_chroms == 0 {
        let mut annot: Vec<&str> = genes_by_chrom.keys().map(|s| s.as_str()).collect();
        annot.sort_unstable();
        let mut fa: Vec<&str> = fasta_names.iter().copied().collect();
        fa.sort_unstable();
        anyhow::bail!(
            "no annotation contig matches any FASTA sequence — the index would contain zero \
             k-mers.\n  annotation contigs (first 5): {:?}\n  FASTA sequences  (first 5): {:?}\n\
             These are usually the same assembly under different naming conventions (Ensembl \
             \"1\" vs UCSC \"chr1\"); use an annotation and reference that agree.",
            &annot[..annot.len().min(5)],
            &fa[..fa.len().min(5)],
        );
    }
    for chrom in genes_by_chrom.keys() {
        if !fasta_names.contains(chrom.as_str()) {
            tracing::warn!(
                chrom = %chrom,
                "annotation contig absent from the FASTA index; its genes contribute no k-mers"
            );
        }
    }

    // Global maps accumulate survivors from all chromosomes.
    let mut kmer_to_gene: HashMap<u64, u32> = HashMap::new();
    // kmer_to_pos stores the 0-based chromosome position of the first occurrence
    // of each k-mer found during gene-body extraction.
    let mut kmer_to_pos: HashMap<u64, (String, u32)> = HashMap::new();
    let mut chroms_done = 0usize;

    for (chrom_name, chrom_len) in &seq_list_for_genes {
        let Some(chrom_genes) = genes_by_chrom.get(chrom_name.as_str()) else {
            continue;
        };

        info!(
            chrom = %chrom_name,
            n_genes = chrom_genes.len(),
            "fetching chromosome for gene k-mer extraction..."
        );

        // A fetch failure is fatal: skipping the chromosome would silently drop its genes'
        // k-mers from the index.
        let chrom_seq = fai
            .fetch(chrom_name, 0, chrom_len.saturating_sub(1))
            .with_context(|| format!("failed to fetch chromosome {chrom_name} from the FASTA"))?;

        // Local map: scoped to this chromosome only. Stays small and cache-hot
        // regardless of how many chromosomes have already been processed.
        let mut local: HashMap<u64, u32> = HashMap::new();
        let mut local_pos: HashMap<u64, u32> = HashMap::new();
        for &(start, end, gene_idx) in chrom_genes {
            let end_clamped = end.min(chrom_seq.len());
            if start >= end_clamped {
                continue;
            }
            for (kmer, offset) in kmer_iter(&chrom_seq[start..end_clamped], k) {
                local
                    .entry(kmer)
                    .and_modify(|v| {
                        if *v != gene_idx {
                            *v = MULTI_GENE;
                        }
                    })
                    .or_insert(gene_idx);
                // Record the chromosome position of the first occurrence only.
                // offset is the true 0-based start position within the slice,
                // so (start + offset) gives the correct chromosome coordinate.
                local_pos.entry(kmer).or_insert((start + offset) as u32);
            }
        }

        // Merge into the global maps WITHOUT pruning first. This used to be
        // `local.retain(|_, v| *v != MULTI_GENE)` before the merge, which dropped
        // within-chromosome ambiguity on the floor: the global map then had no record that
        // the k-mer was ever shared, so a gene on a LATER chromosome hit `or_insert` and
        // claimed it as its own UNIQUE anchor. A k-mer shared by two paralogs on chr17
        // became a unique k-mer for an unrelated gene on chr7 — read-to-gene votes for it,
        // spurious candidates out. Carrying the MULTI_GENE marker into the global map makes
        // that later `or_insert` an `and_modify` instead, so the ambiguity survives to the
        // final prune below. Costs one global entry per ambiguous k-mer until that prune.
        for (kmer, gene_idx) in local {
            let is_new = !kmer_to_gene.contains_key(&kmer);
            kmer_to_gene
                .entry(kmer)
                .and_modify(|v| {
                    *v = MULTI_GENE; // k-mer already seen on a different chromosome
                })
                .or_insert(gene_idx); // gene_idx may itself be MULTI_GENE — that is the point
            if is_new && gene_idx != MULTI_GENE {
                if let Some(&pos) = local_pos.get(&kmer) {
                    kmer_to_pos.insert(kmer, (chrom_name.clone(), pos));
                }
            }
        }

        chroms_done += 1;
        info!(
            chrom = %chrom_name,
            chroms_done,
            n_global = kmer_to_gene.len(),
            "chromosome done"
        );
    }

    // Single final prune for cross-chromosome duplicates.
    kmer_to_gene.retain(|_, v| *v != MULTI_GENE);
    kmer_to_pos.retain(|kmer, _| kmer_to_gene.contains_key(kmer));
    info!(
        n_candidate_kmers = kmer_to_gene.len(),
        "k-mers after cross-gene dedup"
    );

    // Step 2 — optional genome-wide passes: uniqueness check and/or edit-distance
    // neighbor filtering. Both require scanning the full FASTA.
    //
    // --check-genome-uniqueness: removes k-mers that appear more than once
    // genome-wide.
    //
    // --edit-distance-filter N: for every genome k-mer G, enumerates all canonical
    // k-mers within Hamming distance N of G and rejects any that are candidates. Substitution
    // neighbours only: an indel neighbour is never enumerated (C7-081, stated in the help).
    // This "flipped" direction avoids pre-building a large neighbor map; memory is
    // O(n_candidates) rather than O(138 × n_candidates).
    //
    // Both passes are fused into a single parallel scan over genome sequences.
    // Sequences are loaded sequentially, then processed
    // in parallel with rayon, one task per chromosome.

    let mut edit_reject: HashSet<u64> = HashSet::new();
    let mut genome_copies: Option<HashMap<u64, u8>> = None;
    let mut kmer_annot: HashMap<u64, GeneAnnot> = HashMap::new();

    if args.check_genome_uniqueness || args.edit_distance_filter > 0 {
        let seq_list = read_fai_sequences(&args.fasta)?;
        let total_bases: u64 = seq_list.iter().map(|(_, l)| *l as u64).sum();

        let n_threads = if args.threads == 0 {
            rayon::current_num_threads()
        } else {
            args.threads as usize
        };
        info!(
            n_sequences = seq_list.len(),
            total_bases,
            n_candidates = kmer_to_gene.len(),
            n_threads,
            check_genome_uniqueness = args.check_genome_uniqueness,
            edit_distance_filter = args.edit_distance_filter,
            "starting parallel genome scan..."
        );

        // Sort longest sequences first so the largest chromosomes are distributed
        // across threads at startup (longest-job-first scheduling).  Without this,
        // rayon assigns items in FASTA order: one thread gets chr1 (249 MB) while
        // others burn through hundreds of small alt contigs and then sit idle.
        let mut seq_list_sorted = seq_list.clone();
        seq_list_sorted.sort_by_key(|b| std::cmp::Reverse(b.1));

        let fasta_path = args.fasta.clone();
        let ed = args.edit_distance_filter;
        // The scan only asks "is this a candidate?", hundreds of times per genome k-mer, so it
        // uses its own copy of the candidate keys with the k-mer hasher instead of SipHash.
        let candidates: HashSet<u64, crate::fusion_index::KmerBuild> =
            kmer_to_gene.keys().copied().collect();
        let candidates = &candidates;
        let need_counts = args.check_genome_uniqueness;

        // Each parallel task opens its own IndexedFasta (its file cursor is per-reader, so created
        // inside the closure) and fetches exactly one sequence — peak RAM for
        // sequence data is n_threads × largest_contig rather than the full genome.
        //
        // Each task returns:
        //   .0  local_counts: candidate k-mer → copy count on this sequence
        //   .1  local_rejects: candidates with a genome neighbor within ed
        //   .2  local_annot: per-k-mer gene labels for per-copy BED (only when needed)
        type ScanOut = (HashMap<u64, u8>, HashSet<u64>, HashMap<u64, GeneAnnot>);

        // `with_max_len(1)` forces one contig per rayon job. Without it, rayon's
        // count-based range split bundles many contigs into each leaf; with a
        // longest-first sort the leftmost leaf swallows ALL the large chromosomes
        // and back-biased work-stealing strands them on a single thread (the other
        // workers blow through the thousands of tiny ALT/decoy contigs in seconds
        // then sit idle). That made an hg38 build (3366 contigs) run the big
        // chromosomes serially (~15 h) while b37 (85 contigs) parallelized fine.
        // One contig per job makes every chromosome independently stealable, so the
        // longest-first sort actually distributes them across all threads.
        // A worker that cannot read its contig FAILS the build. Skipping it (the old
        // behaviour: a warning and no result) left every copy on that contig uncounted, so a
        // k-mer could survive the uniqueness and edit-distance filters it should have failed.
        let scan_results: Vec<ScanOut> = seq_list_sorted
            .par_iter()
            .with_max_len(1)
            .map(|(seq_name, seq_len)| -> Result<ScanOut> {
                // Each worker opens its own reader; `IndexedFasta` holds a file handle with
                // its own cursor, so workers never contend on a shared seek position.
                let mut fai_local = IndexedFasta::open(&fasta_path)
                    .with_context(|| format!("failed to open the FASTA to scan {seq_name}"))?;
                let seq = fai_local
                    .fetch(seq_name, 0, seq_len.saturating_sub(1))
                    .with_context(|| format!("failed to fetch sequence {seq_name} from the FASTA"))?;

                let mut local_counts: HashMap<u64, u8> = HashMap::new();
                let mut local_rejects: HashSet<u64> = HashSet::new();
                let mut local_annot: HashMap<u64, GeneAnnot> = HashMap::new();

                for (kmer, pos) in kmer_iter(&seq, k) {
                    // Genome-uniqueness copy counting and per-copy BED annotation.
                    if need_counts && candidates.contains(&kmer) {
                        let cnt = local_counts.entry(kmer).or_insert(0);
                        *cnt = cnt.saturating_add(1);

                        if let Some(ref annot) = gene_annot {
                            let entry = local_annot.entry(kmer).or_default();
                            let hits = annot.genes_at(seq_name, pos);
                            if hits.is_empty() {
                                entry.intergenic = true;
                            } else {
                                entry.genes.extend(hits);
                            }
                        }
                    }

                    // Edit-distance filter: enumerate neighbors of this genome k-mer
                    // and reject any that are candidates. The d=1 path avoids allocating a
                    // Vec for every genome k-mer and visits each canonical neighbour once.
                    if ed == 1 {
                        for_each_ed1_neighbor_canonical(kmer, k, |canonical| {
                            if candidates.contains(&canonical) {
                                local_rejects.insert(canonical);
                            }
                        });
                    } else if ed > 1 {
                        // General d>1: accepts a Vec allocation per genome k-mer,
                        // which is tolerable since d>1 is rarely used in practice.
                        for neighbor in hamming_neighbors_canonical(kmer, k, ed) {
                            if candidates.contains(&neighbor) {
                                local_rejects.insert(neighbor);
                            }
                        }
                    }
                }

                info!(seq = %seq_name, rss_mb = crate::mem::current_rss_mb_or_zero(), "sequence scanned");
                Ok((local_counts, local_rejects, local_annot))
            })
            .collect::<Result<Vec<_>>>()?;

        // Merge per-sequence results into the global accumulators.
        let mut genome_counts: HashMap<u64, u8> = HashMap::new();
        for (counts, rejects, annot) in scan_results {
            for (kmer, cnt) in counts {
                let c = genome_counts.entry(kmer).or_insert(0);
                *c = c.saturating_add(cnt);
            }
            edit_reject.extend(rejects);
            for (kmer, ga) in annot {
                let entry = kmer_annot.entry(kmer).or_default();
                entry.genes.extend(ga.genes);
                entry.intergenic |= ga.intergenic;
            }
        }

        if args.check_genome_uniqueness {
            genome_copies = Some(genome_counts);
        }
    }

    // Apply the edit-distance filter now, before stats are written, so that stats
    // reflect the k-mers that will actually end up in the index.
    if args.edit_distance_filter > 0 {
        let before = kmer_to_gene.len();
        // Genes in --panel-unique-genes are exempt: their k-mers survive regardless
        // of a genome neighbor within the edit distance.
        kmer_to_gene.retain(|kmer, gene_idx| {
            survives_genome_filter(*gene_idx, &panel_unique_idx, !edit_reject.contains(kmer))
        });
        kmer_to_pos.retain(|kmer, _| kmer_to_gene.contains_key(kmer));
        info!(
            n_rejected = before - kmer_to_gene.len(),
            n_remaining = kmer_to_gene.len(),
            edit_distance_filter = args.edit_distance_filter,
            "k-mers rejected by edit-distance filter"
        );
    }

    // Per-gene uniqueness stats and the global copy histogram are written here —
    // before the genome-copy retain and the --min-gene-kmers prune — so the maps
    // still hold the full panel-unique set and every gene reports real values.
    if let Some(ref stats_path) = args.gene_stats_output {
        info!(output = %stats_path.display(), "writing per-gene uniqueness TSV...");
        write_gene_stats(
            &genes,
            &pads,
            &kmer_to_gene,
            &kmer_to_pos,
            k,
            genome_copies.as_ref(),
            args.max_genome_copies,
            stats_path,
        )?;
    }
    if let (Some(hist_path), Some(counts)) = (&args.copy_histogram_output, &genome_copies) {
        info!(output = %hist_path.display(), "writing copy-number histogram...");
        write_copy_histogram(counts, hist_path)?;
    }

    // Apply the genome-wide copy filter now that stats are recorded: retain k-mers
    // occurring 1..=max_genome_copies times genome-wide.
    if let Some(ref counts) = genome_copies {
        let max = args.max_genome_copies;
        // Genes in --panel-unique-genes are exempt: their k-mers survive regardless
        // of genome-wide copy number (their true copy count is still recorded in the
        // genome_copies column, so the caller's specificity gates can read it).
        kmer_to_gene.retain(|kmer, gene_idx| {
            let c = counts.get(kmer).copied().unwrap_or(0) as u32;
            survives_genome_filter(*gene_idx, &panel_unique_idx, c >= 1 && c <= max)
        });
        kmer_to_pos.retain(|kmer, _| kmer_to_gene.contains_key(kmer));
        info!(
            n_unique_kmers = kmer_to_gene.len(),
            max_genome_copies = max,
            "k-mers after genome-wide copy filter"
        );
    }

    // Step 3 — drop genes with too few unique k-mers.
    let min_kmers = args.min_gene_kmers;
    if min_kmers > 0 {
        let mut gene_kmer_counts = vec![0u32; genes.len()];
        for &gene_idx in kmer_to_gene.values() {
            gene_kmer_counts[gene_idx as usize] += 1;
        }
        let low_genes: HashSet<u32> = gene_kmer_counts
            .iter()
            .enumerate()
            .filter(|(_, &cnt)| cnt < min_kmers)
            .map(|(i, _)| i as u32)
            .collect();
        let n_removed = low_genes.len();
        kmer_to_gene.retain(|_, gene_idx| !low_genes.contains(gene_idx));
        kmer_to_pos.retain(|kmer, _| kmer_to_gene.contains_key(kmer));
        info!(
            n_genes_removed = n_removed,
            min_kmers, "genes removed due to insufficient unique k-mers"
        );
    }

    // Step 3b — every --genes panel gene must keep at least one k-mer. A gene can lose them all
    // without any single step failing: no annotation match, a contig the FASTA lacks, k-mers
    // shared with another panel gene (including its own body on another contig, as for a gene
    // annotated on both X and Y), or every k-mer removed by the genome-uniqueness,
    // edit-distance or --min-gene-kmers filters. Counted by gene NAME, so a gene with bodies on
    // two contigs is empty only when all of them are.
    let empty_panel_genes: Vec<String> = match &panel {
        None => Vec::new(),
        Some(panel) => {
            let mut per_name: HashMap<&str, u64> = HashMap::new();
            for &gene_idx in kmer_to_gene.values() {
                *per_name
                    .entry(genes[gene_idx as usize].gene_name.as_str())
                    .or_insert(0) += 1;
            }
            let mut empty: Vec<String> = panel
                .iter()
                .filter(|g| per_name.get(g.as_str()).copied().unwrap_or(0) == 0)
                .cloned()
                .collect();
            empty.sort_unstable();
            empty
        }
    };
    {
        let refused: Vec<&str> = empty_panel_genes
            .iter()
            .map(String::as_str)
            .filter(|g| !waived.contains(*g))
            .collect();
        if !refused.is_empty() {
            anyhow::bail!(
                "{} --genes panel gene{} would have no k-mers in the index, so {} be \
                 uncallable: {}. Causes: no annotation record on a contig the FASTA holds, or \
                 every k-mer shared with another panel gene or removed by the genome-uniqueness, \
                 edit-distance or --min-gene-kmers filters (--gene-stats-output shows each \
                 gene's counts). Fix the inputs, exempt a repeat-embedded gene with \
                 --panel-unique-genes, or list the genes in --allow-empty-genes to build \
                 without them.",
                refused.len(),
                if refused.len() == 1 { "" } else { "s" },
                if refused.len() == 1 {
                    "it would"
                } else {
                    "they would"
                },
                refused.join(",")
            );
        }
        if !empty_panel_genes.is_empty() {
            tracing::warn!(
                n = empty_panel_genes.len(),
                genes = %empty_panel_genes.join(","),
                "panel genes with NO k-mers in the index (allowed by --allow-empty-genes); they \
                 are uncallable, and recorded as out_empty_panel_genes in the build parameters"
            );
        }
        let stale: Vec<&str> = waived
            .iter()
            .map(String::as_str)
            .filter(|g| !empty_panel_genes.iter().any(|e| e == g))
            .collect();
        if !stale.is_empty() {
            tracing::warn!(
                genes = %stale.join(","),
                "--allow-empty-genes entries that are not empty in this build; the waiver is unused"
            );
        }
    }

    // Step 4 — write the index, at a staging path beside --output: it is moved into place only
    // once written and stamped, so a failed build never leaves a partial or unstamped index
    // (and a previous index at --output survives it).
    info!(output = %args.output.display(), "writing fusion index...");
    let out = crate::out_file::OutPath::create(&args.output)?;
    write_index(
        &kmer_to_gene,
        &kmer_to_pos,
        &genes,
        genome_copies.as_ref(),
        k,
        args.gene_padding,
        args.edit_distance_filter,
        args.check_genome_uniqueness,
        args.max_genome_copies,
        out.path(),
    )?;

    // Step 4b — the build fingerprint: every parameter that shapes the index, the panel and the
    // annotation by content digest (a path says where a file was, not what it held), the FASTA's
    // contig list, and a digest of the gene table actually written (what --genes, the
    // annotation and the primary-contig filtering produced together).
    {
        use crate::artifact_identity as ai;
        let assembly = ai::Assembly::from_fasta(&args.fasta)?;
        let mut panel_unique = args.panel_unique_genes.clone();
        panel_unique.sort();
        panel_unique.dedup();
        let mut genes_digest = ai::Sha256::new();
        for g in &genes {
            genes_digest.update(
                format!(
                    "{}\t{}\t{}\t{}\t{}\n",
                    g.gene_name, g.chrom, g.strand, g.start, g.end
                )
                .as_bytes(),
            );
        }
        let params = ai::params([
            ("kmer_size", k.to_string()),
            ("min_gene_kmers", args.min_gene_kmers.to_string()),
            (
                "genes_file_sha256",
                match &args.genes {
                    Some(p) => ai::file_sha256(p)?,
                    None => "none".into(),
                },
            ),
            (
                "gene_annotation_sha256",
                ai::file_sha256(&args.gene_annotation)?,
            ),
            ("panel_unique_genes", panel_unique.join(",")),
            (
                "check_genome_uniqueness",
                args.check_genome_uniqueness.to_string(),
            ),
            ("max_genome_copies", args.max_genome_copies.to_string()),
            (
                "edit_distance_filter",
                args.edit_distance_filter.to_string(),
            ),
            ("gene_padding", args.gene_padding.to_string()),
            // The pad stops at neighbouring annotated gene bodies (audit 7 C7-022): an index
            // built before it differs in content at the same gene_padding.
            ("gene_padding_clip", "annotated_bodies".to_string()),
            (
                "fasta_primary_contigs_only",
                assembly.primary_only().to_string(),
            ),
            ("out_n_genes", genes.len().to_string()),
            ("out_n_kmers", kmer_to_gene.len().to_string()),
            ("out_genes_sha256", format!("sha256:{}", genes_digest.hex())),
            ("allow_empty_genes", list_or_none(waived.iter())),
            (
                "out_empty_panel_genes",
                list_or_none(empty_panel_genes.iter()),
            ),
        ]);
        ai::stamp_file(out.path(), ai::KIND_INDEX, &assembly, &params)?;
    }
    out.commit()?;

    // Step 5 — optional BED of merged k-mer intervals (all retained k-mers).
    if let Some(ref bed_path) = args.bed_output {
        info!(output = %bed_path.display(), "writing k-mer coverage BED...");
        write_kmer_bed(&kmer_to_pos, &seq_list_for_genes, k, bed_path)?;
    }

    // Step 5b — optional per-copy-tier BEDs (requires the genome pass).
    if let Some(ref prefix) = args.bed_output_by_copies {
        if let Some(ref counts) = genome_copies {
            info!(prefix = %prefix.display(), "writing per-copy-tier k-mer BEDs...");
            let (annot, names): (Option<&HashMap<u64, GeneAnnot>>, &[String]) = match gene_annot {
                Some(ref gi) => (Some(&kmer_annot), gi.names.as_slice()),
                None => (None, &[]),
            };
            write_kmer_bed_by_copies(
                &kmer_to_pos,
                counts,
                &seq_list_for_genes,
                k,
                args.max_genome_copies,
                prefix,
                annot,
                names,
            )?;
        }
    }

    info!("done");
    Ok(())
}

#[cfg(test)]
mod tests {

    /// The single-strand ed=1 enumeration yields exactly the canonical neighbour set of the
    /// previous two-strand loop, for random k-mers at several k (including palindromes).
    #[test]
    fn ed1_neighbors_match_the_two_strand_enumeration() {
        fn two_strand(kmer: u64, k: usize) -> std::collections::BTreeSet<u64> {
            let mut out = std::collections::BTreeSet::new();
            let rc = reverse_complement(kmer, k);
            for &strand in &[kmer, rc] {
                for pos_k in 0..k {
                    let shift = 2 * (k - 1 - pos_k);
                    let orig = (strand >> shift) & 3;
                    for delta in [1u64, 2, 3] {
                        let nbr = (strand & !(3u64 << shift)) | ((orig ^ delta) << shift);
                        out.insert(nbr.min(reverse_complement(nbr, k)));
                    }
                }
            }
            out
        }
        let mut x: u64 = 0x2545_F491_4F6C_DD1D;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut n = 0;
        for &k in &[1usize, 2, 4, 5, 12, 22, 23, 31] {
            let mask = (1u64 << (2 * k)) - 1;
            let mut kmers: Vec<u64> = (0..2000).map(|_| next() & mask).collect();
            // even-k palindromes: a half followed by its reverse complement
            if k % 2 == 0 {
                for _ in 0..200 {
                    let h = k / 2;
                    let half = next() & ((1u64 << (2 * h)) - 1);
                    kmers.push((half << (2 * h)) | reverse_complement(half, h));
                }
            }
            for kmer in kmers {
                for km in [
                    kmer,
                    reverse_complement(kmer, k),
                    kmer.min(reverse_complement(kmer, k)),
                ] {
                    let mut got = std::collections::BTreeSet::new();
                    let mut calls = 0;
                    for_each_ed1_neighbor_canonical(km, k, |c| {
                        got.insert(c);
                        calls += 1;
                    });
                    assert_eq!(calls, 3 * k);
                    assert_eq!(got, two_strand(km, k), "k={k} kmer={km:#x}");
                    n += 1;
                }
            }
        }
        assert!(n > 40_000);
    }
    use super::*;

    /// The fixed chromosome order (audit 7 C7-062): by number, then X, Y, M, then any other
    /// name; with or without `chr`; never the FASTA's order.
    #[test]
    fn chromosomes_rank_in_a_fixed_order_whatever_the_fasta_lists() {
        let names = [
            "chrUn_KI270302v1",
            "chrM",
            "chr10",
            "chrY",
            "chr2",
            "chrX",
            "chr1",
            "chr22",
            "chr1_KI270706v1_random",
        ];
        let mut sorted = names.to_vec();
        sorted.sort_by_key(|n| (chrom_rank(n), n.to_string()));
        assert_eq!(
            sorted,
            [
                "chr1",
                "chr2",
                "chr10",
                "chr22",
                "chrX",
                "chrY",
                "chrM",
                "chr1_KI270706v1_random",
                "chrUn_KI270302v1",
            ]
        );
        assert_eq!(chrom_rank("7"), chrom_rank("chr7"));
        assert_eq!(chrom_rank("MT"), chrom_rank("chrM"));
    }

    /// A gene list saved with a UTF-8 byte-order mark (as Excel and Notepad write it) loads the
    /// same as one without (audit 7 C7-083): the mark used to stick to the first gene, which then
    /// matched nothing and was reported under a name that printed exactly like the real one.
    #[test]
    fn a_byte_order_mark_does_not_stick_to_the_first_gene() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("panel.txt");
        std::fs::write(&p, "\u{feff}GENEA\nGENEB\n").unwrap();
        let got = load_gene_list(&p).unwrap();
        let want: HashSet<String> = ["GENEA", "GENEB"].iter().map(|s| s.to_string()).collect();
        assert_eq!(got, want);
    }

    /// Unmatched names are shown escaped, so an invisible character in a name is visible.
    #[test]
    fn unmatched_gene_names_show_invisible_characters() {
        let shown = shown_names(&["GENEA", "\u{feff}GENEB", "GENE\u{a0}C"]);
        assert!(shown.contains("\"GENEA\""), "{shown}");
        assert!(shown.contains("\\u{feff}GENEB"), "{shown}");
        assert!(shown.contains("GENE\\u{a0}C"), "{shown}");
    }

    /// The report's gene models: each genePred layout's transcript with its exons and coding
    /// bounds, a GTF transcript assembled from its exon and CDS rows, and the region filter
    /// applied per transcript, never per exon.
    #[test]
    fn transcripts_are_read_with_their_exons_from_every_layout() {
        let dir = tempfile::tempdir().unwrap();
        let gp = dir.path().join("ann.txt");
        std::fs::write(
            &gp,
            "585\tNM_000001\tchr1\t+\t100\t900\t150\t850\t3\t100,400,800,\t200,500,900,\t0\tGENEA\n\
             NR_000002\tchr2\t-\t1000\t2000\t2000\t2000\t2\t1000,1800,\t1100,2000,\t0\tGENEB\tnone\tnone\t-1,-1,\n\
             GENEC\tNM_000003\tchr3\t+\t10\t60\t10\t60\t1\t10,\t60,\n",
        )
        .unwrap();
        let all = parse_transcripts(&gp, &|_, _, _, _| true).unwrap();
        assert_eq!(all.len(), 3);
        assert_eq!(
            all[0],
            Transcript {
                name: "NM_000001".into(),
                gene: "GENEA".into(),
                chrom: "chr1".into(),
                strand: '+',
                start: 100,
                end: 900,
                cds: Some((150, 850)),
                exons: vec![(100, 200), (400, 500), (800, 900)],
                mane: false,
            }
        );
        assert_eq!(
            (all[1].gene.as_str(), all[1].strand, all[1].cds),
            ("GENEB", '-', None)
        );
        assert_eq!(
            (all[2].name.as_str(), all[2].gene.as_str()),
            ("NM_000003", "GENEC")
        );
        let near = parse_transcripts(&gp, &|_, c, s, e| c == "chr1" && s < 450 && e > 420).unwrap();
        assert_eq!(near.len(), 1);
        assert_eq!(near[0].exons.len(), 3, "a transcript keeps every exon");

        let gtf = dir.path().join("ann.gtf");
        std::fs::write(
            &gtf,
            "chr1\tx\tgene\t101\t900\t.\t-\t.\tgene_name \"GENEA\";\n\
             chr1\tx\texon\t801\t900\t.\t-\t.\tgene_name \"GENEA\"; transcript_id \"T1\"; tag \"MANE_Select\";\n\
             chr1\tx\texon\t101\t200\t.\t-\t.\tgene_name \"GENEA\"; transcript_id \"T1\";\n\
             chr1\tx\tCDS\t151\t200\t.\t-\t.\tgene_name \"GENEA\"; transcript_id \"T1\";\n\
             chr1\tx\tCDS\t801\t850\t.\t-\t.\tgene_name \"GENEA\"; transcript_id \"T1\";\n",
        )
        .unwrap();
        let t = parse_transcripts(&gtf, &|_, _, _, _| true).unwrap();
        assert_eq!(t.len(), 1);
        assert_eq!(t[0].exons, vec![(100, 200), (800, 900)]);
        assert_eq!(
            (t[0].start, t[0].end, t[0].cds),
            (100, 900, Some((150, 850)))
        );
        assert_eq!((t[0].gene.as_str(), t[0].strand), ("GENEA", '-'));
        assert!(t[0].mane, "the MANE Select tag is read");
        assert!(!all[0].mane);
        assert!(parse_transcripts(&gtf, &|_, c, _, _| c == "chr2")
            .unwrap()
            .is_empty());
    }

    #[test]
    fn pad_window_stops_at_neighbours_and_ignores_its_own_records() {
        use super::clipped_pad_window as w;
        // Nothing nearby: the full pad, both sides.
        let free = w("P", 1000, 2000, 150, &[]);
        assert_eq!(
            (free.start, free.end, free.left, free.right),
            (850, 2150, 150, 150)
        );
        assert!(free.clipped_by.is_empty());
        // A neighbour 50 bp to the right: the right pad stops at its body.
        let r = w("P", 1000, 2000, 150, &[(2050, 3000, "Q")]);
        assert_eq!((r.end, r.right, r.left), (2050, 50, 150));
        assert_eq!(r.clipped_by, vec!["Q".to_string()]);
        // A neighbour overlapping the gene's own start (an antisense gene): no left pad.
        let o = w("P", 1000, 2000, 150, &[(900, 1100, "AS")]);
        assert_eq!((o.start, o.left), (1000, 0));
        assert_eq!(o.clipped_by, vec!["AS".to_string()]);
        // A gene inside the body, and a record of the gene's own name, stop nothing.
        let i = w(
            "P",
            1000,
            2000,
            150,
            &[(1200, 1300, "IN"), (1990, 2100, "P")],
        );
        assert_eq!(i, free);
        // Several neighbours: the nearest body on each side, all named.
        let m = w(
            "P",
            1000,
            2000,
            150,
            &[(800, 880, "L1"), (700, 950, "L2"), (2100, 2200, "R")],
        );
        assert_eq!((m.start, m.end), (950, 2100));
        assert_eq!(
            m.clipped_by,
            vec!["L1".to_string(), "L2".to_string(), "R".to_string()]
        );
    }

    #[test]
    fn gene_padding_zero_is_identity() {
        assert_eq!(padded_extraction_interval(1000, 2000, 0), (1000, 2000));
    }

    #[test]
    fn gene_padding_expands_symmetrically() {
        assert_eq!(padded_extraction_interval(1000, 2000, 150), (850, 2150));
    }

    #[test]
    fn gene_padding_lower_bound_clamps_to_zero() {
        // Padding wider than the start saturates at 0 (contig start); the upper bound is
        // clamped to the contig length later, at fetch time.
        assert_eq!(padded_extraction_interval(50, 400, 100), (0, 500));
        assert_eq!(padded_extraction_interval(0, 400, 100), (0, 500));
    }

    fn gene(name: &str) -> GeneBody {
        GeneBody {
            gene_name: name.to_string(),
            chrom: "chr1".to_string(),
            start: 0,
            end: 100,
            strand: '+',
        }
    }

    #[test]
    fn resolve_gene_indices_matches_by_name() {
        let genes = [gene("CIC"), gene("DUX4"), gene("SDHA")];
        // single name -> its position in `genes`
        assert_eq!(
            resolve_gene_indices(&genes, &["DUX4".to_string()]),
            HashSet::from([1u32])
        );
        // multiple names, and an unknown name is silently skipped (caller warns)
        assert_eq!(
            resolve_gene_indices(
                &genes,
                &["SDHA".to_string(), "NOPE".to_string(), "CIC".to_string()],
            ),
            HashSet::from([0u32, 2u32])
        );
        // empty list -> empty set (fast path)
        assert!(resolve_gene_indices(&genes, &[]).is_empty());
    }

    #[test]
    fn survives_genome_filter_exempts_panel_unique_genes() {
        let exempt = HashSet::from([1u32]); // e.g. DUX4 at gene_idx 1
                                            // exempt gene survives even when it FAILS the filter (the whole point)
        assert!(survives_genome_filter(1, &exempt, false));
        // non-exempt gene is dropped when it fails the filter
        assert!(!survives_genome_filter(0, &exempt, false));
        // non-exempt gene is kept when it passes the filter
        assert!(survives_genome_filter(0, &exempt, true));
        // exempt gene trivially survives when it also passes
        assert!(survives_genome_filter(1, &exempt, true));
        // with no exemptions, behavior reduces to the filter result
        let none = HashSet::new();
        assert!(!survives_genome_filter(1, &none, false));
        assert!(survives_genome_filter(1, &none, true));
    }

    // ── IndexedFasta ─────────────────────────────────────────────────────────
    //
    // These pin the wrap arithmetic, which is the whole reason this reader can be wrong:
    // a region that straddles line breaks must skip the terminators without shifting the
    // coordinates, and the byte offset of base i is NOT `offset + i` on a wrapped FASTA.

    /// Write a FASTA wrapped at `width` bases per line, plus a correct `.fai`.
    fn write_wrapped(
        dir: &std::path::Path,
        name: &str,
        seq: &str,
        width: usize,
    ) -> std::path::PathBuf {
        let fa = dir.join("t.fa");
        let mut body = String::new();
        for chunk in seq.as_bytes().chunks(width) {
            body.push_str(std::str::from_utf8(chunk).unwrap());
            body.push('\n');
        }
        std::fs::write(&fa, format!(">{name}\n{body}")).unwrap();
        std::fs::write(
            dir.join("t.fa.fai"),
            format!(
                "{name}\t{}\t{}\t{}\t{}\n",
                seq.len(),
                name.len() + 2,
                width,
                width + 1
            ),
        )
        .unwrap();
        fa
    }

    #[test]
    fn indexed_fasta_reads_across_line_wraps() {
        let dir = tempfile::tempdir().unwrap();
        // 130 bases wrapped at 60 → three lines (60, 60, 10).
        let seq: String = (0..130).map(|i| b"ACGT"[i % 4] as char).collect();
        let fa = write_wrapped(dir.path(), "chr1", &seq, 60);
        let mut f = IndexedFasta::open(&fa).unwrap();

        // Whole sequence, terminators stripped.
        assert_eq!(f.fetch("chr1", 0, 129).unwrap(), seq.as_bytes());
        // A window entirely inside the first line.
        assert_eq!(f.fetch("chr1", 5, 9).unwrap(), seq.as_bytes()[5..=9]);
        // A window straddling the first wrap — the newline must not shift anything.
        assert_eq!(f.fetch("chr1", 55, 65).unwrap(), seq.as_bytes()[55..=65]);
        // A window straddling two wraps.
        assert_eq!(f.fetch("chr1", 55, 125).unwrap(), seq.as_bytes()[55..=125]);
        // The short final line.
        assert_eq!(
            f.fetch("chr1", 120, 129).unwrap(),
            seq.as_bytes()[120..=129]
        );
    }

    #[test]
    fn indexed_fasta_clamps_and_rejects() {
        let dir = tempfile::tempdir().unwrap();
        let seq: String = (0..50).map(|i| b"ACGT"[i % 4] as char).collect();
        let fa = write_wrapped(dir.path(), "chr1", &seq, 20);
        let mut f = IndexedFasta::open(&fa).unwrap();

        // An end past the sequence clamps rather than over-reading.
        assert_eq!(f.fetch("chr1", 45, 9_999).unwrap(), seq.as_bytes()[45..=49]);
        // A begin past the end yields nothing.
        assert!(f.fetch("chr1", 50, 60).unwrap().is_empty());
        // An unknown name is an Err — the case rust-htslib's fetch_seq turned into a SIGSEGV.
        let e = f.fetch("nope", 0, 10).unwrap_err().to_string();
        assert!(e.contains("not in the FASTA index"), "got: {e}");
        assert_eq!(f.sequences(), vec![("chr1".to_string(), 50)]);
    }

    /// A bgzipped FASTA's `.fai` offsets address the uncompressed stream, so seeking to them in
    /// the file on disk reads compressed bytes as bases. The reader refuses it at open; the same
    /// sequence uncompressed opens and reads as before.
    #[test]
    fn indexed_fasta_refuses_a_compressed_fasta() {
        let dir = tempfile::tempdir().unwrap();
        let seq: String = (0..130).map(|i| b"ACGT"[i % 4] as char).collect();
        let fa = write_wrapped(dir.path(), "chr1", &seq, 60);
        let text = std::fs::read_to_string(&fa).unwrap();
        let gz = dir.path().join("t.fa.gz");
        std::fs::write(&gz, two_member_gzip(&text)).unwrap();
        std::fs::copy(dir.path().join("t.fa.fai"), dir.path().join("t.fa.gz.fai")).unwrap();
        let e = IndexedFasta::open(&gz)
            .err()
            .expect("a compressed FASTA is refused");
        let e = e.to_string();
        assert!(
            e.contains("compressed") && e.contains("t.fa.gz"),
            "got: {e}"
        );
        let mut plain = IndexedFasta::open(&fa).unwrap();
        assert_eq!(plain.fetch("chr1", 0, 129).unwrap(), seq.as_bytes());
    }

    /// `text` split in two at a line boundary, each half its own gzip member — the shape of a
    /// bgzipped file, whose BGZF blocks are concatenated gzip members.
    fn two_member_gzip(text: &str) -> Vec<u8> {
        use std::io::Write;
        let lines: Vec<&str> = text.split_inclusive('\n').collect();
        let (a, b) = lines.split_at(lines.len() / 2);
        let mut out = Vec::new();
        for half in [a, b] {
            let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
            enc.write_all(half.concat().as_bytes()).unwrap();
            out.extend(enc.finish().unwrap());
        }
        out
    }

    /// A bgzipped annotation is many gzip members. A single-member decoder stops after the
    /// first and the genes in the rest vanish without an error; every gene must be parsed.
    #[test]
    fn a_multi_member_gzip_annotation_parses_every_gene() {
        let dir = tempfile::tempdir().unwrap();
        let n = 40;
        let gtf: String = (0..n)
            .map(|i| {
                format!(
                    "chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"G{i}\";\n",
                    i * 1000 + 1,
                    i * 1000 + 500
                )
            })
            .collect();
        let refflat: String = (0..n)
            .map(|i| {
                format!(
                    "G{i}\tNM_{i}\tchr1\t+\t{}\t{}\t{}\t{}\t1\t{},\t{},\n",
                    i * 1000,
                    i * 1000 + 500,
                    i * 1000,
                    i * 1000 + 500,
                    i * 1000,
                    i * 1000 + 500
                )
            })
            .collect();
        for (name, text) in [("genes.gtf", &gtf), ("refFlat.txt", &refflat)] {
            let plain = dir.path().join(name);
            std::fs::write(&plain, text).unwrap();
            let gz = dir.path().join(format!("{name}.gz"));
            std::fs::write(&gz, two_member_gzip(text)).unwrap();
            let want = parse_gene_bodies(&plain).unwrap();
            assert_eq!(want.len(), n, "{name}: the plain file parses every gene");
            let got = parse_gene_bodies(&gz).unwrap();
            let names = |g: &[GeneBody]| g.iter().map(|b| b.gene_name.clone()).collect::<Vec<_>>();
            assert_eq!(names(&got), names(&want), "{name}.gz parses every member");
        }
    }

    #[test]
    fn indexed_fasta_handles_crlf_line_endings() {
        let dir = tempfile::tempdir().unwrap();
        let seq: String = (0..40).map(|i| b"ACGT"[i % 4] as char).collect();
        let fa = dir.path().join("t.fa");
        // 20 bases per line, CRLF terminated → line_width = 22.
        std::fs::write(
            &fa,
            format!(">chr1\r\n{}\r\n{}\r\n", &seq[..20], &seq[20..]),
        )
        .unwrap();
        std::fs::write(dir.path().join("t.fa.fai"), "chr1\t40\t7\t20\t22\n").unwrap();
        let mut f = IndexedFasta::open(&fa).unwrap();
        assert_eq!(f.fetch("chr1", 0, 39).unwrap(), seq.as_bytes());
        assert_eq!(f.fetch("chr1", 18, 22).unwrap(), seq.as_bytes()[18..=22]);
    }
}
