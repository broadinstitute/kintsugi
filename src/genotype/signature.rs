//! Signature derivation for `kintsugi genotype`.
//!
//! A signature is the set of genome-novel k-mers a specific fusion junction manufactures,
//! derived from files a `fusions` run already writes. A pair fusion's comes from the novel-runs
//! TSV (`--fusion-novel-kmers-output`) and the junction calls TSV (`--fusion-junction-calls`),
//! with the contigs FASTA (`--fusion-contigs-output`) optionally beside them; a bridged
//! fusion's comes from the breakends TSV (`--fusion-breakends-output`), one per arm (see
//! "Bridged fusions" below). There is no separate signature artifact to build or version —
//! the derivation is deterministic, so keeping the diagnostic run's outputs IS keeping the
//! signature.
//!
//! Two rules make the k-mer set junction-specific rather than merely genome-novel:
//!
//! - **Contig selection**: only `role=junction` contigs contribute, PASSing ones by
//!   default. `--pair` narrows to one gene pair; `--pair` + `--contig` selects a single
//!   contig REGARDLESS of its verdict — the escape hatch for a junction the caller
//!   rejected on support that a reviewer still wants to monitor. The source verdicts ride
//!   into the provenance either way, so a signature built from a rejected contig says so.
//!
//! - **The junction-window rule**: within a selected contig, only k-mer windows that SPAN
//!   the junction contribute — windows covering the junction interval the caller read off
//!   the contig's two walls (the junction TSV's / FASTA header's `junction_interval`): a
//!   base gene B does not spell and a base gene A does not spell, so with microhomology the
//!   window spans every shared base. A junction-manufactured k-mer must cross the
//!   breakpoint. Everything else is novelty a fusion-negative library can carry too: a novel
//!   run elsewhere on the contig is a reference gap (a germline insertion allele the
//!   reference lacks), and the non-crossing windows of a run that does cross are a germline
//!   SNV or indel within k-1 bases of the breakpoint, novel only because of the variant and
//!   present in every wild-type molecule carrying it. The rule is per WINDOW, not per run:
//!   such a variant makes its windows contiguous with the junction's, so a run-level rule
//!   let them in. Filtering on position removes both failure modes structurally, without
//!   control libraries. The junction is the interval, never `junction_offset` (the first
//!   gene-B-labelled k-mer, which an index gap or that same variant moves off the
//!   breakpoint); a contig whose interval was not measured (no `--reference` in the
//!   diagnostic run) contributes nothing, with a warning.
//!
//! Control subtraction (`--control`) remains available as belt-and-braces on top: any
//! k-mer observed anywhere in a control's novel TSV is removed. Running without controls
//! warns and is recorded in the provenance rather than refused.

use anyhow::{bail, Context, Result};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::{Path, PathBuf};

/// One junction-crossing novel run that contributed k-mers.
pub struct SignatureRun {
    pub contig: usize,
    /// Run start on the contig (from the novel TSV).
    pub offset: usize,
    pub seq: String,
    /// Where the junction falls WITHIN this run: the first base gene B's reference spells
    /// (the junction interval's `lo + 1`), minus the run offset. The bases left of it are
    /// gene-A arm sequence, right of it gene-B (microhomology on the B side) — the flanks
    /// that pin arm orientation against the reference (`--reference`).
    pub junction_in_run: usize,
    /// Whether `junction_in_run` is drawn and reasoned from. True on the pair path. False
    /// for a bridge arm, whose straddle the report draws without a junction line and whose
    /// arms are not reconstructed — there `junction_in_run` is a placeholder.
    pub junction_known: bool,
    /// How the report draws this run's junction. Display only: the scan, the verdict and
    /// the results TSV never read it.
    pub view: RunView,
}

/// The report's picture of one run's junction: the interval a window must cover, and what
/// spells the bases either side of it. Display only.
#[derive(Default, Clone, Debug, PartialEq, Eq)]
pub struct RunView {
    /// The junction interval in RUN coordinates (0-based, inclusive): the last base the
    /// right side does not spell and the first base the left side does not spell, so the
    /// bases strictly between are shared by both (microhomology). The same interval the
    /// junction-window rule applied; `None` only where nothing was measured.
    pub interval: Option<(usize, usize)>,
    /// What spells the bases left and right of the junction, in the run as written: two
    /// genes on the pair path, the gene and the bridging segment on a bridge arm. `None`
    /// when the input does not say which side is which.
    pub sides: Option<[RunSide; 2]>,
}

/// One side of a drawn junction: its label and the reference base adjacent to the junction
/// on that side, when the source records it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RunSide {
    pub label: String,
    pub locus: Option<(String, u64)>,
}

/// Where a signature came from, as the report states it. Display only, like [`RunView`].
#[derive(Default, Clone, Debug, PartialEq, Eq)]
pub struct Provenance {
    /// (diagnostic sample_id, source file) for every input that contributed, deduplicated:
    /// the novel-runs TSV on the pair path, the breakends TSV for a bridge arm.
    pub diagnostic: Vec<(String, String)>,
    /// The signature was narrowed to one named contig with `--pair` + `--contig`, the only
    /// way a source the caller rejected can reach a signature.
    pub explicit: bool,
    /// A bridge arm's source: the breakend, not a junction contig.
    pub breakend: Option<SourceBreakend>,
}

/// The breakend a bridge arm's signature was read from.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SourceBreakend {
    pub bridge_id: String,
    pub breakend_id: String,
    /// The breakend row's own verdict in the diagnostic run.
    pub verdict: String,
}

/// Everything the scanner and the report need to know about one fusion's signature.
pub struct Signature {
    /// Normalised `A::B` label (gene names sorted, matching neither file's order in
    /// particular — the two inputs may disagree on order and must still join).
    pub pair: String,
    pub runs: Vec<SignatureRun>,
    /// canonical k-mer -> (run index, k-mer start within that run). First occurrence
    /// wins on the (rare) collision; the position is for block-contiguity scoring, and
    /// any one placement serves that.
    pub kmers: HashMap<u64, (usize, usize)>,
    /// (contig, verdict) of every selected source contig — including rejected ones
    /// selected via `--contig`, which the report must disclose. Empty for a bridge arm,
    /// whose source is a breakend ([`Provenance::breakend`]), not a junction contig.
    pub source_contigs: Vec<(usize, String)>,
    /// Junction-contig runs with no window spanning the junction (reference-gap novelty),
    /// and the k-mers the junction-window rule removed: every k-mer of those runs plus the
    /// non-spanning windows of the runs that do cross, counted as DISTINCT k-mers not in the
    /// signature, the unit of `kmers_total` and `n_subtracted` (audit 7 C7-094: it counted
    /// windows, repeats included). Disclosed, not silent.
    pub n_dropped_runs: usize,
    pub n_dropped_kmers: usize,
    /// K-mers removed by `--control` subtraction.
    pub n_subtracted: usize,
    /// Breakpoint coordinates from the junction calls TSV, for display.
    pub breakpoints: Vec<(String, u64, String, u64)>,
    /// Where the signature came from, for the report. Display only.
    pub provenance: Provenance,
    /// Why the signature has no k-mer left to scan for, when it has none (every run dropped by
    /// the junction-window rule, every k-mer control-subtracted, or a bridge arm with no usable
    /// straddle). Such a signature still gets its row, verdict `unassessable`, and this is the
    /// reason given (GS-4): dropping it left the event absent from the results, which a reader
    /// cannot tell from an event never asked about. `None` while it has k-mers.
    pub emptied: Option<String>,
}

/// The warning a pair derivation without `--control` records (results TSV, log). The HTML
/// report states the same fact neutrally instead, so it matches on this exact text.
pub const NO_CONTROLS_WARNING: &str = "no --control libraries were subtracted. The \
    junction-window rule already removes germline novelty (reference gaps, variants near the \
    breakpoint) by position; controls are the belt-and-braces on top. This run's provenance \
    records the omission.";

/// What was derived, plus everything the outputs must say about how.
pub struct Derivation {
    pub signatures: Vec<Signature>,
    pub warnings: Vec<String>,
}

fn norm_pair(a: &str, b: &str) -> String {
    if a <= b {
        format!("{a}::{b}")
    } else {
        format!("{b}::{a}")
    }
}

/// Header-indexed TSV rows. Every consumer here joins by column NAME, so column order
/// changes in the caller's outputs cannot silently shift fields.
fn tsv_rows(path: &Path) -> Result<(HashMap<String, usize>, Vec<Vec<String>>)> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("failed to read {}", path.display()))?;
    let mut lines = text.lines();
    let header = lines
        .next()
        .with_context(|| format!("{} is empty", path.display()))?;
    let idx: HashMap<String, usize> = header
        .split('\t')
        .enumerate()
        .map(|(i, c)| (c.to_string(), i))
        .collect();
    let rows = lines
        .filter(|l| !l.is_empty())
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect();
    Ok((idx, rows))
}

/// A column that only the report reads: its value, or `NA` when the input predates it.
fn optional_col<'a>(row: &'a [String], idx: &HashMap<String, usize>, name: &str) -> &'a str {
    idx.get(name)
        .and_then(|&i| row.get(i))
        .map_or("NA", String::as_str)
}

fn col<'a>(
    row: &'a [String],
    idx: &HashMap<String, usize>,
    name: &str,
    path: &Path,
) -> Result<&'a str> {
    let i = *idx
        .get(name)
        .with_context(|| format!("{} has no `{name}` column", path.display()))?;
    row.get(i)
        .map(String::as_str)
        .with_context(|| format!("{}: short row (no `{name}`)", path.display()))
}

/// A junction interval as the caller writes it (`lo-hi`, 0-based inclusive offsets; `NA`
/// when not measured).
fn parse_interval(v: &str, path: &Path) -> Result<Option<(usize, usize)>> {
    if v == "NA" {
        return Ok(None);
    }
    let parsed = v
        .split_once('-')
        .and_then(|(lo, hi)| Some((lo.parse::<usize>().ok()?, hi.parse::<usize>().ok()?)))
        .filter(|(lo, hi)| lo < hi);
    match parsed {
        Some(iv) => Ok(Some(iv)),
        None => bail!(
            "{}: junction interval `{v}` is not `lo-hi` (0-based, lo < hi) or NA",
            path.display()
        ),
    }
}

/// The column a junction interval lives in, required: an input written before the caller
/// persisted the interval cannot be position-filtered, and guessing from `junction_offset`
/// is the failure the interval exists to fix.
fn interval_col(idx: &HashMap<String, usize>, name: &str, path: &Path) -> Result<usize> {
    idx.get(name).copied().with_context(|| {
        format!(
            "{} has no `{name}` column: it was written by a `fusions` run older than this \
             genotype, which keeps only k-mer windows spanning the junction and needs the \
             junction's interval to do so. Re-run `fusions` (with --reference) to regenerate it.",
            path.display()
        )
    })
}

/// The k-mer starts, within a sequence starting at contig offset `off` and `len` bases
/// long, whose window covers the junction interval `(lo, hi)` (inclusive): a start at or
/// before `lo` whose window reaches `hi`, as offsets into the sequence. `None` when no
/// window of the sequence spans it.
fn spanning_starts(
    off: usize,
    len: usize,
    k: usize,
    (lo, hi): (usize, usize),
) -> Option<std::ops::RangeInclusive<usize>> {
    let last_start = (off + len).checked_sub(k)?;
    let first = off.max((hi + 1).saturating_sub(k));
    let last = lo.min(last_start);
    (first <= last).then(|| (first - off)..=(last - off))
}

/// One junction a contig carries: the caller's k-mer junction offset, and the interval a
/// crossing window must cover (`None` when the caller could not read the walls).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Junction {
    offset: usize,
    interval: Option<(usize, usize)>,
}

/// (pair, contig) -> the junctions on that contig, plus per-pair breakpoints.
/// A contig may carry several isoform rows; a run crossing ANY of them contributes.
struct JunctionMap {
    offsets: HashMap<(String, usize), Vec<Junction>>,
    breakpoints: HashMap<String, Vec<(String, u64, String, u64)>>,
    /// (pair, contig, interval) -> the junction row's two sides, gene A first, each with
    /// its breakpoint base. Display only: what the report labels a drawn junction with.
    sides: HashMap<(String, usize, (usize, usize)), [RunSide; 2]>,
}

fn read_junctions(path: &Path) -> Result<JunctionMap> {
    let (idx, rows) = tsv_rows(path)?;
    let iv_col = interval_col(&idx, "junction_interval", path)?;
    let mut offsets: HashMap<(String, usize), Vec<Junction>> = HashMap::new();
    let mut breakpoints: HashMap<String, Vec<(String, u64, String, u64)>> = HashMap::new();
    let mut sides: HashMap<(String, usize, (usize, usize)), [RunSide; 2]> = HashMap::new();
    for row in &rows {
        let pair = norm_pair(
            col(row, &idx, "gene_a", path)?,
            col(row, &idx, "gene_b", path)?,
        );
        let contig: usize = col(row, &idx, "contig_idx", path)?.parse()?;
        let jx: usize = col(row, &idx, "junction_offset", path)?.parse()?;
        let interval = parse_interval(
            row.get(iv_col).with_context(|| {
                format!("{}: short row (no `junction_interval`)", path.display())
            })?,
            path,
        )?;
        offsets
            .entry((pair.clone(), contig))
            .or_default()
            .push(Junction {
                offset: jx,
                interval,
            });
        if let Some(iv) = interval {
            // A side's breakpoint is shown only when the row has one (`NA` is not a base).
            let side = |gene: &str, chrom: &str, pos: &str| -> Result<RunSide> {
                let (chrom, pos) = (col(row, &idx, chrom, path)?, col(row, &idx, pos, path)?);
                Ok(RunSide {
                    label: col(row, &idx, gene, path)?.to_string(),
                    locus: pos.parse().ok().map(|p| (chrom.to_string(), p)),
                })
            };
            sides.entry((pair.clone(), contig, iv)).or_insert([
                side("gene_a", "chrom_a", "breakpoint_a")?,
                side("gene_b", "chrom_b", "breakpoint_b")?,
            ]);
        }
        let bp = (
            col(row, &idx, "chrom_a", path)?.to_string(),
            col(row, &idx, "breakpoint_a", path)?.parse().unwrap_or(0),
            col(row, &idx, "chrom_b", path)?.to_string(),
            col(row, &idx, "breakpoint_b", path)?.parse().unwrap_or(0),
        );
        let v = breakpoints.entry(pair).or_default();
        if !v.contains(&bp) {
            v.push(bp);
        }
    }
    Ok(JunctionMap {
        offsets,
        breakpoints,
        sides,
    })
}

pub struct DeriveParams<'a> {
    pub novel: &'a [PathBuf],
    pub junctions: &'a [PathBuf],
    /// Optional contigs FASTA per novel input (same order). The junction calls TSV only
    /// carries the REPRESENTATIVE contig of a merged junction; the FASTA's headers carry
    /// `junction=` for every junction contig, so supplying it recovers the novel runs of
    /// merged-away sibling contigs that the TSV cannot position-filter.
    pub contigs: &'a [PathBuf],
    pub controls: &'a [PathBuf],
    pub pair: Option<&'a str>,
    pub contig: Option<usize>,
    pub k: usize,
}

/// Junctions from a contigs FASTA's headers: `>SAMPLE A::B ... contig=N ... junction=M ...
/// junction_interval=LO-HI` — every junction contig has one, merged or not. A header with
/// no `junction_interval` token (written before the caller persisted it) reads as not
/// measured.
fn read_contig_junctions(
    path: &Path,
    into: &mut HashMap<(String, usize), Vec<Junction>>,
    sides: &mut HashMap<(String, usize, (usize, usize)), [RunSide; 2]>,
) -> Result<()> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("failed to read {}", path.display()))?;
    for line in text.lines().filter(|l| l.starts_with('>')) {
        let Some(pair_raw) = line.split_whitespace().nth(1) else {
            continue;
        };
        let mut genes = pair_raw.splitn(2, "::");
        let (Some(a), Some(b)) = (genes.next(), genes.next()) else {
            continue;
        };
        let field = |name: &str| {
            line.split_whitespace()
                .find_map(|t| t.strip_prefix(&format!("{name}=")).map(str::to_string))
        };
        let (Some(c), Some(j)) = (field("contig"), field("junction")) else {
            continue;
        };
        let (Ok(c), Ok(j)) = (c.parse::<usize>(), j.parse::<usize>()) else {
            continue;
        };
        let interval = match field("junction_interval") {
            Some(v) if v != "none" => parse_interval(&v, path)?,
            _ => None,
        };
        let jx = Junction {
            offset: j,
            interval,
        };
        let v = into.entry((norm_pair(a, b), c)).or_default();
        if !v.contains(&jx) {
            v.push(jx);
        }
        // The contig's sides as written (audit 7 C7-062): the 5' gene on the left when the header
        // says it is written 5'->3', else the pair's own order (the contig as stored). No loci:
        // the FASTA has none. A junction row's sides (with loci) are read first and kept.
        if let Some(iv) = interval {
            let left = field("five_prime_gene").filter(|g| g != "NA");
            let (l, r) = match left.as_deref() {
                Some(g) if g == b => (b, a),
                _ => (a, b),
            };
            sides
                .entry((norm_pair(a, b), c, iv))
                .or_insert([l, r].map(|g| RunSide {
                    label: g.to_string(),
                    locus: None,
                }));
        }
    }
    Ok(())
}

pub fn derive(p: &DeriveParams) -> Result<Derivation> {
    if p.novel.len() != p.junctions.len() {
        bail!(
            "--novel and --junctions must pair up: got {} novel TSV(s) and {} junction \
             TSV(s). Pass one --junctions for each --novel, in the same order — both come \
             from the same fusions run.",
            p.novel.len(),
            p.junctions.len()
        );
    }
    if !p.contigs.is_empty() && p.contigs.len() != p.novel.len() {
        bail!(
            "--contigs, when given, must pair up with --novel: got {} contigs FASTA(s) \
             for {} novel TSV(s).",
            p.contigs.len(),
            p.novel.len()
        );
    }
    let want_pair = p.pair.map(|s| {
        let mut it = s.splitn(2, "::");
        let a = it.next().unwrap_or_default();
        let b = it.next().unwrap_or_default();
        norm_pair(a, b)
    });
    if let (Some(w), true) = (&want_pair, p.pair.is_some()) {
        if !w.contains("::") || w.starts_with("::") || w.ends_with("::") {
            bail!(
                "--pair must look like GENEA::GENEB, got `{}`",
                p.pair.unwrap()
            );
        }
    }

    let mut warnings: Vec<String> = Vec::new();
    // pair -> accumulating signature parts. BTreeMap so output order is stable.
    let mut acc: BTreeMap<String, Signature> = BTreeMap::new();
    // Per pair, every k-mer the junction-window rule dropped (distinct; C7-094).
    let mut dropped: BTreeMap<String, HashSet<u64>> = BTreeMap::new();

    for (i, (novel_path, jx_path)) in p.novel.iter().zip(p.junctions).enumerate() {
        let mut jx = read_junctions(jx_path)?;
        if let Some(fa) = p.contigs.get(i) {
            read_contig_junctions(fa, &mut jx.offsets, &mut jx.sides)?;
        }
        let (idx, rows) = tsv_rows(novel_path)?;
        for row in &rows {
            if col(row, &idx, "role", novel_path)? != "junction" {
                continue;
            }
            let pair = norm_pair(
                col(row, &idx, "gene_a", novel_path)?,
                col(row, &idx, "gene_b", novel_path)?,
            );
            if let Some(w) = &want_pair {
                if &pair != w {
                    continue;
                }
            }
            let contig: usize = col(row, &idx, "contig", novel_path)?.parse()?;
            let filter = col(row, &idx, "contig_filter", novel_path)?.to_string();
            // Default: PASS contigs only. --contig selects one specific contig of the
            // named pair regardless of verdict — but never widens to ALL rejected ones.
            match p.contig {
                Some(want) if contig != want => continue,
                Some(_) => {}
                None if filter != "PASS" => continue,
                None => {}
            }
            let offset: usize = col(row, &idx, "offset", novel_path)?.parse()?;
            let seq = col(row, &idx, "seq", novel_path)?.to_string();
            // The k the run was written with: a run of `n` k-mers spans `n + k - 1` bases. A
            // different k derives a different signature from the same run, silently.
            let n_kmers: usize = col(row, &idx, "n_kmers", novel_path)?.parse()?;
            if seq.len() + 1 != n_kmers + p.k {
                anyhow::bail!(
                    "--kmer-size {} does not match {}: its run of {} k-mers spans {} bases, so it \
                     was written with k = {}; pass that k (the diagnostic `fusions` run's)",
                    p.k,
                    novel_path.display(),
                    n_kmers,
                    seq.len(),
                    (seq.len() + 1).saturating_sub(n_kmers)
                );
            }
            let Some(jxs) = jx.offsets.get(&(pair.clone(), contig)) else {
                // Once per contig, not once per row — and say what fixes it.
                let w = format!(
                    "{pair} contig {contig}: no junction row in {} — its novel runs \
                     cannot be position-filtered and were SKIPPED. A junction merged \
                     into a sibling contig has no row of its own; pass the run's \
                     --contigs FASTA to recover it.",
                    jx_path.display()
                );
                if !warnings.contains(&w) {
                    warnings.push(w);
                }
                continue;
            };
            let measured: Vec<(usize, usize)> = jxs.iter().filter_map(|j| j.interval).collect();
            if measured.is_empty() {
                let w = format!(
                    "{pair} contig {contig}: its junction interval was not measured \
                     (junction_interval NA — the diagnostic `fusions` run had no --reference, \
                     or the contig's walls could not be read), so no k-mer window can be \
                     shown to span the junction; its novel runs were SKIPPED"
                );
                if !warnings.contains(&w) {
                    warnings.push(w);
                }
                continue;
            }
            let sig = acc.entry(pair.clone()).or_insert_with(|| Signature {
                pair: pair.clone(),
                runs: Vec::new(),
                kmers: HashMap::new(),
                source_contigs: Vec::new(),
                n_dropped_runs: 0,
                n_dropped_kmers: 0,
                n_subtracted: 0,
                breakpoints: jx.breakpoints.get(&pair).cloned().unwrap_or_default(),
                provenance: Provenance {
                    explicit: p.contig.is_some(),
                    ..Provenance::default()
                },
                emptied: None,
            });
            if !sig.source_contigs.contains(&(contig, filter.clone())) {
                sig.source_contigs.push((contig, filter.clone()));
            }
            // Display only: the diagnostic sample this run came from (absent column: NA).
            let source = (
                optional_col(row, &idx, "sample_id").to_string(),
                novel_path.display().to_string(),
            );
            if !sig.provenance.diagnostic.contains(&source) {
                sig.provenance.diagnostic.push(source);
            }
            // The junction-window rule: the first junction of this contig some window of
            // the run spans, and exactly those windows.
            let crossing = measured.iter().find_map(|&iv| {
                spanning_starts(offset, seq.len(), p.k, iv).map(|starts| (iv, starts))
            });
            let Some(((lo, hi), starts)) = crossing else {
                sig.n_dropped_runs += 1;
                dropped
                    .entry(pair.clone())
                    .or_default()
                    .extend(crate::kmer::kmer_iter(seq.as_bytes(), p.k).map(|(h, _)| h));
                continue;
            };
            let run_idx = sig.runs.len();
            let drop = dropped.entry(pair.clone()).or_default();
            for (km, pos) in crate::kmer::kmer_iter(seq.as_bytes(), p.k) {
                if starts.contains(&pos) {
                    sig.kmers.entry(km).or_insert((run_idx, pos));
                } else {
                    drop.insert(km);
                }
            }
            // The drawn sides, in the run's own orientation: the contig as written (audit 7
            // C7-062), which reads the junction row's genes in the row's order (5'->3' where
            // the row has a 5' partner, else pair-key order, the contig as stored), each with
            // its breakpoint. A FASTA-only sibling has no row: its sides come from its FASTA
            // header (`five_prime_gene`; `read_contig_junctions`), without loci; with neither,
            // the novel row's genes in pair-key order, without loci. Before, the novel row's
            // first gene was always drawn on the left: the contig as stored.
            let (gene_a, gene_b) = (
                col(row, &idx, "gene_a", novel_path)?,
                col(row, &idx, "gene_b", novel_path)?,
            );
            let sides = match jx.sides.get(&(pair.clone(), contig, (lo, hi))) {
                Some(row_sides) => row_sides.clone(),
                None => [gene_a, gene_b].map(|g| RunSide {
                    label: g.to_string(),
                    locus: None,
                }),
            };
            sig.runs.push(SignatureRun {
                contig,
                junction_in_run: lo + 1 - offset,
                junction_known: true,
                view: RunView {
                    interval: Some((lo - offset, hi - offset)),
                    sides: Some(sides),
                },
                offset,
                seq,
            });
        }
    }

    // Bailing loses the warnings unless they ride in the error.
    let why =
        |warnings: &[String]| -> String { warnings.iter().map(|w| format!("\n  - {w}")).collect() };
    if let Some(w) = &want_pair {
        if !acc.contains_key(w) {
            bail!(
                "--pair {w}: no junction novel runs matched{}. The pair must appear in \
                 the novel TSV with role=junction{}, with a measured junction interval.{}",
                p.contig
                    .map(|c| format!(" (with --contig {c})"))
                    .unwrap_or_default(),
                if p.contig.is_some() {
                    " on that contig"
                } else {
                    " on a PASSing contig (or name a specific one with --contig)"
                },
                why(&warnings)
            );
        }
    }
    // Dropped = distinct k-mers the rule removed that the signature does not hold anyway.
    for (pair, sig) in acc.iter_mut() {
        if let Some(d) = dropped.get(pair) {
            sig.n_dropped_kmers = d.iter().filter(|h| !sig.kmers.contains_key(h)).count();
        }
    }
    // A pair whose every run the rule dropped keeps its row, unassessable with the reason.
    for (pair, sig) in acc.iter_mut() {
        if sig.runs.is_empty() {
            let why = "every novel run was dropped by the junction-window rule: nothing on \
                       the selected contig(s) spans the junction, so there is no signature \
                       to scan for";
            warnings.push(format!("{pair}: {why}; verdict unassessable"));
            sig.emptied = Some(why.to_string());
        }
    }
    if acc.is_empty() {
        bail!(
            "no signature could be derived: no PASSing junction contig contributed a \
             k-mer window spanning its junction. Name a rejected contig explicitly with \
             --pair and --contig to monitor a junction the caller did not call.{}",
            why(&warnings)
        );
    }

    // Control subtraction: EVERY k-mer in a control novel TSV is subtracted, any role,
    // any verdict — a control library is by definition fusion-free for the monitored
    // event, so anything it shows is not junction-specific.
    if p.controls.is_empty() {
        warnings.push(NO_CONTROLS_WARNING.to_string());
    } else {
        let subtract = control_kmers(p.controls, p.k)?;
        for sig in acc.values_mut() {
            let before = sig.kmers.len();
            sig.kmers.retain(|km, _| !subtract.contains(km));
            sig.n_subtracted = before - sig.kmers.len();
        }
        for (pair, sig) in acc.iter_mut() {
            if sig.kmers.is_empty() && sig.emptied.is_none() {
                let why = "control subtraction removed every signature k-mer: the junction's \
                           novelty is fully present in a control library, which is itself a \
                           red flag about either the junction or the control";
                warnings.push(format!("{pair}: {why}; verdict unassessable"));
                sig.emptied = Some(why.to_string());
            }
        }
    }

    Ok(Derivation {
        signatures: acc.into_values().collect(),
        warnings,
    })
}

/// Every k-mer present anywhere in the given control novel TSVs — the subtrahend both
/// derivation paths share, computed once per invocation of either.
fn control_kmers(controls: &[PathBuf], k: usize) -> Result<HashSet<u64>> {
    let mut subtract: HashSet<u64> = HashSet::new();
    for ctl in controls {
        let (idx, rows) = tsv_rows(ctl)?;
        for row in &rows {
            let seq = col(row, &idx, "seq", ctl)?;
            for (km, _) in crate::kmer::kmer_iter(seq.as_bytes(), k) {
                subtract.insert(km);
            }
        }
    }
    Ok(subtract)
}

// ---------------------------------------------------------------------------------------
// Bridged fusions (`--breakends`)
//
// An insertion-bridged fusion has no two-gene junction contig anywhere — its two DNA
// junctions are each gene::non-gene — so the pair derivation above structurally cannot
// produce a signature for it. But each junction manufactures its own genome-novel
// straddle, and the breakends TSV persists that straddle's consensus sequence per
// breakend (`straddle_seq`). A bridged signature is therefore TWO ordinary signatures,
// one per junction arm, scanned independently: a molecule that crosses one junction
// proves only that junction, so the arms never pool — the same no-evidence-pooling rule
// the bridge CALLER applies. The combined verdict is the WEAKER arm's (taken in
// `run_genotype`, where both scans exist).
//
// The junction-window rule applies per arm, exactly as on the pair path. A breakend's
// straddle run as a whole is junction-adjacent by construction (novelty bounded by gene
// k-mers on exactly one side), but its windows are not all junction-crossing: a germline
// variant within k-1 bases of the junction, on the gene side or the foreign side, extends
// the run with windows a wild-type molecule carrying the variant also has. So each arm
// keeps only the windows covering its persisted `straddle_junction` interval (the gene's
// wall to where the foreign locus starts spelling the straddle, microhomology between),
// and an arm whose interval was not measured voids the bridge. Control subtraction applies
// unchanged.

/// One bridged fusion's derived signature: the two junction arms, scanned separately.
pub struct BridgeSignature {
    /// Normalised `A::B` — the row label every output uses for the combined claim.
    pub pair: String,
    /// `BR<n>` from the source TSV, for provenance.
    pub bridge_id: String,
    /// The bridged row's own verdict in the diagnostic run, for the report.
    pub call_verdict: String,
    /// `BE<n>` per arm, for provenance.
    pub breakend_ids: [String; 2],
    /// The gene each arm's junction belongs to.
    pub arm_genes: [String; 2],
    /// One ordinary signature per arm. `pair` on each carries a descriptive arm label
    /// (report headings); the combined TSV row uses the plain pair above.
    pub sigs: [Signature; 2],
}

pub struct BridgeDerivation {
    pub bridges: Vec<BridgeSignature>,
    pub warnings: Vec<String>,
}

/// Derive bridged-fusion signatures from breakends TSV(s) (`--fusion-breakends-output`
/// of the diagnostic run). Only `bridged` rows contribute — a lone breakend is not a
/// fusion claim to monitor. `pair` filters as in [`derive`] (order-insensitive).
pub fn derive_bridges(
    breakends: &[PathBuf],
    controls: &[PathBuf],
    pair: Option<&str>,
    k: usize,
) -> Result<BridgeDerivation> {
    let want_pair = pair.map(|s| {
        let mut it = s.splitn(2, "::");
        norm_pair(it.next().unwrap_or_default(), it.next().unwrap_or_default())
    });
    let mut warnings: Vec<String> = Vec::new();
    // pair -> best bridge so far (dedup below keys on the pair, so a run with two
    // bridges of one pair yields ONE row, not a TSV a consumer would double-count).
    let mut best: BTreeMap<String, ((bool, u64), BridgeSignature)> = BTreeMap::new();

    for path in breakends {
        let (idx, rows) = tsv_rows(path)?;
        let iv_col = interval_col(&idx, "straddle_junction", path)?;
        // Arm lookup: BE id -> its row.
        let mut arms: HashMap<&str, &Vec<String>> = HashMap::new();
        for row in &rows {
            if col(row, &idx, "row_type", path)? == "breakend" {
                arms.insert(col(row, &idx, "id", path)?, row);
            }
        }
        for row in &rows {
            if col(row, &idx, "row_type", path)? != "bridged" {
                continue;
            }
            let label = col(row, &idx, "gene", path)?;
            let Some((ga, gb)) = label.split_once("::") else {
                continue;
            };
            let pair_norm = norm_pair(ga, gb);
            if let Some(w) = &want_pair {
                if &pair_norm != w {
                    continue;
                }
            }
            let bridge_id = col(row, &idx, "id", path)?.to_string();
            let n_molecules: u64 = col(row, &idx, "n_molecules", path)?.parse().unwrap_or(0);
            let be_ids = col(row, &idx, "breakend_ids", path)?;
            let Some((be_a, be_b)) = be_ids.split_once('+') else {
                warnings.push(format!(
                    "{pair_norm} {bridge_id}: unparseable breakend_ids `{be_ids}` in {} — \
                     bridge skipped",
                    path.display()
                ));
                continue;
            };
            let mut arm_sigs: Vec<Signature> = Vec::with_capacity(2);
            let mut arm_genes: Vec<String> = Vec::with_capacity(2);
            let mut ok = true;
            for be_id in [be_a, be_b] {
                let Some(arm) = arms.get(be_id) else {
                    warnings.push(format!(
                        "{pair_norm} {bridge_id}: breakend {be_id} has no row in {} — \
                         bridge skipped",
                        path.display()
                    ));
                    ok = false;
                    break;
                };
                let gene = col(arm, &idx, "gene", path)?.to_string();
                // The arm's signature source (audit 7 C7-029, Mark: revised A). First the arm's
                // molecule consensus (`arm_seq`, its junction `arm_junction`; columns since
                // v0.1.28, the junction measured on the consensus itself since v0.1.29): the
                // junction as the molecules agree on it, so one read's error is outvoted, and a
                // base they do not agree on is `N`, whose windows `kmer_iter` skips. Usable when
                // at least one window over its junction has no `N`. Else the representative
                // read's straddle (`straddle_seq`, `straddle_junction`), as before, when a
                // molecule majority confirmed it or the TSV predates `straddle_source`; an
                // UNCONFIRMED straddle may carry that read's error (audit 8 G5-3), so it is not
                // used: the arm has no signature and the bridge is unassessable, with the reason.
                let arm_iv = parse_interval(optional_col(arm, &idx, "arm_junction"), path)?;
                let arm_seq = optional_col(arm, &idx, "arm_seq");
                let from_consensus = arm_iv.filter(|&iv| {
                    arm_seq != "NA"
                        && spanning_starts(0, arm_seq.len(), k, iv).is_some_and(|starts| {
                            crate::kmer::kmer_iter(arm_seq.as_bytes(), k)
                                .any(|(_, pos)| starts.contains(&pos))
                        })
                });
                let unconfirmed = optional_col(arm, &idx, "straddle_source") == "unconfirmed";
                let (seq, interval, source) = if let Some(iv) = from_consensus {
                    (arm_seq.to_string(), Some(iv), "arm consensus")
                } else {
                    let iv = parse_interval(
                        arm.get(iv_col).with_context(|| {
                            format!("{}: short row (no `straddle_junction`)", path.display())
                        })?,
                        path,
                    )?;
                    let seq = col(arm, &idx, "straddle_seq", path)?.to_string();
                    (seq, iv, "straddle")
                };
                // The arm's junction-spanning windows, or why it has none. An arm without any
                // keeps its (empty) signature: the bridge's row then reads `unassessable`, with
                // this reason, instead of the bridge vanishing from the results (GS-4).
                let usable: std::result::Result<_, String> = if source == "straddle" && unconfirmed
                {
                    Err(format!(
                        "breakend {be_id} ({gene}) has no usable arm consensus, and its \
                         representative straddle is one no majority of its molecules confirmed \
                         (straddle_source unconfirmed): it may carry one read's error, so it is \
                         not used"
                    ))
                } else if seq == "NA" || seq.len() < k {
                    Err(format!(
                        "breakend {be_id} ({gene}) carries no usable straddle sequence \
                         (len {} < k {k})",
                        if seq == "NA" { 0 } else { seq.len() }
                    ))
                } else if let Some(interval) = interval {
                    spanning_starts(0, seq.len(), k, interval)
                        .map(|starts| (interval, starts))
                        .ok_or_else(|| {
                            format!(
                                "breakend {be_id} ({gene}): no k-mer window of its straddle \
                                 spans its junction interval {}-{}",
                                interval.0, interval.1
                            )
                        })
                } else {
                    Err(format!(
                        "breakend {be_id} ({gene}) has no measured junction in its straddle \
                         (straddle_junction NA), so no k-mer window can be shown to span it"
                    ))
                };
                if source == "straddle" && idx.contains_key("arm_seq") && usable.is_ok() {
                    warnings.push(format!(
                        "{pair_norm} {bridge_id}: breakend {be_id} ({gene}) has no usable arm \
                         consensus; its signature is its representative read's straddle, which a \
                         molecule majority confirmed"
                    ));
                }
                let verdict = col(arm, &idx, "verdict", path)?.to_string();
                let bp = (
                    col(arm, &idx, "gene_wall_chrom", path)?.to_string(),
                    col(arm, &idx, "gene_wall_pos", path)?.parse().unwrap_or(0),
                    col(arm, &idx, "foreign_chrom", path)?.to_string(),
                    col(arm, &idx, "foreign_boundary", path)?
                        .parse()
                        .unwrap_or(0),
                );
                let provenance = Provenance {
                    diagnostic: vec![(
                        optional_col(arm, &idx, "sample_id").to_string(),
                        path.display().to_string(),
                    )],
                    explicit: false,
                    breakend: Some(SourceBreakend {
                        bridge_id: bridge_id.clone(),
                        breakend_id: be_id.to_string(),
                        verdict,
                    }),
                };
                let label = format!("{pair_norm} [{bridge_id} arm {gene} / {be_id}]");
                let (interval, starts) = match usable {
                    Ok(v) => v,
                    Err(why) => {
                        warnings.push(format!(
                            "{pair_norm} {bridge_id}: {why}; that arm has no signature, so the \
                             bridge is unassessable"
                        ));
                        arm_sigs.push(Signature {
                            pair: label,
                            runs: Vec::new(),
                            kmers: HashMap::new(),
                            source_contigs: Vec::new(),
                            n_dropped_runs: 0,
                            n_dropped_kmers: 0,
                            n_subtracted: 0,
                            breakpoints: vec![bp],
                            provenance,
                            emptied: Some(why),
                        });
                        arm_genes.push(gene);
                        continue;
                    }
                };
                // Display only: which end of the straddle (as written, on the gene's
                // forward strand) the gene spells. `junction_side=right` puts the foreign
                // sequence right of the gene's wall, so the gene reads on the left.
                let gene_side = RunSide {
                    label: gene.clone(),
                    locus: Some((bp.0.clone(), bp.1)).filter(|(_, p)| *p > 0),
                };
                let foreign_side = RunSide {
                    label: "bridging segment".to_string(),
                    locus: Some((bp.2.clone(), bp.3)).filter(|(_, p)| *p > 0),
                };
                let sides = match optional_col(arm, &idx, "junction_side") {
                    "right" => Some([gene_side, foreign_side]),
                    "left" => Some([foreign_side, gene_side]),
                    _ => None,
                };
                let mut kmers: HashMap<u64, (usize, usize)> = HashMap::new();
                let mut dropped: HashSet<u64> = HashSet::new();
                for (km, pos) in crate::kmer::kmer_iter(seq.as_bytes(), k) {
                    if starts.contains(&pos) {
                        kmers.entry(km).or_insert((0, pos));
                    } else {
                        dropped.insert(km);
                    }
                }
                // Distinct k-mers, as kmers_total counts (C7-094).
                let n_dropped_kmers = dropped.iter().filter(|h| !kmers.contains_key(h)).count();
                arm_sigs.push(Signature {
                    pair: label,
                    runs: vec![SignatureRun {
                        contig: 0,
                        offset: 0,
                        // A placeholder: the report draws a bridge arm's straddle without
                        // a junction line, and reference arm reconstruction is gated off
                        // for bridge arms in `run_genotype`; `junction_known: false` is
                        // what keeps any consumer from reasoning from this number. The
                        // measured junction is `interval`, applied above.
                        junction_in_run: seq.len() / 2,
                        junction_known: false,
                        view: RunView {
                            interval: Some(interval),
                            sides,
                        },
                        seq,
                    }],
                    kmers,
                    // A breakend is not a junction contig: its provenance rides in
                    // `provenance.breakend`, so no consumer reads `BE<n>:<verdict>` as a
                    // contig verdict (the report once flagged every PASS arm as REJECTED).
                    source_contigs: Vec::new(),
                    n_dropped_runs: 0,
                    n_dropped_kmers,
                    n_subtracted: 0,
                    breakpoints: vec![bp],
                    provenance,
                    emptied: None,
                });
                arm_genes.push(gene);
            }
            if !ok {
                continue;
            }
            let candidate = BridgeSignature {
                pair: pair_norm.clone(),
                bridge_id: bridge_id.clone(),
                call_verdict: optional_col(row, &idx, "verdict").to_string(),
                breakend_ids: [be_a.to_string(), be_b.to_string()],
                arm_genes: [arm_genes[0].clone(), arm_genes[1].clone()],
                sigs: match (arm_sigs.pop(), arm_sigs.pop()) {
                    (Some(b), Some(a)) => [a, b],
                    _ => unreachable!("two arms pushed above"),
                },
            };
            // A bridge both of whose arms have a signature outranks one that cannot be assessed,
            // whatever their molecule counts: before an unassessable arm kept its row, such a
            // bridge never reached this choice, and it must not displace a scannable one now.
            let rank = (
                candidate.sigs.iter().all(|s| s.emptied.is_none()),
                n_molecules,
            );
            match best.get(&pair_norm) {
                Some((r, kept)) if *r >= rank => {
                    warnings.push(format!(
                        "{pair_norm}: several bridges in the input — kept {} \
                         ({} molecules{}), skipped {bridge_id} ({n_molecules}{})",
                        kept.bridge_id,
                        r.1,
                        if r.0 { "" } else { ", unassessable" },
                        if rank.0 { "" } else { ", unassessable" },
                    ));
                }
                _ => {
                    if let Some(((_, n), prev)) = best.insert(pair_norm.clone(), (rank, candidate))
                    {
                        warnings.push(format!(
                            "{pair_norm}: several bridges in the input — kept the \
                             {n_molecules}-molecule one, skipped {} ({n})",
                            prev.bridge_id
                        ));
                    }
                }
            }
        }
    }

    let mut bridges: Vec<BridgeSignature> = best.into_values().map(|(_, b)| b).collect();

    // Control subtraction, arm by arm. An arm emptied by subtraction makes the WHOLE bridge
    // unassessable (a one-armed claim is not the monitored event); the bridge keeps its row,
    // with the reason.
    if !controls.is_empty() && !bridges.is_empty() {
        let subtract = control_kmers(controls, k)?;
        for b in &mut bridges {
            for (sig, gene) in b.sigs.iter_mut().zip(&b.arm_genes) {
                let before = sig.kmers.len();
                sig.kmers.retain(|km, _| !subtract.contains(km));
                sig.n_subtracted = before - sig.kmers.len();
                if sig.kmers.is_empty() && sig.emptied.is_none() {
                    let why = format!(
                        "control subtraction removed every k-mer of the {gene} arm: the \
                         junction's novelty is fully present in a control library"
                    );
                    warnings.push(format!("{}: {why}; bridge unassessable", b.pair));
                    sig.emptied = Some(why);
                }
            }
        }
    }

    if let Some(w) = &want_pair {
        if bridges.is_empty() {
            warnings.push(format!(
                "--pair {w}: no scannable bridged row in the breakends input(s)"
            ));
        }
    }
    Ok(BridgeDerivation { bridges, warnings })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    /// A breakends TSV in the exact shape `fusions --breakends` writes: two breakend
    /// rows and one bridged row joining them. Only the columns `derive_bridges` reads
    /// carry real values; every other column carries a plausible constant.
    fn write_breakends(
        dir: &Path,
        name: &str,
        bridges: &[(&str, &str, &str, &str, u64, &str, &str)],
        // (bridge_id, gene_a, gene_b, be_ids "BEi+BEj", n_molecules, straddle_a, straddle_b)
    ) -> PathBuf {
        // Each straddle's junction at its middle, as a clean junction's straddle has it.
        let mid = |s: &str| {
            let h = s.len() / 2;
            format!("{}-{h}", h.saturating_sub(1))
        };
        let rows: Vec<_> = bridges
            .iter()
            .map(|&(br, ga, gb, ids, n, sa, sb)| (br, ga, gb, ids, n, sa, sb, mid(sa), mid(sb)))
            .collect();
        let rows: Vec<_> = rows
            .iter()
            .map(|(br, ga, gb, ids, n, sa, sb, ia, ib)| {
                (*br, *ga, *gb, *ids, *n, *sa, *sb, ia.as_str(), ib.as_str())
            })
            .collect();
        write_breakends_iv(dir, name, &rows)
    }

    /// [`write_breakends`] with each arm's `straddle_junction` given.
    #[allow(clippy::type_complexity)]
    fn write_breakends_iv(
        dir: &Path,
        name: &str,
        bridges: &[(&str, &str, &str, &str, u64, &str, &str, &str, &str)],
    ) -> PathBuf {
        let p = dir.join(name);
        let mut f = std::fs::File::create(&p).unwrap();
        writeln!(
            f,
            "row_type\tsample_id\tid\tgene\tgene_wall_chrom\tgene_wall_pos\tn_walled\t\
             junction_side\tn_fragments\tn_molecules\tmax_straddle_kmers\t\
             foreign_chrom\tforeign_boundary\tforeign_extends\tn_sa_placed\t\
             n_mate_corroborated\tpanel_overlap\tverdict\tbridge_id\t\
             breakend_ids\tbridge_span\tstraddle_seq\tstraddle_junction"
        )
        .unwrap();
        for (br, ga, gb, be_ids, n_mol, sa, sb, ia, ib) in bridges {
            let (be_a, be_b) = be_ids.split_once('+').unwrap();
            for (be, g, seq, iv) in [(be_a, ga, sa, ia), (be_b, gb, sb, ib)] {
                writeln!(
                    f,
                    "breakend\tS\t{be}\t{g}\tchr1\t100\t9\tright\t{n_mol}\t{n_mol}\t12\t\
                     chr9\t500\tright\t5\t2\tNA\tPASS\t{br}\tNA\tNA\t{seq}\t{iv}"
                )
                .unwrap();
            }
            writeln!(
                f,
                "bridged\tS\t{br}\t{ga}::{gb}\tNA\tNA\tNA\tNA\t{n_mol}\t{n_mol}\tNA\t\
                 chr9\t500\tNA\tNA\tNA\tNA\tPASS\t{br}\t{be_ids}\t4881\tNA\tNA"
            )
            .unwrap();
        }
        p
    }

    /// Audit 8 G5-3, then audit 7 C7-029 (Mark: revised A): an arm whose signature straddle no
    /// molecule majority confirmed (`straddle_source` = `unconfirmed`), with no usable arm
    /// consensus, is not used: it may carry one read's error and miss the junction's other
    /// molecules, so the arm has no signature and the bridge is unassessable, with the reason
    /// (G5-3 used it with a warning). A TSV without the column (before v0.1.28) says nothing
    /// either way and is used as before.
    #[test]
    fn an_unconfirmed_arm_straddle_is_not_used() {
        let dir = tempfile::tempdir().unwrap();
        let sa = "ACGTACGGTTCAGGCATGCCAGGATGTTCCAG";
        let sb = "TTCTAATCCCACCATTTCTCCACTTTCTTGGT";
        let p = write_breakends(
            dir.path(),
            "b.tsv",
            &[("BR1", "PAX3", "FOXO1", "BE1+BE2", 100, sa, sb)],
        );
        let plain = derive_bridges(std::slice::from_ref(&p), &[], None, 23).unwrap();
        assert!(
            plain.warnings.iter().all(|w| !w.contains("unconfirmed")),
            "{:?}",
            plain.warnings
        );
        let text = std::fs::read_to_string(&p).unwrap();
        let with_source: String = text
            .lines()
            .map(|l| {
                let extra = if l.starts_with("row_type") {
                    "straddle_source"
                } else if l.contains("\tBE1\t") {
                    "unconfirmed"
                } else if l.contains("\tBE2\t") {
                    "confirmed"
                } else {
                    "NA"
                };
                format!("{l}\t{extra}\n")
            })
            .collect();
        std::fs::write(&p, with_source).unwrap();
        let d = derive_bridges(&[p], &[], None, 23).unwrap();
        assert_eq!(d.bridges.len(), 1, "the bridge is still listed");
        assert!(
            d.bridges[0].sigs[0].kmers.is_empty(),
            "BE1 has no signature"
        );
        assert!(
            !d.bridges[0].sigs[1].kmers.is_empty(),
            "BE2's confirmed straddle is used"
        );
        let w: Vec<&String> = d
            .warnings
            .iter()
            .filter(|w| w.contains("unconfirmed"))
            .collect();
        assert_eq!(w.len(), 1, "{:?}", d.warnings);
        assert!(w[0].contains("BE1") && w[0].contains("PAX3"), "{}", w[0]);
    }

    /// Append columns to a written breakends TSV: per column, its value on BE1's row and on
    /// BE2's row (`NA` on every other row).
    fn append_arm_cols(p: &Path, cols: &[(&str, &str, &str)]) {
        let text = std::fs::read_to_string(p).unwrap();
        let out: String = text
            .lines()
            .map(|l| {
                let extra: Vec<&str> = cols
                    .iter()
                    .map(|(name, be1, be2)| {
                        if l.starts_with("row_type") {
                            *name
                        } else if l.contains("\tBE1\t") && l.starts_with("breakend") {
                            *be1
                        } else if l.contains("\tBE2\t") && l.starts_with("breakend") {
                            *be2
                        } else {
                            "NA"
                        }
                    })
                    .collect();
                format!("{l}\t{}\n", extra.join("\t"))
            })
            .collect();
        std::fs::write(p, out).unwrap();
    }

    /// The k-mers of `seq`'s windows whose starts lie in `starts`.
    fn kmers_at(seq: &str, starts: std::ops::RangeInclusive<usize>) -> HashSet<u64> {
        crate::kmer::kmer_iter(seq.as_bytes(), 23)
            .filter(|(_, pos)| starts.contains(pos))
            .map(|(h, _)| h)
            .collect()
    }

    /// Audit 7 C7-029 (Mark: revised A): a bridged arm's signature is cut from the arm's
    /// molecule consensus (`arm_seq`, its junction `arm_junction`), not from one member read's
    /// straddle, which can carry that read's error. Windows over an `N` (a base the molecules did
    /// not agree on) are skipped. Without a usable consensus a CONFIRMED straddle is used as
    /// before; an unconfirmed one is not used at all: the arm is unassessable, with the reason.
    #[test]
    fn a_bridged_arm_signature_is_cut_from_the_arm_consensus() {
        let dir = tempfile::tempdir().unwrap();
        // BE1's straddle carries one read's error five bases past its junction (20-23).
        let mut err = SEQ.as_bytes()[..44].to_vec();
        err[25] = if err[25] == b'A' { b'C' } else { b'A' };
        let sa = String::from_utf8(err).unwrap();
        let sb = &SEQ[10..54];
        let write = |name: &str| {
            write_breakends_iv(
                dir.path(),
                name,
                &[(
                    "BR1", "PAX3", "FOXO1", "BE1+BE2", 100, &sa, sb, "20-23", "21-22",
                )],
            )
        };
        let clean = kmers_at(SEQ, 1..=20);

        // The consensus is the junction's own sequence: the signature is its windows.
        let p = write("cons.tsv");
        append_arm_cols(
            &p,
            &[
                ("straddle_source", "unconfirmed", "confirmed"),
                ("arm_seq", SEQ, "NA"),
                ("arm_junction", "20-23", "NA"),
            ],
        );
        let d = derive_bridges(&[p], &[], None, 23).unwrap();
        let [a, b] = &d.bridges[0].sigs;
        assert!(a.emptied.is_none(), "{:?}", a.emptied);
        let got: HashSet<u64> = a.kmers.keys().copied().collect();
        assert_eq!(got, clean, "the consensus's windows, not the read's");
        // BE2 has no consensus: its confirmed straddle, as before.
        assert_eq!(b.kmers.len(), 22);

        // An N in the consensus drops the windows over it, and only those.
        let mut with_n = SEQ.as_bytes().to_vec();
        with_n[30] = b'N';
        let with_n = String::from_utf8(with_n).unwrap();
        let p = write("n.tsv");
        append_arm_cols(
            &p,
            &[
                ("straddle_source", "unconfirmed", "confirmed"),
                ("arm_seq", &with_n, "NA"),
                ("arm_junction", "20-23", "NA"),
            ],
        );
        let d = derive_bridges(&[p], &[], None, 23).unwrap();
        let got: HashSet<u64> = d.bridges[0].sigs[0].kmers.keys().copied().collect();
        assert_eq!(got, kmers_at(SEQ, 1..=7));

        // No consensus and an unconfirmed straddle: no signature, the bridge unassessable.
        let p = write("none.tsv");
        append_arm_cols(
            &p,
            &[
                ("straddle_source", "unconfirmed", "confirmed"),
                ("arm_seq", "NA", "NA"),
                ("arm_junction", "NA", "NA"),
            ],
        );
        let d = derive_bridges(&[p], &[], None, 23).unwrap();
        let a = &d.bridges[0].sigs[0];
        assert!(
            a.kmers.is_empty(),
            "no signature from an unconfirmed straddle"
        );
        assert!(
            a.emptied.as_deref().unwrap().contains("unconfirmed"),
            "{:?}",
            a.emptied
        );
    }

    /// The core derivation: one bridged row yields one BridgeSignature with two arms,
    /// each arm's k-mers coming from its own straddle and nothing else.
    #[test]
    fn bridge_derivation_yields_two_independent_arms() {
        let dir = tempfile::tempdir().unwrap();
        let sa = "ACGTACGGTTCAGGCATGCCAGGATGTTCCAG";
        let sb = "TTCTAATCCCACCATTTCTCCACTTTCTTGGT";
        let p = write_breakends(
            dir.path(),
            "b.tsv",
            &[("BR1", "PAX3", "FOXO1", "BE1+BE2", 100, sa, sb)],
        );
        let d = derive_bridges(&[p], &[], None, 23).unwrap();
        assert_eq!(d.bridges.len(), 1);
        let b = &d.bridges[0];
        assert_eq!(b.pair, "FOXO1::PAX3", "pair is normalised");
        assert_eq!(b.arm_genes, ["PAX3".to_string(), "FOXO1".to_string()]);
        let n_a = sa.len() - 23 + 1;
        let n_b = sb.len() - 23 + 1;
        assert_eq!(b.sigs[0].kmers.len(), n_a);
        assert_eq!(b.sigs[1].kmers.len(), n_b);
        // Arms share no k-mers: the two straddles are different junctions.
        assert!(b.sigs[0]
            .kmers
            .keys()
            .all(|k| !b.sigs[1].kmers.contains_key(k)));
    }

    /// A bridge arm's source is its BREAKEND, not a junction contig: no contig verdict is
    /// recorded for it (a `BE<n>:<verdict>` label in `source_contigs` once read as a rejected
    /// contig on the page), and its junction is drawn from the interval the window rule
    /// applied, with the gene on the side `junction_side` names.
    #[test]
    fn a_bridge_arms_source_is_its_breakend_and_its_junction_is_drawable() {
        let dir = tempfile::tempdir().unwrap();
        let sa = "ACGTACGGTTCAGGCATGCCAGGATGTTCCAG";
        let sb = "TTCTAATCCCACCATTTCTCCACTTTCTTGGT";
        let p = write_breakends(
            dir.path(),
            "b.tsv",
            &[("BR1", "PAX3", "FOXO1", "BE1+BE2", 100, sa, sb)],
        );
        let d = derive_bridges(std::slice::from_ref(&p), &[], None, 23).unwrap();
        let b = &d.bridges[0];
        assert_eq!(b.call_verdict, "PASS");
        for (sig, (gene, be)) in b.sigs.iter().zip([("PAX3", "BE1"), ("FOXO1", "BE2")]) {
            assert!(sig.source_contigs.is_empty(), "{:?}", sig.source_contigs);
            assert_eq!(
                sig.provenance,
                Provenance {
                    diagnostic: vec![("S".to_string(), p.display().to_string())],
                    explicit: false,
                    breakend: Some(SourceBreakend {
                        bridge_id: "BR1".into(),
                        breakend_id: be.into(),
                        verdict: "PASS".into(),
                    }),
                }
            );
            let h = sig.runs[0].seq.len() / 2;
            assert_eq!(sig.runs[0].view.interval, Some((h - 1, h)));
            // `junction_side=right`: the foreign sequence continues right of the gene's
            // wall, so the gene spells the straddle's left.
            assert_eq!(
                sig.runs[0].view.sides,
                Some([
                    RunSide {
                        label: gene.into(),
                        locus: Some(("chr1".into(), 100)),
                    },
                    RunSide {
                        label: "bridging segment".into(),
                        locus: Some(("chr9".into(), 500)),
                    },
                ])
            );
        }
    }

    /// --pair filters bridges the same order-insensitive way it filters pairs, and a
    /// non-matching pair yields no bridges plus a warning (not an error — the caller
    /// decides whether an empty derivation is fatal).
    #[test]
    fn bridge_pair_filter_is_order_insensitive() {
        let dir = tempfile::tempdir().unwrap();
        let sa = "ACGTACGGTTCAGGCATGCCAGGATGTTCCAG";
        let sb = "TTCTAATCCCACCATTTCTCCACTTTCTTGGT";
        let p = write_breakends(
            dir.path(),
            "b.tsv",
            &[("BR1", "PAX3", "FOXO1", "BE1+BE2", 100, sa, sb)],
        );
        let d = derive_bridges(std::slice::from_ref(&p), &[], Some("FOXO1::PAX3"), 23).unwrap();
        assert_eq!(d.bridges.len(), 1);
        let d = derive_bridges(std::slice::from_ref(&p), &[], Some("PAX3::FOXO1"), 23).unwrap();
        assert_eq!(d.bridges.len(), 1);
        let d = derive_bridges(&[p], &[], Some("EWSR1::FLI1"), 23).unwrap();
        assert!(d.bridges.is_empty());
        assert!(!d.warnings.is_empty());
    }

    /// A straddle too short to yield a k-mer leaves its arm with no signature, which makes the
    /// WHOLE bridge unassessable, not a one-armed claim — and the bridge keeps its row, with the
    /// reason, instead of vanishing from the results (GS-4).
    #[test]
    fn a_short_straddle_leaves_the_bridge_unassessable_with_its_reason() {
        let dir = tempfile::tempdir().unwrap();
        let sb = "TTCTAATCCCACCATTTCTCCACTTTCTTGGT";
        let p = write_breakends(
            dir.path(),
            "b.tsv",
            &[("BR1", "PAX3", "FOXO1", "BE1+BE2", 100, "ACGT", sb)],
        );
        let d = derive_bridges(&[p], &[], None, 23).unwrap();
        assert_eq!(d.bridges.len(), 1, "the bridge keeps its row");
        let [a, b] = &d.bridges[0].sigs;
        assert!(a.kmers.is_empty() && a.runs.is_empty());
        assert!(a.emptied.as_deref().unwrap().contains("no usable straddle"));
        assert!(
            !b.kmers.is_empty() && b.emptied.is_none(),
            "the other arm is intact"
        );
        assert!(d.warnings.iter().any(|w| w.contains("no usable straddle")));
    }

    /// Two bridges of one pair, one of them unassessable: the scannable one is kept even when
    /// the other has more molecules. Before an unassessable bridge kept its row it never
    /// reached this choice, so keeping it here would turn an assessable pair unassessable.
    #[test]
    fn duplicate_pair_bridges_prefer_the_assessable_one() {
        let dir = tempfile::tempdir().unwrap();
        let sa = "ACGTACGGTTCAGGCATGCCAGGATGTTCCAG";
        let sb = "TTCTAATCCCACCATTTCTCCACTTTCTTGGT";
        let sd = "CCTAGGATCATTCCAGCGGCGGCATCATTGAA";
        for rows in [
            [
                ("BR1", "PAX3", "FOXO1", "BE1+BE2", 10, sa, sb),
                ("BR2", "PAX3", "FOXO1", "BE3+BE4", 90, "ACGT", sd),
            ],
            [
                ("BR2", "PAX3", "FOXO1", "BE3+BE4", 90, "ACGT", sd),
                ("BR1", "PAX3", "FOXO1", "BE1+BE2", 10, sa, sb),
            ],
        ] {
            let p = write_breakends(dir.path(), "b.tsv", &rows);
            let d = derive_bridges(&[p], &[], None, 23).unwrap();
            assert_eq!(d.bridges.len(), 1);
            assert_eq!(d.bridges[0].bridge_id, "BR1");
            assert!(d.bridges[0].sigs.iter().all(|s| s.emptied.is_none()));
        }
    }

    /// Two bridges of one pair collapse to the stronger (more molecules) — one row per
    /// pair is a contract with every downstream consumer that keys on (sample, pair).
    #[test]
    fn duplicate_pair_bridges_keep_the_stronger() {
        let dir = tempfile::tempdir().unwrap();
        let sa = "ACGTACGGTTCAGGCATGCCAGGATGTTCCAG";
        let sb = "TTCTAATCCCACCATTTCTCCACTTTCTTGGT";
        let sc = "GGCATTGCAACTCGGTGGATCACCAAGTTTGG";
        let sd = "CCTAGGATCATTCCAGCGGCGGCATCATTGAA";
        let p = write_breakends(
            dir.path(),
            "b.tsv",
            &[
                ("BR1", "PAX3", "FOXO1", "BE1+BE2", 10, sa, sb),
                ("BR2", "PAX3", "FOXO1", "BE3+BE4", 90, sc, sd),
            ],
        );
        let d = derive_bridges(&[p], &[], None, 23).unwrap();
        assert_eq!(d.bridges.len(), 1);
        assert_eq!(d.bridges[0].bridge_id, "BR2");
        assert!(d.warnings.iter().any(|w| w.contains("several bridges")));
    }

    /// Control subtraction that empties one arm makes the bridge unassessable — same reasoning
    /// as the short straddle: no one-armed claims, and the row stays, with the reason.
    /// Audit 7 C7-094: `dropped_kmers` counts distinct k-mers, the unit of `kmers_total` and
    /// `subtracted_kmers` beside it, not windows. An arm whose straddle opens with a homopolymer:
    /// its first 8 windows are one k-mer, all outside the junction window, so they drop as one.
    #[test]
    fn dropped_kmers_counts_distinct_kmers_not_windows() {
        let dir = tempfile::tempdir().unwrap();
        let k = 23;
        let tail = "CGTTCAGGCATGCCAGGATGTTCCAGTTCTAATCCCACCATTTCTCCAC";
        let sa = format!("{}{tail}", "A".repeat(30));
        let sb = "TTCTAATCCCACCATTTCTCCACTTTCTTGGTACGTACGGTTCAGG";
        let ia = "40-41";
        let ib = format!("{}-{}", sb.len() / 2 - 1, sb.len() / 2);
        let p = write_breakends_iv(
            dir.path(),
            "b.tsv",
            &[("BR1", "PAX3", "FOXO1", "BE1+BE2", 100, &sa, sb, ia, &ib)],
        );
        let d = derive_bridges(&[p], &[], None, k).unwrap();
        let a = &d.bridges[0].sigs[0];
        // Windows covering 40-41 start 19..=40; the rest drop.
        let dropped: std::collections::HashSet<u64> = crate::kmer::kmer_iter(sa.as_bytes(), k)
            .filter(|&(_, pos)| !(19..=40).contains(&pos))
            .map(|(h, _)| h)
            .filter(|h| !a.kmers.contains_key(h))
            .collect();
        let windows = crate::kmer::kmer_iter(sa.as_bytes(), k)
            .filter(|&(_, pos)| !(19..=40).contains(&pos))
            .count();
        assert!(
            dropped.len() < windows,
            "the fixture repeats a dropped k-mer"
        );
        assert_eq!(a.n_dropped_kmers, dropped.len());
    }

    #[test]
    fn control_emptying_one_arm_leaves_the_bridge_unassessable() {
        let dir = tempfile::tempdir().unwrap();
        let sa = "ACGTACGGTTCAGGCATGCCAGGATGTTCCAG";
        let sb = "TTCTAATCCCACCATTTCTCCACTTTCTTGGT";
        let p = write_breakends(
            dir.path(),
            "b.tsv",
            &[("BR1", "PAX3", "FOXO1", "BE1+BE2", 100, sa, sb)],
        );
        // A control whose novel TSV carries arm A's entire straddle.
        let ctl = write_novel(
            dir.path(),
            "ctl.tsv",
            &[("X", "Y", 0, "junction", "PASS", 0, sa)],
        );
        let d = derive_bridges(&[p], &[ctl], None, 23).unwrap();
        assert_eq!(d.bridges.len(), 1, "the bridge keeps its row");
        let [a, b] = &d.bridges[0].sigs;
        assert!(a.kmers.is_empty());
        assert!(a
            .emptied
            .as_deref()
            .unwrap()
            .contains("control subtraction"));
        assert!(b.emptied.is_none());
        assert!(d.warnings.iter().any(|w| w.contains("control subtraction")));
    }

    fn write_novel(
        dir: &Path,
        name: &str,
        rows: &[(&str, &str, usize, &str, &str, usize, &str)],
    ) -> PathBuf {
        let p = dir.join(name);
        let mut f = std::fs::File::create(&p).unwrap();
        writeln!(
            f,
            "sample_id\tgene_a\tgene_b\tcontig\trole\tcontig_filter\toffset\tn_kmers\tseq"
        )
        .unwrap();
        for (a, b, c, role, filt, off, seq) in rows {
            // n_kmers as written at the k the tests run with (23).
            let n = (seq.len() + 1).saturating_sub(23);
            writeln!(f, "S\t{a}\t{b}\t{c}\t{role}\t{filt}\t{off}\t{n}\t{seq}").unwrap();
        }
        p
    }

    /// A junction calls TSV whose junctions are clean: the interval is the two bases either
    /// side of `junction_offset`.
    fn write_junctions(dir: &Path, name: &str, rows: &[(&str, &str, usize, usize)]) -> PathBuf {
        let rows: Vec<_> = rows
            .iter()
            .map(|&(a, b, c, jx)| (a, b, c, jx, format!("{}-{jx}", jx - 1)))
            .collect();
        let rows: Vec<_> = rows
            .iter()
            .map(|(a, b, c, jx, iv)| (*a, *b, *c, *jx, iv.as_str()))
            .collect();
        write_junctions_iv(dir, name, &rows)
    }

    /// [`write_junctions`] with each row's `junction_interval` given.
    fn write_junctions_iv(
        dir: &Path,
        name: &str,
        rows: &[(&str, &str, usize, usize, &str)],
    ) -> PathBuf {
        let p = dir.join(name);
        let mut f = std::fs::File::create(&p).unwrap();
        writeln!(f, "sample_id\tgene_a\tgene_b\tchrom_a\tbreakpoint_a\tchrom_b\tbreakpoint_b\tisoform\tn_isoforms\tcontig_idx\tcontig_len\tjunction_offset\tn_spanning\tn_contigs_merged\tsupporting_fragments\tpair_filter\tjunction_filter\tjunction_pass\tbp_a_modal_n\tbp_b_modal_n\tjunction_interval").unwrap();
        for (a, b, c, jx, iv) in rows {
            writeln!(f, "S\t{a}\t{b}\tchr1\t100\tchr2\t200\t0\t1\t{c}\t500\t{jx}\t5\t1\t5\tPASS\tPASS\ttrue\t5\t5\t{iv}").unwrap();
        }
        p
    }

    // 60 bases, no repeats, for run sequences.
    const SEQ: &str = "ACGTACGGTTCAGGCATGCCAGGATGTTCCAGTTCTAATCCCACCATTTCTCCACTTTCT";

    fn params<'a>(
        novel: &'a [PathBuf],
        junctions: &'a [PathBuf],
        controls: &'a [PathBuf],
        pair: Option<&'a str>,
        contig: Option<usize>,
    ) -> DeriveParams<'a> {
        DeriveParams {
            novel,
            junctions,
            contigs: &[],
            controls,
            pair,
            contig,
            k: 23,
        }
    }

    /// The junction-window rule: a run crossing the junction contributes its spanning
    /// windows only, a run elsewhere on the same PASS contig is dropped, and both are
    /// TALLIED — the germline-insertion shape and the near-breakpoint-variant shape.
    #[test]
    fn junction_rule_keeps_spanning_windows_and_tallies_the_rest() {
        let dir = tempfile::tempdir().unwrap();
        let novel = write_novel(
            dir.path(),
            "n.tsv",
            &[
                ("AAA", "BBB", 0, "junction", "PASS", 80, SEQ), // 80..140 straddles 100
                ("AAA", "BBB", 0, "junction", "PASS", 300, SEQ), // 300..360 does not
            ],
        );
        let jx = write_junctions(dir.path(), "j.tsv", &[("AAA", "BBB", 0, 100)]);
        let d = derive(&params(&[novel], &[jx], &[], None, None)).unwrap();
        assert_eq!(d.signatures.len(), 1);
        let s = &d.signatures[0];
        assert_eq!(s.runs.len(), 1);
        assert_eq!(s.runs[0].offset, 80);
        assert_eq!(s.runs[0].junction_in_run, 20);
        assert_eq!(s.n_dropped_runs, 1);
        // The crossing run's windows starting at contig 80..=99 cover 99 and 100 (20 of its
        // 38); its other 18 and the whole second run are dropped. The second run is the same
        // sequence, so its k-mers are the first's: 18 distinct k-mers are dropped (C7-094: the
        // windows, 38 + 18, were counted).
        let n_run = SEQ.len() - 23 + 1;
        assert_eq!(s.kmers.len(), 20);
        assert_eq!(s.n_dropped_kmers, n_run - 20);
        assert!(s.kmers.values().all(|&(_, pos)| pos <= 19));
    }

    /// GS-4: a pair whose every run the rule drops, or whose every k-mer a control holds, keeps
    /// its signature (and so its row, `unassessable`) with the reason, beside a pair that is
    /// intact. Both used to be dropped with a warning only, and a run whose every pair was
    /// emptied failed outright.
    #[test]
    fn an_emptied_pair_signature_keeps_its_row_with_the_reason() {
        let dir = tempfile::tempdir().unwrap();
        let novel = write_novel(
            dir.path(),
            "n.tsv",
            &[
                ("AAA", "BBB", 0, "junction", "PASS", 80, SEQ), // spans 100
                ("CCC", "DDD", 0, "junction", "PASS", 300, SEQ), // does not
            ],
        );
        let jx = write_junctions(
            dir.path(),
            "j.tsv",
            &[("AAA", "BBB", 0, 100), ("CCC", "DDD", 0, 100)],
        );
        let d = derive(&params(
            std::slice::from_ref(&novel),
            std::slice::from_ref(&jx),
            &[],
            None,
            None,
        ))
        .unwrap();
        let by = |p: &str| d.signatures.iter().find(|s| s.pair == p).unwrap();
        assert!(by("AAA::BBB").emptied.is_none());
        let cd = by("CCC::DDD");
        assert!(cd.kmers.is_empty() && cd.runs.is_empty());
        assert!(cd
            .emptied
            .as_deref()
            .unwrap()
            .contains("junction-window rule"));
        assert!(d.warnings.iter().any(|w| w.starts_with("CCC::DDD:")));

        // Alone, it is still a row, not a failed run.
        let d = derive(&params(
            std::slice::from_ref(&novel),
            std::slice::from_ref(&jx),
            &[],
            Some("CCC::DDD"),
            None,
        ))
        .unwrap();
        assert_eq!(d.signatures.len(), 1);
        assert!(d.signatures[0].emptied.is_some());

        // A control holding the whole run empties the intact pair the same way.
        let ctl = write_novel(
            dir.path(),
            "c.tsv",
            &[("XXX", "YYY", 0, "junction", "PASS", 0, SEQ)],
        );
        let d = derive(&params(&[novel], &[jx], &[ctl], Some("AAA::BBB"), None)).unwrap();
        assert_eq!(d.signatures.len(), 1);
        assert!(d.signatures[0].kmers.is_empty());
        assert!(d.signatures[0]
            .emptied
            .as_deref()
            .unwrap()
            .contains("control subtraction"));
    }

    /// Microhomology: the walls leave the shared bases between them, and every signature
    /// window covers the whole interval — a base gene B does not spell and one gene A does
    /// not — so none is spelled by either gene's reference alone.
    #[test]
    fn with_microhomology_every_window_spans_the_whole_interval() {
        let dir = tempfile::tempdir().unwrap();
        let novel = write_novel(
            dir.path(),
            "n.tsv",
            &[("AAA", "BBB", 0, "junction", "PASS", 80, SEQ)],
        );
        // Four bases of microhomology: gene B spells from 100, gene A up to 103.
        let jx = write_junctions_iv(dir.path(), "j.tsv", &[("AAA", "BBB", 0, 100, "99-104")]);
        let d = derive(&params(&[novel], &[jx], &[], None, None)).unwrap();
        let s = &d.signatures[0];
        assert_eq!(s.kmers.len(), 99 - (104 - 22) + 1);
        for &(run, pos) in s.kmers.values() {
            let start = s.runs[run].offset + pos;
            assert!(start <= 99 && start + 22 >= 104, "window at {start}");
        }
        assert_eq!(s.runs[0].junction_in_run, 100 - 80);
        // The report draws that same interval, in run coordinates, with each gene on the
        // side it spells and its breakpoint from the junction row.
        assert_eq!(s.runs[0].view.interval, Some((99 - 80, 104 - 80)));
        assert_eq!(
            s.runs[0].view.sides,
            Some([
                RunSide {
                    label: "AAA".into(),
                    locus: Some(("chr1".into(), 100)),
                },
                RunSide {
                    label: "BBB".into(),
                    locus: Some(("chr2".into(), 200)),
                },
            ])
        );
        assert!(!s.provenance.explicit);
        assert_eq!(s.provenance.diagnostic[0].0, "S");
    }

    /// A junction whose interval the caller could not read (no --reference in the diagnostic
    /// run) contributes nothing: there is no position to keep the spanning windows by, and
    /// `junction_offset` is not one. The refusal carries the reason.
    #[test]
    fn an_unmeasured_junction_interval_contributes_nothing() {
        let dir = tempfile::tempdir().unwrap();
        let novel = write_novel(
            dir.path(),
            "n.tsv",
            &[("AAA", "BBB", 0, "junction", "PASS", 80, SEQ)],
        );
        let jx = write_junctions_iv(dir.path(), "j.tsv", &[("AAA", "BBB", 0, 100, "NA")]);
        let err = derive(&params(&[novel], &[jx], &[], None, None))
            .err()
            .expect("no measured junction: no signature");
        assert!(err.to_string().contains("not measured"), "{err}");
        // An input without the column at all is refused with what to do about it.
        let old = dir.path().join("old.tsv");
        std::fs::write(
            &old,
            "sample_id\tgene_a\tgene_b\tcontig_idx\tjunction_offset\n",
        )
        .unwrap();
        let novel = write_novel(dir.path(), "n2.tsv", &[]);
        let err = derive(&params(&[novel], &[old], &[], None, None))
            .err()
            .unwrap();
        assert!(err.to_string().contains("junction_interval"), "{err}");
    }

    /// A merged-away sibling contig has no junction TSV row; its FASTA header carries its own
    /// interval, which is what lets its runs in. A header without one reads as unmeasured.
    #[test]
    fn a_sibling_contig_brings_its_interval_from_the_fasta() {
        let dir = tempfile::tempdir().unwrap();
        let novel = write_novel(
            dir.path(),
            "n.tsv",
            &[
                ("AAA", "BBB", 0, "junction", "PASS", 80, SEQ),
                ("AAA", "BBB", 1, "junction", "PASS", 30, SEQ),
            ],
        );
        let jx = write_junctions(dir.path(), "j.tsv", &[("AAA", "BBB", 0, 100)]);
        let fa = |name: &str, token: &str| {
            let p = dir.path().join(name);
            std::fs::write(
                &p,
                format!(
                    ">S AAA::BBB filter=PASS contig=1 role=junction junction=50{token}\nACGT\n"
                ),
            )
            .unwrap();
            p
        };
        let with = fa("with.fa", " junction_interval=49-50");
        let d = derive(&DeriveParams {
            contigs: std::slice::from_ref(&with),
            ..params(
                std::slice::from_ref(&novel),
                std::slice::from_ref(&jx),
                &[],
                None,
                None,
            )
        })
        .unwrap();
        assert_eq!(d.signatures[0].runs.len(), 2);
        // With no row, the sibling's drawn sides come from the FASTA: written 5'->3' with BBB on
        // the left (audit 7 C7-062), BBB is drawn left, without loci (the FASTA has none).
        let flipped = fa(
            "flipped.fa",
            " junction_interval=49-50 orientation=5to3 five_prime_gene=BBB",
        );
        let d = derive(&DeriveParams {
            contigs: std::slice::from_ref(&flipped),
            ..params(
                std::slice::from_ref(&novel),
                std::slice::from_ref(&jx),
                &[],
                None,
                None,
            )
        })
        .unwrap();
        let sibling = d.signatures[0].runs.iter().find(|r| r.contig == 1).unwrap();
        assert_eq!(
            sibling
                .view
                .sides
                .as_ref()
                .map(|s| [s[0].label.as_str(), s[1].label.as_str()]),
            Some(["BBB", "AAA"])
        );
        let without = fa("without.fa", "");
        let d = derive(&DeriveParams {
            contigs: std::slice::from_ref(&without),
            ..params(&[novel], &[jx], &[], None, None)
        })
        .unwrap();
        assert_eq!(d.signatures[0].runs.len(), 1);
        assert!(d
            .warnings
            .iter()
            .any(|w| w.contains("contig 1") && w.contains("not measured")));
    }

    /// A bridged arm keeps only the windows of its straddle that cover its junction interval
    /// (here one arm with two bases of microhomology), tallied; an arm with no measured
    /// junction has no signature, which leaves the bridge unassessable, its row kept with the
    /// reason.
    #[test]
    fn a_bridge_arm_keeps_only_windows_spanning_its_junction() {
        let dir = tempfile::tempdir().unwrap();
        let sa = &SEQ[..44];
        let sb = &SEQ[10..54];
        let p = write_breakends_iv(
            dir.path(),
            "b.tsv",
            &[(
                "BR1", "PAX3", "FOXO1", "BE1+BE2", 100, sa, sb, "20-23", "21-22",
            )],
        );
        let d = derive_bridges(&[p], &[], None, 23).unwrap();
        let b = &d.bridges[0];
        for (sig, (lo, hi)) in b.sigs.iter().zip([(20, 23), (21, 22)]) {
            for &(_, pos) in sig.kmers.values() {
                assert!(pos <= lo && pos + 22 >= hi, "window at {pos}");
            }
        }
        assert_eq!(b.sigs[0].kmers.len(), 20);
        assert_eq!(b.sigs[0].n_dropped_kmers, 2);
        assert_eq!(b.sigs[1].kmers.len(), 22);
        assert_eq!(b.sigs[1].n_dropped_kmers, 0);

        let p = write_breakends_iv(
            dir.path(),
            "na.tsv",
            &[(
                "BR1", "PAX3", "FOXO1", "BE1+BE2", 100, sa, sb, "20-23", "NA",
            )],
        );
        let d = derive_bridges(&[p], &[], None, 23).unwrap();
        assert_eq!(d.bridges.len(), 1);
        let [a, b] = &d.bridges[0].sigs;
        assert_eq!(a.kmers.len(), 20, "the measured arm is unchanged");
        assert!(b.kmers.is_empty() && b.runs.is_empty());
        assert!(b
            .emptied
            .as_deref()
            .unwrap()
            .contains("no measured junction"));
        assert!(d
            .warnings
            .iter()
            .any(|w| w.contains("no measured junction")));
    }

    /// Default selection is PASS contigs only; --pair + --contig reaches a rejected one,
    /// and the verdict of what was reached is recorded, not laundered.
    #[test]
    fn contig_flag_reaches_a_rejected_contig_and_records_its_verdict() {
        let dir = tempfile::tempdir().unwrap();
        let novel = write_novel(
            dir.path(),
            "n.tsv",
            &[("AAA", "BBB", 1, "junction", "lowfrag", 80, SEQ)],
        );
        let jx = write_junctions(dir.path(), "j.tsv", &[("AAA", "BBB", 1, 100)]);
        assert!(derive(&params(
            std::slice::from_ref(&novel),
            std::slice::from_ref(&jx),
            &[],
            None,
            None
        ))
        .is_err());
        let d = derive(&params(&[novel], &[jx], &[], Some("AAA::BBB"), Some(1))).unwrap();
        assert_eq!(
            d.signatures[0].source_contigs,
            vec![(1, "lowfrag".to_string())]
        );
        assert!(
            d.signatures[0].provenance.explicit,
            "--contig is an explicit selection, and the report must know it"
        );
    }

    /// Pair normalisation: the novel TSV and the flag may name the genes in either
    /// order and still join.
    #[test]
    fn pair_order_does_not_matter() {
        let dir = tempfile::tempdir().unwrap();
        let novel = write_novel(
            dir.path(),
            "n.tsv",
            &[("BBB", "AAA", 0, "junction", "PASS", 80, SEQ)],
        );
        let jx = write_junctions(dir.path(), "j.tsv", &[("AAA", "BBB", 0, 100)]);
        let d = derive(&params(&[novel], &[jx], &[], Some("AAA::BBB"), None)).unwrap();
        assert_eq!(d.signatures[0].pair, "AAA::BBB");
        // The drawn sides follow the contig AS WRITTEN, which reads the junction row's genes in
        // the row's order (AAA then BBB: the contig is written 5'->3', audit 7 C7-062), each
        // with its own breakpoint, whatever order the novel row (pair-key order, BBB first)
        // names them in. Before, the novel row's first gene was drawn on the left: the contig as
        // stored.
        let sides = d.signatures[0].runs[0].view.sides.clone().unwrap();
        assert_eq!(sides[0].label, "AAA");
        assert_eq!(sides[0].locus, Some(("chr1".into(), 100)));
        assert_eq!(sides[1].label, "BBB");
        assert_eq!(sides[1].locus, Some(("chr2".into(), 200)));
    }

    /// Control subtraction removes shared k-mers and counts them; skipping controls
    /// warns instead of failing.
    #[test]
    fn control_subtraction_counts_and_no_controls_warns() {
        let dir = tempfile::tempdir().unwrap();
        let novel = write_novel(
            dir.path(),
            "n.tsv",
            &[("AAA", "BBB", 0, "junction", "PASS", 80, SEQ)],
        );
        let jx = write_junctions(dir.path(), "j.tsv", &[("AAA", "BBB", 0, 100)]);
        // Control shares the run's first 30 bases -> 30-23+1 = 8 k-mers subtracted.
        let ctl = write_novel(
            dir.path(),
            "c.tsv",
            &[("XXX", "YYY", 0, "B-arm", "nojunction", 0, &SEQ[..30])],
        );
        let d = derive(&params(
            std::slice::from_ref(&novel),
            std::slice::from_ref(&jx),
            &[ctl],
            None,
            None,
        ))
        .unwrap();
        assert_eq!(d.signatures[0].n_subtracted, 8);
        let d2 = derive(&params(&[novel], &[jx], &[], None, None)).unwrap();
        assert!(d2.warnings.iter().any(|w| w.contains("no --control")));
    }

    /// A novel/junctions count mismatch is refused up front, not mispaired silently.
    #[test]
    fn unpaired_inputs_are_refused() {
        let dir = tempfile::tempdir().unwrap();
        let novel = write_novel(
            dir.path(),
            "n.tsv",
            &[("AAA", "BBB", 0, "junction", "PASS", 80, SEQ)],
        );
        let err = derive(&params(&[novel], &[], &[], None, None))
            .err()
            .expect("a novel/junctions count mismatch must be refused");
        assert!(err.to_string().contains("pair up"));
    }
}
