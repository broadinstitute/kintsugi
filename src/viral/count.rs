//! `kintsugi experimental viral-count`: viral molecules per type in one sample, from a
//! `viral-index`. Research use only. Not validated.
//!
//! One read name is one molecule (the input is expected to be a consensus BAM, as for
//! `genotype`). Secondary, supplementary, duplicate-flagged and QC-fail records are skipped. Only
//! SEQ is read: no alignment field is evidence.
//!
//! - A molecule is **viral** when one of its reads carries an unbroken run of at least
//!   `--min-kmer-block` consecutive index k-mers (any type). A stray k-mer or two is a
//!   coincidental match and counts for nothing, as in `genotype`.
//! - A viral molecule is **typed** T when one of its reads carries an unbroken run of at least
//!   `--min-kmer-block` consecutive k-mers that T alone carries. A viral molecule typed by no
//!   type (only shared k-mers, or runs too short) is `unassigned`; one typed by several types is
//!   counted under each and in `multi_typed`.
//! - **Assignment**: a molecule typed by several types goes to the best-supported one (most
//!   k-mers of that type alone) when it has at least `--min-type-ratio` times the next one's
//!   support, else it is `ambiguous`. `molecules` counts assigned molecules; `molecules_typed`
//!   counts every molecule typed by the type before assignment.
//! - **Call**: `detected` at `--min-type-molecules` assigned molecules or more, `below_floor`
//!   under it, `not_detected` at zero. `lineage` names the best-matching record only at
//!   `--min-lineage-molecules` or more. These defaults are placeholders, not yet calibrated on
//!   negative samples; the output's header says so.
//! - **Breadth**: the share of the best-matching record's own k-mers seen in the type's assigned
//!   molecules, a coverage measure comparable to "genome covered".

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::{BufRead, Write};
use std::path::Path;

use anyhow::{bail, Context, Result};
use tracing::info;

use super::RESEARCH_NOTICE;
use crate::cli::ViralCountArgs;

/// A loaded index: k-mer -> the types that carry it (ids into `types`).
pub(crate) struct LoadedIndex {
    pub k: usize,
    pub types: Vec<String>,
    pub kmers: HashMap<u64, Vec<u16>>,
    /// Per type: how many index k-mers it alone carries.
    pub unique_per_type: Vec<usize>,
    /// Record names, and for each k-mer one type alone carries, the records that carry it.
    pub records: Vec<String>,
    pub record_type: Vec<u16>,
    pub kmer_records: HashMap<u64, Vec<u16>>,
    /// Per record: how many k-mers of its type's own it carries.
    pub record_unique: Vec<usize>,
}

pub(crate) fn load_index(path: &Path) -> Result<LoadedIndex> {
    let f =
        std::fs::File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let mut k = None;
    let mut types: Vec<String> = Vec::new();
    let mut ids: HashMap<String, u16> = HashMap::new();
    let mut kmers = HashMap::new();
    let mut header = false;
    let mut records: Vec<String> = Vec::new();
    let mut record_type: Vec<u16> = Vec::new();
    let mut rids: HashMap<String, u16> = HashMap::new();
    let mut kmer_records: HashMap<u64, Vec<u16>> = HashMap::new();
    for (i, line) in std::io::BufReader::new(f).lines().enumerate() {
        let line = line.with_context(|| format!("failed to read {}", path.display()))?;
        if let Some(c) = line.strip_prefix('#') {
            if let Some(v) = c.split_whitespace().find_map(|t| t.strip_prefix("k=")) {
                k = Some(v.parse::<usize>().context("bad k= in the index header")?);
            }
            continue;
        }
        if !header {
            if line != "kmer\ttypes\tn_types\trecords" {
                bail!(
                    "{}: not a viral-index TSV (header {line:?})",
                    path.display()
                );
            }
            header = true;
            continue;
        }
        let mut f = line.split('\t');
        let (Some(seq), Some(ts), _, Some(rs)) = (f.next(), f.next(), f.next(), f.next()) else {
            bail!("{} line {}: too few columns", path.display(), i + 1);
        };
        let Some(k) = k else {
            bail!("{}: no k= line before the rows", path.display());
        };
        let mut it = crate::kmer::kmer_iter(seq.as_bytes(), k);
        let (Some((code, _)), None) = (it.next(), it.next()) else {
            bail!(
                "{} line {}: {seq:?} is not one {k}-mer",
                path.display(),
                i + 1
            );
        };
        let mut v = Vec::new();
        for t in ts.split(',') {
            let n = ids.len();
            let id = *ids.entry(t.to_string()).or_insert_with(|| {
                types.push(t.to_string());
                n as u16
            });
            v.push(id);
        }
        if let [t] = v.as_slice() {
            let mut rv = Vec::new();
            for r in rs.split(',') {
                let n = rids.len();
                let id = *rids.entry(r.to_string()).or_insert_with(|| {
                    records.push(r.to_string());
                    record_type.push(*t);
                    n as u16
                });
                if record_type[id as usize] != *t {
                    bail!("{}: record {r} is listed under two types", path.display());
                }
                rv.push(id);
            }
            kmer_records.insert(code, rv);
        }
        if kmers.insert(code, v).is_some() {
            bail!(
                "{} line {}: k-mer {seq} is listed twice",
                path.display(),
                i + 1
            );
        }
    }
    let Some(k) = k else {
        bail!("{}: no k= header line", path.display());
    };
    if kmers.is_empty() {
        bail!("{}: the index has no k-mers", path.display());
    }
    let mut unique_per_type = vec![0usize; types.len()];
    for v in kmers.values() {
        if let [t] = v.as_slice() {
            unique_per_type[*t as usize] += 1;
        }
    }
    let mut record_unique = vec![0usize; records.len()];
    for rv in kmer_records.values() {
        for r in rv {
            record_unique[*r as usize] += 1;
        }
    }
    Ok(LoadedIndex {
        k,
        types,
        kmers,
        unique_per_type,
        records,
        record_type,
        kmer_records,
        record_unique,
    })
}

/// What one read says: the longest unbroken run of index k-mers (any type), and per type the
/// longest unbroken run of k-mers that type alone carries, with those k-mers.
#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct ReadHits {
    pub any_run: usize,
    pub type_run: BTreeMap<u16, usize>,
    pub type_kmers: BTreeMap<u16, BTreeSet<u64>>,
}

/// Runs are over consecutive k-mer START positions in the read: a non-ACGT base, or a k-mer
/// not in the index, ends a run.
pub(crate) fn read_hits(idx: &LoadedIndex, seq: &[u8]) -> ReadHits {
    let mut h = ReadHits::default();
    let (mut any, mut last_any) = (0usize, None::<usize>);
    let mut cur: HashMap<u16, (usize, usize)> = HashMap::new(); // type -> (run, last pos)
    for (km, pos) in crate::kmer::kmer_iter(seq, idx.k) {
        let Some(ts) = idx.kmers.get(&km) else {
            continue;
        };
        any = if last_any == Some(pos.wrapping_sub(1)) {
            any + 1
        } else {
            1
        };
        last_any = Some(pos);
        h.any_run = h.any_run.max(any);
        if let [t] = ts.as_slice() {
            let e = cur.entry(*t).or_insert((0, usize::MAX));
            e.0 = if e.1 == pos.wrapping_sub(1) {
                e.0 + 1
            } else {
                1
            };
            e.1 = pos;
            let best = h.type_run.entry(*t).or_insert(0);
            *best = (*best).max(e.0);
            h.type_kmers.entry(*t).or_default().insert(km);
        }
    }
    h
}

/// The record of type `t` that best explains the k-mers seen: the one whose own share of them
/// is highest (ties by record name); `None` when no k-mer of the type was seen. Returns (record, its own k-mers, how many were seen,
/// breadth). Breadth against the whole type would be diluted by its sub-lineages, of which a
/// sample carries one.
pub(crate) fn best_record(
    idx: &LoadedIndex,
    t: u16,
    seen: &BTreeSet<u64>,
) -> Option<(String, usize, usize, f64)> {
    let mut hit = vec![0usize; idx.records.len()];
    for km in seen {
        for r in idx.kmer_records.get(km).into_iter().flatten() {
            hit[*r as usize] += 1;
        }
    }
    (0..idx.records.len())
        .filter(|&r| idx.record_type[r] == t && idx.record_unique[r] > 0 && hit[r] > 0)
        .map(|r| {
            let tot = idx.record_unique[r];
            (
                idx.records[r].clone(),
                tot,
                hit[r],
                hit[r] as f64 / tot as f64,
            )
        })
        .max_by(|a, b| a.3.total_cmp(&b.3).then(b.0.cmp(&a.0)))
}

/// Which type a viral molecule is assigned to.
#[derive(Debug, PartialEq, Eq)]
pub(crate) enum Assignment {
    /// No type reached the block floor: viral, type unknown.
    Untyped,
    /// One type, or one type with at least `ratio` times the next type's support.
    Type(u16),
    /// Several types and no clear winner.
    Ambiguous,
}

/// Assign a molecule from the types it was typed by (`typed`) and its support for each (the
/// distinct k-mers of that type alone it carries). A molecule typed by several types goes to the
/// best-supported one when that one has at least `ratio` times the next one's support; otherwise
/// it is ambiguous. One HPV16 molecule carrying a short stretch that matches another type is
/// HPV16, not both.
pub(crate) fn assign(
    typed: &BTreeSet<u16>,
    support: &BTreeMap<u16, usize>,
    ratio: f64,
) -> Assignment {
    let mut s: Vec<(usize, u16)> = typed
        .iter()
        .map(|t| (support.get(t).copied().unwrap_or(0), *t))
        .collect();
    s.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
    match s.as_slice() {
        [] => Assignment::Untyped,
        [(_, t)] => Assignment::Type(*t),
        [(a, t), (b, _), ..] if *a as f64 >= ratio * (*b as f64) && a > b => Assignment::Type(*t),
        _ => Assignment::Ambiguous,
    }
}

/// A type's call from its assigned molecules: `detected` at or above the floor, `below_floor`
/// when some but fewer, `not_detected` at zero.
/// Each type's covered share (`covered(row)`: bases with a read over the record's length), and
/// `low_coverage` for a type at the molecule floor below `min`: a few molecules scattered over a
/// sliver of the genome (cross-talk or contamination from another sample) are not taken as the
/// type being present.
pub(crate) fn apply_coverage(
    typing: &mut Typing,
    covered: impl Fn(&TypingRow) -> Option<f64>,
    min: f64,
) {
    for r in &mut typing.rows {
        r.covered = covered(r);
        if r.call == "detected" && r.covered.is_some_and(|c| c < min) {
            r.call = "low_coverage";
        }
    }
}

pub(crate) fn call(molecules: u64, floor: u64) -> &'static str {
    match molecules {
        0 => "not_detected",
        m if m >= floor => "detected",
        _ => "below_floor",
    }
}

#[derive(Default, Clone)]
struct Molecule {
    viral: bool,
    typed: BTreeSet<u16>,
    kmers: BTreeMap<u16, BTreeSet<u64>>,
    /// Reads of this molecule seen so far.
    reads: u8,
}

/// Running totals over finished molecules.
#[derive(Clone)]
struct Totals {
    typed: Vec<u64>,
    assigned: Vec<u64>,
    seen: Vec<BTreeSet<u64>>,
    viral: u64,
    unassigned: u64,
    multi: u64,
    ambiguous: u64,
}

impl Totals {
    fn new(nt: usize) -> Self {
        Totals {
            typed: vec![0; nt],
            assigned: vec![0; nt],
            seen: vec![BTreeSet::new(); nt],
            viral: 0,
            unassigned: 0,
            multi: 0,
            ambiguous: 0,
        }
    }

    /// Fold in one finished molecule.
    fn add(&mut self, m: &Molecule, ratio: f64) {
        if !m.viral {
            return;
        }
        self.viral += 1;
        if m.typed.len() > 1 {
            self.multi += 1;
        }
        for t in &m.typed {
            self.typed[*t as usize] += 1;
        }
        let support: BTreeMap<u16, usize> = m.kmers.iter().map(|(t, k)| (*t, k.len())).collect();
        match assign(&m.typed, &support, ratio) {
            Assignment::Untyped => self.unassigned += 1,
            Assignment::Ambiguous => self.ambiguous += 1,
            Assignment::Type(t) => {
                self.assigned[t as usize] += 1;
                if let Some(ks) = m.kmers.get(&t) {
                    self.seen[t as usize].extend(ks);
                }
            }
        }
    }
}

/// Per-molecule typing evidence. A molecule is finished, folded into the running totals and
/// dropped as soon as its last read arrives (two for a paired read, one otherwise); only molecules
/// still waiting for a mate are held. One still waiting at the end (its mate skipped, or never
/// viral before the molecule was first seen) is finished then. Every molecule is assigned from the
/// same reads either way, so the result does not depend on read order.
pub(crate) struct TypingAcc {
    ratio: f64,
    pending: HashMap<Vec<u8>, Molecule>,
    done: Totals,
}

impl TypingAcc {
    pub(crate) fn new(n_types: usize, ratio: f64) -> Self {
        TypingAcc {
            ratio,
            pending: HashMap::new(),
            done: Totals::new(n_types),
        }
    }

    /// Add one calling read; `paired` says the molecule has two reads.
    pub(crate) fn observe(
        &mut self,
        idx: &LoadedIndex,
        block: usize,
        qname: &[u8],
        seq: &[u8],
        paired: bool,
    ) {
        self.observe_runs(idx, block, qname, seq, paired);
    }

    /// [`Self::observe`], handing back the read's longest run of each type's own k-mers.
    pub(crate) fn observe_runs(
        &mut self,
        idx: &LoadedIndex,
        block: usize,
        qname: &[u8],
        seq: &[u8],
        paired: bool,
    ) -> BTreeMap<u16, usize> {
        let want = if paired { 2 } else { 1 };
        let h = read_hits(idx, seq);
        let runs = h.type_run.clone();
        if h.any_run == 0 {
            // No viral k-mer: it can still be the last read of a pending molecule.
            if let Some(m) = self.pending.get_mut(qname) {
                m.reads += 1;
                if m.reads >= want {
                    let m = self.pending.remove(qname).unwrap_or_default();
                    self.done.add(&m, self.ratio);
                }
            }
            return runs;
        }
        let m = self.pending.entry(qname.to_vec()).or_default();
        m.reads += 1;
        m.viral |= h.any_run >= block;
        for (t, run) in &h.type_run {
            if *run >= block {
                m.typed.insert(*t);
            }
        }
        for (t, ks) in h.type_kmers {
            m.kmers.entry(t).or_default().extend(ks);
        }
        if m.reads >= want {
            let m = self.pending.remove(qname).unwrap_or_default();
            self.done.add(&m, self.ratio);
        }
        runs
    }

    /// The totals over every molecule, finishing those still pending.
    fn totals(&self) -> Totals {
        let mut t = self.done.clone();
        for m in self.pending.values() {
            t.add(m, self.ratio);
        }
        t
    }
}

/// The typing settings.
pub(crate) struct TypingRules {
    pub block: usize,
    pub ratio: f64,
    pub min_type_molecules: u64,
    pub min_lineage_molecules: u64,
    /// The share of a type's genome positions with at least one read below which a type at the
    /// molecule floor is `low_coverage` instead of `detected` ([`apply_coverage`]; 0 = no rule).
    pub min_covered: f64,
}

/// One type's row of the typing table.
#[derive(Debug, Clone, serde::Serialize)]
pub(crate) struct TypingRow {
    #[serde(rename = "type")]
    pub ty: String,
    #[serde(skip)]
    pub type_id: u16,
    pub call: &'static str,
    pub molecules: u64,
    pub molecules_typed: u64,
    pub per_million_fragments: f64,
    pub type_kmers_seen: usize,
    pub type_kmers: usize,
    pub best_record: Option<String>,
    pub best_record_kmers: Option<usize>,
    pub best_record_seen: Option<usize>,
    pub breadth: Option<f64>,
    pub lineage: Option<String>,
    /// The share of a record's bases with at least one read ([`apply_coverage`]): the type's
    /// best-matching record (`best_record`), else its position record; none without the viral
    /// FASTA (`viral-count`).
    pub covered: Option<f64>,
}

/// The typing result: molecule totals and one row per type, in table order.
#[derive(Debug, Clone, serde::Serialize)]
pub(crate) struct Typing {
    pub viral_molecules: u64,
    pub unassigned: u64,
    pub multi_typed: u64,
    pub ambiguous: u64,
    pub rows: Vec<TypingRow>,
}

/// Assign the molecules and build the typing table.
pub(crate) fn tally(
    idx: &LoadedIndex,
    acc: &TypingAcc,
    fragments: u64,
    rules: &TypingRules,
) -> Typing {
    let nt = idx.types.len();
    debug_assert_eq!(acc.ratio, rules.ratio);
    let Totals {
        typed,
        assigned,
        seen,
        viral,
        unassigned,
        multi,
        ambiguous,
    } = acc.totals();
    let mut order: Vec<usize> = (0..nt).collect();
    order.sort_by(|&a, &b| {
        assigned[b]
            .cmp(&assigned[a])
            .then(typed[b].cmp(&typed[a]))
            .then(idx.types[a].cmp(&idx.types[b]))
    });
    let rows = order
        .into_iter()
        .map(|t| {
            let per_m = if fragments > 0 {
                assigned[t] as f64 * 1e6 / fragments as f64
            } else {
                0.0
            };
            let best = best_record(idx, t as u16, &seen[t]);
            let lineage = match &best {
                Some((r, ..)) if assigned[t] >= rules.min_lineage_molecules => Some(r.clone()),
                _ => None,
            };
            TypingRow {
                ty: idx.types[t].clone(),
                type_id: t as u16,
                call: call(assigned[t], rules.min_type_molecules),
                molecules: assigned[t],
                molecules_typed: typed[t],
                per_million_fragments: per_m,
                type_kmers_seen: seen[t].len(),
                type_kmers: idx.unique_per_type[t],
                best_record: best.as_ref().map(|b| b.0.clone()),
                best_record_kmers: best.as_ref().map(|b| b.1),
                best_record_seen: best.as_ref().map(|b| b.2),
                breadth: best.as_ref().map(|b| b.3),
                lineage,
                covered: None,
            }
        })
        .collect();
    Typing {
        viral_molecules: viral,
        unassigned,
        multi_typed: multi,
        ambiguous,
        rows,
    }
}

/// Write the typing TSV.
pub(crate) fn write_typing_table(
    typing: &Typing,
    totals: &super::ReadTotals,
    sample_id: &str,
    rules: &TypingRules,
    out: &Path,
) -> Result<()> {
    let (records, fragments, skipped) = (totals.records, totals.fragments, totals.skipped);
    let block = rules.block;
    let (viral, unassigned, multi, ambiguous) = (
        typing.viral_molecules,
        typing.unassigned,
        typing.multi_typed,
        typing.ambiguous,
    );
    info!(
        records,
        fragments, viral, unassigned, "viral molecules counted"
    );
    let mut w = crate::out_file::OutFile::create(out)?;
    writeln!(
        w,
        "# kintsugi experimental viral-count v{}: {RESEARCH_NOTICE}",
        env!("CARGO_PKG_VERSION")
    )?;
    writeln!(
        w,
        "# sample={sample_id} records={records} fragments={fragments} skipped_flagged={skipped} \
         viral_molecules={viral} unassigned={unassigned} multi_typed={multi} ambiguous={ambiguous} \
         min_kmer_block={block}"
    )?;
    writeln!(
        w,
        "# rules: min_type_ratio={} min_type_molecules={} min_lineage_molecules={} \
         min_type_covered={} (defaults are placeholders, not calibrated on negative samples)",
        rules.ratio, rules.min_type_molecules, rules.min_lineage_molecules, rules.min_covered
    )?;
    writeln!(
        w,
        "sample_id\ttype\tcall\tmolecules\tmolecules_typed\tper_million_fragments\ttype_kmers_seen\ttype_kmers\tbest_record\tbest_record_kmers\tbest_record_seen\tbreadth\tlineage\tcovered"
    )?;
    let na = |o: Option<String>| o.unwrap_or_else(|| "NA".into());
    for r in &typing.rows {
        writeln!(
            w,
            "{sample_id}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.ty,
            r.call,
            r.molecules,
            r.molecules_typed,
            r.per_million_fragments,
            r.type_kmers_seen,
            r.type_kmers,
            na(r.best_record.clone()),
            na(r.best_record_kmers.map(|v| v.to_string())),
            na(r.best_record_seen.map(|v| v.to_string())),
            na(r.breadth.map(|v| format!("{v:.4}"))),
            na(r.lineage.clone()),
            na(r.covered.map(|v| format!("{v:.4}"))),
        )?;
    }
    w.commit()?;
    Ok(())
}

/// Assign the molecules and write the typing TSV.
pub(crate) fn write_typing(
    idx: &LoadedIndex,
    acc: &TypingAcc,
    totals: &super::ReadTotals,
    sample_id: &str,
    rules: &TypingRules,
    out: &Path,
) -> Result<()> {
    let typing = tally(idx, acc, totals.fragments, rules);
    write_typing_table(&typing, totals, sample_id, rules, out)
}

/// Run `kintsugi experimental viral-count`.
pub fn run_viral_count(args: &ViralCountArgs) -> Result<()> {
    tracing::warn!("kintsugi experimental viral-count: {RESEARCH_NOTICE}");
    let idx = load_index(&args.index)?;
    info!(
        types = idx.types.len(),
        kmers = idx.kmers.len(),
        k = idx.k,
        "viral index loaded"
    );
    let rules = TypingRules {
        block: args.min_kmer_block,
        ratio: args.min_type_ratio,
        min_type_molecules: args.min_type_molecules,
        min_lineage_molecules: args.min_lineage_molecules,
        // the standalone count has no positions, so no coverage and no coverage rule
        min_covered: 0.0,
    };
    let mut acc = TypingAcc::new(idx.types.len(), rules.ratio);
    let totals = super::scan_bam(&args.bam, args.reference.as_deref(), |q, s, paired| {
        acc.observe(&idx, rules.block, q, s, paired)
    })?;
    write_typing(&idx, &acc, &totals, &args.sample_id, &rules, &args.output)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_type_at_the_floor_over_a_sliver_of_its_genome_is_low_coverage() {
        let row = |id: u16, call: &'static str, m: u64| TypingRow {
            ty: format!("T{id}"),
            type_id: id,
            call,
            molecules: m,
            molecules_typed: m,
            per_million_fragments: 0.0,
            type_kmers_seen: 0,
            type_kmers: 0,
            best_record: None,
            best_record_kmers: None,
            best_record_seen: None,
            breadth: None,
            lineage: None,
            covered: None,
        };
        let mut t = Typing {
            viral_molecules: 0,
            unassigned: 0,
            multi_typed: 0,
            ambiguous: 0,
            rows: vec![
                row(0, "detected", 5000),
                row(1, "detected", 18),
                row(2, "below_floor", 1),
                row(3, "detected", 30),
            ],
        };
        let cov = [Some(0.99), Some(0.07), Some(0.001), None];
        apply_coverage(&mut t, |r| cov[r.type_id as usize], 0.10);
        let got: Vec<_> = t.rows.iter().map(|r| (r.call, r.covered)).collect();
        assert_eq!(got[0], ("detected", Some(0.99)));
        assert_eq!(got[1], ("low_coverage", Some(0.07)));
        assert_eq!(got[2], ("below_floor", Some(0.001)));
        assert_eq!(got[3], ("detected", None), "no positions: no rule");
    }

    fn index(k: usize, rows: &[(&str, &[u16])], types: &[&str]) -> LoadedIndex {
        let mut kmers = HashMap::new();
        for (s, ts) in rows {
            let (c, _) = crate::kmer::kmer_iter(s.as_bytes(), k).next().unwrap();
            kmers.insert(c, ts.to_vec());
        }
        let mut unique_per_type = vec![0; types.len()];
        for v in kmers.values() {
            if let [t] = v.as_slice() {
                unique_per_type[*t as usize] += 1;
            }
        }
        LoadedIndex {
            k,
            types: types.iter().map(|s| s.to_string()).collect(),
            kmers,
            unique_per_type,
            records: Vec::new(),
            record_type: Vec::new(),
            kmer_records: HashMap::new(),
            record_unique: Vec::new(),
        }
    }

    /// The k-windows of `s`, asserting they are distinct canonical k-mers: a window that is
    /// another's reverse complement would be one index entry and quietly change the fixture.
    fn windows(s: &str, k: usize) -> Vec<String> {
        let ws: Vec<String> = (0..=s.len() - k).map(|i| s[i..i + k].to_string()).collect();
        let canon: BTreeSet<u64> = crate::kmer::kmer_iter(s.as_bytes(), k)
            .map(|(c, _)| c)
            .collect();
        assert_eq!(
            canon.len(),
            ws.len(),
            "fixture {s} repeats a canonical {k}-mer"
        );
        ws
    }

    #[test]
    fn runs_count_consecutive_index_kmers_and_break_at_a_miss() {
        let k = 5;
        let viral = "ACCAGTCGATGGC"; // 9 windows
        let rows: Vec<(String, Vec<u16>)> = windows(viral, k)
            .into_iter()
            .map(|w| (w, vec![0]))
            .collect();
        let rows: Vec<(&str, &[u16])> = rows
            .iter()
            .map(|(s, v)| (s.as_str(), v.as_slice()))
            .collect();
        let idx = index(k, &rows, &["V1"]);
        let h = read_hits(&idx, viral.as_bytes());
        assert_eq!(h.any_run, 9);
        assert_eq!(h.type_run[&0], 9);
        // An N in the middle splits the run.
        let mut broken = viral.to_string();
        broken.replace_range(6..7, "N");
        let h = read_hits(&idx, broken.as_bytes());
        assert!(h.any_run < 9, "{}", h.any_run);
        // A read with no viral sequence has no hits.
        assert_eq!(read_hits(&idx, b"TTTTTTTTTTTT"), ReadHits::default());
    }

    #[test]
    fn breadth_is_against_the_best_matching_record_of_the_type() {
        // V1 has two records, V1_Ref and V1_B1; a sample carrying V1_B1 sees all of B1's own
        // k-mers but few of Ref's. Pooled breadth would be about half; best-record breadth is 1.
        let k = 5;
        let shared = windows("ACCAGTCGATGGC", k); // 9 k-mers carried by both records
        let ref_only = windows("TTGGACATCCGTA", k); // 9 carried by V1_Ref only
        let dir = std::env::temp_dir().join(format!("viral_breadth_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("idx.tsv");
        let mut t = String::from("# k=5\nkmer\ttypes\tn_types\trecords\n");
        for w in &shared {
            t.push_str(&format!("{w}\tV1\t1\tV1_B1,V1_Ref\n"));
        }
        for w in &ref_only {
            t.push_str(&format!("{w}\tV1\t1\tV1_Ref\n"));
        }
        std::fs::write(&p, t).unwrap();
        let idx = load_index(&p).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        let seen: BTreeSet<u64> = shared
            .iter()
            .map(|w| crate::kmer::kmer_iter(w.as_bytes(), k).next().unwrap().0)
            .collect();
        let (rec, tot, hit, br) = best_record(&idx, 0, &seen).unwrap();
        assert_eq!((rec.as_str(), tot, hit), ("V1_B1", 9, 9));
        assert!((br - 1.0).abs() < 1e-12);
        assert_eq!(idx.unique_per_type[0], 18);
        assert_eq!(
            best_record(&idx, 0, &BTreeSet::new()),
            None,
            "nothing seen, no record"
        );
    }

    #[test]
    fn molecules_finished_as_they_complete_give_the_same_typing_in_any_read_order() {
        let k = 5;
        let viral = "ACCAGTCGATGGC";
        let rows: Vec<(String, Vec<u16>)> = windows(viral, k)
            .into_iter()
            .map(|w| (w, vec![0]))
            .collect();
        let rows: Vec<(&str, &[u16])> = rows
            .iter()
            .map(|(s, v)| (s.as_str(), v.as_slice()))
            .collect();
        let idx = index(k, &rows, &["V1"]);
        let rules = TypingRules {
            block: 5,
            ratio: 2.0,
            min_type_molecules: 2,
            min_lineage_molecules: 10,
            min_covered: 0.0,
        };
        // (name, seq, paired): a viral pair, a pair whose viral read comes second, a pair
        // whose mate never arrives, an unpaired viral read, a non-viral pair
        let reads: Vec<(&[u8], &[u8], bool)> = vec![
            (b"a", viral.as_bytes(), true),
            (b"a", &viral.as_bytes()[2..], true),
            (b"b", b"TTTTTTTTTTTTTT", true),
            (b"b", viral.as_bytes(), true),
            (b"c", viral.as_bytes(), true),
            (b"d", viral.as_bytes(), false),
            (b"e", b"GGGGGGGGGGGG", true),
            (b"e", b"GGGGGGGGGGGG", true),
        ];
        let run = |order: &[usize]| {
            let mut acc = TypingAcc::new(1, rules.ratio);
            for &i in order {
                let (q, sq, p) = reads[i];
                acc.observe(&idx, rules.block, q, sq, p);
            }
            let t = tally(&idx, &acc, 4, &rules);
            (
                t.viral_molecules,
                t.rows[0].molecules,
                t.rows[0].molecules_typed,
                t.rows[0].type_kmers_seen,
            )
        };
        let forward: Vec<usize> = (0..reads.len()).collect();
        let backward: Vec<usize> = forward.iter().rev().copied().collect();
        let interleaved = vec![0, 2, 4, 6, 1, 3, 5, 7];
        let want = run(&forward);
        assert_eq!(want.0, 4, "a, b, c and d are viral molecules");
        assert_eq!(run(&backward), want);
        assert_eq!(run(&interleaved), want);
    }

    #[test]
    fn a_molecule_goes_to_its_best_supported_type_or_is_ambiguous() {
        let set = |v: &[u16]| v.iter().copied().collect::<BTreeSet<u16>>();
        let sup = |v: &[(u16, usize)]| v.iter().copied().collect::<BTreeMap<u16, usize>>();
        assert_eq!(assign(&set(&[]), &sup(&[]), 2.0), Assignment::Untyped);
        assert_eq!(
            assign(&set(&[3]), &sup(&[(3, 6)]), 2.0),
            Assignment::Type(3)
        );
        // the batch-10 case: dozens of HPV16 k-mers against a 5-7 k-mer stretch of another type
        assert_eq!(
            assign(&set(&[0, 7]), &sup(&[(0, 60), (7, 6)]), 2.0),
            Assignment::Type(0)
        );
        // under the ratio, and a tie, are ambiguous
        assert_eq!(
            assign(&set(&[0, 7]), &sup(&[(0, 11), (7, 6)]), 2.0),
            Assignment::Ambiguous
        );
        assert_eq!(
            assign(&set(&[0, 7]), &sup(&[(0, 6), (7, 6)]), 1.0),
            Assignment::Ambiguous
        );
        // the order of the type ids does not matter
        assert_eq!(
            assign(&set(&[0, 7]), &sup(&[(0, 6), (7, 60)]), 2.0),
            Assignment::Type(7)
        );
    }

    #[test]
    fn a_type_is_detected_only_at_the_molecule_floor() {
        assert_eq!(call(0, 2), "not_detected");
        assert_eq!(call(1, 2), "below_floor");
        assert_eq!(call(2, 2), "detected");
        assert_eq!(call(1, 1), "detected");
    }

    #[test]
    fn a_shared_kmer_extends_the_viral_run_but_not_a_type_run() {
        let k = 5;
        let s = "ACCAGTCGATG"; // 7 windows
        let ws = windows(s, k);
        // windows 0-2 unique to V1, 3 shared by V1 and V2, 4-6 unique to V1
        let ts: Vec<Vec<u16>> = (0..ws.len())
            .map(|i| if i == 3 { vec![0, 1] } else { vec![0] })
            .collect();
        let rows: Vec<(&str, &[u16])> = ws
            .iter()
            .zip(&ts)
            .map(|(w, t)| (w.as_str(), t.as_slice()))
            .collect();
        let idx = index(k, &rows, &["V1", "V2"]);
        let h = read_hits(&idx, s.as_bytes());
        assert_eq!(h.any_run, 7);
        assert_eq!(h.type_run[&0], 3, "the shared k-mer breaks V1's own run");
        assert!(!h.type_run.contains_key(&1));
        assert_eq!(h.type_kmers[&0].len(), 6);
    }
}
