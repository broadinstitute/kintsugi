//! The viral HTML report (`kintsugi experimental viral --html-report`). Research use only. Not
//! validated.
//!
//! A self-contained page, like the fusion and genotype reports: the report data travels as JSON
//! inside the page, and the page's own script draws it (no server, no external files). It shows
//! the run and its settings, the typing table, read depth along each detected type's genome, and
//! the candidate joins: a table of every join (up to TABLE_ROWS), and for the top EVIDENCE_ROWS
//! the viral reference beside the wall with each distinct partner sequence aligned at it.
//!
//! **Genome paths**: for the strongest sites (--site-views, each with --site-view-min-molecules), the
//! inserted viral piece read as human, viral piece, human: the chromosome (--cytobands), the human
//! genes around the site (--gene-annotation), and the viral genome with its genes (--viral-genes),
//! with each join drawn from its human end to its viral wall. Each input is optional.
//!
//! **Depth**: for every calling read, the bases of a type's position record (its first record in
//! --viral-fasta, normally its reference genome) that the read's mapped viral k-mers cover, each
//! base counted once per read. A stretch the sample lacks shows as zero depth; so does a stretch
//! where the sample's lineage differs from the position record, or whose k-mers are not in the
//! index (shared with the human genome), so a gap is a prompt to look, not a finding.

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use anyhow::{Context, Result};
use serde::Serialize;

use super::count::{LoadedIndex, Typing, TypingRules};
use super::junctions::{JunctionRow, Positions};
use super::sites::{Site, SiteView};
use super::{ReadTotals, RESEARCH_NOTICE};

/// Joins whose evidence (reads at the wall) the page shows, and rows the page's table carries
/// (the TSV has all of them).
pub(crate) const EVIDENCE_ROWS: usize = 20;
pub(crate) const TABLE_ROWS: usize = 500;

/// The joins section's input.
pub(crate) struct Joins<'a> {
    pub joined_reads: u64,
    pub adapter_trimmed: u64,
    pub rows: &'a [JunctionRow],
    /// Placement was attempted (--reference-positions given).
    pub placement: bool,
    pub sites: &'a [Site],
    pub site_window: u32,
    pub views: &'a [SiteView],
    /// Joins not placed in the human genome (no site), strongest first, with contigs.
    pub unplaced: &'a [JunctionRow],
    pub genomes: &'a std::collections::BTreeMap<String, Genome>,
    /// Read filters recorded in the input's header (`input_filters`).
    pub input_filters: &'a [String],
    /// The events rule: events with at least this many molecules pass.
    pub event_min_molecules: usize,
    /// Events with fewer molecules than this are not listed at all (counted only).
    pub listing_min_molecules: usize,
    /// The first fragments of each detected type, in input order ([`TypeSampler`]).
    pub type_reads: &'a BTreeMap<String, Vec<TypeFragment>>,
    /// Joins with no human position and fewer molecules than the listing floor (counted only).
    pub unplaced_unlisted: usize,
    /// Breaks where the reads carry on along the same viral genome past a variant next to the
    /// wall (class `viral_variant`): not joins, listed apart, strongest first.
    pub variants: &'a [JunctionRow],
    /// Turns onto the other strand nearby in a small share of the molecules (class
    /// `viral_foldback`): counted only.
    pub foldbacks: usize,
    /// Joins within the virus with splice signals (class `viral_splice`): counted only.
    pub splices: usize,
    /// How many of the unplaced joins, strongest first, carry their contig.
    pub contig_views: usize,
    /// A gene annotation was given (--gene-annotation): without one, sites have no genes to name.
    pub gene_annotation: bool,
    /// Bases of the other DNA, next to the break, that tell a join's partner sequences apart
    /// (--partner-prefix).
    pub partner_prefix: usize,
    /// Per detected type: its genome cut into segments at its joins, and the paths through them
    /// (the reconstruction section).
    pub graphs: &'a [super::graph::Graph],
}

/// A viral type's position record, its length and genes, for drawing its genome.
#[derive(Debug, Serialize)]
pub(crate) struct Genome {
    pub record: String,
    pub length: u32,
    pub genes: Vec<(String, u32, u32)>,
}

/// Fragments kept per type for the report's "reads for this type" view.
pub(crate) const TYPE_SAMPLE: usize = 200;

/// The bases k-mers starting at `starts` cover on a circular record of length `len`, as the
/// shortest arc holding them all: (first, last), 1-based; first > last when the arc crosses the
/// record's end and start.
pub(crate) fn circular_span(starts: &mut [u32], k: u32, len: u32) -> Option<(u32, u32)> {
    if starts.is_empty() || len == 0 {
        return None;
    }
    starts.sort_unstable();
    // the arc is the circle minus its largest gap between consecutive k-mer starts
    let n = starts.len();
    let (mut gap, mut after) = (starts[0] + len - starts[n - 1], 0usize);
    for i in 1..n {
        let g = starts[i] - starts[i - 1];
        if g > gap {
            gap = g;
            after = i;
        }
    }
    let first = starts[after];
    let last_start = starts[(after + n - 1) % n];
    let last = (last_start + k - 1) % len;
    Some((first + 1, last + 1))
}

/// One read of a sampled fragment: its sequence and where its k-mers fall on the type's position
/// record (1-based first and last base covered, and how many of its k-mers are on the record).
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub(crate) struct SampleMate {
    pub seq: String,
    pub span: Option<(u32, u32)>,
    pub kmers: usize,
}

/// A fragment (read pair, or single read) sampled for a type, reads in input order.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub(crate) struct TypeFragment {
    pub name: String,
    pub mates: Vec<SampleMate>,
}

/// Up to [`TYPE_SAMPLE`] fragments per type, a uniform random sample (fixed seed, so a rerun
/// keeps the same ones) of the fragments that qualify, kept in the order sampled. A read is sampled for a type when
/// that type alone has its longest run of the type's own k-mers, at least `block` long (the run
/// typing uses); its mate is the name-adjacent read (a name-grouped input).
pub(crate) struct TypeSampler {
    block: usize,
    cap: usize,
    by_type: Vec<Vec<TypeFragment>>,
    prev_name: Vec<u8>,
    prev_seq: Vec<u8>,
    /// The fragment waiting for its second read: (name, type, index).
    open: Option<(Vec<u8>, u16, usize)>,
    /// Qualifying fragments seen per type, and the sampler's random state (fixed seed).
    seen: Vec<u64>,
    rng: u64,
    prev_considered: bool,
}

impl TypeSampler {
    pub(crate) fn new(n_types: usize, block: usize, cap: usize) -> Self {
        TypeSampler {
            block,
            cap,
            by_type: vec![Vec::new(); n_types],
            prev_name: Vec::new(),
            prev_seq: Vec::new(),
            open: None,
            seen: vec![0; n_types],
            rng: 0x9E37_79B9_7F4A_7C15,
            prev_considered: false,
        }
    }

    fn next_rand(&mut self) -> u64 {
        // xorshift64*
        self.rng ^= self.rng >> 12;
        self.rng ^= self.rng << 25;
        self.rng ^= self.rng >> 27;
        self.rng.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    fn mate(pos: &Positions, k: usize, seq: &[u8], t: u16) -> SampleMate {
        let mut starts: Vec<u32> = Vec::new();
        let mut len = 0;
        for (km, _) in crate::kmer::kmer_iter(seq, k) {
            if let Some(&(tt, vs, l, _)) = pos.map.get(&km) {
                if tt == t {
                    starts.push(vs);
                    len = l;
                }
            }
        }
        SampleMate {
            seq: String::from_utf8_lossy(seq).into_owned(),
            span: circular_span(&mut starts, k as u32, len),
            kmers: starts.len(),
        }
    }

    /// Add one calling read with its per-type runs (from typing).
    pub(crate) fn observe(
        &mut self,
        pos: &Positions,
        k: usize,
        qname: &[u8],
        seq: &[u8],
        runs: &BTreeMap<u16, usize>,
    ) {
        if let Some((n, t, i)) = self.open.take() {
            if n == qname {
                let m = Self::mate(pos, k, seq, t);
                self.by_type[t as usize][i].mates.push(m);
                self.prev_name.clear();
                return;
            }
        }
        // the second read of a pair already considered (and passed over) is not a new fragment
        let repeat = self.prev_considered && self.prev_name == qname;
        let best = runs
            .values()
            .copied()
            .filter(|&r| r >= self.block && !repeat)
            .max();
        let t = best.and_then(|b| {
            let mut ts = runs.iter().filter(|&(_, &r)| r == b).map(|(&t, _)| t);
            match (ts.next(), ts.next()) {
                (Some(t), None) => Some(t),
                _ => None,
            }
        });
        // a reservoir sample per type: every qualifying fragment has the same chance to be kept
        let slot = t.and_then(|t| {
            let ti = t as usize;
            self.seen[ti] += 1;
            if self.by_type[ti].len() < self.cap {
                return Some((t, None));
            }
            let j = self.next_rand() % self.seen[ti];
            (j < self.cap as u64).then_some((t, Some(j as usize)))
        });
        if let Some((t, at)) = slot {
            let mut mates = Vec::with_capacity(2);
            let mate_before = self.prev_name == qname;
            if mate_before {
                mates.push(Self::mate(pos, k, &self.prev_seq, t));
            }
            mates.push(Self::mate(pos, k, seq, t));
            let v = &mut self.by_type[t as usize];
            let frag = TypeFragment {
                name: String::from_utf8_lossy(qname).into_owned(),
                mates,
            };
            let i = match at {
                Some(j) => {
                    v[j] = frag;
                    j
                }
                None => {
                    v.push(frag);
                    v.len() - 1
                }
            };
            if !mate_before {
                self.open = Some((qname.to_vec(), t, i));
            }
        }
        self.prev_considered = t.is_some();
        self.prev_name.clear();
        self.prev_name.extend_from_slice(qname);
        self.prev_seq.clear();
        self.prev_seq.extend_from_slice(seq);
    }

    /// The samples of the named types.
    pub(crate) fn for_types(
        self,
        types: &[String],
        keep: &[String],
    ) -> BTreeMap<String, Vec<TypeFragment>> {
        types
            .iter()
            .zip(self.by_type)
            .filter(|(ty, _)| keep.contains(ty))
            .map(|(ty, v)| (ty.clone(), v))
            .collect()
    }
}

/// Depth per type along its position record, accumulated read by read as a difference array.
pub(crate) struct CoverageAcc {
    diff: Vec<Vec<i64>>,
}

impl CoverageAcc {
    pub(crate) fn new(pos: &Positions) -> Self {
        CoverageAcc {
            diff: pos
                .lengths
                .iter()
                .map(|&l| vec![0i64; l as usize + 1])
                .collect(),
        }
    }

    /// Add one calling read: the union of the bases its mapped k-mers cover, per type.
    pub(crate) fn observe(&mut self, idx: &LoadedIndex, pos: &Positions, seq: &[u8]) {
        let k = idx.k as u32;
        let mut spans: Vec<(u16, u32, u32)> = Vec::new(); // (type, start, end) in record coords
        for (km, _) in crate::kmer::kmer_iter(seq, idx.k) {
            if let Some(&(t, vs, len, _)) = pos.map.get(&km) {
                let end = vs + k;
                if end <= len {
                    spans.push((t, vs, end));
                } else {
                    // a k-mer across the circular join covers the end and the start
                    spans.push((t, vs, len));
                    spans.push((t, 0, end - len));
                }
            }
        }
        if spans.is_empty() {
            return;
        }
        spans.sort_unstable();
        let mut cur: Option<(u16, u32, u32)> = None;
        for (t, s, e) in spans {
            match cur {
                Some((ct, cs, ce)) if ct == t && s <= ce => cur = Some((ct, cs, ce.max(e))),
                Some(c) => {
                    self.add(c);
                    cur = Some((t, s, e));
                }
                None => cur = Some((t, s, e)),
            }
        }
        if let Some(c) = cur {
            self.add(c);
        }
    }

    fn add(&mut self, (t, s, e): (u16, u32, u32)) {
        let d = &mut self.diff[t as usize];
        d[s as usize] += 1;
        d[e as usize] -= 1;
    }

    /// Per-base depth along type `t`'s position record.
    pub(crate) fn depth(&self, t: u16) -> Vec<u64> {
        let d = &self.diff[t as usize];
        let mut out = Vec::with_capacity(d.len().saturating_sub(1));
        let mut run = 0i64;
        for v in &d[..d.len().saturating_sub(1)] {
            run += v;
            out.push(run.max(0) as u64);
        }
        out
    }
}

/// Per-base read coverage along every record of the viral FASTA (each lineage record in its own
/// coordinates), for how much of a type's genome its reads cover: measured on the record the
/// sample's reads match best, so a lineage that differs from the type's reference in a stretch
/// is not undercounted there (reads from that stretch carry the lineage's k-mers, not the
/// reference's).
pub(crate) struct RecordCoverage {
    k: usize,
    /// k-mer (canonical) -> (record, 0-based start) for every place it occurs.
    map: HashMap<u64, Vec<(u16, u32)>>,
    names: Vec<String>,
    diff: Vec<Vec<i64>>,
}

impl RecordCoverage {
    /// Only k-mers the index gives to the record's type alone count (`type_kmer(km, type)`):
    /// a k-mer shared with another type would let that type's reads cover this one.
    pub(crate) fn new(
        records: &[super::Record],
        k: usize,
        record_type: impl Fn(&str) -> Option<u16>,
        type_kmer: impl Fn(u64, u16) -> bool,
    ) -> Self {
        let mut map: HashMap<u64, Vec<(u16, u32)>> = HashMap::new();
        for (r, rec) in records.iter().enumerate() {
            let Some(t) = record_type(&rec.name) else {
                continue;
            };
            for (km, o) in crate::kmer::kmer_iter(&rec.seq, k) {
                if type_kmer(km, t) {
                    map.entry(km).or_default().push((r as u16, o as u32));
                }
            }
        }
        RecordCoverage {
            k,
            map,
            names: records.iter().map(|r| r.name.clone()).collect(),
            diff: records
                .iter()
                .map(|r| vec![0i64; r.seq.len() + 1])
                .collect(),
        }
    }

    /// Add one calling read: the union of the bases its k-mers cover, per record.
    pub(crate) fn observe(&mut self, seq: &[u8]) {
        let k = self.k as u32;
        let mut spans: Vec<(u16, u32, u32)> = Vec::new();
        for (km, _) in crate::kmer::kmer_iter(seq, self.k) {
            if let Some(v) = self.map.get(&km) {
                spans.extend(v.iter().map(|&(r, o)| (r, o, o + k)));
            }
        }
        if spans.is_empty() {
            return;
        }
        spans.sort_unstable();
        let mut cur: Option<(u16, u32, u32)> = None;
        for (r, s, e) in spans {
            match cur {
                Some((cr, cs, ce)) if cr == r && s <= ce => cur = Some((cr, cs, ce.max(e))),
                Some(c) => {
                    self.add(c);
                    cur = Some((r, s, e));
                }
                None => cur = Some((r, s, e)),
            }
        }
        if let Some(c) = cur {
            self.add(c);
        }
    }

    fn add(&mut self, (r, s, e): (u16, u32, u32)) {
        let d = &mut self.diff[r as usize];
        let last = d.len() - 1;
        d[s as usize] += 1;
        d[(e as usize).min(last)] -= 1;
    }

    /// The share of the named record's bases with at least one read.
    pub(crate) fn covered(&self, name: &str) -> Option<f64> {
        let r = self.names.iter().position(|n| n == name)?;
        let d = &self.diff[r];
        let len = d.len().saturating_sub(1);
        if len == 0 {
            return None;
        }
        let mut run = 0i64;
        let covered = d[..len]
            .iter()
            .filter(|v| {
                run += **v;
                run > 0
            })
            .count();
        Some(covered as f64 / len as f64)
    }
}

/// Depth along one type's genome, binned for the page.
#[derive(Debug, Serialize)]
pub(crate) struct CoverageTrack {
    #[serde(rename = "type")]
    pub ty: String,
    pub record: String,
    pub length: u32,
    pub bin_size: u32,
    /// Mean depth per bin.
    pub bins: Vec<f64>,
    /// Share of the record's bases with depth at least 1.
    pub covered: f64,
    pub max_depth: u64,
}

/// Bin a per-base depth vector into `n` bins (mean per bin).
pub(crate) fn bin_depth(depth: &[u64], n: usize) -> (u32, Vec<f64>) {
    if depth.is_empty() || n == 0 {
        return (0, Vec::new());
    }
    let size = depth.len().div_ceil(n).max(1);
    let bins = depth
        .chunks(size)
        .map(|c| c.iter().sum::<u64>() as f64 / c.len() as f64)
        .collect();
    (size as u32, bins)
}

#[derive(Debug, Serialize)]
struct Settings {
    index: String,
    viral_fasta: String,
    min_kmer_block: usize,
    min_type_ratio: f64,
    min_type_molecules: u64,
    min_lineage_molecules: u64,
    min_type_covered: f64,
}

#[derive(Debug, Serialize)]
struct Report<'a> {
    notice: &'static str,
    version: &'static str,
    sample_id: &'a str,
    records: u64,
    fragments: u64,
    skipped_flagged: u64,
    settings: Settings,
    typing: &'a Typing,
    coverage: Vec<CoverageTrack>,
    joined_reads: u64,
    adapter_trimmed: u64,
    junctions_total: usize,
    placement: bool,
    junctions: &'a [JunctionRow],
    sites: &'a [Site],
    sites_total: usize,
    site_window: u32,
    views: &'a [SiteView],
    unplaced: &'a [JunctionRow],
    genomes: &'a std::collections::BTreeMap<String, Genome>,
    input_filters: &'a [String],
    event_min_molecules: usize,
    listing_min_molecules: usize,
    type_reads: &'a BTreeMap<String, Vec<TypeFragment>>,
    type_sample: usize,
    unplaced_unlisted: usize,
    variants: &'a [JunctionRow],
    foldbacks: usize,
    splices: usize,
    contig_views: usize,
    gene_annotation: bool,
    partner_prefix: usize,
    graphs: &'a [super::graph::Graph],
    /// Reads kept per join, in input order, for its contig (the rest are counted, not examined).
    pile_cap: usize,
}

/// The coverage tracks shown: every type called `detected`, in table order.
pub(crate) fn tracks(typing: &Typing, cov: &CoverageAcc, pos: &Positions) -> Vec<CoverageTrack> {
    typing
        .rows
        .iter()
        .filter(|r| r.call == "detected" && pos.lengths[r.type_id as usize] > 0)
        .map(|r| {
            let depth = cov.depth(r.type_id);
            let (bin_size, bins) = bin_depth(&depth, 400);
            let covered = depth.iter().filter(|&&d| d > 0).count() as f64 / depth.len() as f64;
            CoverageTrack {
                ty: r.ty.clone(),
                record: pos.records[r.type_id as usize].clone(),
                length: depth.len() as u32,
                bin_size,
                bins,
                covered,
                max_depth: depth.iter().copied().max().unwrap_or(0),
            }
        })
        .collect()
}

/// A path's last component, for the shared page.
fn file_name(p: &Path) -> String {
    p.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| p.display().to_string())
}

/// Render the page.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_report(
    path: &Path,
    sample_id: &str,
    totals: &ReadTotals,
    typing: &Typing,
    rules: &TypingRules,
    coverage: Vec<CoverageTrack>,
    joins: Joins,
    index: &Path,
    viral_fasta: &Path,
) -> Result<()> {
    let rep = Report {
        notice: RESEARCH_NOTICE,
        version: env!("CARGO_PKG_VERSION"),
        sample_id,
        records: totals.records,
        fragments: totals.fragments,
        skipped_flagged: totals.skipped,
        settings: Settings {
            // file names only: the page is shared, and a path names the machine and the user
            index: file_name(index),
            viral_fasta: file_name(viral_fasta),
            min_kmer_block: rules.block,
            min_type_ratio: rules.ratio,
            min_type_molecules: rules.min_type_molecules,
            min_lineage_molecules: rules.min_lineage_molecules,
            min_type_covered: rules.min_covered,
        },
        typing,
        coverage,
        joined_reads: joins.joined_reads,
        adapter_trimmed: joins.adapter_trimmed,
        junctions_total: joins.rows.len(),
        placement: joins.placement,
        junctions: &joins.rows[..joins.rows.len().min(TABLE_ROWS)],
        sites: &joins.sites[..joins.sites.len().min(TABLE_ROWS)],
        sites_total: joins.sites.len(),
        site_window: joins.site_window,
        views: joins.views,
        unplaced: joins.unplaced,
        genomes: joins.genomes,
        input_filters: joins.input_filters,
        event_min_molecules: joins.event_min_molecules,
        listing_min_molecules: joins.listing_min_molecules,
        type_reads: joins.type_reads,
        type_sample: TYPE_SAMPLE,
        unplaced_unlisted: joins.unplaced_unlisted,
        variants: joins.variants,
        foldbacks: joins.foldbacks,
        splices: joins.splices,
        contig_views: joins.contig_views,
        gene_annotation: joins.gene_annotation,
        partner_prefix: joins.partner_prefix,
        graphs: joins.graphs,
        pile_cap: super::junctions::PILE_CAP,
    };
    const TEMPLATE: &str = include_str!("report_template.html");
    let json = serde_json::to_string(&rep).context("failed to serialise viral report")?;
    // `</script>` inside a JSON string would end the block early.
    let json = json.replace("</", "<\\/");
    let page = TEMPLATE.replace("/*__REPORT_JSON__*/null", &json);
    crate::out_file::write_atomic(path, page)
        .with_context(|| format!("failed to write report {}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    #[test]
    fn coverage_is_measured_on_each_record_in_its_own_coordinates() {
        let k = 11;
        let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x % 4) as usize]
        };
        let refseq: Vec<u8> = (0..300).map(|_| next()).collect();
        // a lineage that differs from the reference over bases 100..140 (every 4th base changed)
        let mut lin = refseq.clone();
        for i in (100..140).step_by(4) {
            lin[i] = if lin[i] == b'A' { b'C' } else { b'A' };
        }
        let recs = vec![
            super::super::Record {
                name: "T_Ref".into(),
                seq: refseq.clone(),
            },
            super::super::Record {
                name: "T_L1".into(),
                seq: lin.clone(),
            },
        ];
        let mut c = RecordCoverage::new(&recs, k, |_| Some(0), |_, _| true);
        // reads that tile the lineage: they match the reference outside the changed stretch only
        for s in (0..=300 - 60).step_by(20) {
            c.observe(&lin[s..s + 60]);
        }
        let on_ref = c.covered("T_Ref").unwrap();
        let on_lin = c.covered("T_L1").unwrap();
        assert!(on_lin > 0.99, "{on_lin}");
        assert!(on_ref < 0.95, "{on_ref}");
        assert_eq!(c.covered("absent"), None);
        // a k-mer the index does not give to the record's type alone does not count
        let mut c2 = RecordCoverage::new(&recs, k, |_| Some(0), |_, _| false);
        c2.observe(&lin[..60]);
        assert_eq!(c2.covered("T_L1"), Some(0.0));
    }

    fn pos_one(len: u32, kmers: &[(u64, u32)]) -> Positions {
        Positions {
            map: kmers
                .iter()
                .map(|&(km, s)| (km, (0u16, s, len, true)))
                .collect(),
            records: vec!["V1_Ref".into()],
            lengths: vec![len],
            seqs: vec![],
        }
    }

    #[test]
    fn a_read_counts_once_per_base_and_wraps_the_circular_join() {
        // k = 5 over a 20-base genome; the read's k-mers start at 2, 3 and 18 (across the join)
        let idx = LoadedIndex {
            k: 5,
            types: vec!["V1".into()],
            kmers: HashMap::new(),
            unique_per_type: vec![0],
            records: Vec::new(),
            record_type: Vec::new(),
            kmer_records: HashMap::new(),
            record_unique: Vec::new(),
        };
        let seq = b"ACCAGTCGATGGC";
        let kms: Vec<u64> = crate::kmer::kmer_iter(seq, 5).map(|(k, _)| k).collect();
        let pos = pos_one(20, &[(kms[0], 2), (kms[1], 3), (kms[2], 18)]);
        let mut cov = CoverageAcc::new(&pos);
        cov.observe(&idx, &pos, seq);
        let d = cov.depth(0);
        assert_eq!(d.len(), 20);
        // 2..8 from the first two (overlapping, counted once) and 18..20 + 0..3 from the third, which
        // crosses the join: bases 0..8 and 18..20, each once
        let want: Vec<u64> = (0..20).map(|i| u64::from(!(8..18).contains(&i))).collect();
        assert_eq!(d, want);
    }

    #[test]
    fn bins_are_means_and_cover_the_whole_genome() {
        let depth: Vec<u64> = (0..10).collect();
        let (size, bins) = bin_depth(&depth, 3);
        assert_eq!(size, 4);
        assert_eq!(bins, vec![1.5, 5.5, 8.5]);
        assert_eq!(bin_depth(&[], 3), (0, Vec::new()));
    }

    #[test]
    fn the_page_is_self_contained_and_carries_its_data() {
        let typing = Typing {
            viral_molecules: 3,
            unassigned: 0,
            multi_typed: 0,
            ambiguous: 0,
            rows: Vec::new(),
        };
        let rules = TypingRules {
            block: 5,
            ratio: 2.0,
            min_type_molecules: 2,
            min_lineage_molecules: 10,
            min_covered: 0.1,
        };
        let dir = std::env::temp_dir().join(format!("viral_report_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("r.html");
        write_report(
            &p,
            "S</script>1",
            &ReadTotals::default(),
            &typing,
            &rules,
            Vec::new(),
            Joins {
                joined_reads: 0,
                adapter_trimmed: 0,
                rows: &[],
                placement: false,
                sites: &[],
                site_window: 500_000,
                views: &[],
                unplaced: &[],
                genomes: &Default::default(),
                input_filters: &[],
                event_min_molecules: 10,
                listing_min_molecules: 2,
                type_reads: &Default::default(),
                unplaced_unlisted: 0,
                variants: &[],
                foldbacks: 0,
                splices: 0,
                contig_views: 50,
                gene_annotation: true,
                partner_prefix: 20,
                graphs: &[],
            },
            Path::new("i.tsv"),
            Path::new("v.fa"),
        )
        .unwrap();
        let page = std::fs::read_to_string(&p).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        assert!(
            !page.contains("/*__REPORT_JSON__*/null"),
            "data substituted"
        );
        assert!(page.contains(RESEARCH_NOTICE));
        assert!(
            page.contains("S<\\/script>1"),
            "a closing tag in the data is escaped"
        );
        for ext in ["src=\"http", "href=\"http", "@import"] {
            assert!(!page.contains(ext), "no external resource: {ext}");
        }
    }

    #[test]
    fn the_sampler_keeps_both_reads_of_a_fragment_and_their_spans() {
        // a 200-base "viral" record with every 11-mer placed
        let mut x: u64 = 7;
        let v: Vec<u8> = (0..200)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect();
        let k = 11;
        let map = crate::kmer::kmer_iter(&v, k)
            .map(|(km, o)| (km, (0u16, o as u32, 200u32, true)))
            .collect();
        let pos = Positions {
            map,
            records: vec!["V1_Ref".into()],
            lengths: vec![200],
            seqs: vec![],
        };
        let typed: BTreeMap<u16, usize> = [(0u16, 40usize)].into();
        let none: BTreeMap<u16, usize> = BTreeMap::new();
        let mut s = TypeSampler::new(1, 5, 10);
        // a pair whose first read is human (no run) and second viral: both kept, in order
        s.observe(&pos, k, b"a", b"TTTTTTTTTTTTTTTTTTTT", &none);
        s.observe(&pos, k, b"a", &v[10..60], &typed);
        // a pair whose first read is viral
        s.observe(&pos, k, b"b", &v[100..150], &typed);
        s.observe(&pos, k, b"b", &v[150..190], &typed);
        // a read across the circular record's end and start
        let across = [&v[180..200], &v[0..30]].concat();
        s.observe(&pos, k, b"c", &across, &typed);
        let got = s.for_types(&["V1".into()], &["V1".into()]);
        let f = &got["V1"];
        assert_eq!(f.len(), 3);
        assert_eq!(
            f[2].mates[0].span,
            Some((181, 30)),
            "first > last: crosses the end"
        );
        assert_eq!((f[0].name.as_str(), f[0].mates.len()), ("a", 2));
        assert_eq!((f[0].mates[0].span, f[0].mates[0].kmers), (None, 0));
        assert_eq!(f[0].mates[1].span, Some((11, 60)));
        assert_eq!(f[1].mates[0].span, Some((101, 150)));
        assert_eq!(f[1].mates[1].span, Some((151, 190)));
        // a type not asked for is left out
        assert!(TypeSampler::new(1, 5, 2)
            .for_types(&["V1".into()], &[])
            .is_empty());
    }

    #[test]
    fn the_sample_is_random_capped_and_the_same_on_a_rerun() {
        let pos = Positions {
            map: Default::default(),
            records: vec!["V1_Ref".into()],
            lengths: vec![200],
            seqs: vec![],
        };
        let typed: BTreeMap<u16, usize> = [(0u16, 40usize)].into();
        let run = || {
            let mut s = TypeSampler::new(1, 5, 5);
            for i in 0..1000u32 {
                let n = format!("r{i}");
                s.observe(&pos, 11, n.as_bytes(), b"ACGTACGTACGTACGT", &typed);
                // its mate, also typed: the same fragment, not a second chance
                s.observe(&pos, 11, n.as_bytes(), b"ACGTACGTACGTACGT", &typed);
            }
            s.for_types(&["V1".into()], &["V1".into()])["V1"]
                .iter()
                .map(|f| (f.name.clone(), f.mates.len()))
                .collect::<Vec<_>>()
        };
        let a = run();
        assert_eq!(a.len(), 5);
        assert!(
            a.iter().all(|(_, m)| *m == 2),
            "each kept fragment has both reads"
        );
        assert_ne!(
            a.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>(),
            ["r0", "r1", "r2", "r3", "r4"],
            "not just the first five"
        );
        assert_eq!(a, run(), "fixed seed");
    }

    #[test]
    fn a_span_is_the_shortest_arc_holding_every_kmer() {
        assert_eq!(circular_span(&mut [10, 20, 30], 11, 200), Some((11, 41)));
        // k-mers near the end and near the start: the arc crosses the end
        assert_eq!(circular_span(&mut [5, 190, 195], 11, 200), Some((191, 16)));
        // a k-mer running past the end
        assert_eq!(circular_span(&mut [195], 11, 200), Some((196, 6)));
        assert_eq!(circular_span(&mut [], 11, 200), None);
    }

    #[test]
    fn the_page_names_input_files_without_their_paths() {
        assert_eq!(
            file_name(Path::new("/home/u/ref/hpv.viral_index.tsv")),
            "hpv.viral_index.tsv"
        );
        assert_eq!(file_name(Path::new("a/../b/hpv.fa")), "hpv.fa");
        assert_eq!(file_name(Path::new("hpv.fa")), "hpv.fa");
    }
}
