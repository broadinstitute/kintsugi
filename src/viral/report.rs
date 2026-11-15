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
}

/// A viral type's position record, its length and genes, for drawing its genome.
#[derive(Debug, Serialize)]
pub(crate) struct Genome {
    pub record: String,
    pub length: u32,
    pub genes: Vec<(String, u32, u32)>,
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
            index: index.display().to_string(),
            viral_fasta: viral_fasta.display().to_string(),
            min_kmer_block: rules.block,
            min_type_ratio: rules.ratio,
            min_type_molecules: rules.min_type_molecules,
            min_lineage_molecules: rules.min_lineage_molecules,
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

    fn pos_one(len: u32, kmers: &[(u64, u32)]) -> Positions {
        Positions {
            map: kmers
                .iter()
                .map(|&(km, s)| (km, (0u16, s, len, true)))
                .collect(),
            records: vec!["V1_Ref".into()],
            lengths: vec![len],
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
}
