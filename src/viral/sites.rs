//! Integration sites: placed joins grouped by where they land in the human genome. Research use
//! only. Not validated.
//!
//! An integrated viral piece usually shows as two or more joins at one human locus, one at each
//! end of the inserted viral sequence (and more where the locus is rearranged). Placed joins of
//! one viral type whose human junction bases lie on the same chromosome within `--site-window`
//! bases of one another (chained: A near B near C is one site) form one site. Joins that are not
//! placed have no position and are not grouped. A site is a candidate, like its joins: no site is
//! called.

use std::collections::BTreeMap;

use serde::Serialize;

use super::junctions::JunctionRow;

/// One join of a site.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub(crate) struct SiteJoin {
    pub viral_wall: u32,
    pub partner_side: &'static str,
    pub molecules: usize,
    pub human_pos: u32,
    pub human_direction: &'static str,
}

/// One candidate integration site.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub(crate) struct Site {
    pub id: String,
    #[serde(rename = "type")]
    pub ty: String,
    pub chrom: String,
    /// The human span the site's junction bases cover (1-based, inclusive).
    pub start: u32,
    pub end: u32,
    pub molecules: usize,
    /// Joins, most molecules first.
    pub joins: Vec<SiteJoin>,
}

/// Group the placed rows into sites, most molecules first (ties by type, chromosome, start), ids
/// S1, S2, ... in that order.
pub(crate) fn group_sites(rows: &[JunctionRow], window: u32) -> Vec<Site> {
    // (type, chrom) -> placed joins
    let mut by: BTreeMap<(String, String), Vec<SiteJoin>> = BTreeMap::new();
    for r in rows.iter().filter(|r| r.partner_class == "placed") {
        let (Some(chrom), Some(pos), Some(dir)) = (&r.human_chrom, r.human_pos, r.human_direction)
        else {
            continue;
        };
        by.entry((r.ty.clone(), chrom.clone()))
            .or_default()
            .push(SiteJoin {
                viral_wall: r.viral_wall,
                partner_side: r.partner_side,
                molecules: r.molecules,
                human_pos: pos,
                human_direction: dir,
            });
    }
    let mut sites = Vec::new();
    for ((ty, chrom), mut joins) in by {
        joins.sort_by_key(|j| (j.human_pos, j.viral_wall, j.partner_side));
        let mut cur: Vec<SiteJoin> = Vec::new();
        let flush = |cur: &mut Vec<SiteJoin>, sites: &mut Vec<Site>| {
            if cur.is_empty() {
                return;
            }
            let start = cur.iter().map(|j| j.human_pos).min().unwrap_or(0);
            let end = cur.iter().map(|j| j.human_pos).max().unwrap_or(0);
            let mut js = std::mem::take(cur);
            js.sort_by(|a, b| {
                b.molecules
                    .cmp(&a.molecules)
                    .then(a.human_pos.cmp(&b.human_pos))
                    .then(a.viral_wall.cmp(&b.viral_wall))
            });
            sites.push(Site {
                id: String::new(),
                ty: ty.clone(),
                chrom: chrom.clone(),
                start,
                end,
                molecules: js.iter().map(|j| j.molecules).sum(),
                joins: js,
            });
        };
        for j in joins {
            if let Some(last) = cur.last() {
                if j.human_pos.saturating_sub(last.human_pos) > window {
                    flush(&mut cur, &mut sites);
                }
            }
            cur.push(j);
        }
        flush(&mut cur, &mut sites);
    }
    sites.sort_by(|a, b| {
        b.molecules
            .cmp(&a.molecules)
            .then(a.ty.cmp(&b.ty))
            .then(a.chrom.cmp(&b.chrom))
            .then(a.start.cmp(&b.start))
    });
    for (i, s) in sites.iter_mut().enumerate() {
        s.id = format!("S{}", i + 1);
    }
    sites
}

/// Write the sites TSV: one row per site, then its joins as `wall side molecules @ human_pos dir`
/// separated by `; `.
pub(crate) fn write_sites_table(
    sites: &[Site],
    sample_id: &str,
    window: u32,
    out: &std::path::Path,
) -> anyhow::Result<()> {
    use std::io::Write;
    let mut w = crate::out_file::OutFile::create(out)?;
    writeln!(
        w,
        "# kintsugi experimental viral sites v{}: {} Candidates only: no site is called.",
        env!("CARGO_PKG_VERSION"),
        super::RESEARCH_NOTICE
    )?;
    writeln!(w, "# sample={sample_id} site_window={window}")?;
    writeln!(
        w,
        "sample_id\tsite\ttype\tchrom\tstart\tend\tmolecules\tn_joins\tjoins"
    )?;
    for s in sites {
        let js: Vec<String> = s
            .joins
            .iter()
            .map(|j| {
                format!(
                    "{}{} {} @ {} {}",
                    j.viral_wall, j.partner_side, j.molecules, j.human_pos, j.human_direction
                )
            })
            .collect();
        writeln!(
            w,
            "{sample_id}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            s.id,
            s.ty,
            s.chrom,
            s.start,
            s.end,
            s.molecules,
            s.joins.len(),
            js.join("; ")
        )?;
    }
    w.commit()?;
    Ok(())
}

/// One end of a site's integrated viral piece: the strongest join on that side.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub(crate) struct SiteEnd {
    pub viral_wall: u32,
    pub molecules: usize,
    pub human_pos: u32,
    /// The human sequence runs from `human_pos` toward higher (`+`) or lower coordinates, away
    /// from the viral piece.
    pub human_direction: &'static str,
}

/// A human gene near a site (one transcript per gene: MANE Select, else the longest).
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub(crate) struct NearGene {
    pub name: String,
    /// 1-based, inclusive.
    pub start: u32,
    pub end: u32,
    pub strand: char,
    /// Protein-coding (the chosen transcript has a CDS).
    pub coding: bool,
    pub exons: Vec<(u32, u32)>,
}

/// What the genome-path view draws for one site.
#[derive(Debug, Clone, Serialize)]
pub(crate) struct SiteView {
    pub id: String,
    #[serde(rename = "type")]
    pub ty: String,
    pub record: String,
    pub viral_len: u32,
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub molecules: usize,
    /// Read along the viral forward strand: human, then the viral piece from `left.viral_wall`
    /// (the strongest `-` join), ... to `right.viral_wall` (the strongest `+` join), then human.
    /// An end not seen is `None`.
    pub left: Option<SiteEnd>,
    pub right: Option<SiteEnd>,
    pub joins: Vec<SiteJoin>,
    /// Joins with fewer molecules than this are not drawn (the two ends always are).
    pub draw_floor: usize,
    /// The drawn joins' rows, each with its junction contig, for the page's click-to-show view.
    pub drawn: Vec<super::junctions::JunctionRow>,
    pub viral_genes: Vec<(String, u32, u32)>,
    /// The chromosome's bands (0-based start, end, name, stain) and the band at the site.
    pub bands: Vec<(i64, i64, String, String)>,
    pub band: Option<String>,
    /// The human window drawn, and the genes within CONTEXT_PAD of the site (the page draws those
    /// in the window and names the nearest coding genes from all of them).
    pub window: (u32, u32),
    pub genes: Vec<NearGene>,
}

/// The viral genes of each record from a TSV `record gene start end` (1-based, inclusive).
pub(crate) fn read_viral_genes(
    path: &std::path::Path,
) -> anyhow::Result<BTreeMap<String, Vec<(String, u32, u32)>>> {
    use anyhow::Context;
    let mut out: BTreeMap<String, Vec<(String, u32, u32)>> = BTreeMap::new();
    let text =
        std::fs::read_to_string(path).with_context(|| format!("cannot read {}", path.display()))?;
    for (i, line) in text.lines().enumerate() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let parsed = (f.len() == 4)
            .then(|| {
                Some((
                    f[0],
                    f[1],
                    f[2].parse::<u32>().ok()?,
                    f[3].parse::<u32>().ok()?,
                ))
            })
            .flatten();
        let Some((rec, gene, a, b)) = parsed else {
            anyhow::bail!(
                "{} line {}: expected record, gene, start, end",
                path.display(),
                i + 1
            );
        };
        out.entry(rec.to_string())
            .or_default()
            .push((gene.to_string(), a, b));
    }
    for v in out.values_mut() {
        v.sort_by_key(|g| (g.1, g.2));
    }
    Ok(out)
}

/// A site's joins are drawn from 2% of its strongest join's molecules (at least 2).
fn draw_floor(max_molecules: usize) -> usize {
    max_molecules.div_ceil(50).max(2)
}

impl SiteView {
    /// The joins the page draws: at the floor or above, and the two ends.
    pub(crate) fn drawn_joins(&self) -> impl Iterator<Item = &SiteJoin> {
        let is_end = |j: &SiteJoin| {
            [&self.left, &self.right]
                .into_iter()
                .flatten()
                .any(|e| e.viral_wall == j.viral_wall && e.human_pos == j.human_pos)
        };
        self.joins
            .iter()
            .filter(move |j| j.molecules >= self.draw_floor || is_end(j))
    }
}

/// Genes this far either side of a site are sent for naming its neighbours.
const CONTEXT_PAD: u32 = 1_000_000;

/// The views for the sites with at least `min_molecules` (at most `max` of them, in site order).
#[allow(clippy::too_many_arguments)]
pub(crate) fn views(
    sites: &[Site],
    records: &BTreeMap<String, (String, u32)>,
    viral_genes: &BTreeMap<String, Vec<(String, u32, u32)>>,
    cytobands: Option<&std::path::Path>,
    gene_annotation: Option<&std::path::Path>,
    min_molecules: usize,
    max: usize,
) -> anyhow::Result<Vec<SiteView>> {
    let chosen: Vec<&Site> = sites
        .iter()
        .filter(|s| s.molecules >= min_molecules)
        .take(max)
        .collect();
    if chosen.is_empty() {
        return Ok(Vec::new());
    }
    let chroms: std::collections::HashSet<String> =
        chosen.iter().map(|s| s.chrom.clone()).collect();
    let bands = match cytobands {
        Some(p) => crate::fusions::path_plot::load_cytobands(p, &chroms)?,
        None => Default::default(),
    };
    let win = |s: &Site| {
        let pad = ((s.end - s.start) / 2).max(25_000);
        (
            s.start.saturating_sub(pad).max(1),
            s.end.saturating_add(pad),
        )
    };
    let ctx = |s: &Site| {
        let (a, b) = win(s);
        (
            a.min(s.start.saturating_sub(CONTEXT_PAD)).max(1),
            b.max(s.end.saturating_add(CONTEXT_PAD)),
        )
    };
    let windows: Vec<(String, u32, u32)> = chosen
        .iter()
        .map(|s| {
            let (a, b) = ctx(s);
            (s.chrom.clone(), a, b)
        })
        .collect();
    let transcripts = match gene_annotation {
        Some(p) => crate::build_fusion_index::parse_transcripts(p, &|_, c, st, en| {
            windows
                .iter()
                .any(|(wc, a, b)| wc == c && (st as u64) < *b as u64 && (en as u64) >= *a as u64)
        })?,
        None => Vec::new(),
    };
    let mut out = Vec::new();
    for s in chosen {
        let (wa, wb) = win(s);
        let (ca, cb) = ctx(s);
        // one transcript per gene: MANE Select, else the longest
        let mut best: BTreeMap<&str, &crate::build_fusion_index::Transcript> = BTreeMap::new();
        for t in transcripts.iter().filter(|t| {
            t.chrom == s.chrom && (t.start as u64) < cb as u64 && (t.end as u64) >= ca as u64
        }) {
            let e = best.entry(t.gene.as_str()).or_insert(t);
            let key = |x: &crate::build_fusion_index::Transcript| (x.mane, x.end - x.start);
            if key(t) > key(e) {
                *e = t;
            }
        }
        let mut genes: Vec<NearGene> = best
            .values()
            .map(|t| NearGene {
                name: t.gene.clone(),
                start: t.start as u32 + 1,
                end: t.end as u32,
                strand: t.strand,
                coding: t.cds.is_some(),
                exons: t
                    .exons
                    .iter()
                    .map(|&(a, b)| (a as u32 + 1, b as u32))
                    .collect(),
            })
            .collect();
        genes.sort_by_key(|g| (g.start, g.end));
        let end_of = |side: &str| {
            s.joins
                .iter()
                .filter(|j| j.partner_side == side)
                .max_by_key(|j| (j.molecules, std::cmp::Reverse(j.human_pos)))
                .map(|j| SiteEnd {
                    viral_wall: j.viral_wall,
                    molecules: j.molecules,
                    human_pos: j.human_pos,
                    human_direction: j.human_direction,
                })
        };
        let cb = bands.get(&s.chrom).cloned().unwrap_or_default();
        let mid = (s.start as i64 + s.end as i64) / 2;
        let band = (!cb.is_empty())
            .then(|| crate::fusions::path_plot::band_at(&cb, mid).to_string())
            .filter(|b| !b.is_empty());
        let (record, len) = records.get(&s.ty).cloned().unwrap_or_default();
        let max_m = s.joins.iter().map(|j| j.molecules).max().unwrap_or(0);
        out.push(SiteView {
            id: s.id.clone(),
            ty: s.ty.clone(),
            viral_genes: viral_genes.get(&record).cloned().unwrap_or_default(),
            record,
            viral_len: len,
            chrom: s.chrom.clone(),
            start: s.start,
            end: s.end,
            molecules: s.molecules,
            left: end_of("-"),
            right: end_of("+"),
            joins: s.joins.clone(),
            draw_floor: draw_floor(max_m),
            drawn: Vec::new(),
            bands: cb,
            band,
            window: (wa, wb),
            genes,
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(
        ty: &str,
        wall: u32,
        side: &'static str,
        mol: usize,
        place: Option<(&str, u32)>,
    ) -> JunctionRow {
        JunctionRow {
            ty: ty.into(),
            position_record: format!("{ty}_Ref"),
            viral_wall: wall,
            partner_side: side,
            molecules: mol,
            reads: mol as u64,
            distinct_partners: 1,
            top_partner_molecules: mol,
            partner_class: if place.is_some() {
                "placed"
            } else {
                "not_human"
            },
            human_chrom: place.map(|p| p.0.to_string()),
            human_pos: place.map(|p| p.1),
            human_direction: place.map(|_| "+"),
            placed_kmers_agree: None,
            placed_kmers: None,
            partner_human_kmer_share: None,
            placed_locus_share: None,
            partner_seq: String::new(),
            unmatched_bases: None,
            shared_bases: None,
            partner_viral: None,
            gap_depth_ratio: None,
            foldback_share: None,
            splice_shift: None,
            wall_viral: None,
            contig: None,
        }
    }

    #[test]
    fn joins_near_one_another_on_a_chromosome_are_one_site() {
        let rows = vec![
            row("HPV16", 880, "+", 300, Some(("chr13", 73_456_962))),
            row("HPV16", 3385, "-", 250, Some(("chr13", 73_214_733))),
            // chained: 73.9 Mb is within 500 kb of 73.46 Mb, though not of 73.21 Mb
            row("HPV16", 100, "+", 5, Some(("chr13", 73_900_000))),
            // far away on the same chromosome: its own site
            row("HPV16", 200, "-", 7, Some(("chr13", 90_000_000))),
            // another chromosome, another type, unplaced: separate or not grouped
            row("HPV16", 300, "+", 2, Some(("chr2", 1_000))),
            row("HPV18", 400, "+", 9, Some(("chr13", 73_456_000))),
            row("HPV16", 500, "-", 999, None),
        ];
        let sites = group_sites(&rows, 500_000);
        assert_eq!(sites.len(), 4);
        let s1 = &sites[0];
        assert_eq!(
            (s1.id.as_str(), s1.chrom.as_str(), s1.molecules),
            ("S1", "chr13", 555)
        );
        assert_eq!(
            (s1.start, s1.end, s1.joins.len()),
            (73_214_733, 73_900_000, 3)
        );
        assert_eq!(s1.joins[0].viral_wall, 880, "most molecules first");
        assert_eq!(
            sites
                .iter()
                .map(|s| (s.ty.as_str(), s.molecules))
                .collect::<Vec<_>>(),
            vec![("HPV16", 555), ("HPV18", 9), ("HPV16", 7), ("HPV16", 2)]
        );
        // a smaller window splits the chained site
        assert_eq!(group_sites(&rows, 300_000).len(), 5);
    }

    #[test]
    fn a_site_view_reads_human_then_the_viral_piece_then_human() {
        let rows = vec![
            row("HPV16", 880, "+", 300, Some(("chr13", 73_456_962))),
            row("HPV16", 3385, "-", 250, Some(("chr13", 73_214_733))),
            row("HPV16", 2000, "-", 4, Some(("chr13", 73_300_000))),
            row("HPV16", 100, "+", 3, Some(("chr2", 5_000))),
        ];
        let sites = group_sites(&rows, 500_000);
        let records: BTreeMap<String, (String, u32)> =
            [("HPV16".to_string(), ("HPV16_Ref".to_string(), 7906))].into();
        let genes: BTreeMap<String, Vec<(String, u32, u32)>> = [(
            "HPV16_Ref".to_string(),
            vec![("E2".to_string(), 2756, 3853)],
        )]
        .into();
        let v = views(&sites, &records, &genes, None, None, 10, 10).unwrap();
        // the chr2 site has 3 molecules, under the floor
        assert_eq!(v.len(), 1);
        let v = &v[0];
        assert_eq!((v.record.as_str(), v.viral_len), ("HPV16_Ref", 7906));
        // the strongest `-` join starts the piece; the strongest `+` join ends it
        assert_eq!(
            v.left.as_ref().map(|e| (e.viral_wall, e.molecules)),
            Some((3385, 250))
        );
        assert_eq!(
            v.right.as_ref().map(|e| (e.viral_wall, e.molecules)),
            Some((880, 300))
        );
        assert_eq!(v.joins.len(), 3);
        assert_eq!(v.viral_genes, vec![("E2".to_string(), 2756, 3853)]);
        // no annotation or bands given: none drawn, the window still padded around the site
        assert!(v.genes.is_empty() && v.bands.is_empty() && v.band.is_none());
        assert!(v.window.0 < v.start && v.window.1 > v.end);
        // floor: 2% of 300 is 6, so the 4-molecule join is not drawn
        assert_eq!(v.draw_floor, 6);
        let drawn: Vec<u32> = v.drawn_joins().map(|j| j.viral_wall).collect();
        assert_eq!(drawn, vec![880, 3385]);
    }

    #[test]
    fn a_site_seen_from_one_end_has_no_other_end() {
        let rows = vec![row("HPV16", 880, "+", 30, Some(("chr6", 1_000_000)))];
        let sites = group_sites(&rows, 500_000);
        let v = views(
            &sites,
            &BTreeMap::new(),
            &BTreeMap::new(),
            None,
            None,
            10,
            10,
        )
        .unwrap();
        assert!(v[0].left.is_none() && v[0].right.is_some());
    }

    #[test]
    fn viral_genes_are_read_per_record_in_order() {
        let dir = std::env::temp_dir().join(format!("viral_genes_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("g.tsv");
        std::fs::write(
            &p,
            "# record gene start end\nV1_Ref\tE2\t50\t90\nV1_Ref\tE1\t10\t60\nV2_Ref\tL1\t5\t9\n",
        )
        .unwrap();
        let g = read_viral_genes(&p).unwrap();
        assert_eq!(
            g["V1_Ref"],
            vec![("E1".to_string(), 10, 60), ("E2".to_string(), 50, 90)]
        );
        assert_eq!(g["V2_Ref"].len(), 1);
        std::fs::write(&p, "V1_Ref\tE2\tfifty\t90\n").unwrap();
        assert!(read_viral_genes(&p).is_err(), "a bad line is an error");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
