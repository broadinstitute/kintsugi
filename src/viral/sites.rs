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
            partner_seq: String::new(),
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
}
