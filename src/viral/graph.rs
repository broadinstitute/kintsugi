//! A viral genome cut into segments at its joins, and the links between them: the first step toward
//! reconstructing what a rearranged or integrated viral genome looks like.
//!
//! Every join with enough molecules marks a breakend on its viral genome: a position and the side
//! of it the molecules keep. A join to human DNA gives one viral breakend; a join within the virus
//! gives two (its wall, and where the other side's match ends). Cutting the circular genome at every
//! breakend (cuts within [`CUT_MERGE`] bases are one cut) gives segments; the links are the reference
//! adjacencies across each cut (with the depth on each side of it) and the joins. Measurements only:
//! no path through the graph is chosen here.

use super::junctions::JunctionRow;
use serde::Serialize;

/// Cuts this close (bases) are one cut: the two sides of a join within the virus place their ends
/// a few bases apart (shared bases, bases between the wall and the match).
pub(crate) const CUT_MERGE: u32 = 10;

/// Classes that are not rearrangements of the sample's genome: a variant, a fold-back made in
/// library preparation, an RNA splice, or too little sequence to tell.
const SKIP: [&str; 4] = [
    "viral_variant",
    "viral_foldback",
    "viral_splice",
    "too_short",
];

/// One end of a segment.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
pub(crate) enum End {
    Start,
    End,
}

/// What a join's viral end is linked to.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub(crate) enum Partner {
    /// Another segment end of the same genome.
    Segment { segment: usize, end: End },
    /// A placed human position; `direction` is the join row's human direction.
    Human {
        chrom: String,
        pos: u32,
        direction: String,
    },
    /// Other DNA with no single human position (or another viral type): its class and, for a
    /// viral partner of another type, where it matched.
    Other { class: String, label: String },
}

#[derive(Debug, Clone, Serialize)]
pub(crate) struct Segment {
    pub id: String,
    /// 1-based, inclusive, on the type's position record; `end < start` when it wraps past the
    /// genome's last base.
    pub start: u32,
    pub end: u32,
    pub length: u32,
    pub mean_depth: f64,
}

/// Two neighbouring segments as they lie in the reference genome, across one cut.
#[derive(Debug, Clone, Serialize)]
pub(crate) struct Adjacency {
    pub left: usize,
    pub right: usize,
    /// Depth at the last base of the left segment and the first base of the right one.
    pub depth_left: u64,
    pub depth_right: u64,
    /// Molecules of the joins with an end at this cut.
    pub join_molecules: usize,
}

#[derive(Debug, Clone, Serialize)]
pub(crate) struct Link {
    pub id: String,
    pub segment: usize,
    pub end: End,
    pub partner: Partner,
    pub molecules: usize,
    /// The join rows behind the link, as `wall side (molecules)`; two when a join within the virus
    /// was found from both sides.
    pub rows: Vec<String>,
}

#[derive(Debug, Clone, Serialize)]
pub(crate) struct Graph {
    #[serde(rename = "type")]
    pub ty: String,
    pub length: u32,
    pub segments: Vec<Segment>,
    pub adjacencies: Vec<Adjacency>,
    pub links: Vec<Link>,
    /// Paths from a join to human (or other) DNA, through segments, to another such join; the
    /// strongest first, at most [`PATHS_MAX`].
    pub paths: Vec<Path>,
    /// The join floor used for this type: the larger of the absolute floor and the fraction of its
    /// strongest join; and that strongest join's molecules.
    pub min_molecules: usize,
    pub strongest_join: usize,
    pub min_fraction: f64,
}

/// At most this many paths are kept per type, and the search stops after [`PATHS_SEARCH`].
pub(crate) const PATHS_MAX: usize = 10;
const PATHS_SEARCH: usize = 5000;

/// One way through the graph: it enters a segment from a join to human or other DNA, runs through
/// segments (each at most once, in either direction), crossing between them over a reference
/// adjacency or a join within the virus, and leaves over another join to human or other DNA.
#[derive(Debug, Clone, Serialize)]
pub(crate) struct Path {
    pub id: String,
    /// The links it starts and ends at.
    pub first: usize,
    pub last: usize,
    /// Segments in order, each with its direction (`true`: start to end along the genome).
    pub segments: Vec<(usize, bool)>,
    /// What it crosses between consecutive segments: an adjacency index or a link index.
    pub crossings: Vec<Crossing>,
    /// The fewest molecules over its joins (both ends and any within the virus).
    pub min_join_molecules: usize,
    /// The lowest depth over its reference adjacencies (the lower side of each cut); none when it
    /// crosses none.
    pub min_adjacency_depth: Option<u64>,
    /// The weakest step: the lower of the two above. Depth counts reads, an upper bound on the
    /// molecules crossing an adjacency, so a deleted stretch (depth near 0) is a weak step.
    pub weakest: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(tag = "kind", content = "index", rename_all = "snake_case")]
pub(crate) enum Crossing {
    Adjacency(usize),
    Link(usize),
}

/// A breakend: the base at the edge and whether the kept sequence lies to its left (ends there).
#[derive(Debug, Clone, Copy)]
struct Breakend {
    pos: u32,
    keep_left: bool,
}

impl Breakend {
    /// The cut, as the number of bases before it (0..len): after `pos` when the left is kept,
    /// before it when the right is.
    fn cut(self, len: u32) -> u32 {
        let g = if self.keep_left {
            self.pos
        } else {
            self.pos.saturating_sub(1)
        };
        g % len
    }
}

/// The viral-side breakend of a join row.
fn wall_breakend(r: &JunctionRow) -> Breakend {
    Breakend {
        pos: r.viral_wall,
        keep_left: r.partner_side == "+",
    }
}

/// Where the other side of a join within one genome continues: the match's near edge, kept toward
/// the far side. Other DNA after the wall reads forward from the match's start (same strand) or
/// backward from its end (opposite); before the wall, it ends at the match's end (same strand) or
/// starts at its start (opposite).
fn partner_breakend(r: &JunctionRow) -> Option<Breakend> {
    let pv = r.partner_viral.as_ref()?;
    if pv.ty != r.ty {
        return None;
    }
    let after = r.partner_side == "+";
    Some(match (after, pv.same_strand) {
        (true, true) => Breakend {
            pos: pv.start,
            keep_left: false,
        },
        (true, false) => Breakend {
            pos: pv.end,
            keep_left: true,
        },
        (false, true) => Breakend {
            pos: pv.end,
            keep_left: true,
        },
        (false, false) => Breakend {
            pos: pv.start,
            keep_left: false,
        },
    })
}

/// Group sorted circular cut positions within `CUT_MERGE` of their neighbour; each group's
/// representative is its member with the most molecules. Returns (representatives, group of each
/// input cut).
fn cluster_cuts(cuts: &[(u32, usize)], len: u32) -> (Vec<u32>, Vec<usize>) {
    let mut order: Vec<usize> = (0..cuts.len()).collect();
    order.sort_by_key(|&i| cuts[i].0);
    let mut group = vec![0usize; cuts.len()];
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for &i in &order {
        match groups.last_mut() {
            Some(g) if cuts[i].0 - cuts[*g.last().unwrap()].0 <= CUT_MERGE => g.push(i),
            _ => groups.push(vec![i]),
        }
    }
    // the circle: the last group joins the first when they are close across the genome's end
    if groups.len() > 1 {
        let first = cuts[groups[0][0]].0;
        let last = cuts[*groups.last().unwrap().last().unwrap()].0;
        if first + len - last <= CUT_MERGE {
            let tail = groups.pop().unwrap();
            groups[0].extend(tail);
        }
    }
    let reps = groups
        .iter()
        .enumerate()
        .map(|(gi, g)| {
            for &i in g {
                group[i] = gi;
            }
            g.iter()
                .map(|&i| cuts[i])
                .max_by_key(|&(c, m)| (m, std::cmp::Reverse(c)))
                .unwrap()
                .0
        })
        .collect::<Vec<_>>();
    // keep groups in genome order
    let mut idx: Vec<usize> = (0..reps.len()).collect();
    idx.sort_by_key(|&g| reps[g]);
    let mut rank = vec![0usize; reps.len()];
    for (r, &g) in idx.iter().enumerate() {
        rank[g] = r;
    }
    (
        idx.iter().map(|&g| reps[g]).collect(),
        group.iter().map(|&g| rank[g]).collect(),
    )
}

/// Build one graph per detected viral type from its joins with at least `min_molecules` molecules
/// and at least `min_fraction` of its strongest join's molecules. `depth` gives a
/// type's per-base depth on its position record (its length is the genome's).
pub(crate) fn build(
    rows: &[JunctionRow],
    types_detected: &[String],
    min_molecules: usize,
    min_fraction: f64,
    depth: impl Fn(&str) -> Option<Vec<u64>>,
) -> Vec<Graph> {
    let mut types: Vec<&str> = rows
        .iter()
        .filter(|r| r.molecules >= min_molecules && !SKIP.contains(&r.partner_class))
        .filter(|r| types_detected.contains(&r.ty))
        .map(|r| r.ty.as_str())
        .collect();
    types.sort();
    types.dedup();
    types
        .into_iter()
        .filter_map(|ty| {
            let d = depth(ty)?;
            // a sample with many copies has many weak joins: keep those with at least
            // `min_fraction` of the type's strongest join's molecules
            let strongest = rows
                .iter()
                .filter(|r| r.ty == ty && !SKIP.contains(&r.partner_class))
                .map(|r| r.molecules)
                .max()
                .unwrap_or(0);
            let floor = min_molecules.max((min_fraction * strongest as f64).ceil() as usize);
            build_one(ty, rows, floor, &d).map(|mut g| {
                g.strongest_join = strongest;
                g.min_fraction = min_fraction;
                g
            })
        })
        .collect()
}

fn build_one(ty: &str, rows: &[JunctionRow], min_molecules: usize, d: &[u64]) -> Option<Graph> {
    let len = d.len() as u32;
    if len == 0 {
        return None;
    }
    let rows: Vec<&JunctionRow> = rows
        .iter()
        .filter(|r| r.ty == ty && r.molecules >= min_molecules && !SKIP.contains(&r.partner_class))
        .collect();
    // every breakend, with the molecules behind it
    let mut ends: Vec<(Breakend, usize)> = Vec::new();
    for r in &rows {
        ends.push((wall_breakend(r), r.molecules));
        if let Some(b) = partner_breakend(r) {
            ends.push((b, r.molecules));
        }
    }
    let cuts: Vec<(u32, usize)> = ends.iter().map(|(b, m)| (b.cut(len), *m)).collect();
    let (reps, group) = cluster_cuts(&cuts, len);
    let k = reps.len();
    // segment i runs from the base after cut i to the base at cut i+1 (wrapping)
    let base = |g: u32| -> u32 { g % len + 1 }; // 1-based base after a cut
    let segments: Vec<Segment> = (0..k)
        .map(|i| {
            let a = reps[i];
            let b = if k == 1 {
                reps[i] + len
            } else if i + 1 < k {
                reps[i + 1]
            } else {
                reps[0] + len
            };
            let length = b - a;
            let sum: u64 = (a..b).map(|g| d[(g % len) as usize]).sum();
            Segment {
                id: format!("G{}", i + 1),
                start: base(a),
                end: (b - 1) % len + 1,
                length,
                mean_depth: sum as f64 / length.max(1) as f64,
            }
        })
        .collect();
    // a breakend keeping the left ends the segment before its cut; keeping the right starts the
    // segment after it
    let seg_end = |i: usize, keep_left: bool| -> (usize, End) {
        let g = group[i];
        if keep_left {
            ((g + k - 1) % k, End::End)
        } else {
            (g, End::Start)
        }
    };
    let mut links: Vec<Link> = Vec::new();
    let mut ei = 0usize;
    for r in &rows {
        let (seg, end) = seg_end(ei, wall_breakend(r).keep_left);
        ei += 1;
        let desc = format!("{}{} ({})", r.viral_wall, r.partner_side, r.molecules);
        let partner = if partner_breakend(r).is_some() {
            let pb = partner_breakend(r).unwrap();
            let (s, e) = seg_end(ei, pb.keep_left);
            ei += 1;
            Partner::Segment { segment: s, end: e }
        } else if r.partner_class == "placed" {
            Partner::Human {
                chrom: r.human_chrom.clone().unwrap_or_default(),
                pos: r.human_pos.unwrap_or(0),
                direction: r.human_direction.unwrap_or("").to_string(),
            }
        } else {
            let label = r
                .partner_viral
                .as_ref()
                .map(|pv| format!("{}:{}-{}", pv.ty, pv.start, pv.end))
                .unwrap_or_default();
            Partner::Other {
                class: r.partner_class.to_string(),
                label,
            }
        };
        // a join within the virus found from both sides is one link
        if let Partner::Segment {
            segment: s2,
            end: e2,
        } = partner
        {
            let key = sorted_pair((seg, end), (s2, e2));
            if let Some(l) = links.iter_mut().find(|l| match l.partner {
                Partner::Segment { segment, end: pe } => {
                    sorted_pair((l.segment, l.end), (segment, pe)) == key
                }
                _ => false,
            }) {
                l.molecules = l.molecules.max(r.molecules);
                l.rows.push(desc);
                continue;
            }
        }
        links.push(Link {
            id: String::new(),
            segment: seg,
            end,
            partner,
            molecules: r.molecules,
            rows: vec![desc],
        });
    }
    links.sort_by_key(|l| std::cmp::Reverse(l.molecules));
    for (i, l) in links.iter_mut().enumerate() {
        l.id = format!("J{}", i + 1);
    }
    let adjacencies: Vec<Adjacency> = (0..k)
        .map(|c| {
            let g = reps[c];
            let left = (c + k - 1) % k;
            let at_cut = |l: &Link| {
                let touches = |s: usize, e: End| (s == left && e == End::End) || (s == c && e == End::Start);
                touches(l.segment, l.end)
                    || matches!(l.partner, Partner::Segment { segment, end } if touches(segment, end))
            };
            Adjacency {
                left,
                right: c,
                depth_left: d[((g + len - 1) % len) as usize],
                depth_right: d[(g % len) as usize],
                join_molecules: links.iter().filter(|l| at_cut(l)).map(|l| l.molecules).sum(),
            }
        })
        .collect();
    let paths = find_paths(k, &adjacencies, &links);
    Some(Graph {
        ty: ty.to_string(),
        length: len,
        segments,
        adjacencies,
        links,
        paths,
        min_molecules,
        strongest_join: 0,
        min_fraction: 0.0,
    })
}

fn other(e: End) -> End {
    if e == End::Start {
        End::End
    } else {
        End::Start
    }
}

/// Every path between two terminal links (to human or other DNA), searched depth first from each
/// terminal link; a path and its reverse are one. The strongest `PATHS_MAX` are kept: by the
/// weakest step, then the fewest molecules at a join, then fewer segments.
fn find_paths(k: usize, adj: &[Adjacency], links: &[Link]) -> Vec<Path> {
    let terminal = |l: &Link| !matches!(l.partner, Partner::Segment { .. });
    // what continues from a segment end: reference adjacencies and joins within the virus
    let mut next: std::collections::HashMap<(usize, End), Vec<((usize, End), Crossing)>> =
        std::collections::HashMap::new();
    for (i, a) in adj.iter().enumerate() {
        if k > 1 {
            next.entry((a.left, End::End))
                .or_default()
                .push(((a.right, End::Start), Crossing::Adjacency(i)));
            next.entry((a.right, End::Start))
                .or_default()
                .push(((a.left, End::End), Crossing::Adjacency(i)));
        }
    }
    let mut ends_at: std::collections::HashMap<(usize, End), Vec<usize>> =
        std::collections::HashMap::new();
    for (i, l) in links.iter().enumerate() {
        if let Partner::Segment { segment, end } = l.partner {
            next.entry((l.segment, l.end))
                .or_default()
                .push(((segment, end), Crossing::Link(i)));
            next.entry((segment, end))
                .or_default()
                .push(((l.segment, l.end), Crossing::Link(i)));
        } else {
            ends_at.entry((l.segment, l.end)).or_default().push(i);
        }
    }
    let mut found: Vec<Path> = Vec::new();
    let mut steps = 0usize;
    #[allow(clippy::too_many_arguments)]
    fn walk(
        at: (usize, End),
        first: usize,
        segs: &mut Vec<(usize, bool)>,
        cross: &mut Vec<Crossing>,
        used: &mut Vec<bool>,
        next: &std::collections::HashMap<(usize, End), Vec<((usize, End), Crossing)>>,
        ends_at: &std::collections::HashMap<(usize, End), Vec<usize>>,
        links: &[Link],
        adj: &[Adjacency],
        found: &mut Vec<Path>,
        steps: &mut usize,
    ) {
        *steps += 1;
        if *steps > PATHS_SEARCH {
            return;
        }
        // enter segment at `at`, leave at its other end
        let (s, e) = at;
        used[s] = true;
        segs.push((s, e == End::Start));
        let out = (s, other(e));
        for &last in ends_at.get(&out).into_iter().flatten() {
            if last == first {
                continue;
            }
            let mut joins = vec![links[first].molecules, links[last].molecules];
            let mut depth: Option<u64> = None;
            for c in cross.iter() {
                match *c {
                    Crossing::Link(i) => joins.push(links[i].molecules),
                    Crossing::Adjacency(i) => {
                        let d = adj[i].depth_left.min(adj[i].depth_right);
                        depth = Some(depth.map_or(d, |x| x.min(d)));
                    }
                }
            }
            found.push(Path {
                id: String::new(),
                first,
                last,
                segments: segs.clone(),
                crossings: cross.clone(),
                min_join_molecules: *joins.iter().min().unwrap(),
                min_adjacency_depth: depth,
                weakest: depth
                    .unwrap_or(u64::MAX)
                    .min(*joins.iter().min().unwrap() as u64),
            });
        }
        for &(to, c) in next.get(&out).into_iter().flatten() {
            if !used[to.0] {
                cross.push(c);
                walk(
                    to, first, segs, cross, used, next, ends_at, links, adj, found, steps,
                );
                cross.pop();
            }
        }
        segs.pop();
        used[s] = false;
    }
    for (i, l) in links.iter().enumerate() {
        if terminal(l) {
            let mut used = vec![false; k];
            walk(
                (l.segment, l.end),
                i,
                &mut Vec::new(),
                &mut Vec::new(),
                &mut used,
                &next,
                &ends_at,
                links,
                adj,
                &mut found,
                &mut steps,
            );
        }
    }
    // a path and its reverse are one: keep the one starting at the lower link
    found.retain(|p| p.first < p.last);
    found.sort_by_key(|p| {
        (
            std::cmp::Reverse(p.weakest),
            std::cmp::Reverse(p.min_join_molecules),
            p.segments.len(),
        )
    });
    found.truncate(PATHS_MAX);
    for (i, p) in found.iter_mut().enumerate() {
        p.id = format!("P{}", i + 1);
    }
    found
}

fn sorted_pair(a: (usize, End), b: (usize, End)) -> ((usize, End), (usize, End)) {
    if a <= b {
        (a, b)
    } else {
        (b, a)
    }
}

fn end_txt(s: &[Segment], i: usize, e: End) -> String {
    format!(
        "{} {}",
        s[i].id,
        if e == End::Start { "start" } else { "end" }
    )
}

/// Write the graph TSV: per type, its segments, the reference adjacencies across each cut, and the
/// joins as links between segment ends (or to human or other DNA).
pub(crate) fn write_graph_table(
    graphs: &[Graph],
    sample_id: &str,
    min_molecules: usize,
    min_fraction: f64,
    out: &std::path::Path,
) -> anyhow::Result<()> {
    use std::io::Write;
    let mut w = crate::out_file::OutFile::create(out)?;
    writeln!(
        w,
        "# kintsugi experimental viral graph v{}: {} Segments, links and the paths they allow: measurements only, no path is called.",
        env!("CARGO_PKG_VERSION"),
        super::RESEARCH_NOTICE
    )?;
    writeln!(
        w,
        "# sample={sample_id} min_molecules={min_molecules} min_fraction={min_fraction} cut_merge={CUT_MERGE}"
    )?;
    writeln!(w, "sample_id\ttype\trow_type\tid\tfrom\tto\tstart\tend\tlength\tmean_depth\tmolecules\tdetail")?;
    for g in graphs {
        let s = &g.segments;
        writeln!(
            w,
            "{sample_id}\t{}\tfloor\t-\t-\t-\t-\t-\t-\t-\t{}\tjoins with at least {} molecules: the larger of {min_molecules} and {min_fraction} of the strongest join ({} molecules)",
            g.ty, g.min_molecules, g.min_molecules, g.strongest_join
        )?;
        for x in s {
            writeln!(
                w,
                "{sample_id}\t{}\tsegment\t{}\t-\t-\t{}\t{}\t{}\t{:.1}\t-\t{}",
                g.ty,
                x.id,
                x.start,
                x.end,
                x.length,
                x.mean_depth,
                if x.end < x.start {
                    "wraps past the genome's last base"
                } else {
                    "-"
                }
            )?;
        }
        for (i, a) in g.adjacencies.iter().enumerate() {
            writeln!(
                w,
                "{sample_id}\t{}\tadjacency\tA{}\t{}\t{}\t-\t-\t-\t-\t-\tdepth_left={} depth_right={} join_molecules_at_cut={}",
                g.ty,
                i + 1,
                end_txt(s, a.left, End::End),
                end_txt(s, a.right, End::Start),
                a.depth_left,
                a.depth_right,
                a.join_molecules
            )?;
        }
        let in_paths = |li: usize| -> String {
            let ps: Vec<&str> = g
                .paths
                .iter()
                .filter(|p| {
                    p.first == li || p.last == li || p.crossings.contains(&Crossing::Link(li))
                })
                .map(|p| p.id.as_str())
                .collect();
            if ps.is_empty() {
                "none".into()
            } else {
                ps.join(",")
            }
        };
        for (li, l) in g.links.iter().enumerate() {
            let to = match &l.partner {
                Partner::Segment { segment, end } => end_txt(s, *segment, *end),
                Partner::Human {
                    chrom,
                    pos,
                    direction,
                } => format!("{chrom}:{pos} {direction}"),
                Partner::Other { class, label } => {
                    if label.is_empty() {
                        class.clone()
                    } else {
                        format!("{class} {label}")
                    }
                }
            };
            writeln!(
                w,
                "{sample_id}\t{}\tjunction\t{}\t{}\t{}\t-\t-\t-\t-\t{}\trows: {}; in paths: {}",
                g.ty,
                l.id,
                end_txt(s, l.segment, l.end),
                to,
                l.molecules,
                l.rows.join("; "),
                in_paths(li)
            )?;
        }
        for p in &g.paths {
            let mut walk: Vec<String> = Vec::new();
            for (j, &(si, fwd)) in p.segments.iter().enumerate() {
                if j > 0 {
                    walk.push(match p.crossings[j - 1] {
                        Crossing::Adjacency(i) => format!("A{}", i + 1),
                        Crossing::Link(i) => g.links[i].id.clone(),
                    });
                }
                let x = &s[si];
                walk.push(if fwd {
                    format!("{} {}→{}", x.id, x.start, x.end)
                } else {
                    format!("{} {}←{}", x.id, x.start, x.end)
                });
            }
            writeln!(
                w,
                "{sample_id}\t{}\tpath\t{}\t{}\t{}\t-\t-\t-\t-\t{}\t{} | {} | {}; min_adjacency_depth={} weakest_step={}",
                g.ty,
                p.id,
                g.links[p.first].id,
                g.links[p.last].id,
                p.min_join_molecules,
                g.links[p.first].id,
                walk.join(" "),
                g.links[p.last].id,
                p.min_adjacency_depth.map_or("-".to_string(), |d| d.to_string()),
                p.weakest
            )?;
        }
    }
    w.commit()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::viral::junctions::PartnerViral;

    fn row(
        wall: u32,
        side: &'static str,
        molecules: usize,
        class: &'static str,
        pv: Option<(u32, u32, bool)>,
    ) -> JunctionRow {
        JunctionRow {
            ty: "HPV16".into(),
            position_record: "HPV16_Ref".into(),
            viral_wall: wall,
            partner_side: side,
            molecules,
            reads: molecules as u64,
            distinct_partners: 1,
            top_partner_molecules: molecules,
            partner_class: class,
            human_chrom: (class == "placed").then(|| "chr13".to_string()),
            human_pos: (class == "placed").then_some(73_456_962),
            human_direction: (class == "placed").then_some("-"),
            placed_kmers_agree: None,
            placed_kmers: None,
            partner_human_kmer_share: None,
            placed_locus_share: None,
            partner_seq: String::new(),
            unmatched_bases: None,
            shared_bases: None,
            gap_depth_ratio: None,
            foldback_share: None,
            splice_shift: None,
            wall_viral: None,
            partner_viral: pv.map(|(start, end, same_strand)| PartnerViral {
                ty: "HPV16".into(),
                start,
                end,
                same_strand,
                bases: (end - start + 1) as usize,
                mismatches: 0,
                lead: 0,
                trail: 0,
            }),
            contig: None,
        }
    }

    fn types() -> Vec<String> {
        vec!["HPV16".into()]
    }

    fn depth(len: usize) -> impl Fn(&str) -> Option<Vec<u64>> {
        move |_| Some(vec![10; len])
    }

    #[test]
    fn one_human_join_cuts_the_circle_once() {
        let g = &build(
            &[row(880, "+", 300, "placed", None)],
            &types(),
            10,
            0.01,
            depth(1000),
        )[0];
        assert_eq!(g.segments.len(), 1);
        let s = &g.segments[0];
        assert_eq!((s.start, s.end, s.length), (881, 880, 1000));
        assert_eq!(g.links.len(), 1);
        let l = &g.links[0];
        assert_eq!((l.segment, l.end), (0, End::End));
        assert!(
            matches!(&l.partner, Partner::Human { chrom, pos: 73_456_962, .. } if chrom == "chr13")
        );
        assert_eq!(g.adjacencies[0].join_molecules, 300);
    }

    #[test]
    fn a_deletion_seen_from_both_sides_is_one_link() {
        // reads run HPV16 ..100 then 300.. (bases 101-299 missing); the other side's reads run
        // ..100 (matched 60-100) then 300..
        let rows = [
            row(100, "+", 40, "viral", Some((300, 350, true))),
            row(300, "-", 35, "viral", Some((60, 100, true))),
        ];
        let g = &build(&rows, &types(), 10, 0.01, depth(1000))[0];
        let segs: Vec<(u32, u32)> = g.segments.iter().map(|s| (s.start, s.end)).collect();
        assert_eq!(segs, vec![(101, 299), (300, 100)]);
        assert_eq!(g.links.len(), 1);
        let l = &g.links[0];
        assert_eq!(l.molecules, 40);
        assert_eq!(l.rows.len(), 2);
        // G2's end (base 100) joined to G2's start (base 300): the genome without G1
        let ends = sorted_pair(
            (l.segment, l.end),
            match l.partner {
                Partner::Segment { segment, end } => (segment, end),
                _ => panic!("expected a segment partner"),
            },
        );
        assert_eq!(ends, ((1, End::Start), (1, End::End)));
    }

    #[test]
    fn nearby_cuts_merge_and_skipped_classes_do_not_cut() {
        let rows = [
            row(500, "+", 50, "placed", None),
            row(506, "+", 20, "not_human", None),
            row(700, "+", 90, "viral_foldback", None),
            row(800, "+", 5, "placed", None),
        ];
        let g = &build(&rows, &types(), 10, 0.01, depth(1000))[0];
        assert_eq!(
            g.segments.len(),
            1,
            "500 and 506 are one cut; the fold-back and the 5-molecule join do not cut"
        );
        assert_eq!(g.links.len(), 2);
        assert_eq!(g.segments[0].start, 501);
    }

    #[test]
    fn an_inversion_links_end_to_end() {
        // reads run ..200 then continue backward from 600 (opposite strand)
        let g = &build(
            &[row(200, "+", 30, "viral", Some((550, 600, false)))],
            &types(),
            10,
            0.01,
            depth(1000),
        )[0];
        let l = &g.links[0];
        let segs = &g.segments;
        assert_eq!(
            segs.iter().map(|s| (s.start, s.end)).collect::<Vec<_>>(),
            vec![(201, 600), (601, 200)]
        );
        assert_eq!((l.segment, l.end), (1, End::End));
        assert_eq!(
            l.partner,
            Partner::Segment {
                segment: 0,
                end: End::End
            }
        );
    }

    #[test]
    fn a_two_ended_integration_is_one_path() {
        // human, then HPV16 3385 ... (around the genome's end) ... 880, then human
        let rows = [
            row(880, "+", 300, "placed", None),
            row(3385, "-", 250, "placed", None),
        ];
        let g = &build(&rows, &types(), 10, 0.01, depth(7906))[0];
        assert_eq!(g.paths.len(), 1);
        let p = &g.paths[0];
        let s = &g.segments[p.segments[0].0];
        assert_eq!((s.start, s.end), (3385, 880));
        assert!(p.crossings.is_empty());
        assert_eq!((p.min_join_molecules, p.weakest), (250, 250));
    }

    #[test]
    fn a_deleted_stretch_ranks_below_the_join_that_skips_it() {
        // human X at 500 (before), forward to 2000, a deletion join 2000 -> 3000, forward to 4000,
        // human Y at 4000 (after); bases 2001-2999 have depth 1
        let rows = [
            row(500, "-", 50, "placed", None),
            row(2000, "+", 30, "viral", Some((3000, 3050, true))),
            row(4000, "+", 40, "placed", None),
        ];
        let d = |_: &str| {
            Some(
                (1..=8000u32)
                    .map(|b| if (2001..=2999).contains(&b) { 1 } else { 100 })
                    .collect::<Vec<u64>>(),
            )
        };
        let g = &build(&rows, &types(), 10, 0.01, d)[0];
        assert_eq!(g.paths.len(), 2);
        let best = &g.paths[0];
        assert!(
            best.crossings
                .iter()
                .any(|c| matches!(c, Crossing::Link(_))),
            "the deletion path first"
        );
        assert_eq!(best.weakest, 30);
        assert_eq!(
            g.paths[1].weakest, 1,
            "through the deleted stretch: depth 1"
        );
    }

    #[test]
    fn the_relative_floor_drops_joins_far_weaker_than_the_strongest() {
        let rows = [
            row(880, "+", 5000, "placed", None),
            row(3385, "-", 30, "placed", None),
        ];
        let g = &build(&rows, &types(), 10, 0.01, depth(7906))[0];
        assert_eq!((g.min_molecules, g.strongest_join), (50, 5000));
        assert_eq!(g.links.len(), 1, "30 molecules is under 1% of 5,000");
        let g = &build(&rows, &types(), 10, 0.0, depth(7906))[0];
        assert_eq!((g.min_molecules, g.links.len()), (10, 2));
    }
}
