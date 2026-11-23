//! `--vcf-output`: the candidates that have a genomic position, as VCF 4.2 breakend records,
//! each with its verdict in `FILTER`. Only `FILTER=PASS` records are calls.
//!
//! A projection of the parquet for consumers that speak VCF, not a second deliverable. Every
//! record is built once and the file keeps the records of its [`VcfScope`]:
//! - [`VcfScope::Judged`], the default: every junction the contig filter judged, PASS or
//!   rejected, as a `MATEID`-linked `BND` pair; every bridged fusion as four `BND` records
//!   sharing one `EVENT`; every named breakend, and every placed named-breakend tail that was not
//!   named, as a pair; and — opt-in — every PASS, placed, unchained lone breakend as a pair,
//!   `FILTER=lone_breakend` (judged, never a call). A
//!   rejected record carries the one reason the junction (or named-breakend) TSV reports and the
//!   measurements that verdict read; a rejected junction is placed from its walls
//!   ([`wall_boundary`]), never decomposed for the VCF. A rejected junction with one wall (every
//!   `wall_na` junction, and any other reason's) is ONE record instead: a VCF 4.2 single breakend
//!   from that wall ([`known_wall_end`]), its own reason in `FILTER`.
//! - [`VcfScope::Calls`] (`--vcf-pass-only`): only the calls' records — the PASS records and a
//!   PASS call's `junction_span` representative — each the same bytes as in the default file,
//!   so `bcftools view -f PASS` on the default file gives this file's PASS records.
//!
//! [`DEFAULT_VCF_SCOPE`] decides what `--vcf-output` writes without `--vcf-pass-only`. Junction
//! events are `J<n>`, n the junction's data row in `--fusion-junction-calls`, in both scopes.
//! Pairs with no placeable breakpoint stay in the TSV. Emit-only.
//!
//! Orientation is decided by ONE rule: each end of a junction keeps the sequence to its
//! left or to its right, and VCF 4.2 §5.4's four bracket forms follow from the two ends'
//! retained sides alone ([`alt`]). Direct junctions read their retained sides off the
//! contig anatomy segments and the junction's walls (which is why `--reference` is
//! required) — or, for a junction whose contig did not decompose, off its walls alone
//! ([`wall_boundary`]), which never yields a PASS record; bridge arms read theirs off the
//! breakend's junction side and foreign placement. Design and the worked examples both
//! derivations were checked against: docs/VCF_OUTPUT.md.

use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use anyhow::{bail, Context, Result};
use tracing::info;

use super::anatomy::{Anatomy, JunctionWalls};
use super::breakends::{Breakend, BreakendReport};
use super::filters::{ContigFilterParams, ContigMetrics};
use super::reads::revcomp;
use super::{FusionRecord, JunctionVerdict};
use crate::build_fusion_index::IndexedFasta;
use crate::fusion_assembly::FusionContig;
use crate::fusion_index::FusionIndex;
use crate::fusion_junctions::{gate_failed, junction_passes, JunctionCall};

/// Which side of `pos` the derivative chromosome keeps.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Retained {
    Left,
    Right,
}

/// One end of a junction as the VCF sees it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct End {
    pub chrom: String,
    /// 1-based; the last retained base on this side.
    pub pos: i64,
    pub retained: Retained,
    /// The panel gene at this end; `None` on a foreign (off-panel) end.
    pub gene: Option<String>,
}

/// The `ALT` of the record at `x` whose mate is `y` — VCF 4.2 §5.4, keyed only on which
/// side each end keeps. The four cases pair up consistently: `t[p[` with `]p]t`, and
/// `t]p]` / `[p[t` each with themselves.
///
/// `ins` is the bases between `x` and its mate on `x`'s forward strand (C6-009, usually empty),
/// written next to `x`'s own base: `tINS[p[`, `tINS]p]`, `]p]INSt`, `[p[INSt`.
pub(crate) fn alt(x: &End, y: &End, ref_base: char, ins: &str) -> String {
    let mate = format!("{}:{}", y.chrom, y.pos);
    match (x.retained, y.retained) {
        (Retained::Left, Retained::Right) => format!("{ref_base}{ins}[{mate}["),
        (Retained::Left, Retained::Left) => format!("{ref_base}{ins}]{mate}]"),
        (Retained::Right, Retained::Left) => format!("]{mate}]{ins}{ref_base}"),
        (Retained::Right, Retained::Right) => format!("[{mate}[{ins}{ref_base}"),
    }
}

/// The `ALT`s of a breakend pair's two records, `ends.0`'s then `ends.1`'s (C6-009): [`alt`] with
/// `inserted`, the bases between the two ends that neither reference spells, read from `ends.0`
/// toward `ends.1`. Each record writes them on its own forward strand. Leaving `ends.0`, the
/// reading runs up its forward strand when it keeps its left (the bases as read) and down it when
/// it keeps its right (reverse-complemented); arriving at `ends.1`, up its forward strand when it
/// keeps its right and down it when it keeps its left. Empty `inserted` gives the plain forms.
pub(crate) fn pair_alts(ends: &(End, End), inserted: &[u8], refs: (char, char)) -> [String; 2] {
    let on = |forward: bool| {
        let b = inserted.to_ascii_uppercase();
        String::from_utf8_lossy(&if forward { b } else { revcomp(&b) }).into_owned()
    };
    [
        alt(
            &ends.0,
            &ends.1,
            refs.0,
            &on(ends.0.retained == Retained::Left),
        ),
        alt(
            &ends.1,
            &ends.0,
            refs.1,
            &on(ends.1.retained == Retained::Right),
        ),
    ]
}

/// The breakend pairs of a decomposed junction contig: one per boundary between
/// consecutive anatomy segments (one for `simple`, more for `complex`; none for
/// `undecomposed`). Segment ranges are 0-based half-open; the contig-facing end of the
/// earlier segment and the contig-facing start of the later one are the two breakends.
pub(crate) fn junction_ends(a: &Anatomy) -> Vec<(End, End)> {
    a.segments
        .windows(2)
        .map(|w| {
            let (s, t) = (&w[0], &w[1]);
            let x = if s.forward {
                End {
                    chrom: s.chrom.clone(),
                    pos: s.r_end,
                    retained: Retained::Left,
                    gene: Some(s.name().to_string()),
                }
            } else {
                End {
                    chrom: s.chrom.clone(),
                    pos: s.r_start + 1,
                    retained: Retained::Right,
                    gene: Some(s.name().to_string()),
                }
            };
            let y = if t.forward {
                End {
                    chrom: t.chrom.clone(),
                    pos: t.r_start + 1,
                    retained: Retained::Right,
                    gene: Some(t.name().to_string()),
                }
            } else {
                End {
                    chrom: t.chrom.clone(),
                    pos: t.r_end,
                    retained: Retained::Left,
                    gene: Some(t.name().to_string()),
                }
            };
            (x, y)
        })
        .collect()
}

/// One boundary of a decomposed junction contig as the VCF writes it: [`junction_ends`] with the
/// microhomology placed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct JunctionBoundary {
    pub ends: (End, End),
    /// Each end's microhomology INFO (`CIPOS`, `HOMLEN`, `HOMSEQ`), in `ends` order; empty at
    /// an exact join. Then `KS_PLACEMENT_AMBIGUOUS` when that end's segment is one of several
    /// equal copies the placement rule could not tell apart (`Segment::copies`).
    pub info: [Vec<(&'static str, String)>; 2],
    /// The contig bases between the two ends that neither end's reference spells, read from
    /// `ends.0` toward `ends.1` (C6-009): the stretch between crossed walls at the junction's own
    /// boundary, the gap between two segments elsewhere (between crossed walls too where the
    /// anatomy's walk placed it, NF-1); empty where the ends meet or share bases. `N` for each base when the contig is not given. [`pair_alts`] writes them into both
    /// records' `ALT`.
    pub inserted: Vec<u8>,
    /// Whether the walls' indel readings widened either end's `CIPOS` (`kmer_wall` module doc,
    /// step 5): the run's `indel readings` log line counts these boundaries.
    pub readings_cipos: bool,
}

/// The boundaries of a decomposed junction contig, [`junction_ends`] order.
///
/// **The breakpoint of record** (audit 6, C6-002). The boundary that IS the junction its walls
/// describe (`walls`, `Anatomy::junction_boundary`: pair-key gene A's segment, then gene B's, each
/// wall on its own side of the boundary on the contig) takes both ends from the walls: `POS` is
/// `breakpoint_a`/`breakpoint_b` of the junction TSV as written there (1-based, the gene's last
/// base before / first base after the junction), the retained side from the side each gene's
/// bases lie on (`fwd_a`: gene A keeps its left; `fwd_b`: gene B keeps its right), exactly as
/// [`junction_ends`] reads a forward or reverse segment. A segment ends where its last exact seed
/// ends, so a base the contig carries that differs from the reference within `k - 1` bases of the
/// junction used to move `POS` by up to `k` bases with nothing said; the wall walk crosses such a
/// base.
///
/// **Every other boundary** (a complex contig's further joins, the reciprocal junction of an
/// `A::B::A'` contig, a sliver of one gene before its own arm) is placed by the same walk, run by
/// the anatomy on its two segments' diagonals (`anatomy::PairWindows::place_joins`, audit 6
/// DEC-7 (c), NF-1, the C6-002 residual): its segments' ends ARE that walk's walls (`Anatomy::
/// walled` says where it ran), so [`junction_ends`] writes each gene's last spelled base, and the
/// bases both walls claim and the bases neither spells follow the one rule below. *Change after
/// v0.1.26:* those boundaries kept their seed-bounded segment ends, so a variant within `k - 1`
/// bases of a further join moved its `POS` by up to `k` bases with no `CIPOS`, and the gene's own
/// bases between the shortened segment and the join were written into `ALT` as inserted. Where
/// the walk could not run (a one-reference walk running to the contig's end), the boundary keeps
/// its seed-bounded ends, exact, as before: no coordinate is invented. Without walls for the
/// junction itself, its own boundary is one of these. The anatomy stays the source of
/// `KS_CHAIN`, `KS_ANATOMY` and the complexity reasons, and reads the same wall-placed joins.
///
/// The bases both sides claim at each boundary (`Anatomy::boundary_shared`: at the junction's own
/// boundary the bases both walls claim, elsewhere the segments' overlap, which at a walled
/// boundary is the bases both of its walls claim; exact microhomology, either reference explains
/// them) are placed by the named-breakend convention. One side keeps
/// them: the segment read first in the chain's reading orientation (`sense_flip`; the 5' gene of
/// a sense junction), as the report's genome path gives them. Its `POS` is its full extent; the
/// other end's `POS` is its first base past them, so the pair of records describes one join.
/// Both records carry `CIPOS` pointing into the shared bases (`-h,0` toward lower coordinates,
/// `0,h` toward higher), `HOMLEN` = `h`, and `HOMSEQ`, the shared bases on the forward strand at
/// that record's `POS` (absent when `contig` is not given).
///
/// Bases neither side claims are not homology. At a walled boundary (the junction's own, or any
/// other the anatomy's walk placed) they are the stretch between crossed walls (`b_start >
/// a_end`: `g` contig bases neither reference spells, from untemplated bases or from a variant
/// too close to the join for the wall walk to cross, C6-005). Both `POS` stay at the walls, each
/// side's last base its reference spells, and the true join lies within the stretch: each end can
/// extend into it by up to `g` bases. Both records therefore carry `CIPOS` spanning it (`0,g` on
/// an end that keeps its left, `-g,0` on one that keeps its right), with no `HOMLEN`/`HOMSEQ`.
/// Both `ALT`s carry the stretch as inserted bases (`JunctionBoundary::inserted`, C6-009). Bases
/// between two segments at a boundary the walk did not place (no walls) leave both positions
/// exact, and `ALT` carries them too.
///
/// **Indel readings** (`kmer_wall` module doc, step 5). At a walled boundary each end's `CIPOS`
/// also holds every position an indel reading its wall walk weighed and supports within 1/100
/// puts that end at (the reading the walk refused, or the one without a shift it took), and the
/// bases such a reading of the other end leaves to neither gene: the hull with the interval the
/// rule above writes ([`with_readings`]), so it only widens. `POS` and `ALT` keep the walk's own
/// reading: one record spells one reading. *Change after v0.1.29 (audit 7 fix review F3-2):* an
/// untemplated insertion the walk read as a deletion on a shifted diagonal had `POS` past the true
/// join with no `CIPOS` reaching it; a real deletion a few bases from a join likewise had no
/// `CIPOS` for the reading without it.
pub(crate) fn junction_boundaries(
    a: &Anatomy,
    contig: Option<&[u8]>,
    walls: Option<&JunctionWalls>,
) -> Vec<JunctionBoundary> {
    let keep_first = !super::anatomy::sense_flip(&a.segments);
    let walled = walls.and_then(|w| a.junction_boundary(w).map(|bi| (bi, w)));
    junction_ends(a)
        .into_iter()
        .zip(a.boundary_shared(walls))
        .zip(a.segments.windows(2))
        .enumerate()
        .map(|(bi, (((x, y), shared), w))| {
            // Each end's reading direction on the reference: the walls' at the junction's own
            // boundary, the segments' elsewhere.
            let (mut ends, forward) = match walled {
                Some((wb, jw)) if wb == bi => (
                    [
                        End {
                            pos: jw.a,
                            retained: if jw.fwd_a {
                                Retained::Left
                            } else {
                                Retained::Right
                            },
                            ..x
                        },
                        End {
                            pos: jw.b,
                            retained: if jw.fwd_b {
                                Retained::Right
                            } else {
                                Retained::Left
                            },
                            ..y
                        },
                    ],
                    [jw.fwd_a, jw.fwd_b],
                ),
                _ => ([x, y], [w[0].forward, w[1].forward]),
            };
            let h = shared.len() as i64;
            // Bases neither wall claims, between crossed walls: the junction's own walls at its
            // boundary, the anatomy's wall-placed segment ends at every other boundary the walk
            // placed (NF-1). A boundary the walk could not place has no walls to cross.
            let g = match walled {
                Some((wb, jw)) if wb == bi => jw.b_start.saturating_sub(jw.a_end) as i64,
                _ if a.walled.get(bi) == Some(&true) => {
                    w[1].q_start.saturating_sub(w[0].q_end) as i64
                }
                _ => 0,
            };
            let mut info: [Vec<(&'static str, String)>; 2] = [Vec::new(), Vec::new()];
            // Each end's indel-reading interval, offsets from its wall (`ends` as placed, before
            // the microhomology moves one): the junction's walls' at its own boundary, the
            // anatomy's wall walk's at every other boundary it placed.
            let walls_at = [ends[0].pos, ends[1].pos];
            let ci = match walled {
                Some((wb, jw)) if wb == bi => jw.ci,
                _ if a.walled.get(bi) == Some(&true) => {
                    a.join_ci.get(bi).copied().unwrap_or_default()
                }
                _ => [(0, 0); 2],
            };
            let mut cipos: [Option<(i64, i64)>; 2] = [None, None];
            if h > 0 {
                for (i, e) in ends.iter_mut().enumerate() {
                    let keeps = (i == 0) == keep_first;
                    let left = e.retained == Retained::Left;
                    // The end that does not keep them starts past them, inside its own segment.
                    if !keeps {
                        e.pos += if left { -h } else { h };
                    }
                    cipos[i] = Some(if keeps == left { (-h, 0) } else { (0, h) });
                }
            } else if g > 0 {
                // Each end sits at its gene's last spelled base; the junction can lie up to `g`
                // bases further into the stretch, away from the base the end keeps.
                for (i, e) in ends.iter().enumerate() {
                    cipos[i] = Some(if e.retained == Retained::Left {
                        (0, g)
                    } else {
                        (-g, 0)
                    });
                }
            }
            let poss = [ends[0].pos, ends[1].pos];
            let widened = with_readings(&mut cipos, ci, walls_at, poss);
            let seq = contig.and_then(|c| c.get(shared.clone()));
            for i in 0..2 {
                if let Some((lo, hi)) = cipos[i] {
                    info[i].push(("CIPOS", format!("{lo},{hi}")));
                }
                if h > 0 {
                    info[i].push(("HOMLEN", h.to_string()));
                    if let Some(b) = seq {
                        let b = b.to_ascii_uppercase();
                        let b = if forward[i] { b } else { revcomp(&b) };
                        info[i].push(("HOMSEQ", String::from_utf8_lossy(&b).into_owned()));
                    }
                }
            }
            for (i, s) in w.iter().enumerate() {
                if s.copies > 1 {
                    info[i].push(("KS_PLACEMENT_AMBIGUOUS", String::new()));
                }
            }
            // The bases between the two ends (C6-009): the walls' stretch at the junction's own
            // boundary, the segments' gap elsewhere (empty when they meet or overlap).
            let gap = match walled {
                Some((wb, jw)) if wb == bi => jw.a_end..jw.b_start.max(jw.a_end),
                _ => w[0].q_end..w[1].q_start.max(w[0].q_end),
            };
            let [x, y] = ends;
            JunctionBoundary {
                ends: (x, y),
                info,
                inserted: contig_bases(contig, gap),
                readings_cipos: widened,
            }
        })
        .collect()
}

/// The boundaries of junction `c`'s anatomy `a` ([`junction_ends`] order) that the VCF writes as
/// ANOTHER junction of the pair, not as this one's (audit 6, C6-024).
///
/// **Rule.** A further boundary of the representative contig that another junction of the pair
/// IS (the same walls on the same sides: `JunctionCall::carried_elsewhere`) is written once, as
/// that junction, when that junction is written (`written`, by `isoform_idx`): never as a second
/// event for the same join. The boundary is found on the anatomy as the segments of its two genes
/// holding its offset ([`Anatomy::boundary_at`]). Never this junction's own boundary (the one its
/// walls lie on), never every boundary, and nothing when the other junction is not written, so
/// a join is never left out to avoid writing it twice. The boundaries kept keep their indexes
/// (`J<n>.<b>`). `written(j)` says whether junction `j` takes a join this one carries.
fn written_elsewhere(
    c: &JunctionCall,
    a: &Anatomy,
    pk: (u32, u32),
    written: &dyn Fn(usize) -> bool,
) -> Vec<usize> {
    let own_boundary = c.contig_walls(pk).and_then(|w| a.junction_boundary(&w));
    let mut elsewhere: Vec<usize> = c
        .carried_elsewhere
        .iter()
        .filter(|ce| written(ce.by))
        .filter_map(|ce| {
            let (l, r) = if ce.boundary.left_is_a {
                (pk.0, pk.1)
            } else {
                (pk.1, pk.0)
            };
            a.boundary_at(l, r, ce.boundary.pos)
        })
        .filter(|&bi| Some(bi) != own_boundary)
        .collect();
    elsewhere.sort_unstable();
    elsewhere.dedup();
    if elsewhere.len() >= a.segments.len().saturating_sub(1) {
        elsewhere.clear();
    }
    elsewhere
}

/// A junction's one boundary from its walls alone, for a junction whose contig did not decompose
/// into two segments (no anatomy, so [`junction_boundaries`] has nothing to read): the junction
/// TSV's `breakpoint_a`/`breakpoint_b` in pair-key order, each end keeping the side its gene's
/// bases lie on (`fwd_a`: gene A keeps its left; `fwd_b`: gene B keeps its right), exactly as
/// [`junction_boundaries`] writes a walled boundary. `POS` is each gene's own wall, the TSV's
/// breakpoint: with no anatomy chain there is no read-first side to give shared bases to, so
/// neither end is moved across them. Both records carry `CIPOS` over the bases the walls do not
/// settle: `h` bases both genes' references spell (`HOMLEN`/`HOMSEQ`; each end may give them up,
/// `-h,0` on an end keeping its left, `0,h` on one keeping its right), or `g` bases neither spells
/// between crossed walls (each end may extend into them, `0,g` / `-g,0`, as
/// [`junction_boundaries`] writes them). `None` unless both walls, their sides and the contig
/// offsets are known ([`JunctionCall::contig_walls`]). Such a record is never PASS.
pub(crate) fn wall_boundary<HS: std::hash::BuildHasher + Sync>(
    c: &JunctionCall,
    pk: (u32, u32),
    index: &FusionIndex<HS>,
    contig: Option<&[u8]>,
) -> Option<JunctionBoundary> {
    let w = c.contig_walls(pk)?;
    let end = |g: u32, pos: i64, retained: Retained| -> Option<End> {
        Some(End {
            chrom: index.gene_chroms.get(g as usize)?.clone(),
            pos,
            retained,
            gene: Some(index.gene_names.get(g as usize)?.clone()),
        })
    };
    let a = end(
        w.gene_a,
        w.a,
        if w.fwd_a {
            Retained::Left
        } else {
            Retained::Right
        },
    )?;
    let b = end(
        w.gene_b,
        w.b,
        if w.fwd_b {
            Retained::Right
        } else {
            Retained::Left
        },
    )?;
    let h = w.a_end.saturating_sub(w.b_start) as i64;
    let g = w.b_start.saturating_sub(w.a_end) as i64;
    let shared = contig.and_then(|ct| ct.get(w.b_start..w.a_end.max(w.b_start)));
    let mut info: [Vec<(&'static str, String)>; 2] = [Vec::new(), Vec::new()];
    let mut cipos: [Option<(i64, i64)>; 2] = [None, None];
    for (i, e) in [&a, &b].into_iter().enumerate() {
        let left = e.retained == Retained::Left;
        if h > 0 {
            cipos[i] = Some(if left { (-h, 0) } else { (0, h) });
        } else if g > 0 {
            cipos[i] = Some(if left { (0, g) } else { (-g, 0) });
        }
    }
    // Neither end moves across shared bases here: each `POS` is its wall.
    let widened = with_readings(&mut cipos, w.ci, [a.pos, b.pos], [a.pos, b.pos]);
    for (i, fwd) in [w.fwd_a, w.fwd_b].into_iter().enumerate() {
        if let Some((lo, hi)) = cipos[i] {
            info[i].push(("CIPOS", format!("{lo},{hi}")));
        }
        if h > 0 {
            info[i].push(("HOMLEN", h.to_string()));
            if let Some(bases) = shared {
                let bases = bases.to_ascii_uppercase();
                let bases = if fwd { bases } else { revcomp(&bases) };
                info[i].push(("HOMSEQ", String::from_utf8_lossy(&bases).into_owned()));
            }
        }
    }
    Some(JunctionBoundary {
        ends: (a, b),
        info,
        inserted: contig_bases(contig, w.a_end..w.b_start.max(w.a_end)),
        readings_cipos: widened,
    })
}

/// Each end's `CIPOS` widened to hold its wall's indel readings (`kmer_wall` module doc, step 5;
/// `anatomy::JunctionWalls::ci`, `Anatomy::join_ci`): `ci[i]`, reference-coordinate offsets from
/// that end's wall `walls[i]`, read relative to the `POS` written (`pos[i]`, which differs from
/// the wall only where microhomology moved it). The interval is the hull of what the boundary's
/// own rule wrote (microhomology, or a crossed-walls stretch) and the readings, so it only
/// widens; an end with neither keeps no `CIPOS`. Whether the readings widened either end.
fn with_readings(
    cipos: &mut [Option<(i64, i64)>; 2],
    ci: [(i64, i64); 2],
    walls: [i64; 2],
    pos: [i64; 2],
) -> bool {
    let mut widened = false;
    for i in 0..2 {
        let (lo, hi) = (ci[i].0 + walls[i] - pos[i], ci[i].1 + walls[i] - pos[i]);
        let was = cipos[i].unwrap_or((0, 0));
        let now = (was.0.min(lo), was.1.max(hi));
        if now != was {
            cipos[i] = Some(now);
            widened = true;
        }
    }
    widened
}

/// The contig's bases over `r` (C6-009's inserted bases); `N` for each when the contig is not
/// given or does not reach, so `ALT` still says how many there are.
fn contig_bases(contig: Option<&[u8]>, r: std::ops::Range<usize>) -> Vec<u8> {
    match contig.and_then(|c| c.get(r.clone())) {
        Some(b) => b.to_vec(),
        None => vec![b'N'; r.len()],
    }
}

/// The one wall of a junction that has exactly one, for its single-breakend record (Mark,
/// 2026-10-13, options 1 and B: every judged junction is written, so the VCF stays a complete
/// account of what was assessed, and a BND pair needs two positions): the end at that wall, keeping the side
/// its gene's bases lie on exactly as [`wall_boundary`] reads it (`fwd_a`: gene A keeps its left;
/// `fwd_b`: gene B keeps its right), with its pair-key side (0 = gene A, 1 = gene B), which the
/// record's `ID` carries as a pair's `:0`/`:1` do. `POS` is the junction TSV's `breakpoint_a` or
/// `breakpoint_b` as written there.
///
/// `None` when both walls are placed (the junction has a boundary: [`wall_boundary`]) and when
/// neither is: a junction with no wall has no coordinate at all and is not written, as every
/// candidate with no junction coordinate is not (the scope line). A wall counts only with its
/// side (`Walls::complete`'s rule per wall), since without one there is no retained side and so
/// no `ALT`.
pub(crate) fn known_wall_end<HS: std::hash::BuildHasher + Sync>(
    c: &JunctionCall,
    pk: (u32, u32),
    index: &FusionIndex<HS>,
) -> Option<(usize, End)> {
    let end = |g: u32, pos: i64, retained: Retained| -> Option<End> {
        Some(End {
            chrom: index.gene_chroms.get(g as usize)?.clone(),
            pos,
            retained,
            gene: Some(index.gene_names.get(g as usize)?.clone()),
        })
    };
    match (c.bp_a.zip(c.fwd_a), c.bp_b.zip(c.fwd_b)) {
        (Some((pos, fwd)), None) => Some((
            0,
            end(
                pk.0,
                pos,
                if fwd { Retained::Left } else { Retained::Right },
            )?,
        )),
        (None, Some((pos, fwd))) => Some((
            1,
            end(
                pk.1,
                pos,
                if fwd { Retained::Right } else { Retained::Left },
            )?,
        )),
        _ => None,
    }
}

/// The `ALT` of a single breakend at `x` (VCF 4.2 §5.4.9): `t.` when the retained piece lies to
/// the left of `POS` (`t` joined, after it, to sequence this record does not place), `.t` when it
/// lies to the right. The same retained side [`alt`] reads, with the mate replaced by `.`.
pub(crate) fn single_alt(x: &End, ref_base: char) -> String {
    match x.retained {
        Retained::Left => format!("{ref_base}."),
        Retained::Right => format!(".{ref_base}"),
    }
}

/// A junction record's anatomy INFO (DEC-7 (a), C6-025): `KS_ANATOMY`, the verdict, then
/// `KS_ANATOMY_REASONS`, the anatomy's complexity reasons comma-separated in its own order, when
/// it has any. `complex` means exactly "one or more reasons"; the reasons are what triggered it
/// (the `KS_ANATOMY_REASONS` declaration lists every one). A `reciprocal` or `undetermined`
/// anatomy carries the linking check's reasons with its verdict.
pub(crate) fn anatomy_info(a: &Anatomy) -> Vec<(&'static str, String)> {
    let mut v = vec![("KS_ANATOMY", a.verdict().to_string())];
    if !a.complexity.is_empty() {
        v.push(("KS_ANATOMY_REASONS", a.complexity.join(",")));
    }
    v
}

/// The `KS_CHAIN` of each boundary [`junction_ends`] gives, in the same order. One chain for the
/// whole contig on every boundary — it is one molecule — except on a `reciprocal` anatomy, which
/// is two junctions and no molecule: each boundary then carries its own junction's chain
/// (`A::B`, then `B::A`), never a chain through both.
pub(crate) fn boundary_chains(a: &Anatomy) -> Vec<Option<String>> {
    let n = a.segments.len().saturating_sub(1);
    match a.reciprocal_chains() {
        Some(pieces) => pieces.into_iter().map(Some).collect(),
        None => vec![a.chain(); n],
    }
}

/// A breakend's two ends: the gene-side wall and the foreign placement. A junction on
/// the wall's RIGHT (`junction_right`, from the gene k-mers' strand, not from how the
/// aligner stored the reads) means the foreign sequence follows the gene on the reference,
/// so the gene end keeps its left; a foreign segment that `extends_right` from its boundary
/// keeps its right. `None` when the breakend has no wall, no side or no placement (never
/// true of a chained arm — chaining requires a wall, and a wall has a side).
pub(crate) fn arm_ends(be: &Breakend, gene: &str) -> Option<(End, End)> {
    let (wc, wp) = be.wall.as_ref()?;
    let p = be.place.as_ref()?;
    let g = End {
        chrom: wc.clone(),
        pos: *wp,
        retained: if be.junction_right? {
            Retained::Left
        } else {
            Retained::Right
        },
        gene: Some(gene.to_string()),
    };
    let f = End {
        chrom: p.chrom.clone(),
        pos: p.boundary,
        retained: if p.extends_right {
            Retained::Right
        } else {
            Retained::Left
        },
        gene: None,
    };
    Some((g, f))
}

/// The foreign end's `CIPOS` of a placed breakend whose boundary the consensus could not settle
/// (audit 8 G1-1, `KmerPlace::boundary_uncertain`): the break is at `POS` or up to that many bases
/// further along the segment (`0,u` on a segment that extends right, `-u,0` on one that extends
/// left). `None` when the boundary is exact.
pub(crate) fn foreign_cipos(be: &Breakend) -> Option<String> {
    let kp = be.kmer.as_ref()?;
    let u = kp.boundary_uncertain;
    (u > 0 && be.place.is_some()).then(|| {
        if kp.place.extends_right {
            format!("0,{u}")
        } else {
            format!("-{u},0")
        }
    })
}

/// The two ends of a named breakend: the last gene base at the wall (keeping the gene side),
/// and the partner locus's first tail base (keeping the side the tail runs into).
pub(crate) fn named_ends(c: &super::named::NamedBreakend, gene: &str, partner: &str) -> (End, End) {
    (
        End {
            chrom: c.wall_chrom.clone(),
            pos: c.wall_pos0 + 1,
            retained: if c.gene_left() {
                Retained::Left
            } else {
                Retained::Right
            },
            gene: Some(gene.to_string()),
        },
        End {
            chrom: c.p_chrom.clone(),
            pos: c.p_pos,
            retained: if c.p_strand == '+' {
                Retained::Right
            } else {
                Retained::Left
            },
            gene: Some(partner.to_string()),
        },
    )
}

/// `##INFO` declarations: (ID, Number, Type, Description). Guarded against
/// docs/OUTPUTS.md by `tests/outputs_doc.rs`.
pub(crate) const INFO_FIELDS: &[(&str, &str, &str, &str)] = &[
    ("SVTYPE", "1", "String", "Type of structural variant; always BND"),
    ("MATEID", "1", "String", "ID of the mate breakend"),
    ("EVENT", "1", "String", "ID of the call this breakend belongs to; groups the records of one junction (2; 1 for the single breakend of a rejected junction with one wall), bridged fusion (4) or lone breakend (2)"),
    ("KS_TYPE", "1", "String", "junction (direct gene-gene junction), bridge_arm (one arm of an insertion-bridged fusion: two observed breakends, the segment between their placements inferred from the reference, see ##kintsugi_bridged), breakend (lone placed breakend) or named_breakend (a one-gene breakend whose partner is named from its genome-unique tail)"),
    ("KS_GENES", "1", "String", "GENE_A::GENE_B of the call in CANONICAL (ascending gene-index) order — an identity key, not an orientation claim; the junction's transcriptional sense order is KS_CHAIN, and the bracket forms carry the orientation"),
    ("KS_GENE", "1", "String", "The gene at this record's POS: the panel gene, or on a junction record an end the contig anatomy attributes to another annotated gene, that host gene (--gene-annotation; VF/AF are . there); . on a foreign end"),
    ("KS_ISOFORM", "1", "Integer", "Ordinal of this junction among the pair's junctions (0 = dominant)"),
    ("KS_N_ISOFORMS", "1", "Integer", "How many junctions the pair produced"),
    ("KS_NSPAN", "1", "Integer", "Independent molecules spanning this junction: the representative contig's duplicate- and UMI-collapsed count plus second-pass recruits, the count the support floor judged; an arm's molecule count on a bridge; the carrying molecules of a named breakend"),
    ("KS_NSPAN_RAW", "1", "Integer", "Junction records: spanning fragment names over the junction's merged contigs, before duplicate or UMI collapsing (disclosed; the --min-junction-spanning-molecules gate reads independent molecules, KS_NSPAN)"),
    ("KS_SUPPORT", "1", "Integer", "The pair's supporting fragments (read pairs whose k-mers name both genes)"),
    ("KS_PANEL_UNIQUE", ".", "String", "Junction records: the panel gene(s) of this junction identified by panel-unique k-mers only (kept in the index by --panel-unique-genes: in no other panel gene, more than one copy in the genome). The gene is certain; its locus is not: the wall is written at the annotated copy's coordinate, and the bases could be any copy. Absent when every arm carries a genome-unique k-mer"),
    ("KS_ANATOMY", "1", "String", "simple (two placed segments and no complexity reason), complex (one or more complexity reasons, listed in KS_ANATOMY_REASONS), reciprocal (an A::B::A contig no fragment links across, from a library whose fragments could have: a junction and its reciprocal, not one molecule) or undetermined (no fragment links it, but the library's fragments are too short to span its inner piece: one molecule or two junctions) — the contig anatomy verdict"),
    ("KS_ANATOMY_REASONS", ".", "String", "The anatomy's complexity reasons, comma-separated. On a complex record they are why it is complex; a reciprocal or undetermined record carries the reasons its linking check read (segments:3 and the linking evidence) beside its own verdict: insertion:<n>bp (an interior contig stretch of at least 10 bases no segment places), unplaced_end:<n>bp (a contig end of at least 25 bases no segment places), inversion (consecutive segments on one chromosome read in opposite directions, unless both read in their own genes' sense), antisense:<gene> (a segment read antisense to its gene while others read sense), segments:<n> (more than two segments), off_transcript:<gene>:<kb> (a segment at least 10 kb outside its gene's transcript), single_gene:<gene> (both segments in one gene); and on an A::B::A' contig the linking check's evidence, linking_fragments:<n> with junction_fragments:<n> (fragments crossing either junction), linking_needs:<bp> and library_fragment:<bp|NA> when it is 0. Absent when there is none"),
    ("KS_CHAIN", ".", "String", "The contig's segments in transcriptional sense order, e.g. GENE1(120bp)::GENE2; on a reciprocal anatomy, this BND pair's own junction"),
    ("KS_CONTIG", "1", "String", "The representative junction contig sequence"),
    ("KS_VAF", "1", "Float", "Combined junction allele fraction of this junction, at its own breakpoints (raw; not noise-corrected)"),
    ("KS_VAF_CI", "2", "Float", "Its 95% interval, lo,hi"),
    ("KS_SPAN_OWN", "1", "Integer", "Rejected junction records: fragments (read names) spanning the representative contig's junction, copies not collapsed, the contig's own measured population (. when unmeasured, which is nojunction)"),
    ("KS_MM_RATE", "1", "Float", "Rejected junction records: read-vs-contig mismatch rate of the representative contig, what --max-contig-mm-rate reads (. when no read placed)"),
    ("KS_DUP_RATIO", "1", "Float", "Rejected junction records: fraction of the representative contig's spanning molecules that collapsed under duplicate grouping, what --max-contig-dup-ratio reads (. when unmeasured)"),
    ("KS_ARM_RUN", "1", "Integer", "Rejected junction records: the weaker arm's longest run of consecutive k-mers, each arm at the better of its indexed and reference-window runs, what --min-arm-kmer-run reads (. when unmeasured)"),
    ("KS_STARTS", "1", "Integer", "Rejected junction records: distinct start positions among the spanning molecules, recruits excluded, what --min-distinct-starts reads (. when unmeasured)"),
    ("KS_ONE_LOCUS", "1", "String", "Rejected junction records: yes when the contig is one locus, not a junction (what nobreakpoint reads; the contigs FASTA's one_locus): a gene's reference spells it from its run to the contig's end, or, read against both genes' references, explains it across the junction at least as well as the junction does; no when the junction explains it strictly better and neither gene's reference runs to the end; . when it cannot be read"),
    ("KS_COHERENT", "1", "Integer", "Rejected junction records: fragments with a clean A-block then B-block k-mer layout, what --min-coherent-fragments reads (. when unmeasured)"),
    ("KS_RECRUITS", "1", "Integer", "Rejected junction records: second-pass recruited molecules, counted into KS_NSPAN (. when unmeasured)"),
    ("KS_RESCUE_WOULD_PASS", "0", "Flag", "wall_na junction record: the weaker arm cleared --min-arm-kmer-run only through the reference-window rescue (the junction TSV's rescue_would_pass): a junction v0.1.26 passed, listed for review, never a call"),
    ("KS_BRIDGE_SPAN", "1", "Integer", "Signed length in bases of the reference segment between the two arm placements of a bridged fusion: 0 when the arms abut, negative when their boundaries cross by that many bases; the segment is inferred from the reference, not read-spanned (##kintsugi_bridged)"),
    ("KS_PLACEMENT", "1", "String", "How the foreign end was placed: kmer (its own foreign consensus) or partner-seq (its straddle in the partner's window)"),
    ("KS_UNTEMPLATED", "1", "Integer", "Bridge arm or lone breakend placed by kmer: bases between the gene wall and the foreign end that the foreign locus does not spell (the breakends TSV's untemplated_len); absent when not measured"),
    ("KS_NAME_MARGIN", "1", "Integer", "Named breakend: the genome-wide edit margin its tail holds (2, or 3 meaning at least 3)"),
    ("KS_NAME_THIN", "0", "Flag", "Named breakend: the name holds at margin 2 but not at 3"),
    ("KS_NAME_LEN", "1", "Integer", "Named breakend: bases of its tail that match the partner locus exactly"),
    ("KS_NAME_OFF_TX", "1", "Integer", "Named breakend: the partner's first base lies this many bases outside the named partner gene's annotated transcript span (no annotated body holds it, so the partner was named by its body padded by 1 kb); absent when inside"),
    ("CIPOS", "2", "Integer", "Junction and named breakend: the interval of equally likely positions of this end, as offsets from POS (exact microhomology at the junction: either reference explains those bases; POS gives them to one side. A junction whose walls cross: the stretch of contig bases neither reference spells, into which this end may extend. A junction boundary also covers each position an indel reading the wall walk supports within a factor of 100 puts this end at, and the stretch such a reading of the other end leaves to neither reference). Named breakend: the contiguous run of equally likely walls next to POS; an equally likely wall separated from it by a less likely one is not covered. Bridge arm or lone breakend, foreign end: the break may lie up to this many bases further along the segment, where the molecules agreed on no base and none voted the reference's); absent when the position is exact"),
    ("HOMLEN", ".", "Integer", "Junction: length of the exact microhomology at this boundary (contig bases both sides' references spell: both walls at the junction's own boundary, both segments elsewhere); absent when there is none"),
    ("HOMSEQ", ".", "String", "Junction: the microhomology's bases, on the forward strand at this record's POS"),
    ("KS_PLACEMENT_AMBIGUOUS", "0", "Flag", "Junction: the contig anatomy segment at this end matches several places in its gene's window equally well (a repeat) and neither the junction's walls nor the gene's transcript tell them apart; its coordinates are one copy, kept by coordinate (anatomy_detail: placement_ambiguous)"),
    ("KS_NAME_UNTEMPLATED", "1", "Integer", "Named breakend: untemplated bases between the gene wall and the partner's first base (explained by neither reference)"),
    ("KS_NAME_FUSION", "1", "String", "Named breakend: the fusion in 5'::3' order, from the gene wall's side, the tail's strand at the partner locus and both genes' transcription strands; absent when KS_NAME_ORDER is not 5to3"),
    ("KS_NAME_ORDER", "1", "String", "Named breakend: 5to3 when KS_NAME_FUSION gives the 5'->3' order, else why it is undetermined: antisense (no strand reads both genes sense) or strand_unknown"),
    ("KS_NAME_JUNCTION", "1", "String", "Named breakend: the EVENT (J<n>) of the pair junction this named breakend IS (the same DNA junction: each gene's wall within 2 bp on the same side, the partner's within 2 bp plus its microhomology); both events describe one junction and must not be counted as two fusions. Absent when it is no junction a call is written through (a PASS or junction_span record)"),
    ("KS_NAME_CONFLICT", "0", "Flag", "Named breakend: it IS one of the pair path's passing junctions and KS_NAME_FUSION names a different 5' partner from the one that junction's own contig reads (the calls TSV's orientation_conflict); the call keeps the pair path's order"),
];

/// A named record's link to the pair junction it is: `KS_NAME_JUNCTION` when that junction is a
/// `J<n>` event of this VCF, and `KS_NAME_CONFLICT` when the call row says the two read its 5'
/// partner differently. Read off the call row carrying named call `id`, never re-derived.
fn named_link(
    id: &str,
    call_rows: &[super::CallRow],
    junction_event: &HashMap<((u32, u32), usize), String>,
) -> Vec<(&'static str, String)> {
    let Some(row) = call_rows
        .iter()
        .find(|r| r.named.as_ref().is_some_and(|n| n.id == id))
    else {
        return Vec::new();
    };
    let mut out = Vec::new();
    if let Some(ev) = row
        .named_junction
        .and_then(|ji| junction_event.get(&(row.pair_key, ji)))
    {
        out.push(("KS_NAME_JUNCTION", ev.clone()));
    }
    if row.orientation_conflict == Some(true) {
        out.push(("KS_NAME_CONFLICT", String::new()));
    }
    out
}

/// `##FORMAT` declarations, same shape.
pub(crate) const FORMAT_FIELDS: &[(&str, &str, &str, &str)] = &[
    (
        "VF",
        "R",
        "Integer",
        "Fragments supporting the ref and alt alleles at this breakend's side, in that order",
    ),
    (
        "AF",
        "A",
        "Float",
        "Allele fraction at this breakend's side",
    ),
    (
        "MOL",
        "1",
        "Integer",
        "Independent molecules spanning the junction (KS_NSPAN)",
    ),
];

/// The `INFO` keys that carry VAF: written, and declared, only when VAF is requested
/// (`VcfInputs::with_vaf`).
pub(crate) const VAF_INFO_IDS: &[&str] = &["KS_VAF", "KS_VAF_CI"];
/// The `FORMAT` keys that carry VAF, likewise.
pub(crate) const VAF_FORMAT_IDS: &[&str] = &["VF", "AF"];

/// Which records the VCF holds. Every record is built once; the file keeps the records of its
/// scope, so a call's record is the same bytes in either scope.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum VcfScope {
    /// `--vcf-pass-only`: the calls. Every PASS record (junctions written from their anatomy,
    /// bridged fusions, named breakends) and a PASS
    /// call's `junction_span` representative. No rejected candidate.
    Calls,
    /// The calls' records, byte for byte, plus every rejected candidate that has a coordinate,
    /// each with its verdict in `FILTER` and the measurements that verdict read.
    Judged,
}

/// The scope `--vcf-output` writes unless `--vcf-pass-only` is given: the one place the default
/// file's contents are decided.
pub(crate) const DEFAULT_VCF_SCOPE: VcfScope = VcfScope::Judged;

/// The scope a run writes: `--vcf-pass-only` selects [`VcfScope::Calls`], otherwise
/// [`DEFAULT_VCF_SCOPE`].
pub(crate) fn vcf_scope(pass_only: bool) -> VcfScope {
    if pass_only {
        VcfScope::Calls
    } else {
        DEFAULT_VCF_SCOPE
    }
}

/// The `##kintsugi_vcf_scope` header line of a [`VcfScope::Judged`] file: what is and is not a
/// record, so a file read alone cannot be mistaken for the calls or for every candidate the run
/// saw.
pub(crate) const VCF_SCOPE_JUDGED: &str = "Only FILTER=PASS records are calls and reportable. \
    Every other record is a candidate the caller judged, with its reason in FILTER. Select \
    FILTER=PASS (bcftools view -f PASS), as for other callers' VCFs; --vcf-pass-only writes \
    those records alone. A PASS call none of whose junctions passes the spanning gate is written \
    as FILTER=junction_span, so a PASS-only filter drops it; the calls parquet/TSV lists it. \
    Candidates with no junction coordinate - gene pairs with no assembled \
    junction, junctions whose contig neither decomposed nor has both walls, bridge proposals that \
    did not chain, lone breakends (unless --vcf-breakends, which writes the PASS ones as FILTER=lone_breakend), named-breakend \
    tails that were not placed - are not written; the calls parquet/TSV is the complete record. \
    Of those junctions, a judged junction with one wall is written from it as a single breakend \
    (ALT t. or .t, no MATEID; the partner's position unresolved), its own reason in FILTER. \
    A PASS call has no call record here when no junction it is written through decomposed \
    against the reference (its junctions that pass the spanning gate; for a call none of whose \
    junctions passes it, each junction eligible to represent it, tried strongest first, the \
    first that decomposes representing it). Each such junction with both walls is written from them as a judged candidate with its reason in FILTER (undecomposed for one \
    that passes the spanning gate, junction_span for the representative of a call none of whose \
    junctions passes it); one whose contig neither decomposed nor has both walls is not written \
    (its own verdict passed, so it has no wall: one wall fails wall_na). \
    The call's other junctions are written as any judged candidate is (junction_spanning for one \
    that clears its contig verdict but not the spanning gate). The run's qc.json counts these \
    calls (n_pass_calls_without_vcf_record, written when not 0) and its log warns";

/// The `##kintsugi_vcf_scope` header line of a [`VcfScope::Calls`] file (`--vcf-pass-only`).
pub(crate) const VCF_SCOPE_CALLS: &str = "Only FILTER=PASS records are calls and reportable. \
    Written with --vcf-pass-only: the PASS records, plus a PASS call none of whose junctions \
    passes the spanning gate, written through its representative junction \
    (FILTER=junction_span), which a PASS-only filter drops; the calls parquet/TSV lists it. No \
    other judged candidate is written (without --vcf-pass-only each is, with its reason in \
    FILTER); the calls parquet/TSV is the complete record. A PASS call has no record here when \
    no junction it is written through decomposed against the reference (its junctions that pass \
    the spanning gate; for a call none of whose junctions passes it, each junction eligible to \
    represent it, tried strongest first, the first that decomposes representing it). Without --vcf-pass-only each such junction with both walls is written from them as a \
    judged candidate (FILTER=undecomposed, or junction_span for the representative of a call none \
    of whose junctions passes the spanning gate); one whose contig neither decomposed nor has \
    both walls is never written (its own verdict passed, so it has no wall: one wall fails \
    wall_na). The run's qc.json counts these calls \
    (n_pass_calls_without_vcf_record, written when not 0) and its log warns";

/// The measurement keys a rejected junction record carries (`ContigMetrics::for_contig`, the
/// verdict's own construction), and the verdict's `rescue_would_pass` disclosure a `wall_na`
/// record carries. Declared only in a [`VcfScope::Judged`] file, the only one that can carry them.
pub(crate) const MEASUREMENT_INFO_IDS: &[&str] = &[
    "KS_SPAN_OWN",
    "KS_MM_RATE",
    "KS_DUP_RATIO",
    "KS_ARM_RUN",
    "KS_STARTS",
    "KS_ONE_LOCUS",
    "KS_COHERENT",
    "KS_RECRUITS",
    "KS_RESCUE_WOULD_PASS",
];

/// The `FILTER` values a [`VcfScope::Calls`] file can hold besides `PASS`: a PASS call written
/// through a junction that failed the spanning gate. It declares only these (when they can fire).
pub(crate) const CALL_FILTER_IDS: &[&str] = &["junction_span"];

/// The `##kintsugi_bridged` header line: what a bridged record (`KS_TYPE=bridge_arm`) asserts and
/// what it infers, for a reader who has only this file. Written when the breakend pass ran,
/// quoting the `--bridge-max-span` it ran under and the facing test's overlap allowance
/// (`breakends::BRACKET_TOLERANCE`).
pub(crate) fn bridged_statement(bridge_max_span: i64) -> String {
    format!(
        "A bridged call (KS_TYPE=bridge_arm) asserts two read-supported single-gene \
         breakends of different genes whose foreign tails place on one chromosome within \
         --bridge-max-span {bridge_max_span} bases of each other, facing (each tail runs into the \
         interval between the two placements, which may overlap by at most {tol} bases), plus a \
         reference-based inference that one derivative carries the reference segment between \
         the two placements: no read spans that segment, the two arms were not observed on one \
         molecule and 5'/3' order is not determined (KS_BRIDGE_SPAN is that segment's length in bases, \
         signed: 0 when the arms abut, negative when they cross)",
        tol = super::breakends::BRACKET_TOLERANCE
    )
}

/// `FILTER` vocabulary: every value other than `PASS` the writer can put in `FILTER`, with what
/// it means. First the contig verdict's reasons in the order it checks them (`contig_verdict`,
/// the junction TSV's `junction_filter`), then the three a junction that cleared it can still
/// carry, then the named-breakend TSV's `verdict`s for a placed tail that was not named, then
/// `lone_breakend` (`--vcf-breakends`). Guarded
/// against docs/OUTPUTS.md's FILTER table, meanings included, by `tests/outputs_doc.rs`.
///
/// A file declares the ones that can fire in ITS run, the `Description` this meaning with the
/// threshold in force ([`filter_description`]), plus any it wrote that the parameters did not
/// predict: a gate switched off is not declared, and no value outside this list is written.
pub(crate) const FILTER_IDS: &[(&str, &str)] = &[
    ("nojunction", "the representative contig has no measured spanning population (KS_SPAN_OWN is .), so there is no junction for the contig filter to judge"),
    ("shortarm", "the weaker arm's longest run of consecutive k-mers, indexed or reference-confirmed (KS_ARM_RUN), is under --min-arm-kmer-run"),
    ("nobreakpoint", "one locus, not a junction (KS_ONE_LOCUS is yes; the contigs FASTA's one_locus): a gene's reference spells the contig from its run to the contig's end, or, read against both genes' references, explains it across the junction at least as well as the junction does, where at a real junction both genes' references stop (--require-breakpoint)"),
    ("lowfrag", "fewer independent molecules span the junction (KS_NSPAN) than --min-contig-molecules"),
    ("mismatch", "the read-vs-contig mismatch rate (KS_MM_RATE) is above --max-contig-mm-rate"),
    ("highdup", "the duplicate ratio (KS_DUP_RATIO) is above --max-contig-dup-ratio"),
    ("samestart", "fewer distinct start positions among the spanning molecules (KS_STARTS) than --min-distinct-starts"),
    ("lowcoherence", "fewer coherent A->B fragments (KS_COHERENT) than --min-coherent-fragments"),
    ("wall_na", "the contig cleared every other gate, but its own sequence does not place both walls (the junction TSV's breakpoint_a or breakpoint_b is NA): a gene's run is not placed by genome-unique k-mers (the shortarm rescue's reference-window placement is never read for a wall), or its reference stops within a few bases of the contig's end with too few bases past it for a wall"),
    ("junction_span", "the call passed, but none of its junctions passes the junction gate (its own verdict PASS and at least --min-junction-spanning-molecules independent molecules on its representative contig, KS_NSPAN, second-pass recruits included; possible only when that floor is set above --min-contig-molecules): the call's representative junction, written so the call is not missing from the VCF"),
    ("junction_spanning", "the junction clears the contig verdict, but its representative contig has fewer independent molecules (KS_NSPAN) than --min-junction-spanning-molecules (possible only when that floor is set above --min-contig-molecules; at the defaults, both 3, every junction whose own verdict is PASS clears the gate): the junction TSV's junction_filter is PASS and junction_pass false"),
    ("undecomposed", "the junction clears every gate, but its contig did not decompose against the reference, and a call record is written from its anatomy: this one is placed from its walls, the junction TSV's breakpoint_a/breakpoint_b (no KS_ANATOMY)"),
    ("short", "named-breakend tail: it matches the partner locus exactly (KS_NAME_LEN) for fewer bases than naming requires"),
    ("lowsupport", "named-breakend tail: fewer independent molecules carry it (KS_NSPAN) than --breakend-name-min-molecules"),
    ("cert-fail", "named-breakend tail: it is not certified unique genome-wide at --breakend-name-margin (another nuclear primary-contig locus is fewer than that many edits from it, or its seeds occur too often to verify; a tail too short for the margin is short)"),
    ("lone_breakend", "lone breakend (--vcf-breakends): placed, at or above --breakend-min-molecules independent molecules, with a consensus wall, not local, not inside a panel gene and not capped, but chained to no partner; a structural verdict, not a call: normal samples carry such breakends too"),
];

/// A `FILTER_IDS` meaning as a `##FILTER` `Description`: capitalised.
fn filter_description_bare(meaning: &str) -> String {
    meaning
        .chars()
        .take(1)
        .flat_map(char::to_uppercase)
        .chain(meaning.chars().skip(1))
        .collect()
}

/// The `##FILTER` `Description` of `id` (its `FILTER_IDS` meaning) for THIS run: the meaning,
/// capitalised, then the threshold in force (`; in force: --min-contig-molecules 3`), read from
/// the resolved parameters the verdict read, never restated. `None` when the run's parameters
/// switch the gate off or leave it unable to fire (a duplicate-ratio ceiling at or above 1; the
/// spanning gate at or below the support floor). A reason with no threshold (`nojunction`,
/// `undecomposed`, `wall_na`) is always declared.
fn filter_description<HS: std::hash::BuildHasher + Sync>(
    id: &str,
    meaning: &str,
    inp: &VcfInputs<'_, HS>,
) -> Option<String> {
    let p = inp.contig_params;
    let n = inp.min_junction_spanning_molecules;
    let named = inp.named.is_some();
    let in_force: Option<String> = match id {
        // `wall_na` has no threshold and no switch: it can fire wherever walls are read.
        "nojunction" | "undecomposed" | "wall_na" => None,
        "shortarm" if p.min_arm_run > 0 => Some(format!("--min-arm-kmer-run {}", p.min_arm_run)),
        "nobreakpoint" if p.require_breakpoint => Some("--require-breakpoint true".to_string()),
        "lowfrag" if p.min_fragments > 0 => {
            Some(format!("--min-contig-molecules {}", p.min_fragments))
        }
        "mismatch" => Some(format!("--max-contig-mm-rate {}", p.max_mm_rate?)),
        // A duplicate ratio is the fraction of molecules that collapsed, below 1 by
        // construction, so a ceiling at or above 1 cannot fire.
        "highdup" => Some(format!(
            "--max-contig-dup-ratio {}",
            p.max_dup_ratio.filter(|&m| m < 1.0)?
        )),
        "samestart" if p.min_distinct_starts > 0 => {
            Some(format!("--min-distinct-starts {}", p.min_distinct_starts))
        }
        "lowcoherence" if p.min_coherent > 0 => {
            Some(format!("--min-coherent-fragments {}", p.min_coherent))
        }
        // The gate reads the independent molecules the support floor reads (audit 7 C7-004), so
        // a junction whose verdict passed already has --min-contig-molecules of them: the gate
        // can fail it only when set above that floor (docs audit send-back 3; with the floor
        // off, at any value above 0).
        "junction_span" | "junction_spanning" if n > p.min_fragments => {
            Some(format!("--min-junction-spanning-molecules {n}"))
        }
        "short" if named => Some(format!(
            "{} bases",
            super::named::ell_min(inp.name_margin as usize)
        )),
        "lowsupport" if named && inp.name_min_molecules > 0 => Some(format!(
            "--breakend-name-min-molecules {}",
            inp.name_min_molecules
        )),
        "cert-fail" if named => Some(format!("--breakend-name-margin {}", inp.name_margin)),
        // Written only under --vcf-breakends; its floor is the breakend route's, stated in the
        // meaning.
        "lone_breakend" if inp.include_lone_breakends => None,
        _ => return None,
    };
    let mut d = filter_description_bare(meaning);
    if let Some(f) = in_force {
        d.push_str("; in force: ");
        d.push_str(&f);
    }
    Some(d)
}

/// Everything the writer reads. Borrowed from the run; nothing is recomputed.
/// Which VAF side a breakend reads: `Some(true)` for `pair_key.0`'s gene, `Some(false)` for
/// `pair_key.1`'s, `None` for a segment named for neither (a host gene from the annotation).
/// Keyed on the PAIR KEY because `CallVaf`'s sides are; the record's `gene_a`/`gene_b` labels
/// are swapped by the 5'->3' reorientation and must not be used here.
fn vaf_side(end_gene: Option<&str>, pk: (u32, u32), gene_names: &[String]) -> Option<bool> {
    match end_gene {
        Some(g) if g == gene_names[pk.0 as usize] => Some(true),
        Some(g) if g == gene_names[pk.1 as usize] => Some(false),
        _ => None,
    }
}

pub(crate) struct VcfInputs<'a, HS = std::collections::hash_map::RandomState> {
    pub sample_id: &'a str,
    pub reference: &'a Path,
    pub provenance: &'a [(String, String)],
    pub records: &'a [FusionRecord],
    pub junctions: &'a HashMap<(u32, u32), Vec<JunctionCall>>,
    pub verdicts: &'a HashMap<(u32, u32), Vec<JunctionVerdict>>,
    /// Each pair's representative junction (`assemble::representative_junction`, chosen once
    /// with the call card, the breakpoints TSV and the VAF anchor; for a gate-failed call whose
    /// representative does not decompose, the next eligible junction that does, critic X-1): the
    /// junction a PASS call none
    /// of whose junctions clears the spanning gate is written through (`junction_span`).
    pub representatives: &'a HashMap<(u32, u32), usize>,
    pub min_junction_spanning_molecules: u32,
    /// The contig filter's resolved thresholds: the `##FILTER` descriptions state them.
    pub contig_params: &'a ContigFilterParams,
    /// Each contig's read-vs-contig agreement: the mismatch rate the verdict read, which a
    /// rejected junction record reports.
    pub contig_mm: &'a HashMap<(u32, u32), Vec<crate::fusion_report::AlignStats>>,
    /// `--reference` contig anatomy per PASSing junction, keyed (pair_key, junction index).
    /// A rejected junction has none: it is placed from its walls ([`wall_boundary`]).
    pub anatomy: &'a HashMap<((u32, u32), usize), Anatomy>,
    pub contigs: &'a HashMap<(u32, u32), Vec<FusionContig>>,
    /// Every VAF the pass measured (empty when it did not run): each junction's records carry
    /// their own junction's (`Vafs::at_junction`; audit 6 C6-023).
    pub vafs: &'a super::vaf::Vafs,
    /// Whether VAF was requested (`--fusion-vaf-output`). Research-only: without it the VCF
    /// carries no VAF field ([`VAF_INFO_IDS`], [`VAF_FORMAT_IDS`]) and no definition of one.
    pub with_vaf: bool,
    pub breakends: Option<&'a BreakendReport>,
    pub include_lone_breakends: bool,
    pub index: &'a FusionIndex<HS>,
    /// Named breakends (`--breakend-names`), when that path ran.
    pub named: Option<&'a super::named::NameReport>,
    /// `--breakend-name-min-molecules` and `--breakend-name-margin`, for the `##FILTER`
    /// descriptions of a named-breakend tail's rejection reasons.
    pub name_min_molecules: usize,
    pub name_margin: u8,
    /// Every contig's claimed evidence (the verdict's own measurement), for the independent
    /// molecule count a junction record reports.
    pub contig_ev: &'a HashMap<(u32, u32), Vec<super::measure::ContigEvidence>>,
    /// Each contig's reading: the frame `KS_CONTIG` is written in (audit 7 C7-062).
    pub geometry: &'a super::contig_geometry::Geometry,
    /// The call rows: which pair junction each named call is (`CallRow::named_junction`) and
    /// whether it conflicts with it (`orientation_conflict`), decided once for the calls TSV and
    /// read here, so the VCF cannot drift from it.
    pub call_rows: &'a [super::CallRow],
}

/// Where a junction's records sit: one BND pair per boundary, or, for a rejected junction with
/// one wall, one single breakend at it ([`known_wall_end`]: its pair-key side and end).
enum Placed {
    Boundaries(Vec<JunctionBoundary>),
    Single(usize, End),
}

struct Rec {
    chrom: String,
    pos: i64,
    id: String,
    ref_base: char,
    alt: String,
    /// `PASS`, or the one reason the record's TSV row reports (`FILTER_IDS`); both records of a
    /// pair carry the same.
    filter: String,
    /// A call's record ([`VcfScope::Calls`]): written in every file, the same bytes in each.
    call: bool,
    info: Vec<(&'static str, String)>,
    sample: Vec<String>,
}

fn f4(x: f64) -> String {
    if x.is_finite() {
        format!("{x:.4}")
    } else {
        ".".into()
    }
}

/// A rate compared against a ceiling that may be set as low as 0: six places, so a rate just
/// above a strict ceiling does not print as the ceiling itself; `.` when not measured.
fn f6(x: Option<f64>) -> String {
    match x {
        Some(x) if x.is_finite() => format!("{x:.6}"),
        _ => ".".into(),
    }
}

/// `.` for a measurement that was not taken, which is not the same as zero.
fn opt<T: ToString>(x: Option<T>) -> String {
    x.map(|v| v.to_string()).unwrap_or_else(|| ".".into())
}

/// The `J<n>` event of every pair junction a call is written through, keyed (pair key, junction
/// index): the junctions of a PASS call past the junction gate, or the representative
/// (`representatives`, the junction the call's other views name) of a PASS call none of whose
/// junctions passes it, that have a decomposed
/// anatomy with at least one boundary. These are the VCF's call records (`--vcf-pass-only`
/// writes exactly them), the junctions a named record's `KS_NAME_JUNCTION` may link, and the
/// ones the report's call card labels (audit 6 C6-023).
///
/// `n` is the junction's 1-based data row in `--fusion-junction-calls` (records in order, each
/// record's junctions in order: that TSV's own loop), counted over EVERY junction whether it is
/// a call or not (audit 6 C6-026), exactly as [`build_vcf`] numbers its junction records, so the
/// card, the VCF and the TSV cannot disagree; it needs no VCF to be written.
pub(crate) fn junction_events(
    records: &[FusionRecord],
    junctions: &HashMap<(u32, u32), Vec<JunctionCall>>,
    verdicts: &HashMap<(u32, u32), Vec<JunctionVerdict>>,
    representatives: &HashMap<(u32, u32), usize>,
    min_junction_spanning_molecules: u32,
    anatomy: &HashMap<((u32, u32), usize), Anatomy>,
    contigs: &HashMap<(u32, u32), Vec<FusionContig>>,
) -> HashMap<((u32, u32), usize), String> {
    let mut out = HashMap::new();
    let mut n = 0usize;
    for r in records {
        let pk = r.pair_key;
        let Some(calls) = junctions.get(&pk) else {
            continue;
        };
        let own = super::own_verdicts(verdicts.get(&pk), calls.len());
        let flagged = gate_failed(r.is_pass(), calls, &own, min_junction_spanning_molecules)
            .then(|| representatives.get(&pk).copied())
            .flatten();
        for (ji, c) in calls.iter().enumerate() {
            n += 1;
            let written = r.is_pass()
                && (flagged == Some(ji)
                    || junction_passes(own[ji], c.n_independent, min_junction_spanning_molecules));
            if !written {
                continue;
            }
            let Some(a) = anatomy.get(&(pk, ji)) else {
                continue;
            };
            let contig = contigs.get(&pk).and_then(|v| v.get(c.contig_idx));
            if junction_boundaries(
                a,
                contig.map(|ct| ct.seq.as_slice()),
                c.contig_walls(pk).as_ref(),
            )
            .is_empty()
            {
                continue;
            }
            out.insert((pk, ji), format!("J{n}"));
        }
    }
    out
}

/// How many pair-path PASS calls the VCF writes no call record for (critic X1 of the audit 6
/// review): a PASS call none of whose junctions [`junction_events`] names, because no junction
/// it is written through (its junctions that pass the spanning gate; for a gate-failed call, each
/// junction eligible to represent it, which phase 2 tries strongest first and the first that
/// decomposes represents, critic X-1) decomposed against the reference into an anatomy boundary. Such a call
/// is PASS in the calls parquet/TSV and absent from the VCF's PASS set: in a `Judged` VCF those
/// junctions appear at most as non-call records from their walls (`undecomposed`, or
/// `junction_span` for a gate-failed call's representative), else not at all. qc.json carries
/// the count (`n_pass_calls_without_vcf_record`, when not 0) and the
/// run warns on it, whether or not a VCF is written: `junction_events` needs none.
pub(crate) fn pass_calls_without_vcf_record(
    records: &[FusionRecord],
    events: &HashMap<((u32, u32), usize), String>,
) -> usize {
    let written: std::collections::HashSet<(u32, u32)> = events.keys().map(|(pk, _)| *pk).collect();
    records
        .iter()
        .filter(|r| r.is_pass() && !written.contains(&r.pair_key))
        .count()
}

/// Every VCF record of the run, built once ([`build_vcf`]): written by [`write_built`], and read
/// for the run record's breakpoints by [`VcfBuild::pass_call_ends`], so the record's positions are
/// the VCF's own whether or not a VCF file is written.
pub(crate) struct VcfBuild {
    recs: Vec<Rec>,
    contigs: Vec<(String, usize)>,
    n_readings_cipos: usize,
    stats: [usize; 10],
}

/// One end of a PASS call record, as the VCF writes it: the record's `EVENT`, `KS_TYPE`,
/// `KS_GENES`, `CHROM`, `POS` (1-based), `CIPOS` (offsets from `POS`, absent when the position is
/// exact) and `KS_GENE`.
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub(crate) struct CallEnd {
    pub(crate) id: String,
    pub(crate) event: String,
    #[serde(rename = "type")]
    pub(crate) kind: String,
    #[serde(skip)]
    pub(crate) genes: String,
    pub(crate) chrom: String,
    pub(crate) pos: i64,
    pub(crate) cipos: Option<[i64; 2]>,
    pub(crate) gene: Option<String>,
}

impl VcfBuild {
    /// Every end of every PASS call record (a call record, [`VcfScope::Calls`], whose `FILTER` is
    /// `PASS`), in the VCF's order.
    pub(crate) fn pass_call_ends(&self) -> Vec<CallEnd> {
        let info = |r: &Rec, k: &str| r.info.iter().find(|(x, _)| *x == k).map(|(_, v)| v.clone());
        self.recs
            .iter()
            .filter(|r| r.call && r.filter == "PASS")
            .map(|r| CallEnd {
                id: r.id.clone(),
                event: info(r, "EVENT").unwrap_or_default(),
                kind: info(r, "KS_TYPE").unwrap_or_default(),
                genes: info(r, "KS_GENES").unwrap_or_default(),
                chrom: r.chrom.clone(),
                pos: r.pos,
                cipos: info(r, "CIPOS").and_then(|c| {
                    let (lo, hi) = c.split_once(',')?;
                    Some([lo.parse().ok()?, hi.parse().ok()?])
                }),
                gene: info(r, "KS_GENE").filter(|g| g != "."),
            })
            .collect()
    }
}

/// Every VCF record of the run, built before any is written: [`write_built`] keeps the records of a
/// scope ([`VcfScope`]). Records are sorted by the reference's contig order, then `POS`, then `ID`,
/// so the file is valid without a sort step.
pub(crate) fn build_vcf<HS: std::hash::BuildHasher + Sync>(
    inp: &VcfInputs<'_, HS>,
) -> Result<VcfBuild> {
    let mut fasta = IndexedFasta::open(inp.reference)
        .with_context(|| format!("--vcf-output: opening {}", inp.reference.display()))?;
    let contigs = fasta.contigs();
    let rank: HashMap<&str, usize> = contigs
        .iter()
        .enumerate()
        .map(|(i, (n, _))| (n.as_str(), i))
        .collect();

    let mut recs: Vec<Rec> = Vec::new();
    // (pair key, junction index) -> its `J<n>` event, for the named records that are the same
    // junction (`KS_NAME_JUNCTION`). Only the junctions a call is written through (PASS, and a
    // PASS call's `junction_span` representative), as before the rejected junctions were
    // written: a named call names the call it repeats, and its PASS records do not change
    // because a rejected junction now sits beside them.
    let mut junction_event: HashMap<((u32, u32), usize), String> = HashMap::new();
    let contig_len: HashMap<&str, usize> = contigs.iter().map(|(n, l)| (n.as_str(), *l)).collect();
    // The call junctions and their events, as the report's call card labels them: the loop
    // below decides the same set and numbering, and must agree.
    let events = junction_events(
        inp.records,
        inp.junctions,
        inp.verdicts,
        inp.representatives,
        inp.min_junction_spanning_molecules,
        inp.anatomy,
        inp.contigs,
    );
    let mut n_junctions = 0usize;
    let mut n_junctions_pass = 0usize;
    let mut n_from_walls = 0usize;
    // Junction boundaries whose `CIPOS` the walls' indel readings widened (the run's `indel
    // readings` log line).
    let mut n_readings_cipos = 0usize;
    let mut n_unplaced = 0usize;
    let mut n_single = 0usize;
    let mut n_gate_flagged = 0usize;
    let mut n_bridges = 0usize;
    let mut n_lone = 0usize;

    // The reference base at an end, which every record's `REF` is; the end's sequence must be
    // one of the reference's.
    let ref_base_at = |fasta: &mut IndexedFasta, x: &End| -> Result<char> {
        if !rank.contains_key(x.chrom.as_str()) {
            bail!(
                "--vcf-output: {} is not a sequence of {} — the reference must be the one the calls were made on",
                x.chrom,
                inp.reference.display()
            );
        }
        Ok(fasta
            .fetch(
                &x.chrom,
                (x.pos - 1).max(0) as usize,
                (x.pos - 1).max(0) as usize,
            )?
            .first()
            .map(|b| b.to_ascii_uppercase() as char)
            .unwrap_or('N'))
    };
    // A junction's two records share everything but the end they sit on, FILTER included.
    let push_pair = |recs: &mut Vec<Rec>,
                     fasta: &mut IndexedFasta,
                     ends: &(End, End),
                     inserted: &[u8],
                     ids: (String, String),
                     event: &str,
                     filter: &str,
                     call: bool,
                     shared: &[(&'static str, String)],
                     per_end: &dyn Fn(&End) -> (Vec<(&'static str, String)>, Vec<String>)|
     -> Result<()> {
        let refs = (ref_base_at(fasta, &ends.0)?, ref_base_at(fasta, &ends.1)?);
        let [alt0, alt1] = pair_alts(ends, inserted, refs);
        for (x, id, mate, ref_base, alt) in [
            (&ends.0, &ids.0, &ids.1, refs.0, alt0),
            (&ends.1, &ids.1, &ids.0, refs.1, alt1),
        ] {
            let mut info: Vec<(&'static str, String)> = vec![
                ("SVTYPE", "BND".into()),
                ("MATEID", mate.clone()),
                ("EVENT", event.to_string()),
            ];
            info.extend(shared.iter().cloned());
            let (own, sample) = per_end(x);
            info.extend(own);
            recs.push(Rec {
                filter: filter.to_string(),
                call,
                chrom: x.chrom.clone(),
                pos: x.pos,
                id: id.clone(),
                ref_base,
                alt,
                info,
                sample,
            });
        }
        Ok(())
    };

    // ---- direct junctions: every junction the contig filter judged ----------------------
    // `J<n>`: n is the junction's data row in `--fusion-junction-calls` (records in order, each
    // record's junctions in order: that TSV's own loop), counted over EVERY junction, written
    // or not, so the ID opens the junction's own TSV row and does not move with the filter set
    // (audit 6, C6-026: it counted only the junctions written, so a junction that was no call
    // ahead of one that was shifted every later ID onto another candidate's row).
    let mut ordinal = 0usize;
    for (ri, r) in inp.records.iter().enumerate() {
        let pk = r.pair_key;
        let Some(calls) = inp.junctions.get(&pk) else {
            continue;
        };
        let empty: Vec<JunctionVerdict> = Vec::new();
        let vs = inp.verdicts.get(&pk).unwrap_or(&empty);
        let own = super::own_verdicts(inp.verdicts.get(&pk), calls.len());
        // A PASS call none of whose junctions passes the spanning gate is written through its
        // representative junction, FILTER=junction_span, rather than left out of the VCF: the
        // junction its card, breakpoints TSV and VAF name (D1).
        let flagged = gate_failed(
            r.is_pass(),
            calls,
            &own,
            inp.min_junction_spanning_molecules,
        )
        .then(|| inp.representatives.get(&pk).copied())
        .flatten();
        // Each junction's coordinates and FILTER first (`None`: no coordinate, not written), so
        // that which of the pair's junctions are written, and as what, is known before a
        // boundary two of them share is written (`written_elsewhere`, below).
        let mut planned: Vec<Option<(Placed, Option<&Anatomy>, String)>> =
            Vec::with_capacity(calls.len());
        for (ji, c) in calls.iter().enumerate() {
            let contig_bytes = inp
                .contigs
                .get(&pk)
                .and_then(|v| v.get(c.contig_idx))
                .map(|ct| ct.seq.as_slice());
            // Coordinates, one rule for every junction: the contig anatomy's boundaries, the
            // junction's own written from its walls (`junction_boundaries`), where the run
            // decomposed it (a PASS call's junctions); otherwise its walls alone
            // (`wall_boundary`), never a PASS record. A rejected junction is never decomposed
            // for the VCF. A junction with neither is not written (it keeps its ordinal) and is
            // counted.
            //
            // A junction with one wall (every `wall_na` junction; any other rejected one whose
            // contig places one wall) has neither: it is written as ONE single breakend from that
            // wall (`known_wall_end`; Mark, 2026-10-13, options 1 and B), with the FILTER the rule
            // below gives it, so the VCF stays a complete account of what was assessed. Never a
            // call record (no anatomy), so no call record changes and `--vcf-pass-only` holds none.
            let anat = inp.anatomy.get(&(pk, ji));
            let decomposed = anat
                .map(|a| junction_boundaries(a, contig_bytes, c.contig_walls(pk).as_ref()))
                .filter(|b| !b.is_empty());
            let from_anatomy = decomposed.is_some();
            let on_reference = |e: &End| {
                e.pos >= 1
                    && contig_len
                        .get(e.chrom.as_str())
                        .is_some_and(|&l| e.pos as usize <= l)
            };
            let ends = match decomposed {
                Some(b) => Placed::Boundaries(b),
                None => match wall_boundary(c, pk, inp.index, contig_bytes)
                    .filter(|b| on_reference(&b.ends.0) && on_reference(&b.ends.1))
                {
                    Some(b) => Placed::Boundaries(vec![b]),
                    None => match known_wall_end(c, pk, inp.index).filter(|(_, e)| on_reference(e))
                    {
                        Some((side, e)) => Placed::Single(side, e),
                        None => {
                            planned.push(None);
                            continue;
                        }
                    },
                },
            };
            let anat = anat.filter(|_| from_anatomy);
            // FILTER: ONE value, the reason the junction TSV gives, checked in this order.
            // `junction_span` first: the junction a PASS call is written through. Then the
            // contig verdict's own reason (the TSV's `junction_filter`), then the spanning gate
            // (`junction_pass`), then whether the anatomy placed it. So PASS is exactly the set
            // this writer always wrote: `junction_pass` with a decomposed anatomy, in a PASS
            // call. (A junction whose own verdict passes makes its call PASS,
            // `FilterSet::from_contigs`, so the call's own filter as the last fallback cannot
            // occur; it keeps the rule total.)
            // Invariant: a PASS call's representative passes its own verdict (it is chosen
            // among the pair's own-PASS junctions, `assemble::breakpoint_junctions`), so the
            // junction a gate-failed call is written through is never `wall_na`.
            debug_assert!(
                flagged != Some(ji) || own[ji],
                "invariant violated: a PASS call's representative junction passes its own \
                 verdict, so it is never wall_na (pair {pk:?}, junction {ji})"
            );
            let filter: String = if flagged == Some(ji) {
                "junction_span".into()
            } else if let Some(v) = vs.get(ji).filter(|v| !v.pass()) {
                v.reason.into()
            } else if !junction_passes(
                own[ji],
                c.n_independent,
                inp.min_junction_spanning_molecules,
            ) {
                "junction_spanning".into()
            } else if !from_anatomy {
                "undecomposed".into()
            } else if !r.is_pass() {
                r.filter.to_string()
            } else {
                "PASS".into()
            };
            planned.push(Some((ends, anat, filter)));
        }
        // A boundary of a junction's anatomy that ANOTHER junction of the pair is (audit 6,
        // C6-024: `JunctionCall::carried_elsewhere`) is written once, as that junction, when
        // that junction is written (`written_elsewhere`). Rule for which written junction a
        // shared join goes to, now that rejected junctions are written too (C6-026): a call's
        // record (PASS, or a PASS call's `junction_span`) defers only to another call's record
        // written from its anatomy, exactly as when only calls were written, so no PASS record
        // moves into a rejected junction's event. A junction decomposed but not a call defers to
        // any junction written as BND pairs (a single breakend writes no join); none arises today (only gate-passing junctions, whose call is
        // PASS, and a gate-failed call's representative, written `junction_span`, are
        // decomposed), and the rule keeps it total. A
        // rejected junction written from its walls alone has one boundary, its own, so nothing
        // of it is ever deferred.
        let is_call = |f: &str| f == "PASS" || f == "junction_span";
        let written_call: Vec<bool> = planned
            .iter()
            .map(|p| {
                p.as_ref()
                    .is_some_and(|(_, a, f)| a.is_some() && is_call(f))
            })
            .collect();
        // A single breakend writes no join, so nothing is deferred to it.
        let written_any: Vec<bool> = planned
            .iter()
            .map(|p| {
                p.as_ref()
                    .is_some_and(|(e, _, _)| matches!(e, Placed::Boundaries(_)))
            })
            .collect();
        for (ji, (c, plan)) in calls.iter().zip(planned).enumerate() {
            ordinal += 1;
            let Some((ends, anat, filter)) = plan else {
                n_unplaced += 1;
                continue;
            };
            let from_anatomy = anat.is_some();
            let contig = inp.contigs.get(&pk).and_then(|v| v.get(c.contig_idx));
            // A call's record: PASS, or a PASS call's `junction_span` representative, written
            // from its anatomy: exactly the junction records of the calls-only VCF (v0.1.25's,
            // and `--vcf-pass-only`'s). Every other junction record is a rejected candidate,
            // written only in a `Judged` VCF (the default). A join a call shares with a rejected
            // junction therefore stays with the call (its anatomy's boundaries), and the
            // rejected junction's own record, from its walls, is its own join only and appears
            // only without `--vcf-pass-only`.
            let call = from_anatomy && is_call(&filter);
            // A join this contig's own reciprocal twin is (audit 7 C7-008) is written by the twin,
            // with the twin's verdict and count, whatever that verdict (audit 8 ACC-1; Mark: B):
            // the twin is that join measured as a junction of its own, so a failing twin's join is
            // not a PASS record of this call, and a `--vcf-pass-only` file leaves it out.
            let ct_of = |j: usize| {
                inp.contigs
                    .get(&pk)
                    .and_then(|v| calls.get(j).and_then(|x| v.get(x.contig_idx)))
            };
            let own_twin = |j: usize| {
                let other = calls.get(j).map(|x| x.contig_idx);
                ct_of(j).is_some_and(|t| t.twin_of == Some(c.contig_idx))
                    || ct_of(ji).is_some_and(|o| o.twin_of.is_some() && o.twin_of == other)
            };
            let defer = |j: usize| {
                let any = written_any.get(j).copied().unwrap_or(false);
                if own_twin(j) {
                    any
                } else if call {
                    written_call.get(j).copied().unwrap_or(false)
                } else {
                    any
                }
            };
            let elsewhere = match anat {
                Some(a) => written_elsewhere(c, a, pk, &defer),
                None => Vec::new(),
            };
            n_junctions += 1;
            n_junctions_pass += usize::from(filter == "PASS");
            n_from_walls += usize::from(!from_anatomy && matches!(ends, Placed::Boundaries(_)));
            n_single += usize::from(matches!(ends, Placed::Single(..)));
            n_gate_flagged += usize::from(call && filter == "junction_span");
            let event = format!("J{ordinal}");
            // `junction_events`, which the report's call card reads, walks the same junctions
            // in the same order and must name the same calls with the same events.
            debug_assert_eq!(events.get(&(pk, ji)), call.then_some(&event));
            if call {
                junction_event.insert((pk, ji), event.clone());
            }
            // The contig as written: 5'->3' where its junction reads a 5' partner, the contigs
            // FASTA's sequence (audit 7 C7-062).
            let contig_seq = contig.map(|ct| {
                let cf = super::frame::ContigFrame::new(
                    inp.geometry.contig(pk, c.contig_idx).five_prime,
                    ct.seq.len(),
                );
                String::from_utf8_lossy(&cf.seq(&ct.seq)).into_owned()
            });
            // Independent molecules: the representative contig's `independent()`, the same
            // count the support floor judged (duplicates and UMI families collapsed, recruits
            // added); `.` when the contig was not measured. The raw spanning fragment-name count
            // is disclosed beside it.
            let ev = inp.contig_ev.get(&pk).and_then(|v| v.get(c.contig_idx));
            let n_mol = opt(ev.map(|e| e.independent()));
            let mut shared: Vec<(&'static str, String)> = vec![
                ("KS_TYPE", "junction".into()),
                // Canonical, like the bridged rows: the pair's 5'/3' order is a rollup
                // over its junctions and is undefined on a reciprocal translocation, so
                // the label is an identity key only. Orientation per junction is KS_CHAIN
                // and the brackets.
                (
                    "KS_GENES",
                    super::fusion_pair_label(r.pair_key, &inp.index.gene_names),
                ),
                ("KS_ISOFORM", c.isoform_idx.to_string()),
                ("KS_N_ISOFORMS", c.n_isoforms.to_string()),
                ("KS_NSPAN", n_mol.clone()),
                ("KS_NSPAN_RAW", c.n_spanning.to_string()),
                ("KS_SUPPORT", r.supporting_fragments.to_string()),
            ];
            // An arm identified by panel-unique k-mers only: the gene is certain, the locus (this
            // record's POS when it is that gene's) is not. Absent otherwise.
            if let Some(f) = c.panel_unique_arm.filter(|f| f[0] || f[1]) {
                let names = [
                    inp.index.gene_names[pk.0 as usize].as_str(),
                    inp.index.gene_names[pk.1 as usize].as_str(),
                ];
                shared.push((
                    "KS_PANEL_UNIQUE",
                    crate::fusion_junctions::panel_unique_label(Some(f), names),
                ));
            }
            if let Some(a) = anat {
                shared.extend(anatomy_info(a));
            }
            // KS_CHAIN goes here, per boundary (`boundary_chains`): on a reciprocal contig
            // each BND pair carries its own junction's chain.
            let chain_at = shared.len();
            let chains = anat.map(boundary_chains).unwrap_or_default();
            if let Some(seq) = contig_seq {
                shared.push(("KS_CONTIG", seq));
            }
            // This junction's own VAF, anchored at its own breakpoints; none where it was not
            // measured (it never borrows another junction's). Written on a call's record only
            // (the junctions `junction_events` names): a rejected junction the VAF pass happened
            // to measure (its pair's representative) carries no VAF field.
            let vaf = inp.vafs.at_junction(ri, ji).filter(|_| call);
            if let Some(v) = vaf {
                shared.push(("KS_VAF", f4(v.combined.vaf)));
                shared.push((
                    "KS_VAF_CI",
                    format!("{},{}", f4(v.combined.ci_lo), f4(v.combined.ci_hi)),
                ));
            }
            // A record that is no call carries the measurements its verdict read, by the
            // verdict's own construction (`ContigMetrics::for_contig`, as `judge_junctions`
            // builds it), so a reviewer sees how close it came to each gate. A call's record is
            // left exactly as the calls-only VCF wrote it.
            if !call {
                let mm = inp
                    .contig_mm
                    .get(&pk)
                    .and_then(|v| v.get(c.contig_idx))
                    .and_then(|a| a.rate);
                let m = ev.map(|e| ContigMetrics::for_contig(e, true, mm));
                shared.extend([
                    ("KS_SPAN_OWN", opt(m.and_then(|m| m.n_span))),
                    ("KS_MM_RATE", f6(m.and_then(|m| m.mm_rate))),
                    ("KS_DUP_RATIO", f6(m.and_then(|m| m.dup_ratio))),
                    ("KS_ARM_RUN", opt(m.and_then(|m| m.min_arm_run))),
                    ("KS_STARTS", opt(m.and_then(|m| m.n_starts))),
                    (
                        "KS_ONE_LOCUS",
                        opt(m
                            .and_then(|m| m.one_locus)
                            .map(|o| if o { "yes" } else { "no" })),
                    ),
                    ("KS_COHERENT", opt(m.map(|m| m.n_coherent))),
                    ("KS_RECRUITS", opt(ev.map(|e| e.n_recruited))),
                ]);
                // The would-have-been-rescued set (the junction TSV's `rescue_would_pass`):
                // only ever a `wall_na` junction, which has one wall or none, so only ever on a
                // single breakend.
                if vs.get(ji).is_some_and(|v| v.rescue_would_pass) {
                    shared.push(("KS_RESCUE_WOULD_PASS", String::new()));
                }
            }
            // The VAF sides are the PAIR-KEY sides (`side(true)` = `pair_key.0`), not the
            // record's `gene_a`, which the 5'->3' reorientation may have swapped. Matching an
            // end against the reoriented label gave every reoriented call's breakends each
            // other's fractions.
            let names = &inp.index.gene_names;
            let per_end = |x: &End| {
                let own = vec![("KS_GENE", x.gene.clone().unwrap_or_else(|| ".".into()))];
                let side = vaf_side(x.gene.as_deref(), pk, names);
                let (vf, af) = match (vaf, side) {
                    (Some(v), Some(s)) => {
                        let (rf, al, raw) = v.side(s);
                        (format!("{rf},{al}"), f4(raw))
                    }
                    _ => (".".into(), ".".into()),
                };
                (own, vec![vf, af, n_mol.clone()])
            };
            let ends = match ends {
                Placed::Boundaries(b) => b,
                // One record at the known wall: `<event>:0` from gene A's, `:1` from gene B's,
                // as a pair's records are numbered; no `MATEID`, since the partner's position
                // is not resolved (VCF 4.2 single breakend). Never a call, so never in a
                // `--vcf-pass-only` file.
                Placed::Single(side, x) => {
                    let ref_base = ref_base_at(&mut fasta, &x)?;
                    let mut info: Vec<(&'static str, String)> =
                        vec![("SVTYPE", "BND".into()), ("EVENT", event.clone())];
                    info.extend(shared);
                    let (own, sample) = per_end(&x);
                    info.extend(own);
                    recs.push(Rec {
                        chrom: x.chrom.clone(),
                        pos: x.pos,
                        id: format!("{event}:{side}"),
                        ref_base,
                        alt: single_alt(&x, ref_base),
                        filter,
                        call,
                        info,
                        sample,
                    });
                    continue;
                }
            };
            for (bi, b) in ends.iter().enumerate() {
                if elsewhere.contains(&bi) {
                    continue;
                }
                n_readings_cipos += usize::from(b.readings_cipos);
                let stem = if ends.len() == 1 {
                    event.clone()
                } else {
                    format!("{event}.{bi}")
                };
                let mut info = shared.clone();
                if let Some(Some(chain)) = chains.get(bi) {
                    info.insert(chain_at, ("KS_CHAIN", chain.clone()));
                }
                // This boundary's microhomology, per end, before the end's own KS_GENE.
                let per_boundary_end = |x: &End| {
                    let (own, sample) = per_end(x);
                    let at = usize::from(!std::ptr::eq(x, &b.ends.0));
                    (
                        b.info[at].iter().cloned().chain(own).collect::<Vec<_>>(),
                        sample,
                    )
                };
                push_pair(
                    &mut recs,
                    &mut fasta,
                    &b.ends,
                    &b.inserted,
                    (format!("{stem}:0"), format!("{stem}:1")),
                    &event,
                    &filter,
                    call,
                    &info,
                    &per_boundary_end,
                )?;
            }
        }
    }

    // ---- bridged fusions: four records per bridge ---------------------------------------
    if let Some(rep) = inp.breakends {
        let names = &inp.index.gene_names;
        for (bi, br) in rep.bridges.iter().enumerate() {
            let (ia, ib) = br.arms(&rep.breakends);
            let event = format!("BR{}", bi + 1);
            let genes = format!(
                "{}::{}",
                names[rep.breakends[ia].gene_idx as usize],
                names[rep.breakends[ib].gene_idx as usize]
            );
            for (tag, i) in [("A", ia), ("B", ib)] {
                let be = &rep.breakends[i];
                let gene = &names[be.gene_idx as usize];
                let Some(ends) = arm_ends(be, gene) else {
                    continue;
                };
                let mut shared: Vec<(&'static str, String)> = vec![
                    ("KS_TYPE", "bridge_arm".into()),
                    ("KS_GENES", genes.clone()),
                    ("KS_NSPAN", be.n_molecules.to_string()),
                    ("KS_BRIDGE_SPAN", br.span.to_string()),
                    ("KS_PLACEMENT", be.placement().to_string()),
                ];
                // The arm's own measurement: on both records of its pair, never the other arm's.
                if let Some(u) = be.untemplated_len() {
                    shared.push(("KS_UNTEMPLATED", u.to_string()));
                }
                let mol = be.n_molecules.to_string();
                let cipos = foreign_cipos(be);
                let per_end = |x: &End| {
                    let mut info = Vec::new();
                    // The foreign end only: the gene end's position is the wall, exact.
                    if let (None, Some(c)) = (&x.gene, &cipos) {
                        info.push(("CIPOS", c.clone()));
                    }
                    info.push(("KS_GENE", x.gene.clone().unwrap_or_else(|| ".".into())));
                    (info, vec![".".to_string(), ".".to_string(), mol.clone()])
                };
                push_pair(
                    &mut recs,
                    &mut fasta,
                    &ends,
                    be.untemplated_bases(),
                    (format!("{event}:{tag}0"), format!("{event}:{tag}1")),
                    &event,
                    "PASS",
                    true,
                    &shared,
                    &per_end,
                )?;
            }
            n_bridges += 1;
        }

        // ---- lone breakends: opt-in ------------------------------------------------------
        if inp.include_lone_breakends {
            for (i, be) in rep.breakends.iter().enumerate() {
                if rep.bridge_of.contains_key(&i)
                    || be.verdict(rep.min_fragments, rep.capped.contains(&i)) != "PASS"
                {
                    continue;
                }
                let gene = &names[be.gene_idx as usize];
                let Some(ends) = arm_ends(be, gene) else {
                    continue;
                };
                let event = format!("BE{}", i + 1);
                let mut shared: Vec<(&'static str, String)> = vec![
                    ("KS_TYPE", "breakend".into()),
                    ("KS_NSPAN", be.n_molecules.to_string()),
                    ("KS_PLACEMENT", be.placement().to_string()),
                ];
                if let Some(u) = be.untemplated_len() {
                    shared.push(("KS_UNTEMPLATED", u.to_string()));
                }
                let mol = be.n_molecules.to_string();
                let cipos = foreign_cipos(be);
                let per_end = |x: &End| {
                    let mut info = Vec::new();
                    // The foreign end only: the gene end's position is the wall, exact.
                    if let (None, Some(c)) = (&x.gene, &cipos) {
                        info.push(("CIPOS", c.clone()));
                    }
                    info.push(("KS_GENE", x.gene.clone().unwrap_or_else(|| ".".into())));
                    (info, vec![".".to_string(), ".".to_string(), mol.clone()])
                };
                push_pair(
                    &mut recs,
                    &mut fasta,
                    &ends,
                    be.untemplated_bases(),
                    (format!("{event}:0"), format!("{event}:1")),
                    &event,
                    // Judged, not a call: its PASS in the breakends TSV is structural, and normal
                    // samples carry such breakends too (docs audit A4-10, Mark).
                    "lone_breakend",
                    false,
                    &shared,
                    &per_end,
                )?;
                n_lone += 1;
            }
        }
    }

    // Named breakends: one BND pair per call, gene wall to partner locus (`NB<n>`, the calls'
    // `named_id`); then one per placed tail that was evaluated and NOT named (`NR<n>`, its data
    // row in `--fusion-named-breakends-output`), FILTER its `verdict`: `short`, `lowsupport` or
    // `cert-fail`. Not written: an `unplaced` tail (no partner locus, so no coordinate) and a
    // `named` tail that is not its pair's call (a weaker tail of a pair already called, which the
    // pair's NB record stands for).
    let mut n_named = 0usize;
    let mut n_named_rejected = 0usize;
    if let Some(nr) = inp.named {
        let names = &inp.index.gene_names;
        let push_named = |recs: &mut Vec<Rec>,
                          fasta: &mut IndexedFasta,
                          c: &super::named::NamedBreakend,
                          event: String,
                          filter: &str|
         -> Result<()> {
            // A tied partner is its A/B label (`GENE1/GENE2`) here as in every other output.
            let (gene, partner) = (
                &names[c.gene_idx as usize],
                &super::named::partner_name(c, inp.index),
            );
            let ends = named_ends(c, gene, partner);
            let (a, b) = if c.gene_idx <= c.partner_idx() {
                (gene, partner)
            } else {
                (partner, gene)
            };
            // A call holds its name at some margin by definition; a rejected tail may never have
            // been certified, which is unmeasured (`.`), not margin 0.
            let margin = if filter == "PASS" {
                c.achieved_margin().unwrap_or(0).to_string()
            } else {
                opt(c.achieved_margin())
            };
            let mut shared: Vec<(&'static str, String)> = vec![
                ("KS_TYPE", "named_breakend".into()),
                ("KS_GENES", format!("{a}::{b}")),
                ("KS_NSPAN", c.support.to_string()),
                ("KS_NAME_MARGIN", margin),
                ("KS_NAME_LEN", c.ell.to_string()),
                ("KS_NAME_UNTEMPLATED", c.untemplated_len.to_string()),
                (
                    "KS_NAME_ORDER",
                    c.orientation(inp.index).reason().to_string(),
                ),
            ];
            if c.five_three(inp.index).is_some() {
                shared.push(("KS_NAME_FUSION", super::named::fusion_name(c, inp.index)));
            }
            shared.extend(named_link(&event, inp.call_rows, &junction_event));
            if c.thin_margin() {
                shared.push(("KS_NAME_THIN", String::new()));
            }
            // C7-051: a partner named through the body padding says so.
            if let Some(d) = c.partner_dist_to_tx.filter(|&d| d > 0) {
                shared.push(("KS_NAME_OFF_TX", d.to_string()));
            }
            let mol = c.support.to_string();
            // Microhomology moves both ends together: one more base to the gene is one base
            // later on the gene's side of the wall and one base later along the tail at the
            // partner. POS is the end that gives the homology to the gene.
            let h = c.microhomology();
            let cipos = |toward_lower: bool| {
                if toward_lower {
                    format!("{},0", -h)
                } else {
                    format!("0,{h}")
                }
            };
            let gene_cipos = cipos(c.gene_left());
            let partner_cipos = cipos(c.p_strand == '+');
            let per_end = |x: &End| {
                let mut info = Vec::new();
                if h > 0 {
                    let is_gene_end = std::ptr::eq(x, &ends.0);
                    info.push((
                        "CIPOS",
                        if is_gene_end {
                            gene_cipos.clone()
                        } else {
                            partner_cipos.clone()
                        },
                    ));
                }
                info.push(("KS_GENE", x.gene.clone().unwrap_or_else(|| ".".into())));
                (info, vec![".".to_string(), ".".to_string(), mol.clone()])
            };
            push_pair(
                recs,
                fasta,
                &ends,
                c.untemplated.as_bytes(),
                (format!("{event}:0"), format!("{event}:1")),
                &event,
                filter,
                filter == "PASS",
                &shared,
                &per_end,
            )
        };
        for (i, c) in nr.calls().into_iter().enumerate() {
            push_named(&mut recs, &mut fasta, c, format!("NB{}", i + 1), "PASS")?;
            n_named += 1;
        }
        for (row, c) in nr.rows.iter().enumerate() {
            if !matches!(c.verdict, "short" | "lowsupport" | "cert-fail") || c.partners.is_empty() {
                continue;
            }
            push_named(
                &mut recs,
                &mut fasta,
                c,
                format!("NR{}", row + 1),
                c.verdict,
            )?;
            n_named_rejected += 1;
        }
    }

    recs.sort_by(|a, b| {
        (rank[a.chrom.as_str()], a.pos, &a.id).cmp(&(rank[b.chrom.as_str()], b.pos, &b.id))
    });
    Ok(VcfBuild {
        recs,
        contigs,
        n_readings_cipos,
        stats: [
            n_junctions,
            n_junctions_pass,
            n_from_walls,
            n_gate_flagged,
            n_unplaced,
            n_single,
            n_bridges,
            n_lone,
            n_named,
            n_named_rejected,
        ],
    })
}

/// Write a built VCF ([`build_vcf`]) to `path`, keeping the records of `scope`. Returns how many
/// junction boundaries the walls' indel readings widened the `CIPOS` of.
pub(crate) fn write_built<HS: std::hash::BuildHasher + Sync>(
    path: &Path,
    scope: VcfScope,
    b: &VcfBuild,
    inp: &VcfInputs<'_, HS>,
) -> Result<usize> {
    let [n_junctions, n_junctions_pass, n_from_walls, n_gate_flagged, n_unplaced, n_single, n_bridges, n_lone, n_named, n_named_rejected] =
        b.stats;
    let recs = &b.recs;
    let n_records = write_file(path, scope, recs, &b.contigs, inp)?;
    info!(
        scope = ?scope,
        n_records,
        n_records_calls = recs.iter().filter(|r| r.call).count(),
        n_junctions,
        n_junctions_pass,
        n_placed_from_walls = n_from_walls,
        n_junction_span_flagged = n_gate_flagged,
        n_junctions_unplaced = n_unplaced,
        n_single_breakends = n_single,
        n_bridges,
        n_lone_breakends = n_lone,
        n_named_breakends = n_named,
        n_named_rejected,
        "VCF written: the calls, and unless --vcf-pass-only every judged candidate (FILTER says \
         which); a judged junction with one wall is a single breakend; unplaced junctions (no \
         decomposed contig and no wall) are not written"
    );
    Ok(b.n_readings_cipos)
}

/// Write one VCF file: the header for `scope`, then the records of `scope` from the sorted
/// `recs`. Returns how many records it wrote.
///
/// A [`VcfScope::Calls`] file declares only what it can hold: no measurement key
/// ([`MEASUREMENT_INFO_IDS`]) and, of the `FILTER` values, only [`CALL_FILTER_IDS`]. A
/// [`VcfScope::Judged`] file declares every `FILTER` that can fire in the run.
fn write_file<HS: std::hash::BuildHasher + Sync>(
    path: &Path,
    scope: VcfScope,
    recs: &[Rec],
    contigs: &[(String, usize)],
    inp: &VcfInputs<'_, HS>,
) -> Result<usize> {
    let recs: Vec<&Rec> = recs
        .iter()
        .filter(|r| scope == VcfScope::Judged || r.call)
        .collect();
    // Rendered whole, then written: plain text, or bgzipped and tabix-indexed for a `.gz` path.
    let mut w: Vec<u8> = Vec::new();
    writeln!(w, "##fileformat=VCFv4.2")?;
    // The build, as `kintsugi --version` gives it: a version alone names a release, and a
    // development build many commits past it reports the same string.
    writeln!(w, "##source=kintsugi {}", crate::cli::VERSION_LINE)?;
    writeln!(w, "##reference={}", inp.reference.display())?;
    // What is and is not a record, for a reader who has only this file.
    let scope_line = match scope {
        VcfScope::Calls => VCF_SCOPE_CALLS,
        VcfScope::Judged => VCF_SCOPE_JUDGED,
    };
    writeln!(w, "##kintsugi_vcf_scope={scope_line}")?;
    // What a bridged record asserts, wherever bridged records can be written.
    if let Some(rep) = inp.breakends {
        writeln!(
            w,
            "##kintsugi_bridged={}",
            bridged_statement(rep.bridge_max_span)
        )?;
    }
    for (name, len) in contigs {
        writeln!(w, "##contig=<ID={name},length={len}>")?;
    }
    // The same provenance record the parquet carries, so the VCF alone identifies the
    // binary, inputs and every resolved parameter that produced it.
    for (k, v) in inp.provenance {
        let v: String = v.chars().filter(|c| !c.is_control()).collect();
        // `kintsugi_version` already carries the prefix; everything else gains it.
        let key = k.strip_prefix("kintsugi_").unwrap_or(k);
        writeln!(w, "##kintsugi_{key}={v}")?;
    }
    // VAF is research-only: without --fusion-vaf-output its fields are neither written nor
    // declared, and every other field and header line is unchanged. The measurement keys are
    // declared only where rejected records can carry them.
    let keep_info = |id: &str| inp.with_vaf || !VAF_INFO_IDS.contains(&id);
    let declare_info = |id: &str| {
        keep_info(id) && (scope == VcfScope::Judged || !MEASUREMENT_INFO_IDS.contains(&id))
    };
    let format_kept: Vec<bool> = FORMAT_FIELDS
        .iter()
        .map(|f| inp.with_vaf || !VAF_FORMAT_IDS.contains(&f.0))
        .collect();
    for (id, num, ty, desc) in INFO_FIELDS.iter().filter(|f| declare_info(f.0)) {
        writeln!(
            w,
            "##INFO=<ID={id},Number={num},Type={ty},Description=\"{desc}\">"
        )?;
    }
    // Every FILTER that can fire in this file, with the threshold in force, plus any written
    // that the run's parameters did not predict (none should be; this keeps the file valid if
    // one is), with its bare meaning.
    for (id, meaning) in FILTER_IDS {
        let can_hold = scope == VcfScope::Judged || CALL_FILTER_IDS.contains(id);
        let desc = filter_description(id, meaning, inp)
            .filter(|_| can_hold)
            .or_else(|| {
                recs.iter()
                    .any(|r| r.filter == *id)
                    .then(|| filter_description_bare(meaning))
            });
        if let Some(desc) = desc {
            writeln!(w, "##FILTER=<ID={id},Description=\"{desc}\">")?;
        }
    }
    for ((id, num, ty, desc), _) in FORMAT_FIELDS.iter().zip(&format_kept).filter(|(_, k)| **k) {
        writeln!(
            w,
            "##FORMAT=<ID={id},Number={num},Type={ty},Description=\"{desc}\">"
        )?;
    }
    writeln!(
        w,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}",
        inp.sample_id
    )?;
    let format_keys: Vec<&str> = FORMAT_FIELDS
        .iter()
        .zip(&format_kept)
        .filter(|(_, k)| **k)
        .map(|(f, _)| f.0)
        .collect();
    for r in &recs {
        debug_assert_eq!(r.sample.len(), FORMAT_FIELDS.len());
        let sample: Vec<&str> = r
            .sample
            .iter()
            .zip(&format_kept)
            .filter(|(_, k)| **k)
            .map(|(v, _)| v.as_str())
            .collect();
        // An empty value is a Flag: the key alone.
        let info: Vec<String> = r
            .info
            .iter()
            .filter(|(k, _)| keep_info(k))
            .map(|(k, v)| {
                if v.is_empty() {
                    k.to_string()
                } else {
                    format!("{k}={v}")
                }
            })
            .collect();
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t.\t{}\t{}\t{}\t{}",
            r.chrom,
            r.pos,
            r.id,
            r.ref_base,
            r.alt,
            r.filter,
            info.join(";"),
            format_keys.join(":"),
            sample.join(":")
        )?;
    }
    if is_bgzf_path(path) {
        crate::out_file::write_bgzf_vcf_indexed(path, &w)
    } else {
        crate::out_file::write_atomic(path, &w)
    }
    .with_context(|| format!("failed to write VCF: {}", path.display()))?;
    Ok(recs.len())
}

/// Whether `--vcf-output` names a bgzipped VCF (`.gz`), written with a tabix index beside it.
pub(crate) fn is_bgzf_path(path: &Path) -> bool {
    path.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A junction with no own verdict was never judged, so it does not pass: of a PASS call's two
    /// junctions, both past the spanning floor, only the one whose own verdict passes is a call
    /// record (an event). At f7d38ea the VCF read a missing verdict as passing, so the unjudged
    /// junction was written as a call too.
    #[test]
    fn a_junction_with_no_verdict_is_not_a_call_record() {
        use super::super::emit::{FilterSet, FusionRecord};
        let pk = (0u32, 1u32);
        let rec = FusionRecord {
            pair_key: pk,
            sample_id: "S1".into(),
            gene_a: "G0".into(),
            gene_b: "G1".into(),
            chrom_a: "chr1".into(),
            chrom_b: "chr2".into(),
            supporting_fragments: 40,
            n_spanning_reads: 40,
            n_coherent_fragments: 40,
            filter: FilterSet::from("PASS"),
            filter_reason: "PASS".into(),
            partner_order: "5to3".into(),
            gene_a_is_pair_key_0: true,
            n_unique_anchored: None,
            n_unassembled_fragments: 0,
        };
        let call = |iso: usize, contig: usize| JunctionCall {
            isoform_idx: iso,
            n_isoforms: 2,
            contig_idx: contig,
            contig_len: 200,
            junction: 100,
            n_spanning: 20,
            n_straddling: 0,
            spanning: Default::default(),
            n_contigs_merged: 1,
            complete_members: Vec::new(),
            n_independent: 0,
            panel_unique_arm: None,
            bp_a: None,
            bp_b: None,
            fwd_a: None,
            fwd_b: None,
            interval: None,
            overlap: None,
            carried_elsewhere: Vec::new(),
            readings_ci: None,
        };
        let junctions = HashMap::from([(pk, vec![call(0, 0), call(1, 1)])]);
        // Junction 0 judged PASS; junction 1 never judged.
        let verdicts = HashMap::from([(
            pk,
            vec![JunctionVerdict {
                reason: "PASS",
                rescue_would_pass: false,
                member_would_pass: false,
            }],
        )]);
        let anatomy_map: HashMap<((u32, u32), usize), Anatomy> = (0..2)
            .map(|ji| {
                (
                    (pk, ji),
                    anatomy(vec![
                        seg("chr1", (0, 100), (1000, 1100), true, "G0"),
                        seg("chr2", (100, 200), (5000, 5100), true, "G1"),
                    ]),
                )
            })
            .collect();
        let events = junction_events(
            std::slice::from_ref(&rec),
            &junctions,
            &verdicts,
            &HashMap::from([(pk, 0)]),
            3,
            &anatomy_map,
            &HashMap::new(),
        );
        assert_eq!(
            events,
            HashMap::from([((pk, 0), "J1".to_string())]),
            "only the judged junction is a call record"
        );
    }

    /// A PASS call the VCF has no call record for is in the calls parquet/TSV only (critic X1 of
    /// the audit 6 review). Both scope lines say so and name the qc.json count, so a reader of
    /// the VCF alone knows the PASS set may be larger and where to look.
    #[test]
    fn both_scope_lines_name_the_pass_calls_the_vcf_cannot_hold() {
        for scope in [VCF_SCOPE_JUDGED, VCF_SCOPE_CALLS] {
            assert!(
                scope.contains("n_pass_calls_without_vcf_record")
                    && scope.contains("neither decomposed nor has both walls"),
                "{scope}"
            );
        }
    }

    /// (d) A named record that IS a pair junction written to the VCF names that junction's event
    /// (`KS_NAME_JUNCTION`), and carries `KS_NAME_CONFLICT` exactly when the calls TSV says the two
    /// read its 5' partner differently; a named call at another junction carries neither. Both
    /// are read off the call rows `build_call_rows` makes, never decided a second time.
    #[test]
    fn a_named_record_links_the_pair_junction_it_is_and_flags_a_conflict() {
        use super::super::emit::{FilterSet, FusionRecord, JunctionSite, NamedCallRow, NamedSite};
        use crate::fusion_junctions::Walls;
        let pk = (0u32, 1u32);
        let names: Vec<String> = vec!["G0".into(), "G1".into()];
        let chroms: Vec<String> = vec!["chr0".into(), "chr1".into()];
        // Pair path: gene A 5' at its only PASS junction (walls 1000 / 5000, both forward).
        let rec = FusionRecord {
            pair_key: pk,
            sample_id: "S1".into(),
            gene_a: "G0".into(),
            gene_b: "G1".into(),
            chrom_a: "chr0".into(),
            chrom_b: "chr1".into(),
            supporting_fragments: 40,
            n_spanning_reads: 40,
            n_coherent_fragments: 40,
            filter: FilterSet::from("PASS"),
            filter_reason: "PASS".into(),
            partner_order: "5to3".into(),
            gene_a_is_pair_key_0: true,
            n_unique_anchored: None,
            n_unassembled_fragments: 0,
        };
        let sites = HashMap::from([(
            pk,
            vec![JunctionSite {
                ji: 0,
                walls: Walls {
                    a: Some(1000),
                    fwd_a: Some(true),
                    b: Some(5000),
                    fwd_b: Some(true),
                },
                five: Some(true),
            }],
        )]);
        let named = |five: u32, wall: i64| NamedCallRow {
            id: "NB1".into(),
            pair_key: pk,
            partner_label: None,
            five_three: Some((five, 1 - five)),
            orientation_reason: "5to3",
            n_fragments: 9,
            n_molecules: 9,
            margin: 3,
            thin_margin: false,
            tail_len: 100,
            site: Some(NamedSite {
                gene: 0,
                wall,
                gene_below: true,
                partner_pos: 5000,
                partner_up: true,
                microhomology: 0,
            }),
        };
        let link = |n: NamedCallRow, events: &HashMap<((u32, u32), usize), String>| {
            let rows = super::super::build_call_rows(
                std::slice::from_ref(&rec),
                Vec::new(),
                vec![n],
                "S1",
                &names,
                &chroms,
                &sites,
            );
            named_link("NB1", &rows, events)
        };
        let written = HashMap::from([((pk, 0), "J3".to_string())]);
        let j = ("KS_NAME_JUNCTION", "J3".to_string());
        let conflict = ("KS_NAME_CONFLICT", String::new());
        // The same junction, read the same way: linked, no conflict.
        assert_eq!(link(named(0, 1001), &written), vec![j.clone()]);
        // The same junction, read the other way: linked and flagged.
        assert_eq!(
            link(named(1, 1000), &written),
            vec![j.clone(), conflict.clone()]
        );
        // The junction is not a VCF event (say, undecomposed): no link, the conflict still
        // stands, as in the calls TSV.
        assert_eq!(link(named(1, 1000), &HashMap::new()), vec![conflict]);
        // Another junction (its wall 40 bp away): neither, whatever it reads.
        assert_eq!(link(named(1, 1040), &written), vec![]);
        assert_eq!(link(named(0, 1040), &written), vec![]);
        // No call row carries the id: nothing.
        assert_eq!(named_link("NB9", &[], &written), vec![]);
    }

    /// The `##kintsugi_bridged` line quotes the run's span ceiling and the facing test's
    /// allowance, says what is observed and what is inferred, and is one header line (no newline,
    /// no double quote). The span's declaration says the segment is inferred.
    #[test]
    fn the_bridged_statement_quotes_the_run_and_is_one_line() {
        let s = bridged_statement(12_345);
        assert!(s.contains("--bridge-max-span 12345 bases"), "{s}");
        assert!(
            s.contains(&format!(
                "overlap by at most {} bases",
                super::super::breakends::BRACKET_TOLERANCE
            )),
            "{s}"
        );
        assert!(
            s.contains(
                "no read spans that segment, the two arms were not observed on one molecule"
            ),
            "{s}"
        );
        assert!(!s.contains('\n') && !s.contains('"'), "{s}");
        let decl = |id: &str| INFO_FIELDS.iter().find(|f| f.0 == id).copied();
        assert!(decl("KS_BRIDGE_SPAN")
            .unwrap()
            .3
            .contains("the segment is inferred from the reference, not read-spanned"));
    }

    /// The VCF's retained sides agree with the 5'->3' order on every determined combination:
    /// the 5' partner keeps its upstream (its left on +, its right on -), the 3' partner its
    /// downstream (its right on +, its left on -).
    #[test]
    fn named_bnd_sides_agree_with_the_five_prime_order() {
        use super::super::named::{geometry_only, orient, Orientation};
        let keeps_upstream = |strand: char| {
            if strand == '+' {
                Retained::Left
            } else {
                Retained::Right
            }
        };
        let flip = |r: Retained| match r {
            Retained::Left => Retained::Right,
            Retained::Right => Retained::Left,
        };
        let mut n_determined = 0;
        for gs in ['+', '-'] {
            for ps in ['+', '-'] {
                for wd in [1i8, -1] {
                    for pst in ['+', '-'] {
                        let c = geometry_only(0, 1, wd, pst);
                        let (g, p) = named_ends(&c, "G", "P");
                        let (five, three, s5, s3) = match orient(gs, ps, wd, pst) {
                            Orientation::GeneFivePrime => (g, p, gs, ps),
                            Orientation::PartnerFivePrime => (p, g, ps, gs),
                            Orientation::Undetermined(_) => continue,
                        };
                        n_determined += 1;
                        assert_eq!(five.retained, keeps_upstream(s5), "{gs}{ps}{wd}{pst}");
                        assert_eq!(
                            three.retained,
                            flip(keeps_upstream(s3)),
                            "{gs}{ps}{wd}{pst}"
                        );
                    }
                }
            }
        }
        assert_eq!(n_determined, 8);
    }

    /// A call reoriented 5'->3' carries `gene_a` = `pair_key.1`'s gene. Each breakend must still
    /// read its OWN gene's VAF side: side keys follow the pair key, never the display labels.
    #[test]
    fn a_reoriented_calls_breakends_read_their_own_vaf_sides() {
        let names: Vec<String> = ["G0", "G1", "G2"].iter().map(|s| s.to_string()).collect();
        let pk = (0, 2);
        // Reoriented: the record would display gene_a = "G2", gene_b = "G0".
        assert_eq!(vaf_side(Some("G0"), pk, &names), Some(true));
        assert_eq!(vaf_side(Some("G2"), pk, &names), Some(false));
        assert_eq!(vaf_side(Some("HOST"), pk, &names), None);
        assert_eq!(vaf_side(None, pk, &names), None);
    }

    fn end(chrom: &str, pos: i64, retained: Retained) -> End {
        End {
            chrom: chrom.into(),
            pos,
            retained,
            gene: None,
        }
    }

    /// The four bracket forms, and that each record's mate is the form the spec pairs it
    /// with: `t[p[` ↔ `]p]t`; `t]p]` and `[p[t` are self-paired.
    #[test]
    fn bracket_forms_follow_retained_sides_and_pair_up() {
        let l = |c, p| end(c, p, Retained::Left);
        let r = |c, p| end(c, p, Retained::Right);
        // left / right — the canonical 5'(+) → 3'(+) junction.
        assert_eq!(
            alt(&l("chr22", 100), &r("chr11", 200), 'A', ""),
            "A[chr11:200["
        );
        assert_eq!(
            alt(&r("chr11", 200), &l("chr22", 100), 'G', ""),
            "]chr22:100]G"
        );
        // left / left
        assert_eq!(alt(&l("chr1", 1), &l("chr2", 2), 'C', ""), "C]chr2:2]");
        assert_eq!(alt(&l("chr2", 2), &l("chr1", 1), 'T', ""), "T]chr1:1]");
        // right / right
        assert_eq!(alt(&r("chr1", 1), &r("chr2", 2), 'C', ""), "[chr2:2[C");
        assert_eq!(alt(&r("chr2", 2), &r("chr1", 1), 'T', ""), "[chr1:1[T");
    }

    /// The worked EWSR1::FLI1 example of docs/VCF_OUTPUT.md: both segments reverse, so
    /// the earlier (FLI1) keeps its right from r_start+1 and the later (EWSR1) keeps its
    /// left up to r_end — the functional orientation for two +-strand genes.
    #[test]
    fn junction_ends_from_two_reverse_segments() {
        use super::super::anatomy::Segment;
        let seg = |chrom: &str, rs: i64, re: i64, gene: &str| Segment {
            q_start: 0,
            q_end: 0,
            chrom: chrom.into(),
            r_start: rs,
            r_end: re,
            forward: false,
            gene: gene.into(),
            gene_idx: 0,
            dist_to_tx: 0,
            strand: '+',
            host: None,
            indels: Vec::new(),
            copies: 1,
        };
        let a = Anatomy {
            segments: vec![
                seg("chr11", 128_797_610, 128_797_952, "FLI1"),
                seg("chr22", 29_287_941, 29_288_310, "EWSR1"),
            ],
            unplaced: vec![],
            complexity: vec![],
            linking: None,
            linking_reach: None,
            walled: vec![],
            join_ci: Vec::new(),
            k: 23,
        };
        let ends = junction_ends(&a);
        assert_eq!(ends.len(), 1);
        let (x, y) = &ends[0];
        assert_eq!(
            (x.chrom.as_str(), x.pos, x.retained),
            ("chr11", 128_797_611, Retained::Right)
        );
        assert_eq!(
            (y.chrom.as_str(), y.pos, y.retained),
            ("chr22", 29_288_310, Retained::Left)
        );
        assert_eq!(alt(x, y, 'N', ""), "]chr22:29288310]N");
        assert_eq!(alt(y, x, 'N', ""), "N[chr11:128797611[");
        assert_eq!(x.gene.as_deref(), Some("FLI1"));
    }

    /// Two forward segments — the fixture geometry of the integration test: A keeps its
    /// left up to r_end, B keeps its right from r_start+1.
    #[test]
    fn junction_ends_from_two_forward_segments() {
        use super::super::anatomy::Segment;
        let seg = |rs: i64, re: i64, gene: &str| Segment {
            q_start: 0,
            q_end: 0,
            chrom: "chr1".into(),
            r_start: rs,
            r_end: re,
            forward: true,
            gene: gene.into(),
            gene_idx: 0,
            dist_to_tx: 0,
            strand: '+',
            host: None,
            indels: Vec::new(),
            copies: 1,
        };
        let a = Anatomy {
            segments: vec![seg(340, 400, "GENEA"), seg(600, 660, "GENEB")],
            unplaced: vec![],
            complexity: vec![],
            linking: None,
            linking_reach: None,
            walled: vec![],
            join_ci: Vec::new(),
            k: 23,
        };
        let (x, y) = &junction_ends(&a)[0];
        assert_eq!((x.pos, x.retained), (400, Retained::Left));
        assert_eq!((y.pos, y.retained), (601, Retained::Right));
        assert_eq!(alt(x, y, 'A', ""), "A[chr1:601[");
        assert_eq!(alt(y, x, 'C', ""), "]chr1:400]C");
    }

    /// Three segments (complex anatomy) give two boundaries, each its own pair.
    #[test]
    fn complex_anatomy_gives_one_pair_per_boundary() {
        use super::super::anatomy::Segment;
        let seg = |rs: i64, re: i64, fwd: bool| Segment {
            q_start: 0,
            q_end: 0,
            chrom: "chr1".into(),
            r_start: rs,
            r_end: re,
            forward: fwd,
            gene: "G".into(),
            gene_idx: 0,
            dist_to_tx: 0,
            strand: '+',
            host: None,
            indels: Vec::new(),
            copies: 1,
        };
        let a = Anatomy {
            segments: vec![seg(0, 10, true), seg(100, 110, false), seg(200, 210, true)],
            unplaced: vec![],
            complexity: vec!["x".into()],
            linking: None,
            linking_reach: None,
            walled: vec![],
            join_ci: Vec::new(),
            k: 23,
        };
        let ends = junction_ends(&a);
        assert_eq!(ends.len(), 2);
        // middle segment is reverse: it is the LATER end of boundary 0 (keeps left, pos
        // r_end) and the EARLIER end of boundary 1 (keeps right, pos r_start+1).
        assert_eq!((ends[0].1.pos, ends[0].1.retained), (110, Retained::Left));
        assert_eq!((ends[1].0.pos, ends[1].0.retained), (101, Retained::Right));
    }

    fn seg(
        chrom: &str,
        q: (usize, usize),
        r: (i64, i64),
        forward: bool,
        gene: &str,
    ) -> super::super::anatomy::Segment {
        super::super::anatomy::Segment {
            q_start: q.0,
            q_end: q.1,
            chrom: chrom.into(),
            r_start: r.0,
            r_end: r.1,
            forward,
            gene: gene.into(),
            gene_idx: 0,
            dist_to_tx: 0,
            strand: '+',
            host: None,
            indels: Vec::new(),
            copies: 1,
        }
    }

    fn anatomy(segments: Vec<super::super::anatomy::Segment>) -> Anatomy {
        Anatomy {
            segments,
            unplaced: vec![],
            complexity: vec![],
            linking: None,
            linking_reach: None,
            walled: vec![],
            join_ci: Vec::new(),
            k: 23,
        }
    }

    fn info_of(b: &JunctionBoundary, i: usize) -> Vec<(&'static str, String)> {
        b.info[i].clone()
    }

    /// Two forward segments overlapping by 2 contig bases (the docs/VCF_OUTPUT.md example):
    /// the earlier, read first, keeps the shared bases at its full extent; the later's POS is
    /// its first base past them; both CIPOS point toward lower coordinates, where the break
    /// can also sit.
    #[test]
    fn microhomology_goes_to_the_segment_read_first() {
        let contig: Vec<u8> = (0..200).map(|i| b"ACGT"[i % 4]).collect();
        let a = anatomy(vec![
            seg("chr1", (0, 102), (1000, 1102), true, "G1"),
            seg("chr2", (100, 200), (5000, 5100), true, "G2"),
        ]);
        let b = &junction_boundaries(&a, Some(&contig), None)[0];
        assert_eq!((b.ends.0.pos, b.ends.0.retained), (1102, Retained::Left));
        assert_eq!((b.ends.1.pos, b.ends.1.retained), (5003, Retained::Right));
        let want = |seq: &str| {
            vec![
                ("CIPOS", "-2,0".to_string()),
                ("HOMLEN", "2".to_string()),
                ("HOMSEQ", seq.to_string()),
            ]
        };
        assert_eq!(info_of(b, 0), want("AC"));
        assert_eq!(info_of(b, 1), want("AC"));
        // Without the contig the length is still known.
        let b = &junction_boundaries(&a, None, None)[0];
        assert_eq!(b.info[0].len(), 2);
    }

    /// Both segments read reverse (two `+` genes on the reverse complement): the chain reads
    /// the contig's reverse complement, so the LATER segment is read first and keeps the
    /// shared bases; the earlier one's POS moves up past them. HOMSEQ is on the forward strand
    /// at each record's POS.
    #[test]
    fn on_a_flipped_contig_the_later_segment_keeps_the_microhomology() {
        let mut contig = vec![b'A'; 200];
        contig[100] = b'G';
        contig[101] = b'T';
        let a = anatomy(vec![
            seg("chr1", (0, 102), (1000, 1102), false, "G1"),
            seg("chr2", (100, 200), (5000, 5100), false, "G2"),
        ]);
        assert!(super::super::anatomy::sense_flip(&a.segments));
        let b = &junction_boundaries(&a, Some(&contig), None)[0];
        // G1 reverse keeps its right; without the shared bases its first kept base is 1003.
        assert_eq!((b.ends.0.pos, b.ends.0.retained), (1003, Retained::Right));
        // G2 reverse keeps its left, at its full extent.
        assert_eq!((b.ends.1.pos, b.ends.1.retained), (5100, Retained::Left));
        for i in 0..2 {
            assert_eq!(
                info_of(b, i),
                vec![
                    ("CIPOS", "-2,0".to_string()),
                    ("HOMLEN", "2".to_string()),
                    ("HOMSEQ", "AC".to_string()),
                ]
            );
        }
        // One reverse (keeps right, mover) and one forward keeper: the intervals point in the
        // directions each end can move.
        let a = anatomy(vec![
            seg("chr1", (0, 102), (1000, 1102), true, "G1"),
            seg("chr2", (100, 200), (5000, 5100), false, "G2"),
        ]);
        // More bases in sense as stored (102 against 100): G1 is read first and keeps them.
        assert!(!super::super::anatomy::sense_flip(&a.segments));
        let b = &junction_boundaries(&a, Some(&contig), None)[0];
        assert_eq!((b.ends.0.pos, b.ends.0.retained), (1102, Retained::Left));
        assert_eq!((b.ends.1.pos, b.ends.1.retained), (5098, Retained::Left));
        assert_eq!(b.info[0][0], ("CIPOS", "-2,0".to_string()));
        assert_eq!(b.info[1][0], ("CIPOS", "0,2".to_string()));
        // G2 reads the reverse strand: its HOMSEQ is the shared bases reverse-complemented.
        assert_eq!(b.info[0][2].1, "GT");
        assert_eq!(b.info[1][2].1, "AC");
    }

    /// A sense-score tie (audit 7 C7-047): G1 read in sense and G2 antisense over equal lengths,
    /// sharing 2 bases. Which end keeps the shared bases, and so each record's POS, is the same
    /// whichever strand the contig was stored on: the tie is broken by the genome (the segment
    /// at the lower chromosome, then position, is read first), not by the stored orientation.
    #[test]
    fn a_sense_tie_gives_the_microhomology_to_the_same_end_on_either_strand() {
        let stored = anatomy(vec![
            seg("chr1", (0, 101), (1000, 1101), true, "G1"),
            seg("chr2", (99, 200), (5000, 5101), false, "G2"),
        ]);
        // The same contig reverse-complemented: segment order and reading direction swap, each
        // query range mirrored on the 200-base contig.
        let flipped = anatomy(vec![
            seg("chr2", (0, 101), (5000, 5101), true, "G2"),
            seg("chr1", (99, 200), (1000, 1101), false, "G1"),
        ]);
        let ends = |a: &Anatomy| {
            let b = &junction_boundaries(a, None, None)[0];
            let mut e = vec![
                (b.ends.0.chrom.clone(), b.ends.0.pos, b.info[0][0].1.clone()),
                (b.ends.1.chrom.clone(), b.ends.1.pos, b.info[1][0].1.clone()),
            ];
            e.sort();
            e
        };
        assert_eq!(ends(&stored), ends(&flipped));
        // The chain reads the same genes in the same order either way.
        assert_eq!(
            stored.chain(),
            flipped.chain(),
            "the chain does not follow the stored strand"
        );
    }

    /// The walls of a junction whose gene A segment is `pair_key.0` (gene index 0) and gene B
    /// segment `pair_key.1` (index 1).
    fn walls(
        a: i64,
        fwd_a: bool,
        b: i64,
        fwd_b: bool,
        a_end: usize,
        b_start: usize,
    ) -> JunctionWalls {
        JunctionWalls {
            gene_a: 0,
            a,
            fwd_a,
            gene_b: 1,
            b,
            fwd_b,
            a_end,
            b_start,
            ci: [(0, 0); 2],
        }
    }

    fn genes(mut a: Anatomy, idx: &[u32]) -> Anatomy {
        for (s, &g) in a.segments.iter_mut().zip(idx) {
            s.gene_idx = g;
        }
        a
    }

    /// C6-002. A substitution 10 bases before the junction ends gene A's last exact seed there:
    /// its segment stops at contig 90 (chr1:1090) and a 10-base gap opens. The wall walk crosses
    /// the substitution: gene A's wall is chr1:1100, its reference spelling the contig up to
    /// offset 100. The junction is written from the walls, exactly (no CIPOS: nothing both
    /// claim); without walls, from the segments, as before.
    #[test]
    fn the_junction_boundary_is_written_from_its_walls() {
        let a = genes(
            anatomy(vec![
                seg("chr1", (0, 90), (1000, 1090), true, "G1"),
                seg("chr2", (100, 200), (5000, 5100), true, "G2"),
            ]),
            &[0, 1],
        );
        let w = walls(1100, true, 5001, true, 100, 100);
        assert_eq!(a.junction_boundary(&w), Some(0));
        let b = &junction_boundaries(&a, None, Some(&w))[0];
        assert_eq!((b.ends.0.pos, b.ends.0.retained), (1100, Retained::Left));
        assert_eq!((b.ends.1.pos, b.ends.1.retained), (5001, Retained::Right));
        assert!(b.info[0].is_empty() && b.info[1].is_empty(), "{b:?}");
        assert_eq!(b.ends.0.gene.as_deref(), Some("G1"));
        let old = &junction_boundaries(&a, None, None)[0];
        assert_eq!((old.ends.0.pos, old.ends.1.pos), (1090, 5001));

        // The same on the B side, both genes read reverse (the contig is the antisense strand of
        // two `+` genes): B's segment starts 10 bases late (contig 110), its wall is its first
        // base past the junction on the reverse strand, the HIGHER coordinate, chr2:5100.
        let a = genes(
            anatomy(vec![
                seg("chr1", (0, 100), (1000, 1100), false, "G1"),
                seg("chr2", (110, 200), (5000, 5090), false, "G2"),
            ]),
            &[0, 1],
        );
        let w = walls(1001, false, 5100, false, 100, 100);
        let b = &junction_boundaries(&a, None, Some(&w))[0];
        assert_eq!((b.ends.0.pos, b.ends.0.retained), (1001, Retained::Right));
        assert_eq!((b.ends.1.pos, b.ends.1.retained), (5100, Retained::Left));
        assert_eq!(junction_boundaries(&a, None, None)[0].ends.1.pos, 5090);
    }

    /// C6-002. Microhomology the walls see and the segments do not (a substitution shortened the
    /// read-first segment): the bases both walls claim (`b_start..a_end`) are the junction's
    /// `HOMLEN`, and the named-breakend convention places them as for a segment overlap.
    #[test]
    fn microhomology_at_the_junction_is_read_off_the_walls() {
        let contig: Vec<u8> = (0..200).map(|i| b"ACGT"[i % 4]).collect();
        let a = genes(
            anatomy(vec![
                seg("chr1", (0, 90), (1000, 1090), true, "G1"),
                seg("chr2", (100, 200), (5000, 5100), true, "G2"),
            ]),
            &[0, 1],
        );
        // Gene A spells the contig through offset 101; gene B from offset 100.
        let w = walls(1102, true, 5001, true, 102, 100);
        assert_eq!(a.boundary_shared(Some(&w)), vec![100..102]);
        assert_eq!(a.boundary_shared(None), vec![100..100]);
        let b = &junction_boundaries(&a, Some(&contig), Some(&w))[0];
        // G1 is read first and keeps the two shared bases at its wall; G2 moves past them.
        assert_eq!((b.ends.0.pos, b.ends.1.pos), (1102, 5003));
        let want = vec![
            ("CIPOS", "-2,0".to_string()),
            ("HOMLEN", "2".to_string()),
            ("HOMSEQ", "AC".to_string()),
        ];
        assert_eq!((b.info[0].clone(), b.info[1].clone()), (want.clone(), want));
        // The junction TSV's columns read the same bases.
        assert_eq!(
            crate::fusion_junctions::fmt_homology(
                Some(&a),
                Some(&contig),
                Some(&w),
                &crate::fusions::frame::ContigFrame::stored(contig.len()),
            ),
            ("2".to_string(), "AC".to_string())
        );
    }

    /// C6-002. Only the boundary the walls lie on is the junction. On an `A::B::A'` contig the
    /// second boundary (B into A again, the reciprocal junction) keeps its segments' ends; a
    /// sliver of B before B's own arm (`A::B(sliver)::B`) puts B's wall at the arm, past the
    /// sliver, so the first boundary is not the walls' and keeps its ends too. A boundary of the
    /// wrong genes never is.
    #[test]
    fn only_the_boundary_the_walls_lie_on_is_written_from_them() {
        let aba = genes(
            anatomy(vec![
                seg("chr1", (0, 90), (1000, 1090), true, "G1"),
                seg("chr2", (100, 300), (5000, 5200), true, "G2"),
                seg("chr1", (300, 400), (1100, 1200), true, "G1"),
            ]),
            &[0, 1, 0],
        );
        let w = walls(1100, true, 5001, true, 100, 100);
        assert_eq!(aba.junction_boundary(&w), Some(0));
        let b = junction_boundaries(&aba, None, Some(&w));
        assert_eq!((b[0].ends.0.pos, b[0].ends.1.pos), (1100, 5001));
        assert_eq!(
            (b[1].ends.clone()),
            junction_ends(&aba)[1].clone(),
            "the reciprocal junction keeps its segment ends"
        );
        let sliver = genes(
            anatomy(vec![
                seg("chr1", (0, 100), (1000, 1100), true, "G1"),
                seg("chr2", (100, 128), (3000, 3028), false, "G2"),
                seg("chr2", (128, 300), (5000, 5172), true, "G2"),
            ]),
            &[0, 1, 1],
        );
        let w = walls(1100, true, 5001, true, 100, 128);
        assert_eq!(sliver.junction_boundary(&w), None);
        assert_eq!(
            junction_boundaries(&sliver, None, Some(&w))
                .into_iter()
                .map(|b| b.ends)
                .collect::<Vec<_>>(),
            junction_ends(&sliver)
        );
        let swapped = genes(
            anatomy(vec![
                seg("chr1", (0, 100), (1000, 1100), true, "G1"),
                seg("chr2", (100, 200), (5000, 5100), true, "G2"),
            ]),
            &[1, 0],
        );
        assert_eq!(
            swapped.junction_boundary(&walls(1100, true, 5001, true, 100, 100)),
            None
        );
    }

    /// C6-024. An `A::B::A'` contig's second boundary (B into A again) that another junction of
    /// the pair is, is written by that junction alone, and only when that junction is written;
    /// the contig's own boundary (the one its walls lie on) is always written.
    #[test]
    fn a_boundary_another_written_junction_carries_is_written_once() {
        use crate::fusion_junctions::{CarriedElsewhere, FurtherBoundary, JunctionCall, Walls};
        let aba = genes(
            anatomy(vec![
                seg("chr1", (0, 100), (1000, 1100), true, "G1"),
                seg("chr2", (100, 190), (5000, 5090), true, "G2"),
                seg("chr1", (190, 300), (1100, 1210), true, "G1"),
            ]),
            &[0, 1, 0],
        );
        // The second boundary: gene B's block on the left, gene A's first k-mer at 190.
        let further = |pos: usize, left_is_a: bool, by: usize| CarriedElsewhere {
            boundary: FurtherBoundary {
                pos,
                left_is_a,
                walls: Walls::default(),
                interval: None,
            },
            by,
        };
        let call = |carried: Vec<CarriedElsewhere>| JunctionCall {
            isoform_idx: 1,
            n_isoforms: 2,
            contig_idx: 0,
            contig_len: 300,
            junction: 100,
            n_spanning: 10,
            n_straddling: 0,
            spanning: Default::default(),
            n_contigs_merged: 1,
            complete_members: Vec::new(),
            n_independent: 0,
            panel_unique_arm: None,
            bp_a: Some(1100),
            bp_b: Some(5001),
            fwd_a: Some(true),
            fwd_b: Some(true),
            interval: Some((99, 100)),
            overlap: Some(0),
            carried_elsewhere: carried,
            readings_ci: None,
        };
        let pk = (0, 1);
        let c = call(vec![further(190, false, 0)]);
        assert_eq!(
            written_elsewhere(&c, &aba, pk, &|j| [true, true][j]),
            vec![1]
        );
        // The junction that carries it is not written: this contig still writes it.
        assert!(written_elsewhere(&c, &aba, pk, &|j| [false, true][j]).is_empty());
        // Nothing carried elsewhere: both boundaries written, as before.
        assert!(written_elsewhere(&call(vec![]), &aba, pk, &|j| [true, true][j]).is_empty());
        // A further boundary of the wrong genes, or at an offset no boundary holds, is no
        // boundary of this anatomy; one claiming the walls' own boundary is never skipped.
        for odd in [
            further(190, true, 0),
            further(350, false, 0),
            further(100, true, 0),
        ] {
            assert!(
                written_elsewhere(&call(vec![odd]), &aba, pk, &|j| [true, true][j]).is_empty(),
                "{odd:?}"
            );
        }
        assert_eq!(aba.boundary_at(1, 0, 190), Some(1));
        assert_eq!(aba.boundary_at(0, 1, 100), Some(0));
        assert_eq!(aba.boundary_at(0, 1, 190), None);
    }

    /// C6-002. The walls' contig offsets come back out of the junction interval and overlap that
    /// `contig_geometry` builds from them, whichever way the walls fall: apart (microhomology),
    /// meeting, or crossed (bases neither spells).
    #[test]
    fn the_walls_contig_offsets_invert_the_junction_interval() {
        // (first base gene A does not spell, last base gene B does not spell)
        for (ax, bx) in [(104usize, 99usize), (100, 99), (100, 108), (97, 99)] {
            let c = crate::fusion_junctions::JunctionCall {
                isoform_idx: 0,
                n_isoforms: 1,
                contig_idx: 0,
                contig_len: 200,
                junction: 100,
                n_spanning: 3,
                n_straddling: 0,
                spanning: Default::default(),
                n_contigs_merged: 1,
                complete_members: Vec::new(),
                n_independent: 0,
                panel_unique_arm: None,
                bp_a: Some(1000),
                bp_b: Some(5000),
                fwd_a: Some(true),
                fwd_b: Some(false),
                interval: Some(super::super::contig_geometry::crossing_interval(bx, ax)),
                overlap: Some(ax as i64 - bx as i64 - 1),
                carried_elsewhere: Vec::new(),
                readings_ci: None,
            };
            let w = c.contig_walls((3, 7)).unwrap();
            assert_eq!((w.a_end, w.b_start), (ax, bx + 1), "ax {ax} bx {bx}");
            assert_eq!(
                (w.gene_a, w.a, w.fwd_a, w.gene_b, w.b, w.fwd_b),
                (3, 1000, true, 7, 5000, false)
            );
            let mut no_overlap = c;
            no_overlap.overlap = None;
            assert!(no_overlap.contig_walls((3, 7)).is_none());
        }
    }

    /// C6-005 / C6-002. Crossed walls: a stretch of contig bases neither gene's reference spells
    /// lies between them (gene A spells the contig up to offset 97, gene B from 100: a
    /// substitution 3 bases before the junction, or 3 untemplated bases). Both POS stay at the
    /// walls, and both records carry CIPOS spanning the 3 bases, pointing away from the side each
    /// keeps; no HOMLEN or HOMSEQ (nothing is shared), and ALT is unchanged. The same with both
    /// genes read reverse, and with the stretch on B's side.
    #[test]
    fn a_stretch_neither_reference_spells_is_cipos_on_both_records() {
        let contig: Vec<u8> = (0..200).map(|i| b"ACGT"[i % 4]).collect();
        let fwd = genes(
            anatomy(vec![
                seg("chr1", (0, 90), (1000, 1090), true, "G1"),
                seg("chr2", (100, 200), (5000, 5100), true, "G2"),
            ]),
            &[0, 1],
        );
        let w = walls(1097, true, 5001, true, 97, 100);
        assert_eq!(fwd.junction_boundary(&w), Some(0));
        assert_eq!(
            fwd.boundary_shared(Some(&w)),
            vec![100..100],
            "nothing shared"
        );
        let b = &junction_boundaries(&fwd, Some(&contig), Some(&w))[0];
        assert_eq!((b.ends.0.pos, b.ends.0.retained), (1097, Retained::Left));
        assert_eq!((b.ends.1.pos, b.ends.1.retained), (5001, Retained::Right));
        assert_eq!(b.info[0], vec![("CIPOS", "0,3".to_string())]);
        assert_eq!(b.info[1], vec![("CIPOS", "-3,0".to_string())]);
        assert_eq!(alt(&b.ends.0, &b.ends.1, 'N', ""), "N[chr2:5001[");
        assert_eq!(alt(&b.ends.1, &b.ends.0, 'N', ""), "]chr1:1097]N");

        // Both genes reverse: gene A keeps its right (its bases lie above the wall), gene B its
        // left; each interval still points into the stretch.
        let rev = genes(
            anatomy(vec![
                seg("chr1", (0, 97), (1003, 1100), false, "G1"),
                seg("chr2", (100, 200), (5000, 5100), false, "G2"),
            ]),
            &[0, 1],
        );
        let w = walls(1004, false, 5100, false, 97, 100);
        let b = &junction_boundaries(&rev, Some(&contig), Some(&w))[0];
        assert_eq!((b.ends.0.pos, b.ends.0.retained), (1004, Retained::Right));
        assert_eq!((b.ends.1.pos, b.ends.1.retained), (5100, Retained::Left));
        assert_eq!(b.info[0], vec![("CIPOS", "-3,0".to_string())]);
        assert_eq!(b.info[1], vec![("CIPOS", "0,3".to_string())]);

        // Walls that meet (no stretch) stay exact; a shared stretch keeps the HOMLEN convention.
        let w = walls(1100, true, 5001, true, 100, 100);
        let b = &junction_boundaries(&fwd, Some(&contig), Some(&w))[0];
        assert!(b.info[0].is_empty() && b.info[1].is_empty(), "{b:?}");
        let w = walls(1102, true, 5001, true, 102, 100);
        let b = &junction_boundaries(&fwd, Some(&contig), Some(&w))[0];
        assert_eq!(b.info[0][1], ("HOMLEN", "2".to_string()));

        // A boundary that is not the walls' (no walls) keeps inserted bases exact.
        let b = &junction_boundaries(&fwd, Some(&contig), None)[0];
        assert!(b.info[0].is_empty() && b.info[1].is_empty(), "{b:?}");
    }

    /// A junction whose contig did not decompose is written from its walls alone: each end at
    /// its gene's wall (the junction TSV's `breakpoint_a`/`breakpoint_b`) keeping the side its
    /// bases lie on; bases both walls claim give both ends `CIPOS` toward the other wall plus
    /// `HOMLEN`/`HOMSEQ` (HOMSEQ on the forward strand at each end); crossed walls give `CIPOS`
    /// into the stretch; a missing wall gives no boundary at all.
    #[test]
    fn an_undecomposed_junction_is_placed_from_its_walls() {
        let index = FusionIndex {
            kmer_to_gene: HashMap::new(),
            gene_names: vec!["G0".into(), "G1".into()],
            gene_chroms: vec!["chr1".into(), "chr2".into()],
            gene_strands: vec!['+', '+'],
            gene_tx_start: vec![0, 0],
            gene_tx_end: vec![0, 0],
            has_strand: true,
            unique_kmers: None,
            gene_unique_total: None,
            multi_copy_kmers: None,
        };
        // `ax`: the first contig base gene A does not spell; `bx`: the last gene B does not.
        let call = |ax: usize, bx: usize, fwd_b: bool| JunctionCall {
            isoform_idx: 0,
            n_isoforms: 1,
            contig_idx: 0,
            contig_len: 200,
            junction: 100,
            n_spanning: 3,
            n_straddling: 0,
            spanning: Default::default(),
            n_contigs_merged: 1,
            complete_members: Vec::new(),
            n_independent: 0,
            panel_unique_arm: None,
            bp_a: Some(1100),
            bp_b: Some(if fwd_b { 5001 } else { 5100 }),
            fwd_a: Some(true),
            fwd_b: Some(fwd_b),
            interval: Some(super::super::contig_geometry::crossing_interval(bx, ax)),
            overlap: Some(ax as i64 - bx as i64 - 1),
            carried_elsewhere: Vec::new(),
            readings_ci: None,
        };
        let contig: Vec<u8> = (0..200).map(|i| b"ACGT"[i % 4]).collect();
        let pk = (0, 1);
        let at = |c: &JunctionCall| wall_boundary(c, pk, &index, Some(&contig)).unwrap();
        // A clean join: the walls, nothing else.
        let b = at(&call(100, 99, true));
        assert_eq!(
            (&b.ends.0.chrom[..], b.ends.0.pos, b.ends.0.retained),
            ("chr1", 1100, Retained::Left)
        );
        assert_eq!(
            (&b.ends.1.chrom[..], b.ends.1.pos, b.ends.1.retained),
            ("chr2", 5001, Retained::Right)
        );
        assert_eq!(
            (b.ends.0.gene.as_deref(), b.ends.1.gene.as_deref()),
            (Some("G0"), Some("G1"))
        );
        assert!(b.info[0].is_empty() && b.info[1].is_empty(), "{b:?}");
        assert_eq!(alt(&b.ends.0, &b.ends.1, 'N', ""), "N[chr2:5001[");
        // Two bases both genes spell (contig 100..102, "AC"): neither end moves; each may give
        // them up, toward the other wall.
        let b = at(&call(102, 99, true));
        assert_eq!((b.ends.0.pos, b.ends.1.pos), (1100, 5001));
        let homology = |cipos: &str, seq: &str| {
            vec![
                ("CIPOS", cipos.to_string()),
                ("HOMLEN", "2".to_string()),
                ("HOMSEQ", seq.to_string()),
            ]
        };
        assert_eq!(b.info[0], homology("-2,0", "AC"));
        assert_eq!(b.info[1], homology("0,2", "AC"));
        // Gene B read reverse: it keeps its left, so it gives them up toward lower coordinates,
        // and its HOMSEQ is the bases on the forward strand at its POS.
        let b = at(&call(102, 99, false));
        assert_eq!((b.ends.1.pos, b.ends.1.retained), (5100, Retained::Left));
        assert_eq!(b.info[1], homology("-2,0", "GT"));
        // Crossed walls, 3 bases neither spells: each end may extend into them.
        let b = at(&call(97, 99, true));
        assert_eq!(b.info[0], vec![("CIPOS", "0,3".to_string())]);
        assert_eq!(b.info[1], vec![("CIPOS", "-3,0".to_string())]);
        // A wall missing on either side: no boundary.
        let mut c = call(100, 99, true);
        c.bp_b = None;
        assert!(wall_boundary(&c, pk, &index, Some(&contig)).is_none());
    }

    /// A one-wall junction's single breakend (Mark, 2026-10-13): from its one wall, keeping the
    /// side its gene's bases lie on, with that wall's pair-key side for the `ID`; `ALT` `t.` when
    /// it keeps its left, `.t` its right. Nothing with both walls (that is a BND pair) or with
    /// neither (no coordinate), nor from a wall with no side.
    #[test]
    fn a_single_breakend_is_written_from_the_one_known_wall() {
        let index = FusionIndex {
            kmer_to_gene: HashMap::new(),
            gene_names: vec!["G0".into(), "G1".into()],
            gene_chroms: vec!["chr1".into(), "chr2".into()],
            gene_strands: vec!['+', '+'],
            gene_tx_start: vec![0, 0],
            gene_tx_end: vec![0, 0],
            has_strand: true,
            unique_kmers: None,
            gene_unique_total: None,
            multi_copy_kmers: None,
        };
        let call = |a: Option<(i64, bool)>, b: Option<(i64, bool)>| JunctionCall {
            isoform_idx: 0,
            n_isoforms: 1,
            contig_idx: 0,
            contig_len: 200,
            junction: 100,
            n_spanning: 3,
            n_straddling: 0,
            spanning: Default::default(),
            n_contigs_merged: 1,
            complete_members: Vec::new(),
            n_independent: 0,
            panel_unique_arm: None,
            bp_a: a.map(|w| w.0),
            bp_b: b.map(|w| w.0),
            fwd_a: a.map(|w| w.1),
            fwd_b: b.map(|w| w.1),
            interval: None,
            overlap: None,
            carried_elsewhere: Vec::new(),
            readings_ci: None,
        };
        let pk = (0, 1);
        let at = |c: &JunctionCall| known_wall_end(c, pk, &index);
        let got = |a, b| {
            at(&call(a, b)).map(|(side, e)| (side, e.chrom, e.pos, e.retained, e.gene.unwrap()))
        };
        // Gene A's wall only: `:0`; forward keeps its left (`t.`), reverse its right (`.t`).
        assert_eq!(
            got(Some((1100, true)), None),
            Some((0, "chr1".into(), 1100, Retained::Left, "G0".into()))
        );
        assert_eq!(
            got(Some((1100, false)), None),
            Some((0, "chr1".into(), 1100, Retained::Right, "G0".into()))
        );
        // Gene B's wall only: `:1`; forward keeps its right, reverse its left.
        assert_eq!(
            got(None, Some((5001, true))),
            Some((1, "chr2".into(), 5001, Retained::Right, "G1".into()))
        );
        assert_eq!(
            got(None, Some((5100, false))),
            Some((1, "chr2".into(), 5100, Retained::Left, "G1".into()))
        );
        // Both walls (a pair, `wall_boundary`) or neither (no coordinate): no single breakend.
        assert!(got(Some((1100, true)), Some((5001, true))).is_none());
        assert!(got(None, None).is_none());
        // A wall with no side has no retained side, so no ALT.
        let mut c = call(Some((1100, true)), None);
        c.fwd_a = None;
        assert!(at(&c).is_none());
        // The ALT forms, VCF 4.2 single breakends.
        let e = |retained| End {
            chrom: "chr1".into(),
            pos: 10,
            retained,
            gene: None,
        };
        assert_eq!(single_alt(&e(Retained::Left), 'A'), "A.");
        assert_eq!(single_alt(&e(Retained::Right), 'G'), ".G");
    }

    /// The `##FILTER` descriptions (audit 6, C6-032): the vocabulary's meaning, capitalised, with
    /// the threshold in force; a gate the run switches off is not declared; `nobreakpoint` is the
    /// sequence rule.
    #[test]
    fn filter_descriptions_state_the_rule_and_the_threshold_in_force() {
        let index = FusionIndex {
            kmer_to_gene: HashMap::new(),
            gene_names: vec![],
            gene_chroms: vec![],
            gene_strands: vec![],
            gene_tx_start: vec![],
            gene_tx_end: vec![],
            has_strand: true,
            unique_kmers: None,
            gene_unique_total: None,
            multi_copy_kmers: None,
        };
        let mut params = ContigFilterParams {
            min_fragments: 3,
            min_coherent: 0,
            max_dup_ratio: Some(1.0),
            max_mm_rate: Some(0.005),
            min_arm_run: 6,
            min_distinct_starts: 2,
            require_breakpoint: true,
        };
        let empty_j = HashMap::new();
        let empty_v = HashMap::new();
        let empty_a = HashMap::new();
        let empty_c = HashMap::new();
        let empty_m = HashMap::new();
        let empty_e = HashMap::new();
        let no_vafs = super::super::vaf::Vafs {
            calls: Vec::new(),
            junctions: Vec::new(),
        };
        let desc_n = |id: &str, p: &ContigFilterParams, min_junction_spanning_molecules: u32| {
            let meaning = FILTER_IDS.iter().find(|f| f.0 == id).unwrap().1;
            let inp = VcfInputs {
                sample_id: "S",
                reference: Path::new("ref.fa"),
                provenance: &[],
                records: &[],
                junctions: &empty_j,
                verdicts: &empty_v,
                representatives: &HashMap::new(),
                min_junction_spanning_molecules,
                contig_params: p,
                contig_mm: &empty_m,
                anatomy: &empty_a,
                contigs: &empty_c,
                vafs: &no_vafs,
                with_vaf: false,
                breakends: None,
                include_lone_breakends: false,
                index: &index,
                named: None,
                name_min_molecules: 4,
                name_margin: 2,
                contig_ev: &empty_e,
                geometry: &crate::fusions::Geometry::default(),
                call_rows: &[],
            };
            filter_description(id, meaning, &inp)
        };
        let desc = |id: &str, p: &ContigFilterParams| desc_n(id, p, 3);
        let nb = desc("nobreakpoint", &params).unwrap();
        // Both rules of the one-locus verdict (`contig_geometry::one_locus_either`).
        assert!(
            nb.starts_with(
                "One locus, not a junction (KS_ONE_LOCUS is yes; the contigs FASTA's one_locus): \
                 a gene's reference spells the contig from its run to the contig's end, or, read \
                 against both genes' references, explains it across the junction"
            ),
            "{nb}"
        );
        assert!(
            nb.ends_with("; in force: --require-breakpoint true"),
            "{nb}"
        );
        assert!(!nb.contains("align"), "{nb}");
        assert!(desc("lowfrag", &params)
            .unwrap()
            .ends_with("than --min-contig-molecules; in force: --min-contig-molecules 3"));
        assert!(desc("mismatch", &params)
            .unwrap()
            .ends_with("; in force: --max-contig-mm-rate 0.005"));
        // The spanning gate reads the molecules the support floor reads (audit 7 C7-004): at or
        // below --min-contig-molecules it cannot fail a junction its verdict passed, so neither
        // of its FILTERs can fire or is declared (docs audit send-back 3); above it, both are.
        for id in ["junction_spanning", "junction_span"] {
            assert_eq!(desc(id, &params), None, "{id} at spanning 3, fragments 3");
            assert!(
                desc_n(id, &params, 4)
                    .unwrap()
                    .ends_with("; in force: --min-junction-spanning-molecules 4"),
                "{id} at spanning 4, fragments 3"
            );
        }
        // No threshold: always declared, no suffix.
        assert!(!desc("undecomposed", &params).unwrap().contains("in force"));
        // Off, or unable to fire: not declared.
        assert_eq!(
            desc("highdup", &params),
            None,
            "a ratio below 1 cannot exceed 1"
        );
        assert_eq!(desc("lowcoherence", &params), None);
        assert_eq!(desc("cert-fail", &params), None, "naming did not run");
        params.require_breakpoint = false;
        params.min_fragments = 0;
        assert_eq!(desc("nobreakpoint", &params), None);
        assert_eq!(desc("lowfrag", &params), None);
        // With the support floor off, the spanning gate is the only floor, so it can fire.
        assert!(desc("junction_spanning", &params)
            .unwrap()
            .ends_with("; in force: --min-junction-spanning-molecules 3"));
        assert_eq!(desc_n("junction_span", &params, 0), None, "the gate off");
    }

    /// Inserted bases between the segments (no walls) are not homology: both positions exact,
    /// no CIPOS/HOMLEN/HOMSEQ.
    #[test]
    fn inserted_bases_leave_the_junction_exact() {
        let contig = vec![b'A'; 200];
        let a = anatomy(vec![
            seg("chr1", (0, 100), (1000, 1100), true, "G1"),
            seg("chr2", (108, 200), (5000, 5092), true, "G2"),
        ]);
        let b = &junction_boundaries(&a, Some(&contig), None)[0];
        assert_eq!((b.ends.0.pos, b.ends.1.pos), (1100, 5001));
        assert!(b.info[0].is_empty() && b.info[1].is_empty());
        assert_eq!(junction_ends(&a), vec![b.ends.clone()]);
    }

    /// C6-009: the bases between a pair's two ends that neither reference spells go into `ALT`
    /// (VCF 4.2 §5.4: `tINS[p[`, `]p]INSt`, `tINS]p]`, `[p[INSt`), each record reading them on its
    /// own forward strand. The spec's own example first, then the two self-paired forms, where
    /// the second record reads them reverse-complemented.
    #[test]
    fn inserted_bases_go_into_alt_on_each_records_forward_strand() {
        let l = |c, p| end(c, p, Retained::Left);
        let r = |c, p| end(c, p, Retained::Right);
        // VCF 4.2 §5.4: 13:123456 (C) joined to 2:321682 (T) through AGTNNNNNCA.
        assert_eq!(
            pair_alts(
                &(l("13", 123456), r("2", 321682)),
                b"AGTNNNNNCA",
                ('C', 'T')
            ),
            [
                "CAGTNNNNNCA[2:321682[".to_string(),
                "]13:123456]AGTNNNNNCAT".to_string()
            ]
        );
        // Both keep their left: reading on, the second end is reached on its reverse strand.
        assert_eq!(
            pair_alts(&(l("1", 100), l("2", 200)), b"AAC", ('G', 'T')),
            ["GAAC]2:200]".to_string(), "TGTT]1:100]".to_string()]
        );
        // Both keep their right: the first end is left on its reverse strand.
        assert_eq!(
            pair_alts(&(r("1", 100), r("2", 200)), b"AAC", ('G', 'T')),
            ["[2:200[GTTG".to_string(), "[1:100[AACT".to_string()]
        );
        // The first keeps its right, the second its left: both reverse.
        assert_eq!(
            pair_alts(&(r("1", 100), l("2", 200)), b"AAC", ('G', 'T')),
            ["]2:200]GTTG".to_string(), "TGTT[1:100[".to_string()]
        );
        // No bases: the plain forms, lower-case contig bases written upper-case.
        let e = (l("1", 100), r("2", 200));
        assert_eq!(
            pair_alts(&e, b"", ('G', 'T')),
            [alt(&e.0, &e.1, 'G', ""), alt(&e.1, &e.0, 'T', "")]
        );
        assert_eq!(pair_alts(&e, b"ac", ('G', 'T'))[0], "GAC[2:200[");
    }

    /// C6-009: a boundary carries the contig bases between its two ends, read from `ends.0` to
    /// `ends.1`: the stretch between crossed walls at the junction's own boundary, the gap
    /// between two segments where no walls lie; nothing where the ends meet or share bases. The
    /// records' `ALT`s then rebuild the contig across the join on both strand combinations.
    #[test]
    fn a_boundary_carries_the_bases_between_its_ends_into_alt() {
        let contig: Vec<u8> = (0..200).map(|i| b"ACGT"[i % 4]).collect();
        let fwd = genes(
            anatomy(vec![
                seg("chr1", (0, 90), (1000, 1090), true, "G1"),
                seg("chr2", (100, 200), (5000, 5100), true, "G2"),
            ]),
            &[0, 1],
        );
        // Crossed walls: contig 97..100 ("CGT") neither gene spells.
        let w = walls(1097, true, 5001, true, 97, 100);
        let b = &junction_boundaries(&fwd, Some(&contig), Some(&w))[0];
        assert_eq!(b.inserted, b"CGT".to_vec());
        assert_eq!(
            pair_alts(&b.ends, &b.inserted, ('N', 'N')),
            ["NCGT[chr2:5001[".to_string(), "]chr1:1097]CGTN".to_string()]
        );
        // Both genes reverse: on the forward strand the stretch reads ACG.
        let rev = genes(
            anatomy(vec![
                seg("chr1", (0, 97), (1003, 1100), false, "G1"),
                seg("chr2", (100, 200), (5000, 5100), false, "G2"),
            ]),
            &[0, 1],
        );
        let w = walls(1004, false, 5100, false, 97, 100);
        let b = &junction_boundaries(&rev, Some(&contig), Some(&w))[0];
        assert_eq!(b.inserted, b"CGT".to_vec());
        assert_eq!(
            pair_alts(&b.ends, &b.inserted, ('N', 'N')),
            ["]chr2:5100]ACGN".to_string(), "NACG[chr1:1004[".to_string()]
        );
        // Walls that meet, or share bases: nothing inserted.
        let w = walls(1100, true, 5001, true, 100, 100);
        assert!(junction_boundaries(&fwd, Some(&contig), Some(&w))[0]
            .inserted
            .is_empty());
        let w = walls(1102, true, 5001, true, 102, 100);
        assert!(junction_boundaries(&fwd, Some(&contig), Some(&w))[0]
            .inserted
            .is_empty());
        // No walls: the segments' gap, contig 90..100.
        let b = &junction_boundaries(&fwd, Some(&contig), None)[0];
        assert_eq!(b.inserted, contig[90..100].to_vec());
        // Overlapping segments (shared bases): nothing.
        let ov = anatomy(vec![
            seg("chr1", (0, 102), (1000, 1102), true, "G1"),
            seg("chr2", (100, 200), (5000, 5100), true, "G2"),
        ]);
        assert!(junction_boundaries(&ov, Some(&contig), None)[0]
            .inserted
            .is_empty());
        // No contig to read: the length is still written, as N.
        let b = &junction_boundaries(&fwd, None, Some(&walls(1097, true, 5001, true, 97, 100)))[0];
        assert_eq!(b.inserted, b"NNN".to_vec());
    }

    /// C6-009 on a named breakend: its untemplated bases, read from the gene wall toward the
    /// partner, go into both records' `ALT`, on each record's forward strand.
    #[test]
    fn a_named_breakends_untemplated_bases_go_into_alt() {
        // Gene keeps its left (foreign follows it), tail runs + at the partner.
        let mut c = super::super::named::geometry_only(0, 1, 1, '+');
        c.untemplated = "GAT".into();
        let ends = named_ends(&c, "G0", "G1");
        assert_eq!(
            pair_alts(&ends, c.untemplated.as_bytes(), ('N', 'N')),
            ["NGAT[chr2:5000[".to_string(), "]chr1:1000]GATN".to_string()]
        );
        // Gene keeps its right, tail runs - at the partner: both reverse.
        let mut c = super::super::named::geometry_only(0, 1, -1, '-');
        c.untemplated = "GAT".into();
        let ends = named_ends(&c, "G0", "G1");
        assert_eq!(
            pair_alts(&ends, c.untemplated.as_bytes(), ('N', 'N')),
            ["]chr2:5000]ATCN".to_string(), "NATC[chr1:1000[".to_string()]
        );
    }

    /// DEC-7 (a), C6-025: `KS_ANATOMY=complex` means one or more complexity reasons, and the
    /// record lists them in `KS_ANATOMY_REASONS`, comma-separated in the anatomy's order; a
    /// `simple` anatomy carries none. The header's declarations say exactly what triggers each.
    #[test]
    fn a_complex_anatomy_lists_its_reasons() {
        let mut a = anatomy(vec![
            seg("chr1", (0, 100), (1000, 1100), true, "G1"),
            seg("chr2", (100, 200), (5000, 5100), true, "G2"),
        ]);
        assert_eq!(anatomy_info(&a), vec![("KS_ANATOMY", "simple".to_string())]);
        a.complexity = vec!["insertion:12bp".into(), "off_transcript:G2:194kb".into()];
        assert_eq!(
            anatomy_info(&a),
            vec![
                ("KS_ANATOMY", "complex".to_string()),
                (
                    "KS_ANATOMY_REASONS",
                    "insertion:12bp,off_transcript:G2:194kb".to_string()
                ),
            ]
        );
        let decl = |id: &str| INFO_FIELDS.iter().find(|f| f.0 == id).unwrap().3;
        let reasons = decl("KS_ANATOMY_REASONS");
        for trigger in [
            "insertion:",
            "unplaced_end:",
            "inversion",
            "antisense:",
            "segments:",
            "off_transcript:",
            "single_gene:",
            "linking_fragments:",
        ] {
            assert!(reasons.contains(trigger), "{trigger} undeclared: {reasons}");
        }
        assert!(decl("KS_ANATOMY").contains("KS_ANATOMY_REASONS"));
    }
}
