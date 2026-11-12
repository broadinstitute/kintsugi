//! The report's "contig against a simple join" dot plot. Display only: nothing here is read
//! by any verdict, and no call can change with it.
//!
//! The x-axis is the event as a simple translocation would make it, in transcription order:
//! the first gene's reference read toward its break, cut at the contig's own wall, then the
//! second gene's reference read away from its wall. The y-axis is the junction contig read in
//! the same direction. A contig that is exactly that join is one unbroken diagonal; anything
//! else (an inverted piece, a duplicated stretch, sequence from between the two break ends or
//! from elsewhere) breaks it. The page does the word matching and binning when a contig is
//! selected; this module only cuts and embeds the two reference windows.
//!
//! - **Breaks.** The contig's walls (`contig_geometry`): gene A's last base before the
//!   junction, gene B's first base after it. Without both there is nowhere to cut, and the
//!   plot says so instead of drawing.
//! - **Windows.** [`JOIN_HALF`] reference bases on the side of each wall the contig's own bases
//!   lie on (the strand each gene's run reads), read in the contig's direction, so the two
//!   windows concatenated are the join as the contig would spell it with nothing added.
//! - **Direction.** The contig is shown in the orientation that reads its genes in
//!   transcriptional sense (its own 5'->3' verdict, the junction's `Orientations::junction`);
//!   when the contig cannot say, the pair's order decides (its PASS junctions' shared verdict,
//!   `Orientations::pair`), and failing that gene-index order, which names no 5' gene. The gene
//!   shown first is the junction's own 5' gene whenever either reading named one, as its junction
//!   row says. A contig that, read in sense, starts with the 3' gene of a pair that HAS one order
//!   is a reciprocal-type junction and is drawn against the reversed join (the pair's 3' gene
//!   toward its break, then its 5' gene away from it) — the same windows, read the other way. A
//!   pair with no single order (none oriented, or both orders observed) gives a contig nothing to
//!   contradict, so none of its contigs is reciprocal-type (audit 6 C6-036).
//!
//! Reference sequence only: no read alignment is consulted.

use serde::Serialize;

use super::contig_geometry::{ContigGeometry, FivePrime};

/// Reference bases embedded on each side of the junction.
pub(crate) const JOIN_HALF: usize = 700;
/// Reference bases fetched on each side for the report's zoomed-out view: the `JOIN_HALF`
/// window plus the bases beyond it ([`JoinSide::far`]).
pub(crate) const JOIN_WIDE: usize = 7000;

/// One gene's half of the join, in DISPLAY order (left to right on the x-axis).
#[derive(Serialize, Debug, Clone, PartialEq, Eq)]
pub struct JoinSide {
    pub gene: String,
    pub chrom: String,
    /// The gene's transcription strand ('+', '-', or '.').
    pub strand: char,
    /// 1-based reference coordinate of the base next to the junction (the wall).
    pub wall: i64,
    /// Reference coordinate change per base moving right along the x-axis: +1 when the window
    /// reads the forward strand, -1 when it reads the reverse complement.
    pub dir: i8,
    /// The window's bases, uppercase, in display order.
    pub seq: String,
    /// The reference beyond the window, away from the junction, in display order: the left
    /// side reads `far + seq`, the right side `seq + far`. Empty unless [`split_wide`] made it.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub far: String,
}

impl JoinSide {
    /// Reference coordinate of the window's base at display offset `i` (0-based). The left
    /// window ends at its wall, the right window starts at it.
    #[cfg(test)]
    pub(crate) fn coord(&self, i: usize, left: bool) -> i64 {
        let n = self.seq.len() as i64;
        let i = i as i64;
        let d = self.dir as i64;
        if left {
            self.wall - d * (n - 1 - i)
        } else {
            self.wall + d * i
        }
    }
}

/// The join plot's data for one junction contig: either the two windows, or why there is no
/// plot.
#[derive(Serialize, Debug, Clone, PartialEq, Eq)]
pub struct JoinPlot {
    /// Set when there is no plot: the reason, for the panel to show.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub why: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub left: Option<JoinSide>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub right: Option<JoinSide>,
    /// The y-axis is the contig's reverse complement (the stored contig read the other way).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub flip: bool,
    /// The pair has one 5'->3' order and the contig, read in its own sense, starts with that
    /// order's 3' gene: drawn against the reversed join. Never set when the pair has no order.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub reciprocal: bool,
    /// The pair's order: `pair` (its PASS junctions agree on one) or `index` (they do not, or
    /// none is oriented). With `index` and no `sense`, nothing named a 5' gene: gene-index order,
    /// A first, and the page labels neither gene 5' or 3'.
    pub order: &'static str,
    /// The contig's own sequence read both genes in sense and set the direction; otherwise the
    /// pair's order (or index order) put its 5' gene first.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub sense: bool,
}

impl JoinPlot {
    pub(crate) fn none(why: impl Into<String>) -> Self {
        JoinPlot {
            why: Some(why.into()),
            left: None,
            right: None,
            flip: false,
            reciprocal: false,
            order: "index",
            sense: false,
        }
    }
}

/// How the contig is displayed: (reverse-complement it, it is reciprocal-type, the pair's
/// order source). The contig's own 5'->3' verdict (`Some(true)`: it reads A then B in sense;
/// `Some(false)`: its reverse complement reads B then A in sense) decides the direction;
/// without one, the pair's order puts its 5' gene first, and without that, gene-index order
/// (A first). Reciprocal-type only when the pair HAS an order and the contig's own verdict
/// contradicts it: with no pair order there is nothing to contradict, and a contig without a
/// verdict is drawn in the pair's order.
pub(crate) fn display_orientation(
    contig: FivePrime,
    pair: FivePrime,
) -> (bool, bool, &'static str) {
    let flip = match (contig, pair) {
        (Some(c), _) => !c,
        (None, Some(p)) => !p,
        (None, None) => false,
    };
    let order = if pair.is_some() { "pair" } else { "index" };
    let reciprocal = matches!((contig, pair), (Some(c), Some(p)) if c != p);
    (flip, reciprocal, order)
}

/// What one gene contributes: its name, chromosome, strand, wall and run strand.
pub(crate) struct GeneAt<'a> {
    pub name: &'a str,
    pub chrom: &'a str,
    pub strand: char,
}

fn revcomp_str(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

/// One gene's window in CONTIG order. `before_junction`: the gene lies left of the junction on
/// the contig (gene A), so its window ends at the wall; otherwise it starts there. `fwd`: the
/// contig spells the gene's forward strand. `fetch(chrom, lo, hi)` reads 1-based inclusive
/// reference bases (shorter at a chromosome end, `None` when unreadable).
fn contig_window(
    g: &GeneAt,
    wall: i64,
    fwd: bool,
    before_junction: bool,
    half: usize,
    fetch: &mut dyn FnMut(&str, i64, i64) -> Option<Vec<u8>>,
) -> Option<JoinSide> {
    let h = half as i64;
    // Gene A forward: the contig's bases are the reference up to the wall. Reverse: from the
    // wall up, read as the reverse complement. Gene B mirrors it.
    let ref_below_wall = fwd == before_junction;
    let (lo, hi) = if ref_below_wall {
        ((wall - h + 1).max(1), wall)
    } else {
        (wall, wall + h - 1)
    };
    let mut bases = fetch(g.chrom, lo, hi)?;
    if bases.is_empty() {
        return None;
    }
    bases.make_ascii_uppercase();
    // A window cut short by a chromosome end must still end (A) or start (B) at the wall.
    if ref_below_wall && lo + bases.len() as i64 - 1 != wall {
        return None;
    }
    let seq = if fwd { bases } else { revcomp_str(&bases) };
    Some(JoinSide {
        gene: g.name.to_string(),
        chrom: g.chrom.to_string(),
        strand: g.strand,
        wall,
        dir: if fwd { 1 } else { -1 },
        seq: String::from_utf8_lossy(&seq).into_owned(),
        far: String::new(),
    })
}

/// A plot cut with windows wider than `half`: each side keeps the `half` bases next to the
/// junction in `seq` and moves the rest into `far`, so `seq` is what a `half` cut gives.
pub(crate) fn split_wide(mut p: JoinPlot, half: usize) -> JoinPlot {
    if let Some(l) = p.left.as_mut() {
        if l.seq.len() > half {
            let cut = l.seq.len() - half;
            l.far = l.seq[..cut].to_string();
            l.seq = l.seq[cut..].to_string();
        }
    }
    if let Some(r) = p.right.as_mut() {
        if r.seq.len() > half {
            r.far = r.seq[half..].to_string();
            r.seq.truncate(half);
        }
    }
    p
}

/// The join plot of one junction contig of pair (A, B): `geom` is the contig's geometry, `pair`
/// the pair's 5'->3' order, `fetch` the reference (`None`: no `--reference`).
pub(crate) fn join_plot(
    a: &GeneAt,
    b: &GeneAt,
    geom: &ContigGeometry,
    pair: FivePrime,
    fetch: Option<&mut dyn FnMut(&str, i64, i64) -> Option<Vec<u8>>>,
    half: usize,
) -> JoinPlot {
    let Some(fetch) = fetch else {
        return JoinPlot::none(
            "this plot needs --reference: the join is cut from the reference sequence",
        );
    };
    if geom.one_locus == Some(true) {
        return JoinPlot::none(
            "no breakpoint: this contig reads as one locus (a gene's reference spells it to its \
             end, or explains it across the junction as well as the partner's does), so there is \
             no junction to cut the join at",
        );
    }
    let (wa, fa) = match (geom.wall_a, geom.fwd_a) {
        (Some(w), Some(f)) => (w, f),
        _ => {
            return JoinPlot::none(format!(
                "no wall for {}: its reference was not seen to stop at the junction on this \
                 contig, so there is no place to cut the join",
                a.name
            ))
        }
    };
    let (wb, fb) = match (geom.wall_b, geom.fwd_b) {
        (Some(w), Some(f)) => (w, f),
        _ => {
            return JoinPlot::none(format!(
                "no wall for {}: its reference was not seen to stop at the junction on this \
                 contig, so there is no place to cut the join",
                b.name
            ))
        }
    };
    let Some(sa) = contig_window(a, wa, fa, true, half, fetch) else {
        return JoinPlot::none(format!(
            "the reference window of {} at {}:{} could not be read",
            a.name, a.chrom, wa
        ));
    };
    let Some(sb) = contig_window(b, wb, fb, false, half, fetch) else {
        return JoinPlot::none(format!(
            "the reference window of {} at {}:{} could not be read",
            b.name, b.chrom, wb
        ));
    };
    let (flip, reciprocal, order) = display_orientation(geom.five_prime, pair);
    // Reverse-complementing the contig reverse-complements its join: B's window comes first,
    // each read the other way.
    let turn = |s: JoinSide| JoinSide {
        seq: String::from_utf8_lossy(&revcomp_str(s.seq.as_bytes())).into_owned(),
        dir: -s.dir,
        ..s
    };
    let (left, right) = if flip { (turn(sb), turn(sa)) } else { (sa, sb) };
    JoinPlot {
        why: None,
        left: Some(left),
        right: Some(right),
        flip,
        reciprocal,
        order,
        sense: geom.five_prime.is_some(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    /// Deterministic pseudo-random bases.
    fn gen(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    struct Genome(HashMap<&'static str, Vec<u8>>);

    impl Genome {
        fn new() -> Self {
            Genome([("chr1", gen(1, 5000)), ("chr2", gen(2, 5000))].into())
        }
        /// 1-based inclusive slice.
        fn get(&self, chrom: &str, lo: i64, hi: i64) -> Option<Vec<u8>> {
            let s = self.0.get(chrom)?;
            if lo < 1 || lo as usize > s.len() {
                return None;
            }
            let hi = (hi as usize).min(s.len());
            Some(s[lo as usize - 1..hi].to_vec())
        }
    }

    const A_PLUS: GeneAt = GeneAt {
        name: "GENEA",
        chrom: "chr1",
        strand: '+',
    };
    const B_PLUS: GeneAt = GeneAt {
        name: "GENEB",
        chrom: "chr2",
        strand: '+',
    };
    const A_MINUS: GeneAt = GeneAt {
        name: "GENEA",
        chrom: "chr1",
        strand: '-',
    };

    fn geom(wa: i64, fa: bool, wb: i64, fb: bool, fp: FivePrime) -> ContigGeometry {
        ContigGeometry {
            five_prime: fp,
            wall_a: Some(wa),
            wall_b: Some(wb),
            one_locus: Some(false),
            fwd_a: Some(fa),
            fwd_b: Some(fb),
            junction_interval: None,
            junction_overlap: None,
            wall_regions: None,
            wall_readings: None,
        }
    }

    fn plot(a: &GeneAt, b: &GeneAt, g: &ContigGeometry, pair: FivePrime, half: usize) -> JoinPlot {
        let genome = Genome::new();
        let mut f = |c: &str, lo: i64, hi: i64| genome.get(c, lo, hi);
        join_plot(a, b, g, pair, Some(&mut f), half)
    }

    fn joined(p: &JoinPlot) -> String {
        format!(
            "{}{}",
            p.left.as_ref().unwrap().seq,
            p.right.as_ref().unwrap().seq
        )
    }

    /// A wide cut split at `half` is the `half` cut plus the bases beyond it, in display order,
    /// whichever way the contig is turned.
    #[test]
    fn a_split_wide_cut_is_the_plain_cut_plus_its_far_bases() {
        let cases = [
            (A_PLUS, geom(2000, true, 3001, true, Some(true)), Some(true)),
            (
                A_MINUS,
                geom(2000, false, 3001, true, Some(false)),
                Some(true),
            ),
            (
                A_PLUS,
                geom(2000, true, 3001, true, Some(false)),
                Some(true),
            ),
        ];
        for (a, g, pair) in cases {
            let plain = plot(&a, &B_PLUS, &g, pair, 200);
            let wide = plot(&a, &B_PLUS, &g, pair, 900);
            let split = split_wide(wide.clone(), 200);
            let (pl, pr) = (plain.left.unwrap(), plain.right.unwrap());
            let (wl, wr) = (wide.left.unwrap(), wide.right.unwrap());
            let (sl, sr) = (split.left.unwrap(), split.right.unwrap());
            assert_eq!((&sl.seq, &sr.seq), (&pl.seq, &pr.seq), "{g:?}");
            assert_eq!(
                format!("{}{}", sl.far, sl.seq),
                wl.seq,
                "left: far then seq"
            );
            assert_eq!(
                format!("{}{}", sr.seq, sr.far),
                wr.seq,
                "right: seq then far"
            );
            assert_eq!((sl.far.len(), sr.far.len()), (700, 700));
            assert!(pl.far.is_empty() && pr.far.is_empty());
        }
    }

    /// Two '+' genes read forward: the join is A's reference up to its wall, then B's from its
    /// wall, and a contig built that way is the join exactly.
    #[test]
    fn a_sense_contig_is_its_own_simple_join() {
        let g = Genome::new();
        let contig = [
            g.get("chr1", 1801, 2000).unwrap(),
            g.get("chr2", 3001, 3200).unwrap(),
        ]
        .concat();
        let p = plot(
            &A_PLUS,
            &B_PLUS,
            &geom(2000, true, 3001, true, Some(true)),
            Some(true),
            200,
        );
        assert_eq!(p.why, None);
        assert!(!p.flip && !p.reciprocal);
        assert_eq!(p.order, "pair");
        assert_eq!(joined(&p).as_bytes(), contig.as_slice());
        let (l, r) = (p.left.as_ref().unwrap(), p.right.as_ref().unwrap());
        assert_eq!((l.coord(0, true), l.coord(199, true)), (1801, 2000));
        assert_eq!((r.coord(0, false), r.coord(199, false)), (3001, 3200));
    }

    /// A '-' gene read in sense is the reverse strand: its window lies ABOVE the wall and its
    /// coordinates fall left to right.
    #[test]
    fn a_minus_strand_gene_is_cut_above_its_wall_and_counts_down() {
        let g = Genome::new();
        let contig = [
            revcomp_str(&g.get("chr1", 2000, 2199).unwrap()),
            g.get("chr2", 3001, 3200).unwrap(),
        ]
        .concat();
        let p = plot(
            &A_MINUS,
            &B_PLUS,
            &geom(2000, false, 3001, true, Some(true)),
            None,
            200,
        );
        assert_eq!(joined(&p).as_bytes(), contig.as_slice());
        let l = p.left.as_ref().unwrap();
        assert_eq!(l.dir, -1);
        assert_eq!((l.coord(0, true), l.coord(199, true)), (2199, 2000));
        assert_eq!(p.order, "index");
        assert!(p.sense);
    }

    /// A contig assembled on the other strand is shown reverse-complemented, and its join with
    /// it: still the join exactly, now with B's window first.
    #[test]
    fn an_antisense_contig_is_turned_and_its_join_with_it() {
        let g = Genome::new();
        // Stored contig: A forward then B forward, but both genes are '-': read in sense it is
        // B's reverse strand then A's.
        let a_minus_b_minus = GeneAt {
            name: "GENEB",
            chrom: "chr2",
            strand: '-',
        };
        let stored = [
            g.get("chr1", 1801, 2000).unwrap(),
            g.get("chr2", 3001, 3200).unwrap(),
        ]
        .concat();
        let p = plot(
            &A_MINUS,
            &a_minus_b_minus,
            &geom(2000, true, 3001, true, Some(false)),
            Some(false),
            200,
        );
        assert!(
            p.flip && !p.reciprocal,
            "B is 5' and comes first: a fusion-type contig"
        );
        assert_eq!(joined(&p).as_bytes(), revcomp_str(&stored).as_slice());
        let (l, r) = (p.left.as_ref().unwrap(), p.right.as_ref().unwrap());
        assert_eq!(l.gene, "GENEB");
        assert_eq!((l.coord(0, true), l.coord(199, true)), (3200, 3001));
        assert_eq!((r.coord(0, false), r.coord(199, false)), (2000, 1801));
    }

    /// The pair names A as 5'; a contig whose sense reading starts with B is the reciprocal
    /// junction and is drawn against the reversed join, B toward its break then A away.
    #[test]
    fn a_reciprocal_type_contig_gets_the_reversed_join() {
        let p = plot(
            &A_PLUS,
            &B_PLUS,
            &geom(2000, true, 3001, true, Some(false)),
            Some(true),
            200,
        );
        assert!(p.flip && p.reciprocal);
        assert_eq!(p.left.as_ref().unwrap().gene, "GENEB");
        assert_eq!(p.right.as_ref().unwrap().gene, "GENEA");
    }

    /// The contig's own verdict decides the direction; the pair, then index order, fill in.
    #[test]
    fn orientation_is_the_contigs_then_the_pairs_then_index_order() {
        let o = display_orientation;
        assert_eq!(o(Some(true), Some(true)), (false, false, "pair"));
        assert_eq!(o(Some(false), Some(true)), (true, true, "pair"));
        assert_eq!(o(Some(false), Some(false)), (true, false, "pair"));
        assert_eq!(o(Some(true), Some(false)), (false, true, "pair"));
        assert_eq!(o(Some(true), None), (false, false, "index"));
        // Audit 6 C6-036: with no pair order there is nothing for the contig to contradict; it
        // reads its own 5' gene first and is not reciprocal-type.
        assert_eq!(o(Some(false), None), (true, false, "index"));
        assert_eq!(o(None, Some(false)), (true, false, "pair"));
        assert_eq!(o(None, Some(true)), (false, false, "pair"));
        assert_eq!(o(None, None), (false, false, "index"));
    }

    /// Audit 6 C6-036: on a pair with no single order (its PASS junctions name both genes 5', as
    /// on a balanced reciprocal translocation), a contig that reads gene B then gene A in sense
    /// is drawn B first and is NOT reciprocal-type: its own 5' gene is B, as its junction row
    /// says. Reciprocal-type needs a pair order for the contig to contradict.
    #[test]
    fn a_junction_on_an_unordered_pair_is_drawn_and_labelled_by_its_own_order() {
        let p = plot(
            &A_PLUS,
            &B_PLUS,
            &geom(2000, true, 3001, true, Some(false)),
            None,
            200,
        );
        assert!(p.flip, "drawn in its own sense order, B first");
        assert!(!p.reciprocal, "no pair order to contradict: {p:?}");
        assert_eq!(p.order, "index");
        assert!(p.sense);
        assert_eq!(p.left.as_ref().unwrap().gene, "GENEB");
        assert_eq!(p.right.as_ref().unwrap().gene, "GENEA");
    }

    /// No wall, no locus, no reference: no plot, and the reason says which.
    #[test]
    fn a_missing_wall_or_reference_draws_nothing_and_says_why() {
        let mut g = geom(2000, true, 3001, true, Some(true));
        g.wall_b = None;
        let p = plot(&A_PLUS, &B_PLUS, &g, None, 200);
        assert!(p.left.is_none() && p.right.is_none());
        assert!(
            p.why.as_deref().unwrap().contains("no wall for GENEB"),
            "{p:?}"
        );

        let p = plot(&A_PLUS, &B_PLUS, &ContigGeometry::default(), None, 200);
        assert!(
            p.why.as_deref().unwrap().contains("no wall for GENEA"),
            "{p:?}"
        );

        let mut g1 = geom(2000, true, 3001, true, Some(true));
        g1.one_locus = Some(true);
        let p = plot(&A_PLUS, &B_PLUS, &g1, None, 200);
        assert!(
            p.why.as_deref().unwrap().starts_with("no breakpoint"),
            "{p:?}"
        );

        let p = join_plot(
            &A_PLUS,
            &B_PLUS,
            &geom(2000, true, 3001, true, Some(true)),
            None,
            None,
            200,
        );
        assert!(p.why.as_deref().unwrap().contains("--reference"), "{p:?}");
        assert!(p.left.is_none());

        let p = plot(
            &GeneAt {
                name: "GENEA",
                chrom: "chrUn",
                strand: '+',
            },
            &B_PLUS,
            &geom(2000, true, 3001, true, Some(true)),
            None,
            200,
        );
        assert!(
            p.why.as_deref().unwrap().contains("could not be read"),
            "{p:?}"
        );
    }

    /// Near a chromosome start the window is shorter but still ends at the wall.
    #[test]
    fn a_window_at_a_chromosome_end_is_clipped_not_shifted() {
        let p = plot(
            &A_PLUS,
            &B_PLUS,
            &geom(50, true, 3001, true, Some(true)),
            None,
            200,
        );
        let l = p.left.as_ref().unwrap();
        assert_eq!(l.seq.len(), 50);
        assert_eq!((l.coord(0, true), l.coord(49, true)), (1, 50));
    }

    /// The embedded record: the two windows, walls and strands, and nothing for a missing one.
    #[test]
    fn the_embedded_data_is_two_windows_or_a_reason() {
        let p = plot(
            &A_PLUS,
            &B_PLUS,
            &geom(2000, true, 3001, true, Some(true)),
            None,
            4,
        );
        let j = serde_json::to_value(&p).unwrap();
        assert_eq!(j["left"]["gene"], "GENEA");
        assert_eq!(j["left"]["wall"], 2000);
        assert_eq!(j["left"]["strand"], "+");
        assert_eq!(j["left"]["seq"].as_str().unwrap().len(), 4);
        assert_eq!(j["right"]["wall"], 3001);
        assert!(j.get("why").is_none() && j.get("flip").is_none());
        let n = serde_json::to_value(JoinPlot::none("x")).unwrap();
        assert_eq!(n["why"], "x");
        assert!(n.get("left").is_none());
    }

    /// The page's matching (the template's `joinCore` block) against its node harness: a
    /// contig equal to the join is one diagonal with nothing flagged; an inverted piece inside
    /// the window is an anti-diagonal, one from between the break ends a flagged band. Skipped,
    /// and said so, where node is not installed.
    #[test]
    fn the_pages_join_matching_passes_its_node_harness() {
        let harness = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("js")
            .join("join_plot_harness.js");
        match std::process::Command::new("node").arg(&harness).output() {
            Ok(out) => assert!(
                out.status.success(),
                "join plot harness failed:\n{}{}",
                String::from_utf8_lossy(&out.stdout),
                String::from_utf8_lossy(&out.stderr)
            ),
            Err(_) if std::env::var_os("KINTSUGI_REQUIRE_NODE").is_some() => {
                panic!("node not found, and KINTSUGI_REQUIRE_NODE is set")
            }
            Err(_) => eprintln!("node not found: join plot harness skipped"),
        }
    }
}
