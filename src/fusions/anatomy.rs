//! Contig anatomy: align a PASSing junction contig back to the reference and ask
//! whether the event is MORE than the two-gene junction its k-mers named.
//!
//! The pair label is a claim about which genes contributed sequence; it says nothing
//! about architecture. A contig can be gene A → 30 bp of untemplated insertion → an
//! INVERTED segment from 200 kb upstream of gene B and still carry a perfectly clean
//! A::B k-mer signature. A clinician reading the call needs to know which of those
//! they have.
//!
//! Deliberately self-contained: the contig is decomposed against the reference windows
//! of the TWO NAMED GENES only (transcript bounds ± `pad`), fetched from the same
//! indexed FASTA the genotype arms use — no external aligner, no genome-wide index.
//! Exact-seed chaining is enough because the query is an assembled consensus: seed
//! every contig k-mer into the windows (both strands), group hits by diagonal, merge
//! runs, and keep a set of non-overlapping query segments. Each boundary between two
//! consecutive segments is then placed by the junction walls' two-reference walk on the
//! segments' diagonals (`PairWindows::place_joins`, audit 6 DEC-7 (c), NF-1): a seed stops
//! `k - 1` bases short of a variant, the walk crosses it. Sequence between segments
//! matched neither window: real insertions from ELSEWHERE are reported by size, not
//! placed — placing them is a job for a whole-genome aligner, and the flag is what
//! changes how a call is read, not the address.
//!
//! Runs only when `--reference` is supplied, and only on the junctions the caller gates in: those
//! that pass the junction gate, and the representative junction of a PASS call none of whose
//! junctions does. The anatomy itself never changes a call's or a junction's verdict (`filter`,
//! `junction_filter`, `junction_pass`); it is a disclosure, like the corroboration tiers in
//! `genotype`. Three things do depend on it. It sets which way a contig orients its pair
//! (`partner_order`: a `reciprocal` contig names both genes, an `undetermined` one neither), and
//! with that which junction may represent the pair. And a gate-passing junction is written to the
//! VCF as PASS only when its contig decomposed, otherwise as `FILTER=undecomposed`.
//!
//! The HTML report also decomposes, for display only, contigs the caller never does
//! (`decompose_all`); nothing reads that back.
//!
//! This module's segmentation is also read on its own by the `shortarm` rescue (`arm_ref_runs`),
//! on each junction's representative contig whose weaker indexed arm run is under
//! `--min-arm-kmer-run`; that use CHANGES CALLS (`--reference`, `--anatomy-pad`).

use std::collections::HashMap;

use crate::build_fusion_index::IndexedFasta;
use crate::fusion_index::FusionIndex;

use super::reads::revcomp;
use crate::fusion_report::{
    contig_kmer_pos, fit_read, place_detailed, AlignStats, MateFit, PairContigs, ReadMeta,
};

/// One maximal reference-matched stretch of the contig: its exact seeds' extent, each end that
/// faces a boundary moved to where the two-reference wall walk places that join when the walk
/// runs there (`PairWindows::place_joins`, `Anatomy::walled`).
#[derive(Debug, Clone)]
pub(crate) struct Segment {
    /// Query (contig) range, 0-based half-open.
    pub q_start: usize,
    pub q_end: usize,
    pub chrom: String,
    /// Genomic range, 0-based half-open, always r_start < r_end regardless of strand.
    pub r_start: i64,
    pub r_end: i64,
    /// Contig reads the genome forward here.
    pub forward: bool,
    /// The gene of the pair the segment lies in (or nearest): its name, and its index.
    pub gene: String,
    pub gene_idx: u32,
    /// Distance from the segment to the gene's transcript bounds; 0 when inside.
    pub dist_to_tx: i64,
    /// Transcription strand of the gene this segment is ATTRIBUTED to: the host gene's
    /// when one is named, else the window gene's. '.' when unknown.
    pub strand: char,
    /// The annotation gene actually CONTAINING an off-transcript segment, when
    /// `--gene-annotation` was given and one contains it. This is how a breakend that
    /// the window attributes to "EWSR1 +194kb" gets its real name.
    pub host: Option<String>,
    /// Small indels this segment was merged across ([`merge_small_indels`]): one per merge,
    /// in contig order. Annotation only, never a complexity reason.
    pub indels: Vec<Indel>,
    /// How many equally good placements of this contig stretch the placement rule could not
    /// tell apart, this one included ([`choose_segments`]): 1 when the choice was decided (a
    /// single placement, or the junction's walls or the transcript chose). Above 1 the
    /// coordinates are one copy of a repeat, kept by coordinate, and every output that writes
    /// them says so (`placement_ambiguous`). Annotation only, never a complexity reason.
    pub copies: usize,
}

/// A small indel inside one segment: where it sits on the contig and the two gap sizes
/// the seeds measured either side of it — contig bases between the two flanking seed runs
/// (`q_gap`) and reference bases between them in the segment's direction (`r_gap`). Either
/// can be negative when the flanking runs overlap (a homopolymer or a short repeat lets
/// seeds on both diagonals claim the same bases); `r_gap - q_gap` is the net length change.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Indel {
    pub q: usize,
    pub q_gap: i64,
    pub r_gap: i64,
}

/// A junction's two walls on its representative contig (`JunctionCall::contig_walls`): the
/// junction TSV's `breakpoint_a`/`breakpoint_b`, read off the contig against the reference along
/// the gene k-mers' diagonals (`contig_geometry`), with the side of each its gene's bases lie on
/// and where on the contig each gene's reference stops spelling it. The breakpoint of record
/// (audit 6, C6-002): the VCF writes the junction's `BND` pair from these, never from a segment's
/// seed-bounded end.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct JunctionWalls {
    /// `pair_key.0`'s gene, its wall (1-based: its last base before the junction) and whether
    /// the contig reads it on the forward strand (its bases then lie below the wall).
    pub gene_a: u32,
    pub a: i64,
    pub fwd_a: bool,
    /// `pair_key.1`'s gene, its wall (1-based: its first base after the junction) and strand
    /// (forward: its bases lie above the wall).
    pub gene_b: u32,
    pub b: i64,
    pub fwd_b: bool,
    /// Contig offsets: gene A's reference spells the contig up to `a_end` (exclusive), gene B's
    /// from `b_start`. `b_start < a_end` is exact microhomology (both spell `b_start..a_end`);
    /// `b_start > a_end`, bases neither spells.
    pub a_end: usize,
    pub b_start: usize,
    /// Each wall's indel-reading interval (`JunctionCall::readings_ci`), reference-coordinate
    /// offsets from `a` and from `b`; `(0, 0)` where no reading moves it.
    pub ci: [(i64, i64); 2],
}

impl Segment {
    /// Display name: the containing gene when known, else the window gene.
    pub(crate) fn name(&self) -> &str {
        self.host.as_deref().unwrap_or(&self.gene)
    }

    /// Does the contig read this segment in the attributed gene's transcriptional sense?
    /// `None` when the strand is unknown.
    fn sense(&self) -> Option<bool> {
        match self.strand {
            '+' => Some(self.forward),
            '-' => Some(!self.forward),
            _ => None,
        }
    }
}

#[derive(Debug, Clone)]
pub(crate) struct Anatomy {
    pub segments: Vec<Segment>,
    /// Query ranges matched by NEITHER gene window (insertions / foreign sequence),
    /// interior gaps and unmatched contig ends alike.
    pub unplaced: Vec<(usize, usize)>,
    /// Human-readable reasons the event is more than a two-gene junction; empty = simple.
    pub complexity: Vec<String>,
    /// On an `A::B::A'` contig ([`Anatomy::linked_junctions`]): how many fragments physically
    /// link its two junctions, by sequence ([`count_linking_fragments`]). `Some(0)` makes the
    /// contig two junctions (`reciprocal`), not one molecule — when the library's fragments could
    /// have linked them (`linking_reach`); otherwise `undetermined`. `None` when the shape does
    /// not apply or no reads were weighed.
    pub linking: Option<usize>,
    /// What a linking fragment would have had to cover, and the library's fragment length, set
    /// with `linking` ([`Anatomy::resolve_linking`]).
    pub linking_reach: Option<LinkReach>,
    /// Per boundary between consecutive segments ([`Anatomy::shared_ranges`] order): `true` where
    /// the two-reference wall walk placed both of its ends (audit 6 DEC-7 (c), NF-1). A boundary
    /// missing from the list (an anatomy built without the walk) is not wall-placed.
    pub walled: Vec<bool>,
    /// Per boundary ([`Anatomy::walled`] order): each end's indel-reading interval, where the
    /// wall walk placed it (`kmer_wall::IndelReadings`, the `kmer_wall` module doc, step 5), as
    /// reference-coordinate offsets from that end's wall (its segment's end at the boundary),
    /// left segment first; `(0, 0)` where no reading moves it. The VCF's `CIPOS` at a further
    /// boundary reads it. A boundary missing from the list has none.
    pub join_ci: Vec<[(i64, i64); 2]>,
    /// The run's k-mer size: how far short of a join a seed-bounded segment end can stop.
    pub k: usize,
}

/// Whether the library could have produced a fragment linking an `A::B::A'` contig's two
/// junctions — the condition under which finding none says anything.
///
/// Zero linking fragments proves "two junctions, not one molecule" only if one molecule would
/// have shown some. A true insertion of B into A, read by fragments too short to reach across the
/// inner piece with an anchor on each side, shows zero as well. So the zero counts only when the
/// library's fragments are long enough: its MEDIAN fragment covers the contig from one k-mer before
/// the first junction to one k-mer past the second (`needed`). The median, not the longest: a
/// library that only rarely makes a fragment that long would show zero linking fragments of a
/// real insertion too.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct LinkReach {
    /// Contig bases a linking fragment covers at least: the inner piece's span plus a k-mer of
    /// anchor on each outer piece.
    pub needed: usize,
    /// The library's median fragment length (`measure::LibraryFragments`); `None` when no
    /// fragment could be measured, which is not "long enough".
    pub library: Option<usize>,
    /// Fragments placed across either junction ([`count_linking_fragments`]): the ones a single
    /// molecule long enough would have shown linking both. What a zero linking count rests on
    /// (audit 7 C7-012); reported, never a gate.
    pub crossing: usize,
}

impl LinkReach {
    pub(crate) fn spannable(&self) -> bool {
        self.library.is_some_and(|l| l >= self.needed)
    }
}

/// chrom -> (start, end, gene_name, strand), start-sorted — the optional
/// `--gene-annotation`, reduced to what segment naming needs. Built once per run.
pub(crate) type GeneMap = HashMap<String, Vec<(usize, usize, String, char)>>;

/// Load a gene annotation (GTF or genePred, plain or gzipped — the same formats
/// `build-fusion-index` accepts) into a [`GeneMap`].
pub(crate) fn load_gene_map(path: &std::path::Path) -> anyhow::Result<GeneMap> {
    let bodies = crate::build_fusion_index::parse_gene_bodies(path)?;
    let mut map: GeneMap = HashMap::new();
    for g in bodies {
        map.entry(g.chrom)
            .or_default()
            .push((g.start, g.end, g.gene_name, g.strand));
    }
    for v in map.values_mut() {
        v.sort();
    }
    Ok(map)
}

/// EVERY annotation gene containing `pos`, smallest span first. All of them, not a
/// winner: genes nest (a small ORF inside a large gene's first intron is common), both
/// claims are true, and picking one silently hides the name the reader was looking for.
/// The strand comes back only when every containing gene agrees — with a mixed-strand
/// nest the segment's sense is genuinely ambiguous and saying so beats guessing.
fn genes_containing(map: &GeneMap, chrom: &str, pos: i64) -> Option<(String, char)> {
    let mut hits: Vec<&(usize, usize, String, char)> = map
        .get(chrom)?
        .iter()
        .filter(|&&(s, e, ..)| (s as i64) <= pos && pos < e as i64)
        .collect();
    if hits.is_empty() {
        return None;
    }
    hits.sort_by_key(|&&(s, e, ..)| e - s);
    let strand = if hits.iter().all(|h| h.3 == hits[0].3) {
        hits[0].3
    } else {
        '.'
    };
    Some((
        hits.iter()
            .map(|h| h.2.as_str())
            .collect::<Vec<_>>()
            .join("/"),
        strand,
    ))
}

/// Interior insertions this size and up are architecture, below it assembly slop.
const MIN_INSERTION: usize = 10;
/// Unmatched contig ENDS this size and up are reported (shorter tails are ragged assembly).
const MIN_END_UNPLACED: usize = 25;
/// An `A::B::A'` contig is offered to the linking check when its two A pieces lie within this
/// many bases of each other on the reference (either order: a gap is a loss at the break, an
/// overlap a duplication). Tens of bases is the scale of the losses and gains at a balanced
/// translocation's breaks; this admits them with room, and stays far below the scale at which two
/// pieces of one gene read as two breaks. It only offers: the linking check decides. Measured
/// between wall-placed ends; widened by `2k` where either is not (C6-046,
/// [`Anatomy::linked_junctions`]).
pub(crate) const RECIPROCAL_MAX_GAP: i64 = 100;
/// A breakend this far outside the transcript is worth a flag of its own.
const OFF_TX_FLAG: i64 = 10_000;
/// Merge same-diagonal seed runs separated by at most this many query bases (SNP/indel holes).
const DIAG_MERGE_GAP: usize = 100;
/// Seeds hitting the windows more times than this are repeats and teach nothing.
const MAX_SEED_HITS: usize = 50;

impl Anatomy {
    pub(crate) fn verdict(&self) -> &'static str {
        if self.segments.len() < 2 {
            // Nothing decomposable (window overlap, repeat-only contig): honest "don't know".
            "undecomposed"
        } else if self.linking == Some(0) {
            if self.linking_reach.is_some_and(|r| r.spannable()) {
                "reciprocal"
            } else {
                "undetermined"
            }
        } else if self.complexity.is_empty() {
            "simple"
        } else {
            "complex"
        }
    }

    /// The derivative read as a gene chain, in TRANSCRIPTIONAL SENSE order — the
    /// annotation a reader actually wants for a chained rearrangement (e.g.
    /// `GENEA::GENEC(28bp)::GENEB`). The contig's stored orientation is an assembler
    /// artifact, so the chain picks whichever orientation puts more matched bases in
    /// their gene's sense direction; segments still antisense in that orientation are
    /// marked `(inv)`, sub-50bp slivers carry their size, and interior unplaced
    /// stretches appear as `[Nbp]`. `None` below two segments — no chain to state.
    ///
    /// A `reciprocal` contig is two junctions, not one molecule, and reads as each junction's
    /// own chain, each in its own sense order: `GENEA::GENEB | GENEB::GENEA`.
    pub(crate) fn chain(&self) -> Option<String> {
        if let Some(pieces) = self.reciprocal_chains() {
            return Some(pieces.join(" | "));
        }
        if self.segments.len() < 2 {
            return None;
        }
        Some(chain_of(&self.segments, &self.unplaced))
    }

    /// A `reciprocal` contig's two junction chains, `[A::B, B::A]` in contig order; `None`
    /// on any other verdict. Unplaced stretches go with the junction they sit in: the leading
    /// end and the first gap with the first, the second gap and the trailing end with the second.
    pub(crate) fn reciprocal_chains(&self) -> Option<[String; 2]> {
        if self.verdict() != "reciprocal" || self.segments.len() != 3 {
            return None;
        }
        let mid = &self.segments[1];
        let (first, second): (Vec<_>, Vec<_>) =
            self.unplaced.iter().partition(|&&(a, _)| a < mid.q_start);
        Some([
            chain_of(&self.segments[..2], &first),
            chain_of(&self.segments[1..], &second),
        ])
    }

    /// The two junctions of an `A::B::A'` contig, when it has that shape: exactly three
    /// segments, the outer two the SAME gene on one chromosome read in one direction, within
    /// [`RECIPROCAL_MAX_GAP`] of each other on the reference (either order), the middle one the
    /// other gene. Each junction is its query boundary `(lo, hi)`: the segments meet between `lo`
    /// and `hi` (`lo == hi` when they abut on the contig; apart across an insertion, or across
    /// the bases both segments claim at a microhomology).
    ///
    /// This is the shape a balanced translocation takes when a stretch of B longer than `k`
    /// sits on BOTH derivatives (a small duplication at the break): the assembler walks the
    /// fusion junction into the shared stretch and out through the reciprocal junction, and
    /// the contig reads A, B, then A again where A broke. It is also the shape of a true
    /// insertion of B into A. Sequence alone cannot tell them apart; whether any fragment
    /// physically links the two junctions can ([`count_linking_fragments`]), when the library's
    /// fragments are long enough to have linked them ([`LinkReach`]).
    ///
    /// Why a modest distance and not "abutting": the A pieces used to have to abut (within `k`,
    /// as near as seeding places a segment's end), which assumed A broke cleanly. A balanced
    /// translocation often loses or duplicates a few dozen bases at a break. A reciprocal with a
    /// 32-base loss on A then read as one `complex` molecule, and the pair took its 5' partner
    /// from whichever of the two junctions the contig's A->B transition happened to be — the
    /// reciprocal one.
    ///
    /// **Which ends** (audit 6 DEC-7 (c), C6-046). The A pieces' ends facing the two joins are
    /// the wall walk's ([`PairWindows::place_joins`]), each gene's last base its reference spells:
    /// a variant on A within `k - 1` bases of a join no longer stops A's end short and pushes two
    /// pieces within the tolerance past it. Where either join is not walled (the walk could not
    /// run there, [`Anatomy::walled`]), an end can still sit up to `k - 1` bases short of its
    /// join, so the tolerance widens by `2k` (both ends' worth) for this test; with both walled
    /// it is [`RECIPROCAL_MAX_GAP`]. *Change after v0.1.26:* the test read seed-bounded ends
    /// always, with no allowance, so a contig whose pieces lie within the tolerance could fail it
    /// through a variant near a join. This changes which contigs are offered, so which read
    /// `reciprocal` or `undetermined` and with that the pair's partner order.
    pub(crate) fn linked_junctions(&self) -> Option<[(usize, usize); 2]> {
        let [a, b, a2] = self.segments.as_slice() else {
            return None;
        };
        // C6-046: an end the wall walk did not confirm can sit up to `k - 1` bases short of its
        // join, so with either join not walled the tolerance widens by `2k`.
        let confirmed = self.walled.first() == Some(&true) && self.walled.get(1) == Some(&true);
        let tol = RECIPROCAL_MAX_GAP + if confirmed { 0 } else { 2 * self.k as i64 };
        let near = (a2.r_start - a.r_end).abs() <= tol || (a.r_start - a2.r_end).abs() <= tol;
        (a.gene_idx == a2.gene_idx
            && a.gene_idx != b.gene_idx
            && a.chrom == a2.chrom
            && a.forward == a2.forward
            && near)
            .then(|| {
                let at =
                    |s: &Segment, t: &Segment| (s.q_end.min(t.q_start), s.q_end.max(t.q_start));
                [at(a, b), at(b, a2)]
            })
    }

    /// Record the linking check's answer. No linking fragment, from a library whose fragments
    /// could have linked the junctions ([`LinkReach::spannable`]): the contig is two junctions,
    /// the direct one and its reciprocal, so `segments:3` (a claim about one molecule) goes, and
    /// the verdict becomes `reciprocal`. No linking fragment from a library that could not have
    /// shown one: `undetermined` — one molecule or two junctions, sequence cannot say — and the
    /// chain stays as read. Some: the chain stands. Either way the count is a reason,
    /// `linking_fragments:<n>`, and a zero says what it was weighed against: the fragments that
    /// crossed either junction (`junction_fragments:<n>`, C7-012), the reach a link needed
    /// (`linking_needs:<bp>`) and the library's (`library_fragment:<bp>` or
    /// `library_fragment:NA`), so the anatomy says what it rests on.
    pub(crate) fn resolve_linking(&mut self, n: usize, reach: LinkReach) {
        self.linking = Some(n);
        self.linking_reach = Some(reach);
        if n == 0 && reach.spannable() {
            self.complexity.retain(|r| r != "segments:3");
        }
        self.complexity.push(format!("linking_fragments:{n}"));
        if n == 0 {
            self.complexity
                .push(format!("junction_fragments:{}", reach.crossing));
            self.complexity
                .push(format!("linking_needs:{}bp", reach.needed));
            self.complexity.push(match reach.library {
                Some(l) => format!("library_fragment:{l}bp"),
                None => "library_fragment:NA".to_string(),
            });
        }
    }

    /// The linking check on this contig, when it has the `A::B::A'` shape
    /// ([`Anatomy::linked_junctions`]): count the fragments linking its two junctions
    /// ([`count_linking_fragments`], over the pair's reads and its sibling contigs) and record the
    /// answer against the library's median fragment length `library`. The one place the caller's
    /// anatomy and the report's display-only anatomy both run it, so the two cannot disagree.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn check_linking(
        &mut self,
        ci: usize,
        contig: &[u8],
        reads: &[ReadMeta],
        siblings: &PairContigs,
        st: Option<&AlignStats>,
        k: usize,
        library: Option<usize>,
    ) {
        let Some(js) = self.linked_junctions() else {
            return;
        };
        let (n, crossing) = count_linking_fragments(js, ci, contig, reads, siblings, st, k);
        let needed = js[1].1.saturating_sub(js[0].0) + 2 * k;
        self.resolve_linking(
            n,
            LinkReach {
                needed,
                library,
                crossing,
            },
        );
    }

    /// Each boundary between consecutive segments, in contig order (the boundaries the VCF
    /// writes, `vcf::junction_ends`): the contig range both segments claim
    /// ([`shared_bases`]), empty when they abut or bases neither claims lie between them.
    /// Bases both claim are exact microhomology: both references spell them, so the break can
    /// sit anywhere across them (at a walled boundary, the bases both of its walls claim). Bases
    /// between the segments are inserted, not shared.
    pub(crate) fn shared_ranges(&self) -> Vec<std::ops::Range<usize>> {
        self.segments
            .windows(2)
            .map(|w| {
                let (a, b) = (&w[0], &w[1]);
                let n = shared_bases((a.q_start, a.q_end), (b.q_start, b.q_end));
                b.q_start..b.q_start + n
            })
            .collect()
    }

    /// The boundary between consecutive segments that IS the junction its walls describe
    /// (`w`), in [`Anatomy::shared_ranges`] order: a segment of `pair_key.0`'s gene followed by
    /// one of `pair_key.1`'s (the stored contig reads `pair_key.0` first), where each wall lies
    /// on its own side of the boundary on the contig. Gene A's reference stops spelling the
    /// contig (`a_end`) past the start of A's segment and no later than the end of B's (a
    /// seed-bounded segment can stop short of the wall, and microhomology can carry the wall into
    /// B's segment), and gene B's starts (`b_start`) inside the two and before the end of B's.
    /// A boundary the walls do not lie on (a complex contig's further joins, the reciprocal
    /// junction of an `A::B::A'` contig, a sliver of B before B's own arm) is not the junction.
    /// `None` when no boundary is.
    pub(crate) fn junction_boundary(&self, w: &JunctionWalls) -> Option<usize> {
        self.segments.windows(2).position(|p| {
            let (s, t) = (&p[0], &p[1]);
            s.gene_idx == w.gene_a
                && t.gene_idx == w.gene_b
                && s.q_start < w.a_end
                && w.a_end <= t.q_end
                && s.q_start <= w.b_start
                && w.b_start < t.q_end
        })
    }

    /// The boundary between consecutive segments, [`Anatomy::shared_ranges`] order, that is the
    /// gene-to-gene transition of the contig's k-mer labels at `pos` (the first k-mer right of it,
    /// `fusion_junctions::FurtherBoundary::pos`): a segment of gene `left` followed by one of gene
    /// `right` that together hold `pos` (`s.q_start < pos < t.q_end`, the containment
    /// [`Anatomy::junction_boundary`] asks of walls, seeds stopping short of a transition
    /// included). `None` unless exactly one boundary is: the VCF then leaves the boundary as
    /// it is.
    pub(crate) fn boundary_at(&self, left: u32, right: u32, pos: usize) -> Option<usize> {
        let mut hits = self.segments.windows(2).enumerate().filter(|(_, p)| {
            let (s, t) = (&p[0], &p[1]);
            s.gene_idx == left && t.gene_idx == right && s.q_start < pos && pos < t.q_end
        });
        match (hits.next(), hits.next()) {
            (Some((bi, _)), None) => Some(bi),
            _ => None,
        }
    }

    /// The contig bases both sides claim at each boundary, [`Anatomy::shared_ranges`] order: at
    /// the junction's own boundary ([`Anatomy::junction_boundary`]) the bases both walls claim
    /// (`b_start..a_end`, empty unless `b_start < a_end`), elsewhere the segments' overlap. The
    /// junction TSV's `homology_len`/`homology_seq` and the VCF's `HOMLEN`/`CIPOS`/`HOMSEQ` read
    /// this, so they describe the breakpoints each writes. Without walls, the segments' overlap
    /// everywhere.
    pub(crate) fn boundary_shared(
        &self,
        walls: Option<&JunctionWalls>,
    ) -> Vec<std::ops::Range<usize>> {
        let mut ranges = self.shared_ranges();
        if let Some(w) = walls {
            if let Some(bi) = self.junction_boundary(w) {
                ranges[bi] = w.b_start..w.a_end.max(w.b_start);
            }
        }
        ranges
    }

    /// [`Anatomy::detail_in`] in the stored frame, for tests.
    #[cfg(test)]
    pub(crate) fn detail(&self) -> String {
        self.detail_in(&crate::fusions::frame::ContigFrame::stored(0))
    }

    /// Compact one-cell rendering for the junctions TSV, in the contig as written (`frame`,
    /// audit 7 C7-062):
    /// `0-257=chr21:38399341-38399597:+ | 257-287=unplaced:30bp | ...` then `; reasons`.
    ///
    /// Segment and unplaced spans are half-open contig ranges, mirrored as such; a segment's
    /// strand is relative to the contig, so negated; an indel sits at contig base `q`, covering
    /// `q_gap` contig bases when positive (a point, between bases, otherwise), so its written
    /// position is the start of that mirrored stretch. Pieces come in the written contig's order.
    /// The reference coordinates and the complexity reasons do not depend on the contig's frame.
    pub(crate) fn detail_in(&self, frame: &crate::fusions::frame::ContigFrame) -> String {
        let span = |a: usize, b: usize| {
            let (x, y) = frame.span((a as i64, b as i64));
            (x as usize, y as usize)
        };
        let strand = |fwd: bool| if frame.strand(fwd) { '+' } else { '-' };
        let mut parts: Vec<(usize, String)> = self
            .segments
            .iter()
            .map(|s| {
                let tx = if let Some(host) = &s.host {
                    format!("({host}; {} +{}kb from tx)", s.gene, s.dist_to_tx / 1000)
                } else if s.dist_to_tx > 0 {
                    format!("({} +{}kb from tx)", s.gene, s.dist_to_tx / 1000)
                } else {
                    format!("({})", s.gene)
                };
                let mut indels: Vec<(usize, String)> = s
                    .indels
                    .iter()
                    .map(|d| {
                        let q = span(d.q, d.q + d.q_gap.max(0) as usize).0;
                        (
                            q,
                            format!("[indel q{q}: {}bp contig, {}bp ref]", d.q_gap, d.r_gap),
                        )
                    })
                    .collect();
                // In the written contig's order: reversed with it (stored order kept otherwise).
                if frame.flipped() {
                    indels.reverse();
                }
                let mut indels: String = indels.into_iter().map(|(_, t)| t).collect();
                if s.copies > 1 {
                    indels.push_str(&format!("[placement_ambiguous:{}:{}]", s.gene, s.copies));
                }
                let (q0, q1) = span(s.q_start, s.q_end);
                (
                    q0,
                    format!(
                        "{}-{}={}:{}-{}:{}{}{}",
                        q0,
                        q1,
                        s.chrom,
                        s.r_start + 1, // 1-based for display, like every breakpoint column
                        s.r_end,
                        strand(s.forward),
                        tx,
                        indels
                    ),
                )
            })
            .chain(self.unplaced.iter().map(|&(a, b)| {
                let (x, y) = span(a, b);
                (x, format!("{}-{}=unplaced:{}bp", x, y, b - a))
            }))
            .collect();
        parts.sort_by_key(|(q, _)| *q);
        let body = parts
            .into_iter()
            .map(|(_, s)| s)
            .collect::<Vec<_>>()
            .join(" | ");
        if self.complexity.is_empty() {
            body
        } else {
            format!("{body}; {}", self.complexity.join(","))
        }
    }
}

/// Bases two adjacent pieces of a contig both claim, from their contig ranges (half-open, `a`
/// before `b`): `a`'s end past `b`'s start, at most `b`'s length; 0 when they abut or a gap lies
/// between them. A segment runs to its wall at a walled boundary (the last base its reference
/// spells), else to the end of the last seed k-mer its reference spells wholly, so at a junction
/// the overlap is the bases both references spell there: the microhomology.
/// The report's genome path gives these bases to the earlier piece; the junction TSV
/// (`homology_len`) and the VCF (`HOMLEN`, `CIPOS`) count them.
pub(crate) fn shared_bases(a: (usize, usize), b: (usize, usize)) -> usize {
    a.1.saturating_sub(b.0).min(b.1 - b.0)
}

/// `segments` (two or more, contig order) and the `unplaced` stretches among them as a gene
/// chain in transcriptional sense order — see [`Anatomy::chain`].
fn chain_of(segments: &[Segment], unplaced: &[(usize, usize)]) -> String {
    let flip = sense_flip(segments); // read the reverse complement instead
    let mut parts: Vec<(usize, String)> = segments
        .iter()
        .map(|s| {
            let mut el = s.name().to_string();
            let mut notes = Vec::new();
            if s.q_end - s.q_start < 50 {
                notes.push(format!("{}bp", s.q_end - s.q_start));
            }
            if s.sense() == Some(flip) {
                // sense()==flip means: antisense in the CHOSEN orientation.
                notes.push("inv".to_string());
            }
            if !notes.is_empty() {
                el = format!("{el}({})", notes.join(","));
            }
            (s.q_start, el)
        })
        .chain(unplaced.iter().map(|&(a, b)| (a, format!("[{}bp]", b - a))))
        .collect();
    parts.sort_by_key(|(q, _)| *q);
    if flip {
        parts.reverse();
    }
    parts
        .into_iter()
        .map(|(_, s)| s)
        .collect::<Vec<_>>()
        .join("::")
}

/// Whether the chain reads the contig's reverse complement: the orientation that puts more
/// matched bases in their gene's sense direction. On a tie (a head-to-head or tail-to-tail join
/// over equal lengths, or strandless genes) the genome decides: the chain starts at whichever end
/// segment lies at the lower (chromosome, start), so the reading, and the VCF end that keeps a
/// microhomology, do not follow the strand the contig was stored on (audit 7 C7-047). Shared by
/// [`Anatomy::chain`] and the `antisense` reason, so the segment a reason names is the one the
/// chain marks `(inv)`.
pub(crate) fn sense_flip(segments: &[Segment]) -> bool {
    let score: i64 = segments
        .iter()
        .filter_map(|s| {
            s.sense()
                .map(|f| (s.q_end - s.q_start) as i64 * if f { 1 } else { -1 })
        })
        .sum();
    match (score, segments.first(), segments.last()) {
        (0, Some(first), Some(last)) => {
            (last.chrom.as_str(), last.r_start) < (first.chrom.as_str(), first.r_start)
        }
        _ => score < 0,
    }
}

/// `run_a`/`run_b` re-measured against the GENOME: for each gene of the pair, the longest
/// run of CONSECUTIVE contig k-mers that occur EXACTLY ONCE (counting both strands) in
/// that gene's padded reference window, never in the other's, and — the load-bearing
/// third condition — INSIDE a placement of that gene's window that SURVIVES
/// [`decompose`]'s query-coverage competition. Presence answers "does this sequence
/// exist in the window"; only placement answers "is that window the best explanation
/// of this stretch of the contig". Each restriction was added against a measured
/// false-rescue mode:
///   - a k-mer both windows contain (homology between the pair) counts for neither arm;
///   - a k-mer occurring more than once within the gene's OWN window counts for nothing
///     either. A gene hosting a tandem-repeat array matches any copy of its repeat unit,
///     so window PRESENCE there says "looks like the repeat family", not "is this locus";
///   - a k-mer outside a surviving segment counts for nothing. Measured false-rescue
///     mode: a single-locus contig carrying a 1bp indel in low-complexity sequence. The
///     indel-spanning k-mers vanish from the host gene's own window (so the exclusivity
///     test cannot fire) and, in low-complexity space, the same 30-odd bases exist once
///     in the partner's ~0.5Mb window — collinearly, so even diagonal-consistency would
///     pass them. What tells the truth is the competition: the host gene's segments
///     explain almost all of that query range, so the partner's segment is discarded as
///     redundant and its k-mers stop vouching. A real fusion arm is the SOLE surviving
///     explanation of its side of the contig.
///
/// The index's k-mer set is depleted at build time — near-duplicate k-mers are stripped —
/// so an arm lying in a depleted stretch of its gene can be real DNA of that gene while
/// carrying almost no INDEXED k-mers. `shortarm` asks "is this gene genuinely on the
/// contig"; this measures the same statistic as `longest_gene_run` with the depletion
/// taken out, and nothing more: it does not vouch for support, duplication or start
/// diversity, which keep their own floors.
///
/// Returns `None` when the index carries no transcript coordinates or a window cannot be
/// fetched (chrom naming mismatch, truncated reference) — absent, not zero, exactly like
/// [`decompose`], whose gating this inherits by sharing its segmentation.
#[allow(clippy::too_many_arguments)]
pub(crate) fn arm_ref_runs<HS: std::hash::BuildHasher + Sync>(
    fasta: &mut IndexedFasta,
    index: &FusionIndex<HS>,
    ga: u32,
    gb: u32,
    contig: &[u8],
    k: usize,
    pad: usize,
    walls: Anchors,
) -> Option<(usize, usize)> {
    if contig.len() < k {
        return None;
    }
    // Placement first: the segments that survive decompose's greedy query-coverage
    // competition are the contig's best explanations. K-mers outside them never count,
    // whatever the count maps below say. A segment belongs to the gene it lies in
    // (`Segment.gene_idx`, by index, never by name: two genes can share one; `host` renaming
    // is display-only).
    //
    // The RAW segments, before `merge_small_indels`: that merge is an annotation for the
    // anatomy a reader sees, and this feeds a verdict (`shortarm`), which it must not move.
    //
    // The same placement rule as the anatomy (`walls`, `choose_segments`): it only picks which
    // copy represents a stretch tied with others, never which stretches are kept, and this reads
    // only each kept stretch's query range and gene. A stretch with an equally good copy elsewhere
    // in the windows has every seed k-mer at two loci, so none of them is unique to one window and
    // none counts for either arm, whichever copy is kept.
    let segments = segments_of(fasta, index, ga, gb, contig, k, pad, None, walls)?;
    let mut placed: [Vec<(usize, usize)>; 2] = [Vec::new(), Vec::new()];
    for s in &segments {
        if s.gene_idx == ga {
            placed[0].push((s.q_start, s.q_end));
        } else if s.gene_idx == gb {
            placed[1].push((s.q_start, s.q_end));
        }
    }
    let inside = |iv: &[(usize, usize)], q: usize| iv.iter().any(|&(s, e)| s <= q && q + k <= e);
    let mut spans: Vec<(String, usize, usize)> = Vec::with_capacity(2);
    for &g in &[ga, gb] {
        let gi = g as usize;
        let chrom = index.gene_chroms.get(gi)?.clone();
        let (ts, te) = (
            *index.gene_tx_start.get(gi)? as usize,
            *index.gene_tx_end.get(gi)? as usize,
        );
        spans.push((chrom, ts.saturating_sub(pad), te + pad));
    }
    // Two genes on one chromosome closer than the pad: the windows overlap, and every k-mer of
    // the shared stretch would count in both and vouch for neither arm. Count the UNION once
    // instead; which arm a k-mer belongs to is the segment it lies in (`placed`), as always.
    let union = spans[0].0 == spans[1].0 && spans[0].1 < spans[1].2 && spans[1].1 < spans[0].2;
    if union {
        let (lo, hi) = (spans[0].1.min(spans[1].1), spans[0].2.max(spans[1].2));
        spans = vec![(spans[0].0.clone(), lo, hi)];
    }
    let mut windows: Vec<Vec<u8>> = Vec::with_capacity(2);
    for (chrom, lo, hi) in &spans {
        let mut seq = fasta.fetch(chrom, *lo, *hi).ok()?;
        seq.make_ascii_uppercase();
        windows.push(seq);
    }
    // Window k-mer COUNTS (not sets): uniqueness within the window is load-bearing. Only the
    // contig's own k-mers (both strands) are ever looked up, so only they are counted: each
    // window is scanned once and adds to the k-mers that are keys (`WindowCounts`), giving every
    // queried k-mer the count a table of all ~1 M window k-mers would give it.
    let counts: Vec<WindowCounts> = windows
        .iter()
        .map(|w| WindowCounts::count(contig, w, k))
        .collect();
    let (mut best_a, mut cur_a) = (0usize, 0usize);
    let (mut best_b, mut cur_b) = (0usize, 0usize);
    for q in 0..=contig.len() - k {
        let fwd = &contig[q..q + k];
        let rev = revcomp(fwd);
        // Occurrences of this k-mer in a window, both orientations. A k-mer sitting at
        // one window locus scores 1: its forward form is counted by that locus and its
        // reverse complement occurs nowhere else, or vice versa. Any second locus —
        // either strand — pushes it past 1 and it stops vouching for the arm.
        let occ = |m: &WindowCounts| m.get(fwd) + m.get(rev.as_slice());
        // Unique in its own window and absent from the other; with one union window, unique
        // in it.
        let (na, nb) = if union {
            let n = occ(&counts[0]);
            (n, n)
        } else {
            (occ(&counts[0]), occ(&counts[1]))
        };
        let (only_a, only_b) = if union {
            (na == 1, nb == 1)
        } else {
            (na == 1 && nb == 0, nb == 1 && na == 0)
        };
        cur_a = if only_a && inside(&placed[0], q) {
            cur_a + 1
        } else {
            0
        };
        cur_b = if only_b && inside(&placed[1], q) {
            cur_b + 1
        } else {
            0
        };
        best_a = best_a.max(cur_a);
        best_b = best_b.max(cur_b);
    }
    Some((best_a, best_b))
}

/// A candidate segment: (query start, query end, window, forward?, ref min, ref max, seeds).
type Cand = (usize, usize, u8, bool, u32, u32, usize);

/// A chosen segment: [`Cand`] with, in place of its seed count, how many equally good placements
/// of its stretch the placement rule could not tell apart (`Segment::copies`).
type Chosen = (usize, usize, u8, bool, u32, u32, usize);

/// A junction's walls in pair-key order (1-based: the junction TSV's `breakpoint_a`/`breakpoint_b`,
/// `ContigGeometry::wall_a`/`wall_b`), the anchor [`choose_segments`] places a repeated stretch
/// by. `[None, None]` ([`NO_WALLS`]) for a contig without them.
pub(crate) type Anchors = [Option<i64>; 2];
/// No walls: equal placements are ranked by the transcript, then coordinate.
pub(crate) const NO_WALLS: Anchors = [None, None];

/// How a candidate placement ranks among equally good placements of the SAME contig stretch
/// (same query range, same seed count), lower first (audit 6, C6-003). Field order is the rule.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Placement {
    /// Bases from the placement's reference range to the nearest junction wall on its chromosome:
    /// 0 when the range contains it, `i64::MAX` when no wall is on that chromosome. The walls are
    /// placed by the index k-mers' own positions, which sit in the annotated copy, so the copy
    /// containing (else nearest) a wall is the one the junction's other outputs name.
    wall: i64,
    /// The placement lies outside both pair genes' transcripts.
    off_tx: bool,
}

/// One genomic placement, to count distinct copies: two windows on one chromosome (genes closer
/// than the pad) find the same placement twice, and that is one copy, not two.
type Site = (u8, i64, bool);

/// Greedy segment choice: longest query span first, keeping the ones that add fresh coverage.
///
/// The candidates arrive in HashMap order, which differs from process to process. Two
/// candidates for the same stretch (homologous windows, a repeat) can tie on span and seed
/// count, and the greedy pass keeps whichever comes first, so the sort must be TOTAL on
/// content: span and seeds, then every coordinate. Otherwise the chosen segments, and the
/// reference arm runs `shortarm` reads from them, change from run to run.
///
/// Rule for equally good placements of one stretch (same query range and seed count: copies of a
/// repeat, such as DUX4 in the D4Z4 array, which fills its window; audit 6, C6-003): prefer the
/// placement containing, else nearest to, a junction wall on its chromosome ([`Placement::wall`]),
/// then one inside a pair gene's transcript, then coordinate as before. Only placements that tie
/// on all of span, seeds, query range and that rank can be told apart by coordinate alone; that
/// choice is kept but disclosed: the chosen segment's `copies` is how many distinct placements
/// tied with it (1 when decided). The rank only reorders candidates for the SAME query range, so
/// the chosen query ranges, and which stretch of the contig each covers, are what they were;
/// only which copy represents a tied stretch changes. `place` gives each candidate its rank and
/// genomic site.
fn choose_segments(cands: Vec<Cand>, place: &dyn Fn(&Cand) -> (Placement, Site)) -> Vec<Chosen> {
    let mut keyed: Vec<(Cand, Placement, Site)> = cands
        .into_iter()
        .map(|c| {
            let (p, site) = place(&c);
            (c, p, site)
        })
        .collect();
    keyed.sort_unstable_by_key(|&((qs, qe, wi, is_fwd, r_min, r_max, n), p, _)| {
        (
            std::cmp::Reverse(qe - qs),
            std::cmp::Reverse(n),
            qs,
            qe,
            p,
            wi,
            !is_fwd,
            r_min,
            r_max,
        )
    });
    let mut chosen: Vec<Chosen> = Vec::new();
    for (i, &((qs, qe, wi, is_fwd, r_min, r_max, n), p, _)) in keyed.iter().enumerate() {
        let overlap: usize = chosen
            .iter()
            .map(|&(cs, ce, ..)| qe.min(ce).saturating_sub(qs.max(cs)))
            .sum();
        if overlap * 2 > qe - qs {
            continue; // mostly redundant with something stronger
        }
        // A kept candidate is the first of its tie group in sort order (any earlier member would
        // have been kept instead, and this one dropped as redundant), so its group follows it.
        let copies = keyed[i..]
            .iter()
            .take_while(|&&((qs2, qe2, _, _, _, _, n2), p2, _)| {
                (qs2, qe2, n2, p2) == (qs, qe, n, p)
            })
            .map(|&(_, _, site)| site)
            .collect::<std::collections::HashSet<Site>>()
            .len();
        chosen.push((qs, qe, wi, is_fwd, r_min, r_max, copies));
    }
    chosen
        .sort_by_key(|&(qs, qe, wi, is_fwd, r_min, r_max, _)| (qs, qe, wi, !is_fwd, r_min, r_max));
    chosen
}

/// Decompose one contig against the padded reference windows of its pair's two genes.
///
/// Returns `None` when the index carries no transcript coordinates (`has_strand`
/// false — legacy indexes) or a window cannot be fetched; the caller reports NA.
#[allow(clippy::too_many_arguments)]
pub(crate) fn decompose<HS: std::hash::BuildHasher + Sync>(
    fasta: &mut IndexedFasta,
    index: &FusionIndex<HS>,
    ga: u32,
    gb: u32,
    contig: &[u8],
    k: usize,
    pad: usize,
    genes: Option<&GeneMap>,
    // The junction's walls (`Anchors`): which of several equal copies a stretch is placed at.
    walls: Anchors,
) -> Option<Anatomy> {
    if !index.has_strand || contig.len() < k {
        return None;
    }
    let windows = PairWindows::fetch(fasta, index, ga, gb, pad)?;
    let segments = windows
        .segment_all(index, &[contig], k, genes, &[walls])
        .pop()
        .flatten()?;
    let (segments, walled, join_ci) =
        windows.place_joins(index, contig, merge_small_indels(segments, k), k);
    let mut a = anatomy_of(segments, walled, contig.len(), k);
    a.join_ci = join_ci;
    Some(a)
}

/// [`decompose`] for several contigs of one pair, the windows fetched and seeded once: each
/// contig's anatomy is exactly what [`decompose`] returns for it alone. For the report, which
/// draws contigs the caller never decomposes (display only; nothing reads it back).
#[allow(clippy::too_many_arguments)]
pub(crate) fn decompose_all<HS: std::hash::BuildHasher + Sync>(
    fasta: &mut IndexedFasta,
    index: &FusionIndex<HS>,
    ga: u32,
    gb: u32,
    contigs: &[&[u8]],
    k: usize,
    pad: usize,
    genes: Option<&GeneMap>,
    // Each contig's walls (`Anchors`), aligned with `contigs`.
    walls: &[Anchors],
) -> Vec<Option<Anatomy>> {
    let windows = if index.has_strand {
        PairWindows::fetch(fasta, index, ga, gb, pad)
    } else {
        None
    };
    let Some(w) = windows else {
        return contigs.iter().map(|_| None).collect();
    };
    w.segment_all(index, contigs, k, genes, walls)
        .into_iter()
        .zip(contigs)
        .map(|(segs, c)| {
            segs.map(|s| {
                let (s, walled, join_ci) = w.place_joins(index, c, merge_small_indels(s, k), k);
                let mut a = anatomy_of(s, walled, c.len(), k);
                a.join_ci = join_ci;
                a
            })
        })
        .collect()
}

/// Consecutive segments that are ONE stretch of one gene broken by a small indel, joined.
///
/// A germline-sized indel shifts the seed diagonal, so the seeds either side of it chain into
/// two runs, and the contig used to read `A::A::B` (`segments:3`) for one simple `A::B`
/// junction. Two consecutive segments are joined when they are the same gene on the same
/// chromosome, read in the same direction, collinear (the second continues the first in the
/// reading direction on the reference), and both the contig gap and the reference gap between
/// them are under `k`.
///
/// Why `k`: a gap under `k` bases cannot hold a single seed, so k-mer seeding has no way to
/// say anything about what lies in it — it is exactly the indel the method cannot resolve, and
/// two runs either side of it are one stretch of DNA. At `k` and over, the gap can hold its own
/// seeds: on the contig side, sequence that matched neither window there is a real insertion;
/// on the reference side, a stretch the contig skips is a real deletion. Those stay separate
/// segments. Only CONSECUTIVE segments are considered, so `A` and `A'` on either side of an
/// intervening `B` never join, and a same-gene pair whose second piece does not continue the
/// first (a duplication, a reordering) fails collinearity.
fn merge_small_indels(segments: Vec<Segment>, k: usize) -> Vec<Segment> {
    let k = k as i64;
    let mut out: Vec<Segment> = Vec::with_capacity(segments.len());
    for t in segments {
        if let Some(s) = out.last_mut() {
            let q_gap = t.q_start as i64 - s.q_end as i64;
            // Reference bases between the two in the READING direction: forward, the second
            // starts after the first ends; reverse, it ends before the first starts.
            let (r_gap, advances) = if s.forward {
                (
                    t.r_start - s.r_end,
                    t.r_start > s.r_start && t.r_end > s.r_end,
                )
            } else {
                (
                    s.r_start - t.r_end,
                    t.r_end < s.r_end && t.r_start < s.r_start,
                )
            };
            if s.gene_idx == t.gene_idx
                && s.chrom == t.chrom
                && s.forward == t.forward
                && s.host == t.host
                && advances
                && q_gap.abs() < k
                && r_gap.abs() < k
            {
                s.indels.push(Indel {
                    q: s.q_end.min(t.q_start),
                    q_gap,
                    r_gap,
                });
                s.indels.extend(t.indels);
                s.copies = s.copies.max(t.copies);
                s.q_end = s.q_end.max(t.q_end);
                s.r_start = s.r_start.min(t.r_start);
                s.r_end = s.r_end.max(t.r_end);
                s.dist_to_tx = s.dist_to_tx.min(t.dist_to_tx);
                continue;
            }
        }
        out.push(t);
    }
    out
}

/// The query-range segmentation [`decompose`] reads: seeded, chained and chosen, NOT merged.
#[allow(clippy::too_many_arguments)]
fn segments_of<HS: std::hash::BuildHasher + Sync>(
    fasta: &mut IndexedFasta,
    index: &FusionIndex<HS>,
    ga: u32,
    gb: u32,
    contig: &[u8],
    k: usize,
    pad: usize,
    // `--gene-annotation`, when given: names segments that land OUTSIDE the pair's
    // transcripts (the window only says "near gene X"; the annotation says whose
    // territory the breakend actually lives in).
    genes: Option<&GeneMap>,
    walls: Anchors,
) -> Option<Vec<Segment>> {
    if !index.has_strand || contig.len() < k {
        return None;
    }
    PairWindows::fetch(fasta, index, ga, gb, pad)?
        .segment_all(index, &[contig], k, genes, &[walls])
        .pop()
        .flatten()
}

/// Multiplicative hasher for the packed k-mer keys of [`SeedTable`]; the table is only
/// looked up, never iterated, so the hash cannot change an output.
#[derive(Default)]
struct PackedHasher(u64);

impl std::hash::Hasher for PackedHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 ^ b as u64).wrapping_mul(0x100_0000_01b3);
        }
    }
    fn write_u64(&mut self, v: u64) {
        let x = (v ^ (v >> 32)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        self.0 = x ^ (x >> 29);
    }
}

/// 2-bit code of an unambiguous uppercase base.
fn base_code(b: u8) -> Option<u64> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// Packs a k-mer of `k <= 32` unambiguous uppercase bases into a u64.
fn pack_kmer(kmer: &[u8]) -> Option<u64> {
    if kmer.len() > 32 {
        return None;
    }
    let mut v = 0u64;
    for &b in kmer {
        v = (v << 2) | base_code(b)?;
    }
    Some(v)
}

/// How often each of a contig's k-mers (both strands) occurs in one reference window, counted by
/// scanning the window once. `get` answers for those k-mers only (0 for any other), exactly as a
/// count over every window k-mer would for them. K-mers of unambiguous uppercase bases are packed
/// (`pack_kmer`) and the window is rolled; any other k-mer is compared by its bytes.
struct WindowCounts {
    packed: HashMap<u64, u32, std::hash::BuildHasherDefault<PackedHasher>>,
    loose: HashMap<Vec<u8>, u32>,
    k: usize,
}

impl WindowCounts {
    fn count(contig: &[u8], window: &[u8], k: usize) -> Self {
        let mut t = WindowCounts {
            packed: HashMap::default(),
            loose: HashMap::new(),
            k,
        };
        if contig.len() >= k {
            for q in 0..=contig.len() - k {
                let fwd = &contig[q..q + k];
                for km in [fwd.to_vec(), revcomp(fwd)] {
                    match pack_kmer(&km) {
                        Some(p) => {
                            t.packed.entry(p).or_insert(0);
                        }
                        None => {
                            t.loose.entry(km).or_insert(0);
                        }
                    }
                }
            }
        }
        if window.len() < k || k == 0 || k > 32 {
            if window.len() >= k && k > 32 {
                for off in 0..=window.len() - k {
                    if let Some(c) = t.loose.get_mut(&window[off..off + k]) {
                        *c += 1;
                    }
                }
            }
            return t;
        }
        let mask = if k == 32 {
            u64::MAX
        } else {
            (1u64 << (2 * k)) - 1
        };
        let (mut v, mut last_bad) = (0u64, -1i64);
        for (i, &b) in window[..k - 1].iter().enumerate() {
            match base_code(b) {
                Some(x) => v = (v << 2) | x,
                None => last_bad = i as i64,
            }
        }
        for off in 0..=window.len() - k {
            let end = off + k - 1;
            match base_code(window[end]) {
                Some(x) => v = ((v << 2) | x) & mask,
                None => last_bad = end as i64,
            }
            if end as i64 - last_bad >= k as i64 {
                if let Some(c) = t.packed.get_mut(&v) {
                    *c += 1;
                }
            } else if !t.loose.is_empty() {
                if let Some(c) = t.loose.get_mut(&window[off..off + k]) {
                    *c += 1;
                }
            }
        }
        t
    }

    /// The window count of `kmer`, one of the contig's k-mers or their reverse complements.
    fn get(&self, kmer: &[u8]) -> u32 {
        debug_assert_eq!(kmer.len(), self.k);
        match pack_kmer(kmer) {
            Some(p) => self.packed.get(&p).copied().unwrap_or(0),
            None => self.loose.get(kmer).copied().unwrap_or(0),
        }
    }
}

/// k-mer -> (window, offset) hits, for the k-mers of a pair's contigs only (both strands).
/// Each k-mer's hits are in window order, then offset order, and at most `MAX_SEED_HITS + 1`
/// are kept: enough to tell a k-mer over the cap, which `segment_one` skips.
struct SeedTable {
    packed: HashMap<u64, usize, std::hash::BuildHasherDefault<PackedHasher>>,
    /// k-mers that do not pack (ambiguous or lowercase bases, or k > 32), keyed by bytes.
    loose: HashMap<Vec<u8>, usize>,
    hits: Vec<Vec<(u8, u32)>>,
}

impl SeedTable {
    fn build(contigs: &[&[u8]], windows: &[(String, String, i64, Vec<u8>)], k: usize) -> Self {
        let mut t = SeedTable {
            packed: HashMap::default(),
            loose: HashMap::new(),
            hits: Vec::new(),
        };
        for c in contigs.iter().filter(|c| c.len() >= k) {
            for q in 0..=c.len() - k {
                let fwd = &c[q..q + k];
                t.slot(fwd);
                t.slot(&revcomp(fwd));
            }
        }
        for (wi, (_, _, _, wseq)) in windows.iter().enumerate() {
            if wseq.len() < k {
                continue;
            }
            let fast = k <= 32;
            let mask = if k == 32 {
                u64::MAX
            } else {
                (1u64 << (2 * k)) - 1
            };
            let (mut v, mut last_bad) = (0u64, -1i64);
            for off in 0..=wseq.len() - k {
                let id = if fast {
                    // Roll in the last base of this k-mer, wseq[off + k - 1]; the k - 1
                    // before it are rolled in at offset 0.
                    if off == 0 {
                        for (i, &b) in wseq[..k - 1].iter().enumerate() {
                            match base_code(b) {
                                Some(x) => v = (v << 2) | x,
                                None => last_bad = i as i64,
                            }
                        }
                    }
                    let end = off + k - 1;
                    match base_code(wseq[end]) {
                        Some(x) => v = ((v << 2) | x) & mask,
                        None => last_bad = end as i64,
                    }
                    if end as i64 - last_bad >= k as i64 {
                        t.packed.get(&v).copied()
                    } else if t.loose.is_empty() {
                        None
                    } else {
                        t.loose.get(&wseq[off..off + k]).copied()
                    }
                } else {
                    t.loose.get(&wseq[off..off + k]).copied()
                };
                if let Some(id) = id {
                    let h = &mut t.hits[id];
                    if h.len() <= MAX_SEED_HITS {
                        h.push((wi as u8, off as u32));
                    }
                }
            }
        }
        t
    }

    /// Index of `kmer`'s hit list, created empty when absent.
    fn slot(&mut self, kmer: &[u8]) -> usize {
        let next = self.hits.len();
        let id = match pack_kmer(kmer) {
            Some(p) => *self.packed.entry(p).or_insert(next),
            None => *self.loose.entry(kmer.to_vec()).or_insert(next),
        };
        if id == next {
            self.hits.push(Vec::new());
        }
        id
    }

    /// The hits of `kmer`, `None` when no window holds it.
    fn get(&self, kmer: &[u8]) -> Option<&Vec<(u8, u32)>> {
        let id = match pack_kmer(kmer) {
            Some(p) => self.packed.get(&p),
            None => self.loose.get(kmer),
        }?;
        Some(&self.hits[*id]).filter(|h| !h.is_empty())
    }
}

/// The two genes' padded reference windows of one pair, fetched once: the reference
/// [`segments_of`] seeds every contig of the pair against.
struct PairWindows {
    ga: u32,
    gb: u32,
    /// (gene, chrom, window start, bases) per gene, `ga` first.
    windows: Vec<(String, String, i64, Vec<u8>)>,
}

impl PairWindows {
    /// Window per gene: transcript bounds ± pad. Both fetched up front; a failed fetch
    /// (chrom naming mismatch, truncated reference) disables anatomy rather than erroring
    /// the run — this is an annotation, not a gate.
    fn fetch<HS: std::hash::BuildHasher + Sync>(
        fasta: &mut IndexedFasta,
        index: &FusionIndex<HS>,
        ga: u32,
        gb: u32,
        pad: usize,
    ) -> Option<Self> {
        let mut windows: Vec<(String, String, i64, Vec<u8>)> = Vec::new(); // (gene, chrom, w_start, seq)
        for &g in &[ga, gb] {
            let gi = g as usize;
            let chrom = index.gene_chroms.get(gi)?.clone();
            let (ts, te) = (
                *index.gene_tx_start.get(gi)? as usize,
                *index.gene_tx_end.get(gi)? as usize,
            );
            let lo = ts.saturating_sub(pad);
            let hi = te + pad;
            let mut seq = fasta.fetch(&chrom, lo, hi).ok()?;
            seq.make_ascii_uppercase();
            windows.push((index.gene_names.get(gi)?.clone(), chrom, lo as i64, seq));
        }
        Some(PairWindows { ga, gb, windows })
    }

    /// Each contig's segmentation against the windows (`None` for one shorter than `k`). The
    /// seed table is built once for all of them; every contig is segmented exactly as it would
    /// be alone.
    fn segment_all<HS: std::hash::BuildHasher + Sync>(
        &self,
        index: &FusionIndex<HS>,
        contigs: &[&[u8]],
        k: usize,
        genes: Option<&GeneMap>,
        walls: &[Anchors],
    ) -> Vec<Option<Vec<Segment>>> {
        // Seed table: only the contigs' own k-mers (both strands) are keyed, and each window
        // is scanned once for them, so the table never holds the windows' ~2M k-mers.
        let seeds = SeedTable::build(contigs, &self.windows, k);
        contigs
            .iter()
            .enumerate()
            .map(|(i, c)| {
                let w = walls.get(i).copied().unwrap_or(NO_WALLS);
                (c.len() >= k).then(|| self.segment_one(index, &seeds, c, k, genes, w))
            })
            .collect()
    }

    /// One contig against the seed table of [`PairWindows::segment_all`].
    fn segment_one<HS: std::hash::BuildHasher + Sync>(
        &self,
        index: &FusionIndex<HS>,
        seeds: &SeedTable,
        contig: &[u8],
        k: usize,
        genes: Option<&GeneMap>,
        walls: Anchors,
    ) -> Vec<Segment> {
        let (ga, gb, windows) = (self.ga, self.gb, &self.windows);
        let window_gene = [ga, gb];
        // Match every contig k-mer (both strands), binned by (window, strand, diagonal).
        // On the forward strand rpos - qpos is constant along a gapless match; on the
        // reverse strand rpos + qpos is. Small indels move the diagonal and start a new
        // run; runs are merged again below when they sit close in query space.
        #[derive(Default)]
        struct Run {
            q_min: usize,
            q_max: usize,
            r_min: u32,
            r_max: u32,
            n: usize,
        }
        let mut runs: HashMap<(u8, bool, i64), Vec<Run>> = HashMap::new();
        for q in 0..=contig.len() - k {
            let fwd = &contig[q..q + k];
            let rev = revcomp(fwd);
            for (is_fwd, kmer) in [(true, fwd), (false, rev.as_slice())] {
                let Some(hits) = seeds.get(kmer) else {
                    continue;
                };
                if hits.len() > MAX_SEED_HITS {
                    continue;
                }
                for &(wi, rpos) in hits {
                    let diag = if is_fwd {
                        rpos as i64 - q as i64
                    } else {
                        rpos as i64 + q as i64
                    };
                    let v = runs.entry((wi, is_fwd, diag)).or_default();
                    match v.last_mut() {
                        Some(last) if q <= last.q_max + DIAG_MERGE_GAP => {
                            last.q_max = q;
                            last.r_min = last.r_min.min(rpos);
                            last.r_max = last.r_max.max(rpos);
                            last.n += 1;
                        }
                        _ => v.push(Run {
                            q_min: q,
                            q_max: q,
                            r_min: rpos,
                            r_max: rpos,
                            n: 1,
                        }),
                    }
                }
            }
        }

        // Candidate segments, longest query span first; greedily keep the ones that add
        // fresh query coverage. Two candidates for the same stretch (homologous windows)
        // resolve to whichever spans more, and a tie by a total order (`choose_segments`).
        let cands: Vec<Cand> = runs
            .into_iter()
            .flat_map(|((wi, is_fwd, _), v)| {
                v.into_iter()
                    .map(move |r| (r.q_min, r.q_max + k, wi, is_fwd, r.r_min, r.r_max, r.n))
            })
            // Floor: a couple of bases past one seed, with at least two seeds agreeing.
            // Deliberately SMALL — a 23-mer exact match inside a ~1Mb window is already
            // ~10^-7 by chance, and micro-segments are load-bearing: a chained rearrangement
            // can route through under 30bp of a partner gene, and that sliver is exactly the
            // piece that reconciles the k-mer pair label with the DNA architecture.
            .filter(|&(qs, qe, _, _, _, _, n)| qe - qs >= k + 2 && n >= 2)
            .collect();
        // Each candidate's rank among equal placements of its stretch (`choose_segments`): its
        // distance to the junction's walls on its chromosome, and whether it lies in a pair
        // gene's transcript. Two windows on one chromosome share a site id.
        let tx = |g: u32| -> Option<(&String, i64, i64)> {
            let gi = g as usize;
            Some((
                index.gene_chroms.get(gi)?,
                *index.gene_tx_start.get(gi)?,
                *index.gene_tx_end.get(gi)?,
            ))
        };
        let place = |c: &Cand| -> (Placement, Site) {
            let &(_, _, wi, is_fwd, r_min, r_max, _) = c;
            let (_, ref chrom, w_start, _) = windows[wi as usize];
            let (r_start, r_end) = (w_start + r_min as i64, w_start + r_max as i64 + k as i64);
            let wall = window_gene
                .iter()
                .zip(walls)
                .filter_map(|(&g, w)| {
                    let w0 = w? - 1; // 0-based
                    (tx(g)?.0 == chrom).then_some(if w0 < r_start {
                        r_start - w0
                    } else if w0 >= r_end {
                        w0 - r_end + 1
                    } else {
                        0
                    })
                })
                .min()
                .unwrap_or(i64::MAX);
            let in_tx = window_gene.iter().any(|&g| {
                tx(g).is_some_and(|(c, ts, te)| c == chrom && r_end > ts && r_start < te)
            });
            let site_chrom = if wi == 1 && windows[1].1 == windows[0].1 {
                0
            } else {
                wi
            };
            (
                Placement {
                    wall,
                    off_tx: !in_tx,
                },
                (site_chrom, r_start, is_fwd),
            )
        };
        let chosen = choose_segments(cands, &place);

        let mut segments: Vec<Segment> = Vec::new();
        for (qs, qe, wi, is_fwd, r_min, r_max, copies) in chosen {
            let (_, ref chrom, w_start, _) = windows[wi as usize];
            let (r_start, r_end) = (w_start + r_min as i64, w_start + r_max as i64 + k as i64);
            let dist_to = |g: u32| dist_to_tx(index, g, chrom, r_start, r_end);
            // The segment belongs to the gene its GENOMIC position is in (or nearest), not to the
            // window it was found in: two genes on one chromosome closer than the pad have
            // overlapping windows, and a stretch of the second gene is then found in both, at the
            // same coordinates. Attributing it by window gave it to whichever window the tie-break
            // preferred. Equally near both (genes that overlap): the window's own gene. Genes are
            // identified by index, never by name (two genes can share one).
            let own = window_gene[wi as usize];
            let other = if own == ga { gb } else { ga };
            let gi = match (dist_to(own), dist_to(other)) {
                (Some(a), Some(b)) if b < a => other,
                _ => own,
            } as usize;
            let gene = &index.gene_names[gi];
            let dist = dist_to(gi as u32).unwrap_or(0);
            // An off-transcript segment gets named by the annotation when one contains its
            // midpoint (smallest containing gene wins); its strand comes with the name. An
            // in-transcript segment already IS the window gene — no lookup, index strand.
            let (host, strand) = if dist > 0 {
                match genes.and_then(|m| genes_containing(m, chrom, (r_start + r_end) / 2)) {
                    Some((name, st)) if name != *gene => (Some(name), st),
                    Some((_, st)) => (None, st),
                    None => (None, index.gene_strands.get(gi).copied().unwrap_or('.')),
                }
            } else {
                (None, index.gene_strands.get(gi).copied().unwrap_or('.'))
            };
            segments.push(Segment {
                q_start: qs,
                q_end: qe,
                chrom: chrom.clone(),
                r_start,
                r_end,
                forward: is_fwd,
                gene: gene.clone(),
                gene_idx: gi as u32,
                dist_to_tx: dist,
                strand,
                host,
                indels: Vec::new(),
                copies,
            });
        }
        segments
    }
}

impl PairWindows {
    /// The reference base at 0-based `pos` of `chrom`, from a window holding it (`N` outside
    /// every window: the walk reads it as a mismatch, so it never claims a base it has not seen).
    fn base(&self, chrom: &str, pos: i64) -> u8 {
        self.windows
            .iter()
            .find_map(|(_, c, ws, seq)| {
                (c == chrom && pos >= *ws)
                    .then(|| seq.get((pos - ws) as usize).copied())
                    .flatten()
            })
            .unwrap_or(b'N')
    }

    /// Every boundary between consecutive segments placed by the two-reference wall walk (audit 6
    /// DEC-7 (c), NF-1, the C6-002 residual): the segments with each walled boundary's two ends
    /// moved to the walk's, and per boundary whether the walk placed it.
    ///
    /// **Why.** A segment ends where its last exact seed ends. A base the contig carries that
    /// differs from the reference within `k - 1` bases of a join (a germline or somatic variant,
    /// a consensus error, a 1-bp indel) ends every seed there, so the segment stops up to `k - 1`
    /// bases short of the join: its `POS` moved with nothing said, the bases between it and the
    /// join (the gene's own sequence, with the variant) read as untemplated (inserted bases in the
    /// VCF `ALT`, an `insertion:<n>bp` reason from 10 bases), and the reciprocal-shape test
    /// ([`Anatomy::linked_junctions`]) measured from the shortened end. The junction's own walls
    /// (`kmer_wall::junction_walls`, C6-002) cross such a base; the anatomy's other boundaries did
    /// not.
    ///
    /// **Rule.** At each boundary, segment `s` then segment `t`, the walk is
    /// `kmer_wall::join_walls`, the junction walls' own walk: `s`'s diagonal (fixed by its exact
    /// seeds at its contig-facing end) walked toward the join from `s`'s end, `t`'s from `t`'s
    /// start, each a change point with the walls' scores (`S_MATCH`/`S_MISMATCH`) and indel shifts
    /// (up to `DIAG_SLOP`), the look-ahead ending at the partner's first spelled base, and each
    /// wall bounded by the two-reference change point `s | t` over the stretch from `s`'s last seed
    /// k-mer to `t`'s first. `s` then ends after its last spelled base (`q_end`, and its reference
    /// end facing the join), `t` starts at its first; bases both spell are the segments' overlap
    /// (exact microhomology), bases neither spells lie between them. The walk only ever extends a
    /// segment toward its join (its seeds are bases it spells), never past the partner's first
    /// seed k-mer. `dist_to_tx` follows the moved reference range. The segments' `indels` list
    /// only the seed-run merges (`merge_small_indels`), not an indel shift the walk took.
    ///
    /// **When the walk cannot run** (either one-reference walk runs to the contig's end or stops
    /// within `WALL_MIN_TAIL` of it, so there is no wall to bound): the boundary keeps its
    /// seed-bounded ends and is not walled (`false`), and the outputs say so where it matters
    /// (the reciprocal-shape test widens by `2k`, C6-046). The walk never invents a coordinate.
    /// Without `--reference` there is no anatomy at all.
    ///
    /// Every boundary, the junction's own included: the anatomy reads one geometry. The VCF and
    /// the junction TSV still write the junction's own boundary from its walls
    /// (`vcf::junction_boundaries`), the breakpoint of record, which the same walk places on the
    /// gene k-mers' runs; the two agree wherever the seed segment and the k-mer run hold the
    /// same diagonal up to the stretch the walk reads.
    fn place_joins<HS: std::hash::BuildHasher + Sync>(
        &self,
        index: &FusionIndex<HS>,
        contig: &[u8],
        segments: Vec<Segment>,
        k: usize,
    ) -> (Vec<Segment>, Vec<bool>, Vec<[(i64, i64); 2]>) {
        let comp = super::kmer_wall::complement;
        // Each boundary's cut, read on the segments as seeded (a later boundary's walk reads its
        // segment's other end, which an earlier one does not move).
        let cuts: Vec<Option<super::kmer_wall::JoinCut>> = segments
            .windows(2)
            .map(|w| {
                let (s, t) = (&w[0], &w[1]);
                let a_last = s.q_end.checked_sub(k)?;
                let mut expect = |is_a: bool, v: i64| -> u8 {
                    if is_a {
                        // `s`'s last base, contig offset `q_end - 1`, is reference `r_end - 1`
                        // read forward, `r_start` read reverse.
                        if s.forward {
                            self.base(&s.chrom, s.r_end - s.q_end as i64 + v)
                        } else {
                            comp(self.base(&s.chrom, s.r_start + s.q_end as i64 - 1 - v))
                        }
                    } else if t.forward {
                        self.base(&t.chrom, t.r_start - t.q_start as i64 + v)
                    } else {
                        comp(self.base(&t.chrom, t.r_end - 1 + t.q_start as i64 - v))
                    }
                };
                super::kmer_wall::join_walls(contig, k, a_last, t.q_start, &mut expect)
            })
            .collect();
        let walled: Vec<bool> = cuts.iter().map(Option::is_some).collect();
        // Each boundary's indel-reading intervals (`kmer_wall::IndelReadings`), as reference-
        // coordinate offsets from its two ends: a segment read reverse counts its coordinates
        // down as the contig counts up.
        let join_ci: Vec<[(i64, i64); 2]> = cuts
            .iter()
            .zip(segments.windows(2))
            .map(|(c, w)| {
                c.map_or([(0, 0); 2], |c| {
                    let r = c.readings.on_reference(w[0].forward, w[1].forward);
                    [r.ci_a, r.ci_b]
                })
            })
            .collect();
        let seeded = segments.clone();
        let mut out = segments;
        for (bi, cut) in cuts.into_iter().enumerate() {
            let Some(c) = cut else {
                continue; // the walk could not run: the seed-bounded ends stand
            };
            let (s0, t0) = (&seeded[bi], &seeded[bi + 1]);
            // The 0-based reference position of `s`'s last spelled base and `t`'s first, on each
            // segment's diagonal at virtual offset `offset - shift`.
            let va = c.a_x as i64 - 1 - c.sh_a;
            let vb = c.b_first as i64 - c.sh_b;
            let s = &mut out[bi];
            s.q_end = c.a_x;
            if s0.forward {
                s.r_end = s0.r_end - s0.q_end as i64 + va + 1;
            } else {
                s.r_start = s0.r_start + s0.q_end as i64 - 1 - va;
            }
            let t = &mut out[bi + 1];
            t.q_start = c.b_first;
            if t0.forward {
                t.r_start = t0.r_start - t0.q_start as i64 + vb;
            } else {
                t.r_end = t0.r_end - 1 + t0.q_start as i64 - vb + 1;
            }
        }
        for (s, s0) in out.iter_mut().zip(&seeded) {
            if (s.r_start, s.r_end) != (s0.r_start, s0.r_end) {
                s.dist_to_tx = dist_to_tx(index, s.gene_idx, &s.chrom, s.r_start, s.r_end)
                    .unwrap_or(s.dist_to_tx);
            }
        }
        (out, walled, join_ci)
    }
}

/// Distance from the reference range `[r_start, r_end)` of `chrom` to gene `g`'s transcript; 0
/// inside it, `None` when the gene is on another chromosome.
fn dist_to_tx<HS: std::hash::BuildHasher + Sync>(
    index: &FusionIndex<HS>,
    g: u32,
    chrom: &str,
    r_start: i64,
    r_end: i64,
) -> Option<i64> {
    let gi = g as usize;
    (index.gene_chroms.get(gi)? == chrom).then(|| {
        let (ts, te) = (index.gene_tx_start[gi], index.gene_tx_end[gi]);
        if r_end <= ts {
            ts - r_end
        } else if r_start >= te {
            r_start - te
        } else {
            0
        }
    })
}

/// Unplaced ranges and complexity reasons for a final segmentation of a contig of `len` bases,
/// whose boundaries `walled` says the wall walk placed (`PairWindows::place_joins`): interior
/// gaps are read between the wall-placed ends, so a variant near a join is not an insertion.
fn anatomy_of(segments: Vec<Segment>, walled: Vec<bool>, len: usize, k: usize) -> Anatomy {
    // Unplaced query ranges: interior gaps at MIN_INSERTION, ends at MIN_END_UNPLACED.
    let mut unplaced = Vec::new();
    let mut cursor = 0usize;
    for s in &segments {
        if s.q_start > cursor {
            let (a, b) = (cursor, s.q_start);
            let floor = if cursor == 0 {
                MIN_END_UNPLACED
            } else {
                MIN_INSERTION
            };
            if b - a >= floor {
                unplaced.push((a, b));
            }
        }
        cursor = cursor.max(s.q_end);
    }
    if len > cursor && len - cursor >= MIN_END_UNPLACED {
        unplaced.push((cursor, len));
    }

    // Complexity reasons, in reading order of severity.
    let mut complexity = Vec::new();
    for &(a, b) in &unplaced {
        if a > 0 && b < len {
            complexity.push(format!("insertion:{}bp", b - a));
        } else {
            complexity.push(format!("unplaced_end:{}bp", b - a));
        }
    }
    // An inversion is a change of direction ALONG ONE CHROMOSOME. Across chromosomes the
    // direction of each piece says only how the two loci are oriented on the reference, and a
    // functional fusion of a '+' gene to a '-' gene must change it; flagging that called every
    // such fusion inverted. On one chromosome the same holds for two neighbours on opposite
    // strands (DEC-7 (b), C6-011): when both pieces read in their own genes' sense, the change
    // of direction is what fusing them in sense requires (the EML4::ALK class), not architecture
    // beyond the fusion. With either strand unknown the two cannot be told apart: inversion.
    if segments.windows(2).any(|w| {
        w[0].chrom == w[1].chrom
            && w[0].forward != w[1].forward
            && !matches!((w[0].sense(), w[1].sense()), (Some(x), Some(y)) if x == y)
    }) {
        complexity.push("inversion".to_string());
    }
    // What a direction change across chromosomes CAN mean is a different statement, about
    // transcription: a piece read antisense to its own gene while the chain's reading
    // orientation (`sense_flip`, the one with most matched bases in sense) reads others in
    // sense. Exactly the segments the chain marks `(inv)`; needs both strands known.
    let flip = sense_flip(&segments);
    if segments.iter().any(|s| s.sense() == Some(!flip)) {
        for s in segments.iter().filter(|s| s.sense() == Some(flip)) {
            complexity.push(format!("antisense:{}", s.name()));
        }
    }
    if segments.len() > 2 {
        complexity.push(format!("segments:{}", segments.len()));
    }
    for s in &segments {
        if s.dist_to_tx >= OFF_TX_FLAG {
            complexity.push(format!(
                "off_transcript:{}:{}kb",
                s.gene,
                s.dist_to_tx / 1000
            ));
        }
    }
    // One gene of the index, not one symbol: two indexed genes may share a name (C7-049).
    if segments.len() == 2 && segments[0].gene_idx == segments[1].gene_idx {
        complexity.push(format!("single_gene:{}", segments[0].gene));
    }

    Anatomy {
        segments,
        unplaced,
        complexity,
        linking: None,
        linking_reach: None,
        walled,
        join_ci: Vec::new(),
        k,
    }
}

/// Fragments that physically link the two junctions of an `A::B::A'` contig, and (second) the
/// fragments that cross either of them, linking or not: one mate crossing
/// the first and the other the second, or one read crossing both. By SEQUENCE only — no
/// alignment field is read:
///
/// - a read is placed on the contig by its k-mers (`place_detailed`, the anchor floor the
///   spanning count uses), and it CROSSES a junction `(lo, hi)` when its matched k-mers include
///   one wholly before `lo` and one wholly from `hi` on. A whole k-mer is the unit of sequence
///   identity the method resolves: a read reaching only a few bases past a junction matches
///   them by chance one time in four per base, which is how a mate that leaves the shared
///   stretch into the OTHER derivative's sequence would otherwise be read as crossing;
/// - a read that fits a sibling contig of the pair better ([`PairContigs::fits_better_elsewhere`],
///   the same test the report's pileup marks) does not count: by its sequence it is not this
///   contig's read.
///
/// `reads` are the pair's reads (`report_reads`), `ci` this contig's ordinal among `siblings`,
/// `st` the caller's agreement for it.
pub(crate) fn count_linking_fragments(
    junctions: [(usize, usize); 2],
    ci: usize,
    contig: &[u8],
    reads: &[ReadMeta],
    siblings: &PairContigs,
    st: Option<&AlignStats>,
    k: usize,
) -> (usize, usize) {
    let kpos = contig_kmer_pos(contig, k);
    let mut placed: Vec<(&ReadMeta, &[u8], MateFit)> = Vec::new();
    for r in reads {
        let seq = r.clip.apply(&r.seq);
        if let Some(f) = fit_read(seq, contig, &kpos, k) {
            placed.push((r, seq, MateFit::of(&f, contig)));
        }
    }
    let fits: Vec<(&[u8], MateFit)> = placed.iter().map(|&(_, s, f)| (s, f)).collect();
    let elsewhere = siblings.fits_better_elsewhere(ci, &fits, st);
    let k = k as i64;
    let crosses = |p: &crate::fusion_report::Placement, (lo, hi): (usize, usize)| {
        p.anchor_lo + k <= lo as i64 && p.anchor_hi >= hi as i64
    };
    // name -> (crosses the first junction, crosses the second), over its reads here.
    let mut by_name: HashMap<&str, (bool, bool)> = HashMap::new();
    for ((r, seq, _), other) in placed.iter().zip(elsewhere) {
        if other.is_some() {
            continue;
        }
        let Some(p) = place_detailed(seq, &kpos, k as usize) else {
            continue;
        };
        if p.votes < crate::fusion_junctions::MIN_SPANNING_ANCHOR_KMERS {
            continue;
        }
        let e = by_name.entry(r.name.as_str()).or_default();
        e.0 |= crosses(&p, junctions[0]);
        e.1 |= crosses(&p, junctions[1]);
    }
    (
        by_name.values().filter(|&&(a, b)| a && b).count(),
        by_name.values().filter(|&&(a, b)| a || b).count(),
    )
}

#[cfg(test)]
mod tests {
    /// `WindowCounts` must give every contig k-mer (both strands) the count a table of EVERY
    /// window k-mer gives it — the table `arm_ref_runs` used to build — whatever the bases:
    /// unambiguous, N, IUPAC, lower case, a window shorter than k, k up to 31.
    #[test]
    fn window_counts_equal_a_count_of_every_window_kmer() {
        use std::collections::HashMap;
        let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut rnd = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n
        };
        let pick = |alphabet: &[u8], r: u64| alphabet[(r as usize) % alphabet.len()];
        for case in 0..400 {
            let k = [1usize, 3, 5, 7, 15, 21, 31][case % 7];
            // Mostly ACGT; some cases sprinkle N, other IUPAC codes and lower case. A small
            // alphabet window (case % 3 == 0) makes repeats, so counts above 1 occur.
            let wlen = (rnd(600) as usize) + if case % 11 == 0 { 0 } else { k };
            let rich: &[u8] = if case % 5 == 0 {
                b"ACGTNacgtRY"
            } else {
                b"ACGT"
            };
            let small: &[u8] = b"AC";
            let window: Vec<u8> = (0..wlen)
                .map(|_| {
                    let r = rnd(1000);
                    if case % 3 == 0 {
                        pick(small, r)
                    } else {
                        pick(rich, r)
                    }
                })
                .collect();
            // Contigs: a stretch of the window (so k-mers hit), its reverse complement, or
            // random bases; occasionally shorter than k.
            let contig: Vec<u8> = match case % 4 {
                0 if window.len() > k + 2 => {
                    let a = rnd((window.len() - k) as u64) as usize;
                    let b = (a + k + rnd(80) as usize).min(window.len());
                    window[a..b].to_vec()
                }
                1 if window.len() > k + 2 => {
                    let a = rnd((window.len() - k) as u64) as usize;
                    let b = (a + k + rnd(80) as usize).min(window.len());
                    revcomp(&window[a..b])
                }
                _ => (0..(rnd(120) as usize))
                    .map(|_| pick(rich, rnd(1000)))
                    .collect(),
            };
            let mut all: HashMap<&[u8], u32> = HashMap::new();
            if window.len() >= k {
                for off in 0..=window.len() - k {
                    *all.entry(&window[off..off + k]).or_insert(0) += 1;
                }
            }
            let wc = WindowCounts::count(&contig, &window, k);
            if contig.len() >= k {
                for q in 0..=contig.len() - k {
                    let fwd = &contig[q..q + k];
                    let rev = revcomp(fwd);
                    for km in [fwd, rev.as_slice()] {
                        assert_eq!(
                            wc.get(km),
                            all.get(km).copied().unwrap_or(0),
                            "case {case}, k {k}, k-mer {}",
                            String::from_utf8_lossy(km)
                        );
                    }
                }
            }
        }
    }

    /// Audit 7 C7-062: `anatomy_detail` in the contig as WRITTEN. Written from the stored frame
    /// it is `detail()`; written reverse-complemented, each segment's contig span is mirrored,
    /// its strand negated, its indel positions mirrored, and the segments come in the written
    /// contig's order.
    #[test]
    fn the_anatomy_detail_is_rendered_in_the_written_frame() {
        let seg = |q_start: usize, q_end: usize, forward: bool| Segment {
            q_start,
            q_end,
            chrom: "chr1".into(),
            r_start: 100,
            r_end: 100 + (q_end - q_start) as i64,
            forward,
            gene: "G".into(),
            gene_idx: 0,
            dist_to_tx: 0,
            strand: '+',
            host: None,
            indels: Vec::new(),
            copies: 1,
        };
        let mut left = seg(0, 20, true);
        left.indels.push(Indel {
            q: 8,
            q_gap: 2,
            r_gap: 0,
        });
        let a = Anatomy {
            segments: vec![left, seg(26, 50, false)],
            unplaced: vec![(20, 26)],
            complexity: vec![],
            linking: None,
            linking_reach: None,
            walled: vec![],
            join_ci: Vec::new(),
            k: 23,
        };
        let stored = crate::fusions::frame::ContigFrame::stored(50);
        assert_eq!(
            a.detail_in(&stored).split("; ").next().unwrap(),
            "0-20=chr1:101-120:+(G)[indel q8: 2bp contig, 0bp ref] | 20-26=unplaced:6bp | \
             26-50=chr1:101-124:-(G)"
        );
        let flipped = crate::fusions::frame::ContigFrame::new(Some(false), 50);
        let d = a.detail_in(&flipped);
        let body = d.split("; ").next().unwrap();
        assert_eq!(
            body,
            "0-24=chr1:101-124:+(G) | 24-30=unplaced:6bp | \
             30-50=chr1:101-120:-(G)[indel q40: 2bp contig, 0bp ref]",
            "{d}"
        );
        // Whatever follows the segments is unchanged.
        assert_eq!(
            d.split_once("; ").map(|x| x.1),
            a.detail_in(&stored).split_once("; ").map(|x| x.1)
        );
    }

    use super::*;
    use std::io::Write;

    /// The bases two adjacent segments both claim, per boundary: an overlap is shared (exact
    /// microhomology), a gap is inserted (none shared), abutting shares none.
    #[test]
    fn shared_ranges_count_overlaps_not_gaps() {
        let seg = |q_start: usize, q_end: usize| Segment {
            q_start,
            q_end,
            chrom: "chr1".into(),
            r_start: 0,
            r_end: (q_end - q_start) as i64,
            forward: true,
            gene: "G".into(),
            gene_idx: 0,
            dist_to_tx: 0,
            strand: '+',
            host: None,
            indels: Vec::new(),
            copies: 1,
        };
        let a = Anatomy {
            segments: vec![seg(0, 105), seg(100, 200), seg(207, 300), seg(300, 400)],
            unplaced: vec![],
            complexity: vec![],
            linking: None,
            linking_reach: None,
            walled: vec![],
            join_ci: Vec::new(),
            k: 23,
        };
        assert_eq!(a.shared_ranges(), vec![100..105, 207..207, 300..300]);
        assert_eq!(
            shared_bases((0, 105), (100, 103)),
            3,
            "at most the later piece"
        );
    }

    /// Tied candidates (same span, same seed count, homologous windows) resolve to the same
    /// segments whatever order they arrive in: the order is a HashMap's, which differs from one
    /// process to the next.
    #[test]
    fn tied_segment_candidates_resolve_the_same_in_any_order() {
        let cands: Vec<Cand> = vec![
            // The same query stretch explained by both windows, both strands: a four-way tie.
            (10, 60, 1, true, 500, 550, 20),
            (10, 60, 0, true, 900, 950, 20),
            (10, 60, 1, false, 700, 750, 20),
            (10, 60, 0, false, 300, 350, 20),
            // A shorter, overlapping and a disjoint one.
            (40, 70, 1, true, 100, 130, 9),
            (80, 120, 1, true, 200, 240, 12),
            (80, 120, 0, true, 210, 250, 12),
        ];
        // No walls and nothing in a transcript: the rank ties, coordinate decides, and the tie
        // is disclosed: four distinct placements of the first stretch, two of the second.
        let want = vec![
            (10, 60, 0, true, 900, 950, 4),
            (80, 120, 0, true, 210, 250, 2),
        ];
        // Every rotation and the reversal of every rotation.
        for r in 0..cands.len() {
            let mut c = cands.clone();
            c.rotate_left(r);
            assert_eq!(choose_segments(c.clone(), &unranked), want, "rotation {r}");
            c.reverse();
            assert_eq!(choose_segments(c, &unranked), want, "reversed rotation {r}");
        }
    }

    /// Every candidate ranks the same (no wall on its chromosome, outside every transcript); its
    /// site is its window, strand and window offset.
    fn unranked(c: &Cand) -> (Placement, Site) {
        (
            Placement {
                wall: i64::MAX,
                off_tx: true,
            },
            (c.2, c.4 as i64, c.3),
        )
    }

    /// C6-003. Equal placements of one stretch (same query range and seed count) go to the one
    /// containing, else nearest, a junction wall; then to one inside a transcript; only then to
    /// coordinate, and only that last choice is disclosed (`copies` > 1). The rank never makes a
    /// shorter or weaker candidate win, and never changes which query ranges are kept.
    #[test]
    fn equal_placements_go_to_the_wall_then_the_transcript_then_coordinate() {
        // Window offsets stand in for coordinates; the rank is read off them here.
        let ranked = |wall: Option<u32>, tx: (u32, u32)| {
            move |c: &Cand| {
                let (lo, hi) = (c.4 as i64, c.5 as i64 + 23);
                let wall = wall.map_or(i64::MAX, |w| {
                    let w = w as i64;
                    if w < lo {
                        lo - w
                    } else if w >= hi {
                        w - hi + 1
                    } else {
                        0
                    }
                });
                let off_tx = !(hi > tx.0 as i64 && lo < tx.1 as i64);
                (Placement { wall, off_tx }, (c.2, c.4 as i64, c.3))
            }
        };
        // Four copies of one stretch at 100, 300, 500 and 700, and a longer candidate elsewhere.
        let copies: Vec<Cand> = [100u32, 300, 500, 700]
            .into_iter()
            .map(|r| (0, 50, 0, true, r, r + 27, 28))
            .chain([(60, 140, 0, true, 2000, 2057, 58)])
            .collect();
        let pick = |wall: Option<u32>, tx: (u32, u32)| {
            let mut got = choose_segments(copies.clone(), &ranked(wall, tx));
            got.retain(|c| c.0 == 0);
            assert_eq!(got.len(), 1, "one copy kept: {got:?}");
            (got[0].4, got[0].6)
        };
        // The wall inside the copy at 500 decides, wherever the transcript is.
        assert_eq!(pick(Some(510), (90, 160)), (500, 1));
        // Nearest the wall when none contains it.
        assert_eq!(pick(Some(640), (0, 0)), (700, 1));
        // No wall: the copy inside the transcript.
        assert_eq!(pick(None, (300, 340)), (300, 1));
        // Neither decides: the lowest coordinate, and the four-way tie said.
        assert_eq!(pick(None, (0, 0)), (100, 4));
        // Two copies inside the transcript, no wall: the lower one, two tied (the copies outside
        // were decided against).
        assert_eq!(pick(None, (280, 540)), (300, 2));
        // One site found in both windows (genes closer than the pad) is one placement, not two.
        let twice: Vec<Cand> = vec![(0, 50, 0, true, 100, 127, 28), (0, 50, 1, true, 40, 67, 28)];
        let same_site = |c: &Cand| {
            (
                Placement {
                    wall: i64::MAX,
                    off_tx: true,
                },
                (0u8, c.4 as i64 + if c.2 == 1 { 60 } else { 0 }, c.3),
            )
        };
        assert_eq!(choose_segments(twice, &same_site)[0].6, 1);
        // The rank never outranks span or seeds: a longer stretch away from the wall wins.
        let unequal: Vec<Cand> = vec![
            (0, 50, 0, true, 100, 127, 28),
            (0, 51, 0, true, 900, 928, 29),
        ];
        let got = choose_segments(unequal, &ranked(Some(110), (100, 150)));
        assert_eq!((got[0].1, got[0].4), (51, 900));
    }

    /// Deterministic sequence: an LCG over ACGT. Different seeds share no 23-mers in
    /// practice at these lengths, which is all the tests need.
    fn gen(seed: u64, n: usize) -> Vec<u8> {
        let mut s = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (0..n)
            .map(|_| {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(s >> 33) as usize % 4]
            })
            .collect()
    }

    /// Single-line FASTA + matching .fai in a fresh temp dir.
    fn write_ref(chroms: &[(&str, &[u8])]) -> std::path::PathBuf {
        // Unique per CALL, not per (pid, shape): tests run in parallel and two tests
        // sharing one path raced on ref.fa the first time this suite ran.
        static NEXT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let dir = std::env::temp_dir().join(format!(
            "kintsugi_anatomy_test_{}_{}",
            std::process::id(),
            NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("ref.fa");
        let mut body = Vec::new();
        let mut fai = String::new();
        let mut offset = 0usize;
        for (name, seq) in chroms {
            let header = format!(">{name}\n");
            offset += header.len();
            body.extend_from_slice(header.as_bytes());
            body.extend_from_slice(seq);
            body.push(b'\n');
            fai.push_str(&format!(
                "{name}\t{len}\t{offset}\t{len}\t{width}\n",
                len = seq.len(),
                width = seq.len() + 1
            ));
            offset += seq.len() + 1;
        }
        std::fs::File::create(&fa)
            .unwrap()
            .write_all(&body)
            .unwrap();
        std::fs::write(fa.with_extension("fa.fai"), fai).unwrap();
        fa
    }

    fn mk_index(tx_b: (i64, i64)) -> FusionIndex {
        FusionIndex {
            kmer_to_gene: HashMap::new(),
            gene_names: vec!["GENEA".to_string(), "GENEB".to_string()],
            gene_chroms: vec!["chr1".to_string(), "chr2".to_string()],
            gene_strands: vec!['+', '+'],
            gene_tx_start: vec![2000, tx_b.0],
            gene_tx_end: vec![3000, tx_b.1],
            has_strand: true,
            unique_kmers: None,
            gene_unique_total: None,
            multi_copy_kmers: None,
        }
    }

    fn rc(s: &[u8]) -> Vec<u8> {
        super::super::reads::revcomp(s)
    }

    #[test]
    fn a_clean_two_gene_junction_reads_simple() {
        let (c1, c2) = (gen(11, 6000), gen(22, 6000));
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let idx = mk_index((2000, 3000));
        let contig: Vec<u8> = [&c1[2400..2600], &c2[2500..2700]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let a = decompose(&mut fasta, &idx, 0, 1, &contig, 23, 500, None, NO_WALLS).unwrap();
        assert_eq!(a.verdict(), "simple", "{:?}", a.complexity);
        assert_eq!(a.segments.len(), 2);
        assert_eq!(a.segments[0].gene, "GENEA");
        assert_eq!(a.segments[1].gene, "GENEB");
        // The split lands on the junction: segment bounds meet at query 200.
        assert_eq!(a.segments[0].q_end, 200);
        assert_eq!(a.segments[1].q_start, 200);
        assert_eq!(a.segments[0].r_start, 2400);
        assert!(a.segments.iter().all(|s| s.forward && s.dist_to_tx == 0));
        assert!(a.unplaced.is_empty());
        assert_eq!(a.chain().as_deref(), Some("GENEA::GENEB"));
    }

    /// Two genes on one chromosome closer than the pad: each padded window contains the other
    /// gene, so a stretch of the second gene is found in both windows at the same coordinates.
    /// It is the second gene's by position, so the junction reads simple, A then B, whichever
    /// order the pair key puts them in.
    #[test]
    fn overlapping_windows_attribute_each_segment_to_the_gene_it_lies_in() {
        let c1 = gen(11, 9000);
        let fa = write_ref(&[("chr1", &c1)]);
        let mut idx = mk_index((4000, 5000));
        idx.gene_chroms = vec!["chr1".to_string(), "chr1".to_string()];
        let contig: Vec<u8> = [&c1[2400..2600], &c1[4500..4700]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        for (ga, gb) in [(0u32, 1u32), (1, 0)] {
            let a = decompose(&mut fasta, &idx, ga, gb, &contig, 23, 2500, None, NO_WALLS).unwrap();
            assert_eq!(
                a.verdict(),
                "simple",
                "pair ({ga},{gb}): {:?}",
                a.complexity
            );
            assert_eq!(a.segments.len(), 2);
            assert_eq!(a.segments[0].gene, "GENEA");
            assert_eq!(a.segments[1].gene, "GENEB");
            assert!(a.segments.iter().all(|s| s.dist_to_tx == 0));
            assert_eq!(a.chain().as_deref(), Some("GENEA::GENEB"));
        }
    }

    /// The reference arm runs (`shortarm` rescue) of a junction between two genes whose padded
    /// windows overlap: each arm's k-mers occur in both windows, which used to leave both runs
    /// at zero. Counted over the union, each arm keeps its full run.
    #[test]
    fn overlapping_windows_keep_both_reference_arm_runs() {
        let c1 = gen(11, 9000);
        let fa = write_ref(&[("chr1", &c1)]);
        let mut idx = mk_index((4000, 5000));
        idx.gene_chroms = vec!["chr1".to_string(), "chr1".to_string()];
        let contig: Vec<u8> = [&c1[2400..2600], &c1[4500..4700]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let (ra, rb) = arm_ref_runs(&mut fasta, &idx, 0, 1, &contig, 23, 2500, NO_WALLS).unwrap();
        // 200 bases of each gene: 200 - 23 + 1 k-mers apiece.
        assert_eq!((ra, rb), (178, 178));
        // Far apart (windows disjoint), the same arms measure the same.
        let (ra2, rb2) = arm_ref_runs(&mut fasta, &idx, 0, 1, &contig, 23, 500, NO_WALLS).unwrap();
        assert_eq!((ra2, rb2), (178, 178));
    }

    /// A '+' gene fused in frame to a '-' gene on another chromosome: the contig must read the
    /// second locus reverse to stay in both genes' sense. That is the ordinary shape of a
    /// functional fusion, not an inversion.
    #[test]
    fn opposite_strand_genes_on_two_chromosomes_are_not_an_inversion() {
        let (c1, c2) = (gen(11, 6000), gen(22, 6000));
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let mut idx = mk_index((2000, 3000));
        idx.gene_strands = vec!['+', '-'];
        let contig: Vec<u8> = [&c1[2400..2600], &rc(&c2[2500..2700])[..]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let a = decompose(&mut fasta, &idx, 0, 1, &contig, 23, 500, None, NO_WALLS).unwrap();
        assert!(!a.segments[1].forward);
        assert_eq!(a.verdict(), "simple", "{:?}", a.complexity);
        assert_eq!(a.chain().as_deref(), Some("GENEA::GENEB"));
    }

    /// Same-strand genes on two chromosomes: read both forward, simple as before; read with the
    /// second reversed, the second is antisense to its gene, which is said as such, not as an
    /// inversion.
    #[test]
    fn same_strand_genes_on_two_chromosomes_flag_antisense_not_inversion() {
        let (c1, c2) = (gen(11, 6000), gen(22, 6000));
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let idx = mk_index((2000, 3000));
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let fwd: Vec<u8> = [&c1[2400..2600], &c2[2500..2700]].concat();
        let a = decompose(&mut fasta, &idx, 0, 1, &fwd, 23, 500, None, NO_WALLS).unwrap();
        assert_eq!(a.verdict(), "simple", "{:?}", a.complexity);
        let rev: Vec<u8> = [&c1[2400..2600], &rc(&c2[2500..2700])[..]].concat();
        let a = decompose(&mut fasta, &idx, 0, 1, &rev, 23, 500, None, NO_WALLS).unwrap();
        assert_eq!(a.complexity, vec!["antisense:GENEB".to_string()]);
        assert_eq!(a.chain().as_deref(), Some("GENEA::GENEB(inv)"));
    }

    /// A change of direction along ONE chromosome is still an inversion.
    #[test]
    fn a_direction_change_within_one_chromosome_is_an_inversion() {
        let c1 = gen(11, 9000);
        let fa = write_ref(&[("chr1", &c1)]);
        let mut idx = mk_index((6000, 7000));
        idx.gene_chroms = vec!["chr1".to_string(), "chr1".to_string()];
        let contig: Vec<u8> = [&c1[2400..2600], &rc(&c1[6500..6700])[..]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let a = decompose(&mut fasta, &idx, 0, 1, &contig, 23, 500, None, NO_WALLS).unwrap();
        assert_eq!(a.verdict(), "complex");
        assert!(
            a.complexity.iter().any(|r| r == "inversion"),
            "{:?}",
            a.complexity
        );
    }

    /// DEC-7 (b), C6-011: two genes on ONE chromosome on opposite strands, fused so both read in
    /// their own sense (the EML4::ALK class). The direction change is what a sense fusion of
    /// such neighbours requires, not an architecture beyond the fusion: `simple`, no `inversion`.
    /// With either strand unknown it cannot be told apart from an inversion and stays one.
    #[test]
    fn opposite_strand_neighbours_fused_in_sense_are_simple() {
        let c1 = gen(11, 9000);
        let fa = write_ref(&[("chr1", &c1)]);
        let mut idx = mk_index((6000, 7000));
        idx.gene_chroms = vec!["chr1".to_string(), "chr1".to_string()];
        idx.gene_strands = vec!['+', '-'];
        let contig: Vec<u8> = [&c1[2400..2600], &rc(&c1[6500..6700])[..]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let a = decompose(&mut fasta, &idx, 0, 1, &contig, 23, 500, None, NO_WALLS).unwrap();
        assert!(!a.segments[1].forward);
        assert_eq!(a.verdict(), "simple", "{:?}", a.complexity);
        assert_eq!(a.chain().as_deref(), Some("GENEA::GENEB"));
        // The second gene's strand unknown: still an inversion.
        idx.gene_strands = vec!['+', '.'];
        let a = decompose(&mut fasta, &idx, 0, 1, &contig, 23, 500, None, NO_WALLS).unwrap();
        assert!(
            a.complexity.iter().any(|r| r == "inversion"),
            "{:?}",
            a.complexity
        );
        // Same-strand neighbours with the second read reverse: an inversion, and antisense.
        idx.gene_strands = vec!['+', '+'];
        let a = decompose(&mut fasta, &idx, 0, 1, &contig, 23, 500, None, NO_WALLS).unwrap();
        assert!(
            a.complexity.iter().any(|r| r == "inversion"),
            "{:?}",
            a.complexity
        );
    }

    #[test]
    fn insertion_and_an_antisense_partner_read_complex() {
        let (c1, c2) = (gen(11, 6000), gen(22, 6000));
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let idx = mk_index((2000, 3000));
        // gene A forward, 30 bp from NOWHERE, then gene B INVERTED.
        let contig: Vec<u8> =
            [&c1[2400..2600], &gen(99, 30)[..], &rc(&c2[2500..2700])[..]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let a = decompose(&mut fasta, &idx, 0, 1, &contig, 23, 500, None, NO_WALLS).unwrap();
        assert_eq!(a.verdict(), "complex");
        assert_eq!(a.segments.len(), 2);
        assert!(a.segments[0].forward);
        assert!(!a.segments[1].forward, "B segment must read reverse");
        assert_eq!(a.unplaced, vec![(200, 230)]);
        assert!(
            a.complexity.iter().any(|r| r == "insertion:30bp"),
            "{:?}",
            a.complexity
        );
        // Two chromosomes: B read reverse is antisense to its '+' gene, not an inversion.
        assert!(
            !a.complexity.iter().any(|r| r == "inversion"),
            "{:?}",
            a.complexity
        );
        assert!(
            a.complexity.iter().any(|r| r == "antisense:GENEB"),
            "{:?}",
            a.complexity
        );
    }

    #[test]
    fn a_far_off_transcript_breakend_is_flagged() {
        let (c1, c2) = (gen(11, 6000), gen(22, 40000));
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        // B's transcript is [2000,3000) but the contig's B side comes from 14000 —
        // 11 kb past the end, inside the padded window, far outside the annotation.
        let idx = mk_index((2000, 3000));
        let contig: Vec<u8> = [&c1[2400..2600], &c2[14000..14200]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let a = decompose(&mut fasta, &idx, 0, 1, &contig, 23, 20000, None, NO_WALLS).unwrap();
        assert_eq!(a.verdict(), "complex");
        assert_eq!(a.segments[1].dist_to_tx, 11000);
        assert!(
            a.complexity
                .iter()
                .any(|r| r.starts_with("off_transcript:GENEB")),
            "{:?}",
            a.complexity
        );
    }

    /// C6-003. Gene B's arm (`c2[30500..30700]`, inside its transcript `[30000, 31000)`) has
    /// three exact copies 9-25 kb upstream, inside its window, all at lower coordinates. The walls
    /// (the junction TSV's breakpoints, placed by the index k-mers in the gene) put the arm in the
    /// gene: simple, nothing disclosed. Without walls the transcript decides the same. A stretch
    /// whose every copy lies outside the transcript (`x`, three copies), with no wall, cannot be
    /// decided: it is kept at the lowest coordinate and disclosed (`placement_ambiguous`, the VCF
    /// flag); a wall on its chromosome decides it.
    #[test]
    fn a_repeated_arm_goes_to_the_wall_and_an_undecided_one_is_disclosed() {
        let c1 = gen(11, 6000);
        let mut c2 = gen(22, 40_000);
        let arm = c2[30_400..30_800].to_vec();
        for at in [5_000usize, 13_000, 21_000] {
            c2[at..at + arm.len()].copy_from_slice(&arm);
        }
        let x = gen(33, 400);
        for at in [8_000usize, 16_000, 24_000] {
            c2[at..at + x.len()].copy_from_slice(&x);
        }
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let idx = mk_index((30_000, 31_000));
        let contig: Vec<u8> = [&c1[2400..2600], &c2[30_500..30_700]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let pad = 30_000;
        let at_gene = |a: &Anatomy| {
            assert_eq!(a.verdict(), "simple", "{}", a.detail());
            let b = &a.segments[1];
            // Its end (a chance base or two of microhomology can move its start).
            assert_eq!(
                (b.r_end, b.dist_to_tx, b.copies),
                (30_700, 0, 1),
                "{}",
                a.detail()
            );
            assert!(
                !a.detail().contains("placement_ambiguous"),
                "{}",
                a.detail()
            );
        };
        // Walls: gene A's last base 2600, gene B's first 30501 (1-based).
        let walls = [Some(2600), Some(30_501)];
        at_gene(&decompose(&mut fasta, &idx, 0, 1, &contig, 23, pad, None, walls).unwrap());
        // No walls: the copy in the transcript.
        at_gene(&decompose(&mut fasta, &idx, 0, 1, &contig, 23, pad, None, NO_WALLS).unwrap());
        // The coordinate rule alone would have taken the copy at 5 kb (25 kb from the transcript).
        let lowest = choose_segments(
            vec![
                (200, 400, 1, true, 30_500, 30_677, 178),
                (200, 400, 1, true, 5_100, 5_277, 178),
            ],
            &unranked,
        );
        assert_eq!(lowest[0].4, 5_100);

        // `x`'s three copies, none in the transcript.
        let far: Vec<u8> = [&c1[2400..2600], &x[100..300]].concat();
        let a = decompose(&mut fasta, &idx, 0, 1, &far, 23, pad, None, NO_WALLS).unwrap();
        let b = &a.segments[1];
        assert_eq!((b.r_end, b.copies), (8_300, 3), "{}", a.detail());
        assert!(
            a.detail().contains("[placement_ambiguous:GENEB:3]"),
            "{}",
            a.detail()
        );
        // A disclosure, not a complexity reason: what makes this complex is its distance.
        assert!(!a.complexity.iter().any(|r| r.contains("placement")));
        let vb = &super::super::vcf::junction_boundaries(&a, Some(&far), None)[0];
        assert!(vb.info[1].contains(&("KS_PLACEMENT_AMBIGUOUS", String::new())));
        assert!(!vb.info[0]
            .iter()
            .any(|(k, _)| *k == "KS_PLACEMENT_AMBIGUOUS"));
        // A wall on its chromosome decides it: the copy nearest the wall.
        let a = decompose(
            &mut fasta,
            &idx,
            0,
            1,
            &far,
            23,
            pad,
            None,
            [Some(2600), Some(30_501)],
        )
        .unwrap();
        assert_eq!((a.segments[1].r_end, a.segments[1].copies), (24_300, 1));
    }

    #[test]
    fn a_micro_segment_of_a_real_gene_is_a_segment_not_an_insertion() {
        let (c1, c2) = (gen(11, 6000), gen(22, 6000));
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let idx = mk_index((2000, 3000));
        // A chained junction routing through 28bp of gene B from ELSEWHERE in its
        // window, inverted, before the main B arm: the sliver must surface as its own
        // segment (it is what reconciles the pair label with the architecture), not be
        // dropped to the floor and misreported as an untemplated insertion.
        let contig: Vec<u8> = [&c1[2400..2600], &rc(&c2[2100..2128])[..], &c2[2500..2700]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let a = decompose(&mut fasta, &idx, 0, 1, &contig, 23, 500, None, NO_WALLS).unwrap();
        assert_eq!(a.verdict(), "complex");
        assert_eq!(a.segments.len(), 3, "{:?}", a.segments);
        let micro = &a.segments[1];
        assert_eq!((micro.q_start, micro.q_end), (200, 228));
        assert_eq!(micro.gene, "GENEB");
        assert!(!micro.forward);
        assert!(a.unplaced.is_empty(), "{:?}", a.unplaced);
        assert!(a.complexity.iter().any(|r| r == "inversion"));
        assert!(
            a.complexity.iter().any(|r| r == "segments:3"),
            "{:?}",
            a.complexity
        );
        assert!(!a.complexity.iter().any(|r| r.starts_with("insertion")));
        assert_eq!(a.chain().as_deref(), Some("GENEA::GENEB(28bp,inv)::GENEB"));
    }

    #[test]
    fn an_annotation_names_the_off_transcript_segment_and_the_chain_uses_it() {
        let (c1, c2) = (gen(11, 6000), gen(22, 40000));
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let idx = mk_index((2000, 3000));
        let contig: Vec<u8> = [&c1[2400..2600], &c2[14000..14200]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        // Without an annotation the far segment is "GENEB +11kb"; with one naming the
        // territory, it gets its real name — and the chain speaks it, strand included.
        let mut genes: GeneMap = HashMap::new();
        genes.insert(
            "chr2".to_string(),
            vec![(13000, 16000, "OTHERG".to_string(), '-')],
        );
        let a = decompose(
            &mut fasta,
            &idx,
            0,
            1,
            &contig,
            23,
            20000,
            Some(&genes),
            NO_WALLS,
        )
        .unwrap();
        let seg = &a.segments[1];
        assert_eq!(seg.host.as_deref(), Some("OTHERG"));
        assert_eq!(seg.name(), "OTHERG");
        assert_eq!(seg.strand, '-');
        assert_eq!(
            seg.dist_to_tx, 11000,
            "distance stays relative to the WINDOW gene"
        );
        // GENEA(+, fwd) is sense; OTHERG(-, fwd) is antisense — as-is orientation wins
        // the tie by sign convention and the inverted sliver is marked.
        assert_eq!(a.chain().as_deref(), Some("GENEA::OTHERG(inv)"));
        assert!(
            a.detail().contains("(OTHERG; GENEB +11kb from tx)"),
            "{}",
            a.detail()
        );
    }

    /// A germline-sized indel inside gene A, ~500 bp before the junction: 3 contig bases where
    /// the reference has a 6-base homopolymer. The seeds either side sit on two diagonals; the
    /// anatomy is still the one simple A::B junction, with the indel annotated on A's segment.
    #[test]
    fn a_small_indel_inside_a_gene_does_not_split_its_segment() {
        let (mut c1, c2) = (gen(11, 6000), gen(22, 6000));
        c1[2500..2506].copy_from_slice(b"TTTTTT");
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let idx = mk_index((2000, 3000));
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        for lead in [&b"TTT"[..], &b"TTTTTTTA"[..]] {
            let contig: Vec<u8> =
                [&c1[2000..2500], lead, &c1[2506..3000], &c2[2500..2700]].concat();
            // The seeds alone split A in two; the merge is what makes it one segment.
            let raw =
                segments_of(&mut fasta, &idx, 0, 1, &contig, 23, 500, None, NO_WALLS).unwrap();
            assert_eq!(raw.len(), 3, "{raw:?}");
            let a = decompose(&mut fasta, &idx, 0, 1, &contig, 23, 500, None, NO_WALLS).unwrap();
            assert_eq!(a.segments.len(), 2, "{:?}", a.segments);
            assert_eq!(a.verdict(), "simple", "{:?}", a.complexity);
            assert_eq!(a.chain().as_deref(), Some("GENEA::GENEB"));
            let s = &a.segments[0];
            assert_eq!((s.q_start, s.r_start, s.r_end), (0, 2000, 3000));
            assert_eq!(s.indels.len(), 1, "{:?}", s.indels);
            // Net length change as the two diagonals measure it: the contig is shorter by 3
            // bases, or longer by 2 with the inserted base after the homopolymer.
            let d = &s.indels[0];
            assert_eq!(d.r_gap - d.q_gap, 6 - lead.len() as i64, "{d:?}");
            assert!(a.detail().contains("[indel q"), "{}", a.detail());
        }
    }

    /// A same-gene gap of a few hundred reference bases is a real deletion the seeds resolve,
    /// and a same-gene piece that does not continue the one before it (a duplication) is a
    /// real rearrangement: neither is merged.
    #[test]
    fn a_large_deletion_or_a_duplication_inside_a_gene_stays_separate() {
        let (c1, c2) = (gen(11, 6000), gen(22, 6000));
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let idx = mk_index((2000, 3000));
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let deletion: Vec<u8> = [&c1[2000..2300], &c1[2600..2900], &c2[2500..2700]].concat();
        let duplication: Vec<u8> = [&c1[2000..2500], &c1[2300..2700], &c2[2500..2700]].concat();
        for contig in [deletion, duplication] {
            let a = decompose(&mut fasta, &idx, 0, 1, &contig, 23, 500, None, NO_WALLS).unwrap();
            assert_eq!(a.segments.len(), 3, "{:?}", a.segments);
            assert!(a.segments.iter().all(|s| s.indels.is_empty()));
            assert!(
                a.complexity.iter().any(|r| r == "segments:3"),
                "{:?}",
                a.complexity
            );
            assert_eq!(a.chain().as_deref(), Some("GENEA::GENEA::GENEB"));
        }
    }

    /// A read for the linking check: a name, a mate number and its bases. The BAM fields are
    /// placeholders — the check never reads them.
    fn read(name: &str, mate: u8, seq: &[u8]) -> ReadMeta {
        ReadMeta {
            seq: seq.to_vec(),
            name: name.to_string(),
            xv: None,
            rx: None,
            mate,
            chrom: "*".into(),
            pos: 0,
            mapq: 0,
            flag: 0,
            cigar: "*".into(),
            mate_chrom: "*".into(),
            mate_pos: 0,
            tlen: 0,
            nm: None,
            sa: None,
            fl: String::new(),
            clip: Default::default(),
        }
    }

    /// A clean contig's measured agreement, for the sibling test inside the linking check.
    fn clean_stats() -> AlignStats {
        AlignStats {
            n_reads: 80,
            n_bases: 10_000,
            n_mismatch: 10,
            rate: Some(0.001),
            ..AlignStats::default()
        }
    }

    /// A balanced translocation between gene A (chr1) and gene B (chr2) whose break in B
    /// duplicated a 200 bp stretch D, present on BOTH derivatives:
    ///   der1 = A_left · D · B_right      der2 = B_left · D · A_right
    /// The assembler walks der1's junction into D and leaves through der2's, so the contig
    /// reads A, B, A again (A and A' abutting where A broke). No fragment carries both junctions:
    /// der1's fragments continue into B_right past D, der2's come from B_left before it, and a
    /// wild-type A fragment fits A and A' but crosses neither junction. So the contig is two
    /// junctions, the fusion and its reciprocal, not one molecule — in the anatomy and the VCF.
    #[test]
    fn a_reciprocal_translocation_with_a_shared_segment_is_two_junctions() {
        let (c1, c2) = (gen(11, 6000), gen(22, 6000));
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let idx = mk_index((2000, 3000));
        let der1: Vec<u8> = [&c1[2000..2600], &c2[2500..3000]].concat(); // junction at 600
        let der2: Vec<u8> = [&c2[2000..2700], &c1[2600..3200]].concat(); // junction at 700
        let x: Vec<u8> = [&c1[2300..2600], &c2[2500..2700], &c1[2600..2900]].concat();
        // The pair's other contigs: a B arm (where der1's B_right mates fit) and der2 itself.
        let b_arm = c2[2300..3000].to_vec();
        let y: Vec<u8> = [&c2[2300..2700], &c1[2600..2900]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let mut a = decompose(&mut fasta, &idx, 0, 1, &x, 23, 500, None, NO_WALLS).unwrap();
        assert_eq!(a.segments.len(), 3, "{:?}", a.segments);
        assert_eq!(a.chain().as_deref(), Some("GENEA::GENEB::GENEA"));
        let js = a.linked_junctions().expect("an A::B::A' contig");
        // Each junction's boundary brackets where the pieces were joined (a base or two either
        // way where the next base happens to match both sides).
        for ((lo, hi), j) in js.into_iter().zip([300, 500]) {
            assert!(lo <= j && j <= hi && hi - lo < 23, "{js:?}");
        }
        let reads = [
            // der1: crosses the fusion junction; its mate runs out of D into B_right.
            read("der1", 1, &der1[520..640]),
            read("der1", 2, &der1[750..870]),
            // der2: crosses the reciprocal junction; its mate comes from B_left into D.
            read("der2", 1, &der2[660..780]),
            read("der2", 2, &der2[450..570]),
            // Inside D only.
            read("dup", 1, &c2[2520..2640]),
            read("dup", 2, &c2[2560..2680]),
            // Wild-type A, one mate either side of A's break.
            read("wt", 1, &c1[2400..2520]),
            read("wt", 2, &c1[2650..2770]),
        ];
        let sibs = PairContigs::new([(0usize, &x[..]), (1, &b_arm[..]), (2, &y[..])], 23);
        let (n, _) = count_linking_fragments(js, 0, &x, &reads, &sibs, Some(&clean_stats()), 23);
        assert_eq!(n, 0);
        // The inner piece spans about 200 bases (its boundaries bracket the joins by a base or
        // two): a linking fragment covers that plus a k-mer on each side.
        let needed = js[1].1 - js[0].0 + 2 * 23;
        assert!((246..=250).contains(&needed), "{js:?}");
        let unshown = {
            let mut u = a.clone();
            u.check_linking(0, &x, &reads, &sibs, Some(&clean_stats()), 23, Some(200));
            u
        };
        a.check_linking(0, &x, &reads, &sibs, Some(&clean_stats()), 23, Some(300));
        assert_eq!(a.linking_reach.map(|r| r.needed), Some(needed));
        assert_eq!(a.verdict(), "reciprocal");
        assert_eq!(a.chain().as_deref(), Some("GENEA::GENEB | GENEB::GENEA"));
        assert!(
            !a.complexity.iter().any(|r| r == "segments:3"),
            "{:?}",
            a.complexity
        );
        assert!(a.complexity.iter().any(|r| r == "linking_fragments:0"));
        // C7-012: what the zero rests on, the fragments that crossed either junction (der1's and
        // der2's), each of which would have shown both junctions on one molecule long enough.
        assert!(
            a.complexity.iter().any(|r| r == "junction_fragments:2"),
            "{:?}",
            a.complexity
        );
        // The VCF: one BND pair per junction, each carrying its own junction's chain.
        assert_eq!(super::super::vcf::junction_ends(&a).len(), 2);
        assert_eq!(
            super::super::vcf::boundary_chains(&a),
            vec![Some("GENEA::GENEB".into()), Some("GENEB::GENEA".into())]
        );
        // The same zero from a library whose median fragment (200) could not have reached
        // across: no evidence either way. Undetermined, the chain kept as read, the reason said.
        assert_eq!(unshown.verdict(), "undetermined");
        assert_eq!(unshown.chain().as_deref(), Some("GENEA::GENEB::GENEA"));
        assert!(unshown.reciprocal_chains().is_none());
        assert!(
            unshown.detail().ends_with(&format!(
                "segments:3,linking_fragments:0,junction_fragments:2,linking_needs:{needed}bp,\
                 library_fragment:200bp"
            )),
            "{}",
            unshown.detail()
        );
        // Unmeasured is not long enough.
        let mut unmeasured = unshown.clone();
        unmeasured.linking = None;
        unmeasured.complexity.retain(|r| r == "segments:3");
        unmeasured.check_linking(0, &x, &reads, &sibs, Some(&clean_stats()), 23, None);
        assert_eq!(unmeasured.verdict(), "undetermined");
    }

    /// The same contig shape from a true insertion of B into A: fragments carry both junctions
    /// (mates either side of the inserted stretch, and a read crossing it whole), so the chain
    /// stands and the anatomy records how many fragments link it.
    #[test]
    fn an_insertion_whose_fragments_link_both_junctions_keeps_its_chain() {
        let (c1, c2) = (gen(11, 6000), gen(22, 6000));
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let idx = mk_index((2000, 3000));
        let x: Vec<u8> = [&c1[2300..2600], &c2[2500..2700], &c1[2600..2900]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let mut a = decompose(&mut fasta, &idx, 0, 1, &x, 23, 500, None, NO_WALLS).unwrap();
        assert!(a.linked_junctions().is_some(), "an A::B::A' contig");
        let reads = [
            read("pair", 1, &x[250..370]),
            read("pair", 2, &x[450..570]),
            read("whole", 1, &x[260..540]),
            // One junction only: does not link.
            read("half", 1, &x[250..370]),
            read("half", 2, &x[320..440]),
        ];
        let sibs = PairContigs::new([(0usize, &x[..])], 23);
        a.check_linking(0, &x, &reads, &sibs, Some(&clean_stats()), 23, Some(300));
        assert_eq!(a.linking, Some(2));
        assert_eq!(a.verdict(), "complex");
        assert_eq!(a.chain().as_deref(), Some("GENEA::GENEB::GENEA"));
        assert!(a.complexity.iter().any(|r| r == "segments:3"));
        assert!(
            a.detail().ends_with("linking_fragments:2"),
            "{}",
            a.detail()
        );
        assert_eq!(
            super::super::vcf::boundary_chains(&a),
            vec![Some("GENEA::GENEB::GENEA".into()); 2]
        );
    }

    /// The shape needs A and A' within `RECIPROCAL_MAX_GAP` of each other: a contig reading A,
    /// B, then a stretch of A 200 bases on is not offered to the linking check; one whose A
    /// pieces are 32 bases apart (a small loss at the break, beyond the old abut-within-k rule)
    /// is.
    #[test]
    fn an_a_b_a_contig_is_offered_when_its_a_pieces_are_a_modest_distance_apart() {
        let (c1, c2) = (gen(11, 6000), gen(22, 6000));
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let idx = mk_index((2000, 3000));
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let far: Vec<u8> = [&c1[2100..2400], &c2[2500..2700], &c1[2600..2900]].concat();
        let a = decompose(&mut fasta, &idx, 0, 1, &far, 23, 500, None, NO_WALLS).unwrap();
        assert_eq!(a.segments.len(), 3);
        assert!(a.linked_junctions().is_none());
        let near: Vec<u8> = [&c1[2268..2568], &c2[2500..2700], &c1[2600..2900]].concat();
        let a = decompose(&mut fasta, &idx, 0, 1, &near, 23, 500, None, NO_WALLS).unwrap();
        assert_eq!(a.segments.len(), 3, "{:?}", a.segments);
        assert!(a.linked_junctions().is_some(), "{:?}", a.segments);
    }

    #[test]
    fn legacy_index_without_tx_coords_declines() {
        let (c1, c2) = (gen(11, 6000), gen(22, 6000));
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let mut idx = mk_index((2000, 3000));
        idx.has_strand = false;
        let contig: Vec<u8> = [&c1[2400..2600], &c2[2500..2700]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        assert!(decompose(&mut fasta, &idx, 0, 1, &contig, 23, 500, None, NO_WALLS).is_none());
    }

    // ─── DEC-7 (c): every boundary placed by the two-reference wall walk (NF-1, C6-046) ───

    /// A base other than `b` and, when given, other than `c` too.
    fn other_than(b: u8, c: Option<u8>) -> u8 {
        *b"ACGT"
            .iter()
            .find(|&&x| x != b && Some(x) != c)
            .expect("four bases")
    }

    /// The two chromosomes of the further-join fixtures, the further join made clean: GENEB's last
    /// base (chr2:2700) differs from the base before A' (chr1:2800), and GENEB's continuation
    /// (chr2:2701) from A''s first base (chr1:2801), so no base is shared by chance.
    fn clean_chroms() -> (Vec<u8>, Vec<u8>) {
        let (mut c1, mut c2) = (gen(11, 6000), gen(22, 6000));
        c1[2799] = other_than(c2[2699], None);
        c2[2700] = other_than(c1[2800], None);
        (c1, c2)
    }

    /// A complex contig `A::B::A'` whose A' lies far from A (not the reciprocal shape): GENEA
    /// (chr1) 2300..2600, then `b` (GENEB's chr2 2500..2700 as the caller gives it), then `mid`,
    /// then GENEA again from chr1 2800. Its own junction is the A->B join at contig 300, given
    /// its walls (GENEA's last base chr1:2600, GENEB's first chr2:2501); the B->A' join is a
    /// further boundary. Returns the anatomy, the contig and the own junction's walls.
    fn further_join(
        c1: &[u8],
        c2: &[u8],
        b: &[u8],
        mid: &[u8],
    ) -> (Anatomy, Vec<u8>, JunctionWalls) {
        // No chance microhomology at the own join, so its walls are exactly the cut.
        assert_ne!(c1[2600], c2[2500], "fixture: the own join must be clean");
        assert_ne!(c1[2599], c2[2499], "fixture: the own join must be clean");
        let fa = write_ref(&[("chr1", c1), ("chr2", c2)]);
        let idx = mk_index((2000, 3000));
        let contig: Vec<u8> = [&c1[2300..2600], b, mid, &c1[2800..3000]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let a = decompose(
            &mut fasta,
            &idx,
            0,
            1,
            &contig,
            23,
            500,
            None,
            [Some(2600), Some(2501)],
        )
        .unwrap();
        assert_eq!(a.segments.len(), 3, "{:?}", a.segments);
        let own = JunctionWalls {
            gene_a: 0,
            a: 2600,
            fwd_a: true,
            gene_b: 1,
            b: 2501,
            fwd_b: true,
            a_end: 300,
            b_start: 300,
            ci: [(0, 0); 2],
        };
        (a, contig, own)
    }

    /// DEC-7 (c), NF-1 (test a). A substitution on GENEB 5 bases before the FURTHER join (B->A')
    /// ends GENEB's last exact seed there, so its segment used to stop 6 bases short: `POS` 6
    /// bases off with no `CIPOS`, and the 6 bases (GENEB's own sequence with the variant) written
    /// into `ALT` as inserted. The wall walk crosses the substitution, as it does at the junction's
    /// own boundary: `POS` is GENEB's true last base (chr2:2700), A' starts at chr1:2801, nothing
    /// is inserted and no `CIPOS` is written for the crossed base. The own boundary is unchanged.
    #[test]
    fn a_variant_before_a_further_join_is_crossed_by_the_wall_walk() {
        let (c1, c2) = clean_chroms();
        let mut b = c2[2500..2700].to_vec();
        b[194] = other_than(b[194], None); // 5 GENEB bases follow it before the join
        let (a, contig, own) = further_join(&c1, &c2, &b, &[]);
        let bs = super::super::vcf::junction_boundaries(&a, Some(&contig), Some(&own));
        assert_eq!(bs.len(), 2);
        // The own boundary: from its walls, as before.
        assert_eq!((bs[0].ends.0.pos, bs[0].ends.1.pos), (2600, 2501));
        assert!(bs[0].info.iter().all(Vec::is_empty), "{:?}", bs[0].info);
        assert!(bs[0].inserted.is_empty());
        // The further boundary: GENEB's true last base, A''s first, exact.
        assert_eq!(
            (bs[1].ends.0.chrom.as_str(), bs[1].ends.0.pos),
            ("chr2", 2700),
            "{:?}",
            a.segments
        );
        assert_eq!(
            (bs[1].ends.1.chrom.as_str(), bs[1].ends.1.pos),
            ("chr1", 2801)
        );
        assert!(bs[1].info.iter().all(Vec::is_empty), "{:?}", bs[1].info);
        assert!(
            bs[1].inserted.is_empty(),
            "reference bases with a variant are not inserted: {:?}",
            String::from_utf8_lossy(&bs[1].inserted)
        );
        assert_eq!(a.walled, vec![true, true]);
        // The anatomy reads the same joins (one geometry): GENEB's segment runs to the join.
        assert_eq!((a.segments[1].q_end, a.segments[1].r_end), (500, 2700));
        assert_eq!(a.segments[2].q_start, 500);
        assert!(a.unplaced.is_empty(), "{:?}", a.unplaced);
    }

    /// DEC-7 (c), NF-1, point 2. A substitution 15 bases before the further join used to leave a
    /// 16-base gap between the seed-bounded segments: the anatomy read it as an untemplated
    /// insertion (`insertion:16bp`, `[16bp]` in the chain) of GENEB's own sequence. The anatomy
    /// reads the wall-placed join: no insertion, and the VCF writes the join exactly.
    #[test]
    fn a_variant_further_from_a_join_is_not_an_insertion() {
        let (c1, c2) = clean_chroms();
        let mut b = c2[2500..2700].to_vec();
        b[184] = other_than(b[184], None); // 15 GENEB bases follow it before the join
        let (a, contig, own) = further_join(&c1, &c2, &b, &[]);
        assert!(
            !a.complexity.iter().any(|r| r.starts_with("insertion:")),
            "{:?}",
            a.complexity
        );
        assert_eq!(a.chain().as_deref(), Some("GENEA::GENEB::GENEA"));
        let bs = super::super::vcf::junction_boundaries(&a, Some(&contig), Some(&own));
        assert_eq!((bs[1].ends.0.pos, bs[1].ends.1.pos), (2700, 2801));
        assert!(bs[1].inserted.is_empty());
        assert!(bs[1].info.iter().all(Vec::is_empty), "{:?}", bs[1].info);
    }

    /// DEC-7 (c), NF-1 (test b). Seven bases neither reference spells at the further join (each
    /// differs from GENEB's continuation and from what precedes A' on chr1, so neither walk
    /// claims any): the ends stay at each gene's last spelled base, the true join lies somewhere
    /// in the stretch, so both records carry `CIPOS` spanning it (`0,7` on GENEB's end, which
    /// keeps its left; `-7,0` on A''s, which keeps its right), as the junction's own boundary
    /// writes a crossed-wall stretch (C6-005), and both `ALT`s carry the seven bases (C6-009).
    #[test]
    fn untemplated_bases_at_a_further_join_are_cipos_and_inserted() {
        let (c1, c2) = clean_chroms();
        let mid: Vec<u8> = (0..7)
            .map(|i| other_than(c2[2700 + i], Some(c1[2793 + i])))
            .collect();
        let (a, contig, own) = further_join(&c1, &c2, &c2[2500..2700], &mid);
        let bs = super::super::vcf::junction_boundaries(&a, Some(&contig), Some(&own));
        assert_eq!((bs[1].ends.0.pos, bs[1].ends.1.pos), (2700, 2801));
        assert_eq!(bs[1].inserted, mid);
        assert_eq!(bs[1].info[0], vec![("CIPOS", "0,7".to_string())]);
        assert_eq!(bs[1].info[1], vec![("CIPOS", "-7,0".to_string())]);
        // The anatomy: an interior stretch under MIN_INSERTION, not a reason.
        assert!(a.unplaced.is_empty(), "{:?}", a.unplaced);
    }

    /// DEC-7 (c), NF-1 (test c). Three bases both references spell at the further join (the end
    /// of GENEB's piece equals the three bases before A' on chr1): exact microhomology, placed
    /// by the named-breakend convention as before. GENEB, read first, keeps them (`POS`
    /// chr2:2700); A''s `POS` is its first base past them (chr1:2801); both records carry
    /// `CIPOS=-3,0`, `HOMLEN=3` and the bases.
    #[test]
    fn microhomology_at_a_further_join_is_homlen_as_before() {
        let (mut c1, c2) = clean_chroms();
        c1[2797..2800].copy_from_slice(&c2[2697..2700]);
        c1[2796] = other_than(c2[2696], None);
        let (a, contig, own) = further_join(&c1, &c2, &c2[2500..2700], &[]);
        let bs = super::super::vcf::junction_boundaries(&a, Some(&contig), Some(&own));
        assert_eq!((bs[1].ends.0.pos, bs[1].ends.1.pos), (2700, 2801));
        let hom = String::from_utf8_lossy(&c2[2697..2700]).into_owned();
        for i in 0..2 {
            assert_eq!(
                bs[1].info[i],
                vec![
                    ("CIPOS", "-3,0".to_string()),
                    ("HOMLEN", "3".to_string()),
                    ("HOMSEQ", hom.clone()),
                ],
                "end {i}"
            );
        }
        assert!(bs[1].inserted.is_empty());
    }

    /// DEC-7 (c), C6-046 (test e). An `A::B::A'` contig whose A pieces lie 96 bases apart on the
    /// reference (within `RECIPROCAL_MAX_GAP`), but with a substitution on A 6 bases before the
    /// first join: A's seed-bounded segment stopped 6 bases short, so the shape test read 102
    /// and did not offer the contig to the linking check. The test reads the wall-placed ends.
    #[test]
    fn a_seed_shortened_end_no_longer_hides_the_reciprocal_shape() {
        let (mut c1, mut c2) = (gen(11, 6000), gen(22, 6000));
        // The second join clean: no base shared by chance between GENEB's end and A''s start.
        c1[2695] = other_than(c2[2699], None);
        c2[2700] = other_than(c1[2696], None);
        let fa = write_ref(&[("chr1", &c1), ("chr2", &c2)]);
        let idx = mk_index((2000, 3000));
        let mut a_piece = c1[2300..2600].to_vec();
        a_piece[294] = other_than(a_piece[294], None);
        let x: Vec<u8> = [&a_piece[..], &c2[2500..2700], &c1[2696..2900]].concat();
        let mut fasta = IndexedFasta::open(&fa).unwrap();
        let a = decompose(&mut fasta, &idx, 0, 1, &x, 23, 500, None, NO_WALLS).unwrap();
        assert_eq!(a.segments.len(), 3, "{:?}", a.segments);
        assert_eq!(a.segments[0].r_end, 2600, "{:?}", a.segments);
        let js = a.linked_junctions().expect("offered to the linking check");
        assert!(
            js[0].0 <= 300 && 300 <= js[0].1 && js[0].1 - js[0].0 < 3,
            "{js:?}"
        );
    }

    /// DEC-7 (c), C6-046. Where an end entering the reciprocal-shape test is not wall-confirmed
    /// (the walk could not run at its join), the end may sit up to `k - 1` bases short of the
    /// join, so the gap tolerance widens by `2k` for that test; wall-confirmed ends keep
    /// `RECIPROCAL_MAX_GAP`. A pieces 120 bases apart: offered unless both joins are walled.
    #[test]
    fn an_end_the_walk_did_not_confirm_widens_the_shape_tolerance_by_2k() {
        let seg = |q: (usize, usize), chrom: &str, r: (i64, i64), gi: u32| Segment {
            q_start: q.0,
            q_end: q.1,
            chrom: chrom.into(),
            r_start: r.0,
            r_end: r.1,
            forward: true,
            gene: format!("G{gi}"),
            gene_idx: gi,
            dist_to_tx: 0,
            strand: '+',
            host: None,
            indels: Vec::new(),
            copies: 1,
        };
        let at = |walled: Vec<bool>, gap: i64| Anatomy {
            segments: vec![
                seg((0, 300), "chr1", (2300, 2600), 0),
                seg((300, 500), "chr2", (2500, 2700), 1),
                seg((500, 700), "chr1", (2600 + gap, 2800 + gap), 0),
            ],
            unplaced: vec![],
            complexity: vec![],
            linking: None,
            linking_reach: None,
            walled,
            join_ci: Vec::new(),
            k: 23,
        };
        assert!(at(vec![true, true], 120).linked_junctions().is_none());
        assert!(at(vec![true, true], 100).linked_junctions().is_some());
        assert!(at(vec![false, true], 120).linked_junctions().is_some());
        assert!(at(vec![true, false], 120).linked_junctions().is_some());
        assert!(at(vec![], 146).linked_junctions().is_some());
        assert!(at(vec![], 147).linked_junctions().is_none());
    }

    /// Audit 7 C7-049: `single_gene` is one gene of the index, not one symbol. Two indexed genes
    /// sharing a name (X/Y PAR genes, a duplicated symbol) are two genes, and their clean join is
    /// simple; one gene on both sides is still `single_gene`.
    #[test]
    fn single_gene_compares_genes_by_index_not_name() {
        let seg = |q: (usize, usize), chrom: &str, r: (i64, i64), gi: u32| Segment {
            q_start: q.0,
            q_end: q.1,
            chrom: chrom.into(),
            r_start: r.0,
            r_end: r.1,
            forward: true,
            gene: "GENEA".into(),
            gene_idx: gi,
            dist_to_tx: 0,
            strand: '+',
            host: None,
            indels: Vec::new(),
            copies: 1,
        };
        let two = anatomy_of(
            vec![
                seg((0, 150), "chrX", (1000, 1150), 0),
                seg((150, 300), "chrY", (5000, 5150), 1),
            ],
            vec![],
            300,
            23,
        );
        assert!(
            !two.complexity.iter().any(|c| c.starts_with("single_gene")),
            "{:?}",
            two.complexity
        );
        let one = anatomy_of(
            vec![
                seg((0, 150), "chr1", (1000, 1150), 0),
                seg((150, 300), "chr1", (5000, 5150), 0),
            ],
            vec![],
            300,
            23,
        );
        assert!(
            one.complexity.iter().any(|c| c == "single_gene:GENEA"),
            "{:?}",
            one.complexity
        );
    }
}
