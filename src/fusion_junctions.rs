//! Junction-level fusion calling. The junction gate runs on every run; the junction calls TSV
//! (`--fusion-junction-calls`) is its optional output, and writing it changes no call.
//!
//! Reframes the call unit from the gene PAIR to the JUNCTION CONTIG. A pair routinely assembles
//! several contigs — a bridged junction plus arms, and sometimes several distinct junctions (real
//! isoforms). This module: takes the pair's assembled contigs and its supporting reads, counts the
//! fragments (read names; copies not collapsed) that SPAN each junction contig, MERGES junction
//! contigs that are the same junction (the same walls on the same sides; shared spanning
//! molecules only for a wall one of them lacks, never against a wall both place) into one call,
//! each contig joining at most one, and returns one call per merged junction sorted by spanning
//! support. A contig carrying a further junction (the reciprocal join of an `A::B::A'` contig)
//! offers that one to merging too, so a join is one call however many contigs carry it.
//! The caller then judges each junction on its own representative contig and applies a
//! per-junction gate to that verdict (`junction_passes`, `--min-junction-spanning-molecules`: a floor on
//! the representative contig's independent molecules); a junction does not inherit the pair's
//! PASS.
//!
//! Rationale: the count of fragments bridging
//! a single junction de-confounds co-capture depth from real junction support — high-read chimeras
//! bridge a junction with only 2–6 molecules, real fusions with tens to thousands. Merging on the
//! walls each contig's own sequence places keeps real isoforms and reciprocal derivatives separate
//! while collapsing assembly jitter.

use std::collections::{HashMap, HashSet};

use anyhow::{Context, Result};

use crate::fusion_assembly::{FusionContig, KmerGene};
use crate::fusion_report::{contig_kmer_pos, place_detailed, ReadMeta};
use crate::fusions::FusionRecord;

/// Two junction contigs merge into one call when their spanning-molecule sets overlap at least this
/// much (Jaccard). Same breakpoint reuses the same molecules; a distinct isoform does not.
///
/// Why one half: Jaccard >= 0.5 holds exactly when the molecules the two contigs share are at least
/// as many as the ones only one of them has (|A ∩ B| >= |A △ B|). Two contigs of one junction
/// split its molecules by which contig each read assembled into, and most molecules land in both;
/// two junctions share a molecule only by chance (a read placing on the wrong one), so the shared
/// ones are the minority. Majority-shared is the line between "one junction's molecules" and
/// "two junctions' molecules with some overlap" (audit 7 C7-044).
const MERGE_JACCARD: f64 = 0.5;

/// The Jaccard of two contigs' spanning-molecule sets and how many they share, when it reaches
/// [`MERGE_JACCARD`] with at least one shared molecule; `None` otherwise (an empty set included).
fn molecule_share<T: Eq + std::hash::Hash>(a: &HashSet<T>, b: &HashSet<T>) -> Option<(f64, usize)> {
    if a.is_empty() || b.is_empty() {
        return None;
    }
    let inter = a.intersection(b).count();
    let jac = inter as f64 / (a.len() + b.len() - inter) as f64;
    (inter > 0 && jac >= MERGE_JACCARD).then_some((jac, inter))
}

/// Two junction contigs whose walls (`fusions::contig_geometry`: where each gene's reference stops
/// spelling the contig) agree within this many bases on BOTH sides, each on the same side, are the
/// same junction ([`Walls::same_junction`]). This is the merge key whenever both contigs have both
/// walls; when one of them lacks a wall, a wall both place must still agree
/// ([`Walls::disagrees`]) and shared molecules decide for the one missing. The walls are read off the
/// contigs' own sequence, so two contigs of one junction give the same walls; the tolerance is the
/// breakends' `MODE_TOL`, for a sequencing error at the wall itself.
pub(crate) const MERGE_WALL_TOL: i64 = 2;

/// A junction contig's two walls, each with the SIDE of it the contig's own bases of that gene lie
/// on: `fwd_a` is whether the contig reads gene A on the reference's forward strand, so gene A's
/// bases lie BELOW its wall (`Some(true)`) or above it (`Some(false)`); likewise `fwd_b`, where
/// forward puts gene B's bases ABOVE its wall. 1-based coordinates, as
/// `ContigGeometry::wall_a`/`wall_b`.
///
/// A position alone is not a junction. The two derivative junctions of a balanced reciprocal
/// translocation break each gene at the same place, so their walls sit within a base or two of each
/// other on both genes; what differs is which side of each break each derivative keeps. Keyed on
/// position alone, the two merged into one junction (judged on whichever contig was longer), and
/// the pair's second derivative, with its opposite 5' partner, disappeared from every output.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Walls {
    pub a: Option<i64>,
    pub fwd_a: Option<bool>,
    pub b: Option<i64>,
    pub fwd_b: Option<bool>,
}

impl Walls {
    /// Both walls placed, each with its side.
    pub(crate) fn complete(&self) -> bool {
        self.a.is_some() && self.b.is_some() && self.fwd_a.is_some() && self.fwd_b.is_some()
    }

    /// Two complete wall sets describe the same DNA junction: each gene's wall within
    /// [`MERGE_WALL_TOL`], on the same side. `false` when either is incomplete (the caller decides
    /// those on shared molecules, unless [`Walls::disagrees`]).
    pub(crate) fn same_junction(&self, other: &Walls) -> bool {
        match (self.a, self.b, other.a, other.b) {
            (Some(ai), Some(bi), Some(aj), Some(bj)) => {
                self.complete()
                    && other.complete()
                    && (ai - aj).abs() <= MERGE_WALL_TOL
                    && (bi - bj).abs() <= MERGE_WALL_TOL
                    && self.fwd_a == other.fwd_a
                    && self.fwd_b == other.fwd_b
            }
            _ => false,
        }
    }

    /// Gene A's wall with its side, when the contig places both.
    fn wall_a(&self) -> Option<(i64, bool)> {
        Some((self.a?, self.fwd_a?))
    }

    /// Gene B's wall with its side, when the contig places both.
    fn wall_b(&self) -> Option<(i64, bool)> {
        Some((self.b?, self.fwd_b?))
    }

    /// Some gene's wall is placed, with its side, by BOTH wall sets and the two disagree: more
    /// than [`MERGE_WALL_TOL`] apart, or on opposite sides. Two contigs that disagree on a wall
    /// both know are two junctions, however many molecules they share and whatever wall either
    /// lacks (audit 6, C6-013). On two complete wall sets it is exactly `!same_junction`.
    pub(crate) fn disagrees(&self, other: &Walls) -> bool {
        let differ = |x: Option<(i64, bool)>, y: Option<(i64, bool)>| match (x, y) {
            (Some((p, s)), Some((q, t))) => (p - q).abs() > MERGE_WALL_TOL || s != t,
            _ => false,
        };
        differ(self.wall_a(), other.wall_a()) || differ(self.wall_b(), other.wall_b())
    }
}

/// Whether each gene's arm of a contig is identified by panel-unique k-mers only, for the pair's
/// genes `genes` (pair-key order): the contig carries that gene's index k-mers and every one of
/// them occurs more than once in the genome (`multi_copy`, the index's `genome_copies > 1` set).
/// Such a gene is in the index only through `--panel-unique-genes` (its k-mers are in no other
/// panel gene, so the GENE is certain), and its wall is written at the annotated copy's
/// coordinate though the bases could be any copy (the LOCUS is not certain). One genome-unique
/// k-mer of the gene on the contig places it. `None` when the index records no copy counts.
pub(crate) fn panel_unique_arms<S1: std::hash::BuildHasher>(
    seq: &[u8],
    k: usize,
    kmer_to_gene: &std::collections::HashMap<u64, u32, S1>,
    multi_copy: Option<&std::collections::HashSet<u64, S1>>,
    genes: (u32, u32),
) -> Option<[bool; 2]> {
    let multi = multi_copy?;
    let (mut seen, mut multi_n) = ([0usize; 2], [0usize; 2]);
    if seq.len() >= k {
        for (h, _) in crate::kmer::kmer_iter(seq, k) {
            let side = match kmer_to_gene.get(&h) {
                Some(&g) if g == genes.0 => 0,
                Some(&g) if g == genes.1 => 1,
                _ => continue,
            };
            seen[side] += 1;
            multi_n[side] += usize::from(multi.contains(&h));
        }
    }
    Some([0, 1].map(|s| seen[s] > 0 && multi_n[s] == seen[s]))
}

/// The `panel_unique_arm` column: the flagged genes' names in `names`' order, joined by `,`;
/// `none` when neither arm is; `NA` when copies are unknown.
pub(crate) fn panel_unique_label(flags: Option<[bool; 2]>, names: [&str; 2]) -> String {
    match flags {
        None => "NA".to_string(),
        Some(f) => {
            let v: Vec<&str> = (0..2).filter(|&i| f[i]).map(|i| names[i]).collect();
            if v.is_empty() {
                "none".to_string()
            } else {
                v.join(",")
            }
        }
    }
}

/// One merged junction call for a pair.
pub struct JunctionCall {
    /// 0 = dominant (most spanning support); higher = weaker isoforms.
    pub isoform_idx: usize,
    /// Number of distinct junction calls this pair produced.
    pub n_isoforms: usize,
    /// Representative contig's ordinal within the pair's assembly (matches the FASTA `contig=`).
    pub contig_idx: usize,
    pub contig_len: usize,
    /// Representative contig's A→B junction offset.
    pub junction: usize,
    /// Fragments (distinct read names) spanning this junction, unioned over the merged contigs —
    /// the `nspan` signal. Not independent molecules: copies of one molecule that carry no
    /// duplicate flag (UMI family members, unflagged duplicates) each count. A fragment spans
    /// through a read across the junction, or as a straddling pair consistent with one molecule
    /// ([`SpanTarget`]).
    pub n_spanning: usize,
    /// Of `n_spanning`, the straddling pairs: fragments counted although no read of them covers
    /// the junction on its own (audit 7, D1-2). A disclosure; no gate reads it.
    pub n_straddling: usize,
    /// The molecules themselves, not just how many. Breakpoint estimates are attributed
    /// to a junction by asking which molecules demonstrably cross it, so the identities
    /// have to survive, not only the count.
    pub spanning: HashSet<String>,
    /// How many junction contigs merged into this call: those whose own junction it is, and
    /// those carrying it as a further boundary ([`FurtherBoundary`]).
    pub n_contigs_merged: usize,
    /// The merged junction's other COMPLETE members (contig ordinals): contigs whose own junction
    /// it is and that place both its walls, besides the representative. Read only for the
    /// `member_would_pass` disclosure (audit 7 fix review F2-3); no verdict reads it.
    pub complete_members: Vec<usize>,
    /// The representative contig's independent molecules, second-pass recruits included: the
    /// count its verdict's support floor reads (`ContigEvidence::independent`), and the count the
    /// junction gate reads ([`junction_passes`], audit 7 C7-004).
    pub n_independent: usize,
    /// Whether each gene's arm on the representative contig is identified by panel-unique k-mers
    /// only ([`panel_unique_arms`]), in pair-key order: its gene is certain, its locus is not.
    /// `None` when the index records no genome copy counts. Emit-only: no verdict reads it.
    pub panel_unique_arm: Option<[bool; 2]>,
    /// Each gene's wall on the representative contig, 1-based reference coordinates: gene A's last
    /// base before the junction and gene B's first base after it (`fusions::contig_geometry`).
    /// `None` when the contig's sequence does not place it (no `--reference`, or no wall).
    pub bp_a: Option<i64>,
    pub bp_b: Option<i64>,
    /// The side of each wall the representative contig's bases lie on ([`Walls`]): whether it
    /// reads gene A (gene B) on the reference's forward strand. `None` with the wall.
    pub fwd_a: Option<bool>,
    pub fwd_b: Option<bool>,
    /// The representative contig's junction as an interval of its offsets — the bases a window
    /// must cover to cross the junction (`ContigGeometry::junction_interval`), and what each
    /// contig's spanning molecules covered ([`SpanTarget`]); here, a copy for the outputs.
    pub interval: Option<(usize, usize)>,
    /// The bases inside `interval` by whose reference spells them
    /// (`ContigGeometry::junction_overlap`): positive, that many both genes spell (exact
    /// microhomology); negative, that many neither spells; 0, a clean join. With `interval`, it
    /// says where on the contig each wall is ([`JunctionCall::contig_walls`]). Emit-only.
    pub overlap: Option<i64>,
    /// The representative contig's further boundaries that are ANOTHER call of the pair (the
    /// same walls on the same sides as that call's junction): the VCF writes such a join once,
    /// as that call's, and not again as one of this contig's boundaries (audit 6, C6-024).
    pub carried_elsewhere: Vec<CarriedElsewhere>,
    /// Each wall's indel-reading interval on the representative contig (pair-key order:
    /// `ContigGeometry::wall_readings`), reference-coordinate offsets from `bp_a`/`bp_b`: where
    /// each wall lies under the indel readings its walk weighed. The VCF's `CIPOS` reads it; no
    /// verdict does. `None` where the two-reference walls were not read. Set by the caller, which
    /// has the geometry (`assemble::build_junctions`).
    pub readings_ci: Option<[(i64, i64); 2]>,
}

impl JunctionCall {
    /// The contigs whose arms the shortarm reference-window rescue measures: every contig a
    /// verdict reads, the representative (`contig_idx`) and each complete member (the
    /// `member_would_pass` disclosure judges those by the same rule, rescue included). Their walls
    /// are this junction's, which a complete member places by definition.
    pub fn shortarm_rescue_contigs(&self) -> impl Iterator<Item = usize> + '_ {
        std::iter::once(self.contig_idx).chain(self.complete_members.iter().copied())
    }

    /// The representative contig's two walls as the anatomy and the VCF read them (audit 6,
    /// C6-002): the junction TSV's `breakpoint_a`/`breakpoint_b` (pair-key order, 1-based) with
    /// their sides, and where on the contig each gene's reference stops spelling it. `None` unless
    /// both walls, both sides and the interval are known.
    ///
    /// The contig offsets come back out of `interval` and `overlap`, which `contig_geometry`
    /// computes from them: with `ax` the first base gene A does not spell and `bx` the last base
    /// gene B does not spell, `interval = crossing_interval(bx, ax)` and `overlap = ax - bx - 1`.
    /// When the walls do not cross (`overlap >= 0`) the interval is `(bx, ax)`; when they do, it is
    /// `(ax - 1, bx + 1)`.
    pub(crate) fn contig_walls(
        &self,
        pk: (u32, u32),
    ) -> Option<crate::fusions::anatomy::JunctionWalls> {
        let (lo, hi) = self.interval?;
        let ov = self.overlap?;
        let (a_end, b_start) = if ov >= 0 { (hi, lo + 1) } else { (lo + 1, hi) };
        Some(crate::fusions::anatomy::JunctionWalls {
            gene_a: pk.0,
            a: self.bp_a?,
            fwd_a: self.fwd_a?,
            gene_b: pk.1,
            b: self.bp_b?,
            fwd_b: self.fwd_b?,
            a_end,
            b_start,
            ci: self.readings_ci.unwrap_or_default(),
        })
    }
}

/// Minimum k-mers a read must contribute to its chosen placement before it can testify to
/// spanning. `place_detailed` returns the best offset even when a SINGLE k-mer produced it, and
/// everything past that one k-mer is projection, not observation — so one incidental k-mer match
/// used to be enough to enrol a read as a spanning molecule.
pub(crate) const MIN_SPANNING_ANCHOR_KMERS: usize = 2;

/// `--junction-straddle-max-insert`'s default: the longest molecule, in bases, a straddling pair
/// may imply and still count as one molecule's two ends ([`SpanTarget`]). Far above any cfDNA
/// fragment and above the insert of a sheared hybrid-capture library, so it removes only pairs no
/// such library makes as one molecule: a chimera of two captured fragments, or mates placed by
/// chance far apart on a long contig.
pub(crate) const DEFAULT_STRADDLE_MAX_INSERT: u32 = 1_000;

/// What a molecule's matched footprint must cover to span a junction: an inclusive interval of
/// contig offsets (audit 6, C6-113). THE spanning rule, read by every spanning count: the
/// verdict's support (`measure::contig_evidence_from`), the junction rows' `n_spanning`
/// ([`junction_calls`]), the second pass's pass-1 molecules (`second_pass::pass1_molecules`) and
/// its recruits (`second_pass::run`, on each recruit's own footprint).
///
/// **Rule.** A footprint `[lo, hi)` (matched k-mers, end exclusive) spans when it holds both ends
/// of the target: `lo <= target.lo && target.hi < hi`, so at least one base on each side of the
/// junction.
///
/// A molecule's footprint is the union of its reads'. When no read covers the target on its own,
/// the molecule is a straddling pair, its reads on either side, and spans only when they are one
/// molecule's two ends: opposite strands, facing each other, the implied insert at most
/// `--junction-straddle-max-insert` (audit 7, D1-2; `one_molecule`).
///
/// - **The wall interval** (`ContigGeometry::junction_interval`), when the walls were read: the
///   last base gene B's reference does not spell and the first base gene A's reference does not,
///   so a footprint covering it holds a base only gene A explains and one only gene B explains.
///   It is read from sequence against both genes' references, so where the contig's labels put
///   the junction does not move it: neither an index gap (gene k-mers dropped as non-unique) nor
///   a germline variant on one side, and swapping the genes' roles gives the same count. With
///   microhomology it spans the shared bases, so a footprint ending inside them does not span.
/// - **Fallback, no interval read** (no `--reference`, an index without strands, a wall not
///   found): the two bases either side of `junction_pos`, the first gene-B-labelled k-mer, which
///   is exactly the older test `lo < junction_pos < hi`.
///
/// At a clean junction whose labels sit at the walls the two agree: the interval is then
/// `junction_pos - 1 ..= junction_pos`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct SpanTarget {
    lo: i64,
    hi: i64,
}

impl SpanTarget {
    /// The junction's wall interval when one was read, else the fallback at `junction_pos`.
    pub(crate) fn of(junction_pos: usize, interval: Option<(usize, usize)>) -> Self {
        match interval {
            Some((lo, hi)) => SpanTarget {
                lo: lo as i64,
                hi: hi as i64,
            },
            None => Self::at(junction_pos),
        }
    }

    /// The fallback: the bases either side of the first gene-B-labelled k-mer at `jx`.
    pub(crate) fn at(jx: usize) -> Self {
        SpanTarget {
            lo: jx as i64 - 1,
            hi: jx as i64,
        }
    }

    /// Whether a matched footprint `[lo, hi)` (end exclusive) covers the target.
    pub(crate) fn covered_by(&self, lo: i64, hi: i64) -> bool {
        lo <= self.lo && self.hi < hi
    }

    /// Whether bases `[lo, hi)` (end exclusive) hold at least one base of the target. Not a
    /// spanning test: the second pass admits a junction's novel runs by it (`second_pass::c_table`)
    /// and asks the spanning question of each recruit's footprint.
    pub(crate) fn overlapped_by(&self, lo: i64, hi: i64) -> bool {
        lo <= self.hi && self.lo < hi
    }
}

/// Fragment names (molecules) whose MATCHED k-mer footprint crosses this contig's junction
/// ([`SpanTarget`]).
///
/// This deliberately does NOT use the read's projected extent `[off, off + len)`. That extent is
/// derived from read LENGTH, so a read whose only matching k-mers sit entirely on the A side was
/// counted as spanning whenever it happened to be long enough to reach past the junction —
/// inflating `n_spanning`, which is the signal `--min-junction-spanning-molecules` gates on and the one this
/// module's rationale rests on (chimeras bridge with 2–6 molecules, real fusions with tens to
/// thousands). Requiring matched contig sequence on both sides makes the count evidence-based.
///
/// Returns the names, and which of them span only as a straddling pair: no read of the fragment
/// covers the target on its own (`n_straddling`, audit 7 D1-2).
pub(crate) fn spanning_names<'a>(
    seq: &[u8],
    target: SpanTarget,
    reads: &'a [ReadMeta],
    k: usize,
    max_insert: i64,
) -> (HashSet<&'a str>, HashSet<&'a str>) {
    let mut all = HashSet::new();
    let mut straddling = HashSet::new();
    for (n, _, straddle) in spanning_detail(seq, target, reads, k, max_insert).0 {
        all.insert(n);
        if straddle {
            straddling.insert(n);
        }
    }
    (all, straddling)
}

/// One molecule's identity on a contig: its matched k-mer footprint, plus its raw UMI.
///
/// The footprint is what `spanning_names` already computed and discarded. It is also the
/// duplicate key: two copies of the same physical molecule place at the same contig
/// coordinates even when the aligner scattered them across the genome.
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub(crate) struct MoleculeFootprint {
    /// Start of the matched footprint on the contig.
    pub(crate) lo: i64,
    /// End of the matched footprint on the contig.
    pub(crate) hi: i64,
    /// The molecule's PROJECTED extent: where its reads physically sit on the contig,
    /// `[off, off + len)` unioned across mates, regardless of which bases matched.
    ///
    /// Grouping keys on this, not on `lo`/`hi`. The matched footprint is bounded by where
    /// k-mers AGREE, so a single mismatch near a read's end destroys every k-mer covering it
    /// and moves the boundary by up to k — 23 bases, against a ±2 bp window. Two copies of one
    /// molecule then key apart, and a read with a sequencing error two bases in registers as a
    /// second start position. Observed both ways round: duplicates that failed to collapse, and
    /// positional diversity that was not there.
    ///
    /// `lo`/`hi` stay because the SPANNING test needs them — crossing a junction means matched
    /// sequence on both sides, which a projected extent cannot show.
    pub(crate) plo: i64,
    pub(crate) phi: i64,
    /// Raw `RX` UMI, normalised; empty when the reads carry none.
    pub(crate) umi: String,
}

/// Normalise a UMI so the two strands of one duplex molecule collapse together.
///
/// A duplex UMI has two halves, and the two strands of the SAME physical molecule observe
/// them in opposite order — `TCA+GAT` on one strand is `GAT+TCA` on the other. They are one
/// molecule of evidence, so the parts are sorted into a canonical order.
///
/// The separator is NOT assumed. The SAM spec writes `RX` parts hyphen-separated, but
/// pipelines in the wild use `+` (and others), and a normaliser that only knows one of them
/// silently fails open: an unrecognised separator leaves the string untouched, the two
/// strands stay distinct, and one molecule is counted as two pieces of independent evidence.
/// That is the exact shape of a false positive — three fragments, one start/stop, "different"
/// UMIs. So: split on anything that is not a base character, sort, rejoin canonically.
///
/// **A tag with fewer than two non-empty parts is returned exactly as given**, separators
/// included, NOT rejoined (audit 6 C6-067): a simplex UMI `ACGT` stays `ACGT`; a one-sided tag
/// keeps its separator, so `ACGT-` and `-ACGT` are two different tags (fail-open: they count as
/// two molecules even if they are the two strands of one); a bare separator `-` stays `-`, a
/// non-empty tag; the empty string stays empty (untagged). No known `RX` source writes these
/// shapes. Kept as is on purpose: this function is the molecule identity behind second-pass
/// credit (`molecules::record_umi`, the recount against pass-1 molecules, the flood cap and the
/// reproducibility floor), so canonicalising one-part tags would change which recruits are
/// credited, and with them the evidence BAM, on any input that carries them. Pinned by
/// `a_one_part_tag_is_returned_as_given`.
pub(crate) fn normalise_umi(rx: &str) -> String {
    let mut parts: Vec<&str> = rx
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|p| !p.is_empty())
        .collect();
    if parts.len() < 2 {
        return rx.to_string();
    }
    parts.sort_unstable();
    parts.join("-")
}

/// Molecules whose matched k-mer footprint crosses this contig's junction, WITH that
/// footprint — the input to duplicate grouping.
///
/// Same membership test as [`spanning_names`]; this form keeps the footprint that one throws
/// away.
/// Takes an ITERATOR of reads, not a slice: a contig is now measured over the reads assigned to
/// it rather than over every read of the pair, and that subset is a set of borrows into the
/// pair's read list. Requiring a slice would force a clone of every read per contig.
pub(crate) fn spanning_molecules<'a>(
    seq: &[u8],
    target: SpanTarget,
    reads: impl IntoIterator<Item = &'a ReadMeta>,
    k: usize,
    max_insert: i64,
) -> Vec<(&'a str, MoleculeFootprint)> {
    spanning_molecules_detail(seq, target, reads, k, max_insert).0
}

/// One read's placement on a contig, as the molecule roll-up saw it.
///
/// Emitted by `--fusion-molecules-output`. The roll-up in `spanning_molecules_detail` unions
/// over the reads that PLACED, so a mate that fell below the anchor floor silently narrows its
/// molecule's footprint — and a narrowed footprint keys apart from its own duplicates and reads
/// as a second start position. That is invisible from any output the caller has: this makes it
/// one row.
pub(crate) struct ReadPlacement<'a> {
    pub(crate) name: &'a str,
    pub(crate) umi: String,
    pub(crate) mate: u8,
    /// Whether this read entered its molecule's footprint at all.
    pub(crate) placed: bool,
    /// Anchor k-mers agreeing with the placement; below `MIN_SPANNING_ANCHOR_KMERS` it is
    /// excluded, which is the value to look at when a molecule's extent seems too narrow.
    pub(crate) votes: usize,
    /// The strand the read placed on (`+`: as it reads; `-`: reverse complemented). A fragment's
    /// two mates read opposite strands of it.
    pub(crate) orient: char,
    /// This READ's own placement, before the union with its mate.
    pub(crate) off: i64,
    pub(crate) ext_lo: i64,
    pub(crate) ext_hi: i64,
    /// The placed read's length (0 with no placement): what `off` is mirrored with when the
    /// contig is written reverse-complemented (audit 7 C7-062).
    pub(crate) len: i64,
}

/// The spanning molecules AND every read's own placement, from one walk.
///
/// Two walks would be two chances to disagree, and the point of the per-read rows is to explain
/// the molecule numbers — a diagnostic derived independently could not.
pub(crate) fn spanning_molecules_detail<'a>(
    seq: &[u8],
    target: SpanTarget,
    reads: impl IntoIterator<Item = &'a ReadMeta>,
    k: usize,
    max_insert: i64,
) -> (Vec<(&'a str, MoleculeFootprint)>, Vec<ReadPlacement<'a>>) {
    let (mols, rows) = spanning_detail(seq, target, reads, k, max_insert);
    (mols.into_iter().map(|(n, f, _)| (n, f)).collect(), rows)
}

/// Whether a fragment's placed reads, none of which covers the junction on its own, are the two
/// ends of ONE molecule (audit 7, D1-2): exactly two reads, on opposite strands of the contig,
/// the forward one not past the reverse one (each read faces its mate, as a sequencer reads a
/// fragment from both ends), and the insert they imply (`[ext_lo, ext_hi)` of the pair, the
/// indel-corrected extents) at most `max_insert` bases.
///
/// A straddling pair is evidence of the junction only as one molecule: its two reads lie wholly
/// on either side, so nothing but their being one fragment says the junction joins them. Two
/// reads on the same strand, facing away from each other, or implying a molecule far longer
/// than the library's are not the ends of one fragment of this contig: a chimera of two captured
/// fragments, or reads placed by chance, which the union of their footprints used to count as a
/// molecule crossing the junction.
fn one_molecule(ends: &[(char, i64, i64)], max_insert: i64) -> bool {
    let [a, b] = ends else {
        return false;
    };
    let (fwd, rev) = match (a.0, b.0) {
        ('+', '-') => (a, b),
        ('-', '+') => (b, a),
        _ => return false,
    };
    fwd.1 <= rev.1 && fwd.2 <= rev.2 && rev.2 - fwd.1 <= max_insert
}

/// [`spanning_molecules_detail`] with, per molecule, whether it spans only as a straddling pair
/// (no read of it covers the target on its own).
#[allow(clippy::type_complexity)]
fn spanning_detail<'a>(
    seq: &[u8],
    target: SpanTarget,
    reads: impl IntoIterator<Item = &'a ReadMeta>,
    k: usize,
    max_insert: i64,
) -> (
    Vec<(&'a str, MoleculeFootprint, bool)>,
    Vec<ReadPlacement<'a>>,
) {
    let kpos = contig_kmer_pos(seq, k);
    let mut rows: Vec<ReadPlacement<'a>> = Vec::new();
    // Per molecule, the union of its reads' MATCHED k-mer footprints — not their projected
    // extents. A molecule spans the junction when that footprint covers the junction's
    // `SpanTarget`, i.e. matched contig sequence on both sides of it: through one read's own
    // footprint (a read across the junction), or as a straddling pair, its two reads on either
    // side, counted only when they are one molecule's two ends ([`one_molecule`]).
    struct Frag {
        lo: i64,
        hi: i64,
        plo: i64,
        phi: i64,
        umi: String,
        // A read of this fragment covers the target on its own.
        split: bool,
        // Each placed read's strand on the contig and indel-corrected extent.
        ends: Vec<(char, i64, i64)>,
    }
    let mut ext: HashMap<&str, Frag> = HashMap::new();
    for r in reads {
        let umi_r = r.rx.as_deref().map(normalise_umi).unwrap_or_default();
        // The read-through-clipped insert, as every other measurement of a contig reads it:
        // adapter past the fragment end is not sample DNA, and placed whole it projects the
        // molecule's extent out to the read length.
        let Some(p) = place_detailed(r.clip.apply(&r.seq), &kpos, k) else {
            rows.push(ReadPlacement {
                name: r.name.as_str(),
                umi: umi_r,
                mate: r.mate,
                placed: false,
                votes: 0,
                orient: '.',
                off: 0,
                ext_lo: 0,
                ext_hi: 0,
                len: 0,
            });
            continue;
        };
        if p.votes < MIN_SPANNING_ANCHOR_KMERS {
            rows.push(ReadPlacement {
                name: r.name.as_str(),
                umi: umi_r,
                mate: r.mate,
                placed: false,
                votes: p.votes,
                orient: p.orient,
                off: p.off,
                ext_lo: p.ext_lo,
                ext_hi: p.ext_hi,
                len: p.seq.len() as i64,
            });
            continue;
        }
        rows.push(ReadPlacement {
            name: r.name.as_str(),
            umi: umi_r,
            mate: r.mate,
            placed: true,
            votes: p.votes,
            orient: p.orient,
            off: p.off,
            ext_lo: p.ext_lo,
            ext_hi: p.ext_hi,
            len: p.seq.len() as i64,
        });
        let (lo, hi) = (p.anchor_lo, p.anchor_hi + k as i64);
        // The contig interval the read COVERS — indel-corrected, so a copy of this molecule
        // carrying a homopolymer deletion lands on the same interval rather than 4 bp away.
        let (plo, phi) = (p.ext_lo, p.ext_hi);
        let umi = rows.last().expect("just pushed").umi.clone();
        let e = ext.entry(r.name.as_str()).or_insert(Frag {
            lo,
            hi,
            plo,
            phi,
            umi: umi.clone(),
            split: false,
            ends: Vec::new(),
        });
        e.lo = e.lo.min(lo);
        e.hi = e.hi.max(hi);
        e.plo = e.plo.min(plo);
        e.phi = e.phi.max(phi);
        if e.umi.is_empty() {
            e.umi = umi;
        }
        e.split |= target.covered_by(lo, hi);
        e.ends.push((p.orient, plo, phi));
    }
    // In molecule-name order: `ext` is a HashMap, and the footprint group ids written to the
    // molecules TSV are indices into this list, so map order would renumber them run to run.
    let mut ext: Vec<_> = ext.into_iter().collect();
    ext.sort_unstable_by(|a, b| a.0.cmp(b.0));
    let mols = ext
        .into_iter()
        .filter(|(_, f)| {
            target.covered_by(f.lo, f.hi) && (f.split || one_molecule(&f.ends, max_insert))
        })
        .map(|(n, f)| {
            (
                n,
                MoleculeFootprint {
                    lo: f.lo,
                    hi: f.hi,
                    plo: f.plo,
                    phi: f.phi,
                    umi: f.umi,
                },
                !f.split,
            )
        })
        .collect();
    (mols, rows)
}

/// Half-width (bp) of the window that absorbs end jitter when grouping duplicates.
///
/// It was set for the k-mer anchors (`anchor_lo`/`anchor_hi`), where a sequencing error in the
/// terminal k-mer moves an edge by a base or two. The keys it is applied to now are the
/// PROJECTED extents (`plo`/`phi`: where the read's bases sit, indel-corrected), on which two
/// copies of one molecule coincide unless their reads were trimmed differently (adapter or
/// quality trimming, a soft-clipped base) or a terminal indel defeats the correction. So the 2 bp
/// is no longer derived from a mechanism: it is a small allowance for that residual,
/// unmeasured (audit 7 C7-063: a measured plo spread of copies sharing a UMI would set it). Its cost is the other direction: two independent molecules whose ends lie within 2 bp of
/// each other count once in `footprint_diversity` (and so in `--min-contig-molecules`), which in
/// a capture panel, where endpoints concentrate by shearing and probe tiling, is not rare.
pub(crate) const DUP_WINDOW: i64 = 2;

/// Distinct MOLECULES among a set of spanning footprints, after duplicate grouping.
///
/// Returns `(n_distinct, n_total)`. Two molecules group when their PROJECTED extents
/// (`plo`/`phi`, where the reads sit) agree within [`DUP_WINDOW`] AND their UMIs are the same
/// molecule. With UMIs present the UMI does the work and the extent guards against UMI
/// collision; without them the extent alone is the key, which is the contig-space analogue of
/// coordinate duplicate marking.
///
/// The extent test is the same one `footprint_diversity` applies for `n_footprints`, plus the
/// UMI. The two count differently: this one is single linkage (a duplicate ratio asks how much
/// was merged), `n_footprints` counts pairwise-distinguishable representatives (a floor asks how
/// many originals are certain). `n_footprints` is the count of independent molecules.
///
/// This exists because genome-space duplicate marking cannot see these: a chimeric read has
/// no contiguous placement, so the aligner picks among near-tied positions and two copies of
/// one molecule land apart. fgbio's grouper keys on UMI **plus position**, so it splits them
/// too — which is why they arrive here as separate families of size 1.
/// Mismatches tolerated between two UMIs before they are called different molecules.
///
/// A UMI base is as mis-sequenceable as any other. `CAA+CCA` and `CAA+CCG` on reads with the
/// same contig footprint are one molecule whose UMI was misread once, not two molecules that
/// coincidentally share both endpoints — and requiring exact equality reported them as two.
/// This is the same 1-edit adjacency fgbio and UMI-tools use.
///
/// Not raised beyond 1: for a duplex UMI of two 3-base halves (4,096 sequences), a 1-mismatch
/// neighbourhood is 19 sequences under one pairing of the halves, and up to 38 under the two
/// pairings [`umi_same_molecule`] compares (fewer when the halves are close). At 2 it would be
/// 154 under one pairing and up to 308 under two, and the merge would start to be driven by the
/// size of the neighbourhood rather than by evidence.
const UMI_MAX_MISMATCH: usize = 1;

/// Whether two normalised UMIs denote the same molecule.
///
/// An empty UMI means the reads carry none, in which case the footprint alone decides and this
/// must not veto — that is the contig-space analogue of plain coordinate duplicate marking.
pub(crate) fn umi_same_molecule(a: &str, b: &str) -> bool {
    if a.is_empty() || b.is_empty() || a == b {
        return true;
    }
    if a.len() != b.len() {
        return false; // different UMI structure entirely; not comparable base-for-base
    }
    let hamming =
        |x: &str, y: &str| -> usize { x.bytes().zip(y.bytes()).filter(|(p, q)| p != q).count() };
    // Compare duplex UMIs HALF-WISE, not as one string.
    //
    // `normalise_umi` sorts the halves so the two strands of one molecule collapse — but the
    // sort is per-UMI, so a difference in one half can reorder it while its neighbour keeps
    // the original order. Observed: `CCG+CCC` normalises to `CCC-CCG` while `CCG+GGG` stays
    // `CCG-GGG`, which puts the SHARED `CCG` in different positions. Positional Hamming then
    // compares `CCC` to `CCG` and `CCG` to `GGG` and reports 3 where the true half-wise
    // distance is 2 — the distance is meaningless exactly when the halves disagree, which is
    // the only case this tolerance exists for.
    let (ha, hb): (Vec<&str>, Vec<&str>) = (a.split('-').collect(), b.split('-').collect());
    if ha.len() == 2 && hb.len() == 2 && ha[0].len() == hb[0].len() && ha[1].len() == hb[1].len() {
        // Both pairings, because the sort may have swapped either one.
        let straight = hamming(ha[0], hb[0]) + hamming(ha[1], hb[1]);
        let crossed = hamming(ha[0], hb[1]) + hamming(ha[1], hb[0]);
        return straight.min(crossed) <= UMI_MAX_MISMATCH;
    }
    hamming(a, b) <= UMI_MAX_MISMATCH
}

/// Distinct normalised UMIs among these molecules, and how many carry none.
///
/// The same question `footprint_diversity` asks of POSITION, asked of the TAG. They are lower
/// bounds on the same quantity — how many distinct original molecules this contig rests on —
/// under assumptions that fail differently: position collapses when independent molecules
/// happen to shear alike, the tag collapses when two molecules collide on a short UMI. Where
/// the two DISAGREE is where one of them is wrong, which is the point of having both.
///
/// `None` when NOT ONE molecule carries a UMI. That is unknown, not zero, and rendering it as
/// zero would assert a contig has no independent support when nobody asked the question.
pub(crate) fn umi_diversity(footprints: &[MoleculeFootprint]) -> (Option<usize>, usize) {
    let n_no_umi = footprints.iter().filter(|f| f.umi.is_empty()).count();
    if n_no_umi == footprints.len() {
        return (None, n_no_umi);
    }
    // Already normalised by `normalise_umi` when the footprint was built, so the two strands
    // of one duplex molecule are one entry here rather than two.
    let tags: HashSet<&str> = footprints
        .iter()
        .filter(|f| !f.umi.is_empty())
        .map(|f| f.umi.as_str())
        .collect();
    (Some(tags.len()), n_no_umi)
}

/// The group each molecule was assigned, by both-ends and by start — the assignments behind
/// `footprint_diversity`'s counts.
///
/// Emitted by `--fusion-molecules-output` so "which molecules did the caller consider the same"
/// is readable instead of inferrable. Derived here rather than re-implemented downstream: a
/// consumer reproducing the window rule from `plo`/`phi` would be a second implementation of
/// the thing under investigation.
pub(crate) fn footprint_group_ids(footprints: &[MoleculeFootprint]) -> (Vec<usize>, Vec<usize>) {
    (
        footprint_groups(footprints, &|x, y| (x.phi - y.phi).abs() <= DUP_WINDOW),
        footprint_groups(footprints, &|_, _| true),
    )
}

/// Representatives that are pairwise distinguishable, and each molecule's representative.
///
/// Two molecules COULD be copies of one original when their `plo` agree within
/// [`DUP_WINDOW`] and `same` holds. A set of molecules no two of which could be copies must
/// come from that many distinct originals, so its size is a certified lower bound on the count.
/// The representatives are that set, chosen greedily in `(plo, phi)` order: a molecule becomes a
/// representative unless an earlier representative could be its copy, and is otherwise assigned
/// to the earliest such representative.
///
/// This replaced single linkage (union-find over "could be copies"), which counts connected
/// components. Components chain: in deep data where molecules start at nearly every base, each
/// one lies within the window of its neighbour, and a run of tens of distinct starts collapsed
/// to one or two. Worse, a component count can FALL when evidence is added — one molecule
/// landing between two groups joins them. The representative count does neither: it only ever
/// names molecules that provably differ, and jitter still collapses, because copies of one
/// molecule sit within the window of the first of them.
fn footprint_groups(
    footprints: &[MoleculeFootprint],
    same: &dyn Fn(&MoleculeFootprint, &MoleculeFootprint) -> bool,
) -> Vec<usize> {
    let n = footprints.len();
    let mut order: Vec<usize> = (0..n).collect();
    // `i` last makes the order total, so the assignment does not depend on sort stability.
    order.sort_by_key(|&i| (footprints[i].plo, footprints[i].phi, i));
    let mut reps: Vec<usize> = Vec::new(); // in `order`, so non-decreasing `plo`
    let mut group = vec![0usize; n];
    for &i in &order {
        let mut rep = None;
        for &r in reps.iter().rev() {
            if footprints[i].plo - footprints[r].plo > DUP_WINDOW {
                break;
            }
            if same(&footprints[r], &footprints[i]) {
                rep = Some(r); // keeps the earliest compatible one, scanning backwards
            }
        }
        group[i] = match rep {
            Some(r) => r,
            None => {
                reps.push(i);
                i
            }
        };
    }
    group
}

/// Positional diversity of a set of footprints, ignoring UMIs entirely.
///
/// Returns `(n_distinct_footprints, n_distinct_starts)`: the number of pairwise-distinguishable
/// representatives (see `footprint_groups`) by both ends and by start alone, each within
/// [`DUP_WINDOW`], so a base of jitter does not read as independence.
///
/// Separate from `dedup_molecules` on purpose. That asks "how much of this support is
/// duplicated", and answers it with the UMI doing the work. This asks a blunter question the
/// UMI cannot answer: does the evidence occupy more than one position on the contig at all?
/// Copies of one molecule share a footprint; independently sheared molecules tile. A contig
/// whose every read begins at the same base has no read reaching further left than any other,
/// which is what one molecule looks like however many tags it carries.
///
/// The counter-risk is real and is written down beside `DUP_WINDOW`: capture data concentrates
/// endpoints through shearing and probe tiling, so genuine molecules can share a start. Emitted
/// as a measurement first for exactly that reason.
pub(crate) fn footprint_diversity(footprints: &[MoleculeFootprint]) -> (usize, usize) {
    let (both, start) = footprint_group_ids(footprints);
    let distinct = |g: &[usize]| g.iter().copied().collect::<HashSet<usize>>().len();
    (distinct(&both), distinct(&start))
}

/// THE ONE COUNT OF INDEPENDENT MOLECULES among a contig's own fragments
/// (`ContigEvidence::independent`): the SMALLER of what position says (`n_footprints`,
/// [`footprint_diversity`]: pairwise-distinguishable representatives within [`DUP_WINDOW`]) and
/// what the tag says (`n_umis` DISTINCT normalised tags, exact, plus `n_no_umi` untagged
/// molecules, each of which adds one: [`umi_diversity`]). With no tag anywhere (`n_umis` None)
/// it is `n_footprints`. No Hamming tolerance inside the minimum: chained across positions, a
/// one-base tag tolerance collapses distinct molecules on short UMIs; the copies it would catch
/// at one place the footprint term already counts once ([`umi_same_molecule`] is for
/// [`dedup_molecules`]' duplicate ratio and the recruit recount, which also require the place).
/// Second-pass recruits are NOT counted by this rule: they share footprints too often for its
/// position term, and [`recruit_molecules`] counts them by place and tag.
pub(crate) fn independent_count(
    n_footprints: usize,
    n_umis: Option<usize>,
    n_no_umi: usize,
) -> usize {
    match n_umis {
        Some(tags) => n_footprints.min(tags + n_no_umi),
        None => n_footprints,
    }
}

/// Molecules among credited second-pass recruits (audit 7 C7-003, fix review F1-1, audit 8
/// G3-1). A recruit's footprint is the one read that carries the junction, pinned by its partner
/// overhang (under k bases, or pass 1 would have seen it), so distinct recruits share footprints
/// often and the tag has to separate them. Not the organic `min(footprints, tags)`
/// ([`independent_count`]): its position term collapsed two tags at one footprint into one.
///
/// Counted so that the order the recruits arrive in cannot matter (G3-1: the list comes from a
/// hash map whose order changes from process to process, and a greedy walk over a relation that
/// is not transitive let the first recruit decide the count at the floor):
/// - **tagged** recruits are one molecule per connected component of "the same exact tag,
///   anywhere" (as the flood cap counts them; audit 8 G3-6) and "the same place (both footprint
///   ends within [`DUP_WINDOW`]) and the same tag ([`umi_same_molecule`], one base of misread
///   allowed)". A chain or star of one-base tag differences is one molecule seen through misreads;
///   distinct tags at one place are distinct molecules;
/// - an **untagged** recruit at the place of a tagged one is that molecule's copy (its missing
///   tag can neither separate it nor join two others) and adds nothing;
/// - the other **untagged** recruits are counted by place alone ([`footprint_groups`]), as
///   untagged copies always were.
///
/// A lower bound, like every molecule count here, and conservative on tag chains, which is what
/// the reproducibility floor (`--second-pass-min-recruit-molecules`) is for.
pub(crate) fn recruit_molecules(footprints: &[MoleculeFootprint]) -> usize {
    let place = |x: &MoleculeFootprint, y: &MoleculeFootprint| {
        (x.plo - y.plo).abs() <= DUP_WINDOW && (x.phi - y.phi).abs() <= DUP_WINDOW
    };
    let (tagged, untagged): (Vec<&MoleculeFootprint>, Vec<&MoleculeFootprint>) =
        footprints.iter().partition(|f| !f.umi.is_empty());
    // Tagged: connected components over place AND tag, in place order, past the window no pair.
    let mut order: Vec<usize> = (0..tagged.len()).collect();
    order.sort_by_key(|&i| (tagged[i].plo, tagged[i].phi));
    let mut parent: Vec<usize> = (0..tagged.len()).collect();
    // One exact tag is one molecule wherever its records sit, as the flood cap counts it (audit 8
    // G3-6), so the credited count never exceeds the cap's for any tag.
    let mut first_of_tag: HashMap<&str, usize> = HashMap::new();
    for (i, t) in tagged.iter().enumerate() {
        if let Some(&j) = first_of_tag.get(t.umi.as_str()) {
            let (ri, rj) = (uf_find(&mut parent, i), uf_find(&mut parent, j));
            if ri != rj {
                parent[ri] = rj;
            }
        } else {
            first_of_tag.insert(t.umi.as_str(), i);
        }
    }
    for (a, &i) in order.iter().enumerate() {
        for &j in &order[a + 1..] {
            if tagged[j].plo - tagged[i].plo > DUP_WINDOW {
                break;
            }
            if place(tagged[i], tagged[j]) && umi_same_molecule(&tagged[i].umi, &tagged[j].umi) {
                let (ri, rj) = (uf_find(&mut parent, i), uf_find(&mut parent, j));
                if ri != rj {
                    parent[ri] = rj;
                }
            }
        }
    }
    let n_tagged = (0..tagged.len())
        .map(|i| uf_find(&mut parent, i))
        .collect::<HashSet<usize>>()
        .len();
    // Untagged: copies of a tagged recruit at their place add nothing; the rest by place alone.
    let free: Vec<MoleculeFootprint> = untagged
        .into_iter()
        .filter(|u| !tagged.iter().any(|t| place(u, t)))
        .cloned()
        .collect();
    let n_untagged = footprint_groups(&free, &|x, y| (x.phi - y.phi).abs() <= DUP_WINDOW)
        .into_iter()
        .collect::<HashSet<usize>>()
        .len();
    n_tagged + n_untagged
}

pub(crate) fn dedup_molecules(footprints: &[MoleculeFootprint]) -> (usize, usize) {
    let n = footprints.len();
    if n == 0 {
        return (0, 0);
    }
    // Single-linkage over "same molecule", NOT a hash of a rounded key.
    //
    // The key used to be `lo / DUP_WINDOW`, which is BINNING, not a window: it splits at bin
    // boundaries, so two footprints 1 bp apart landed in different bins whenever they straddled
    // one — exactly the jitter the window exists to absorb. (The test that covered this used
    // lo=10 and lo=11, which happen to share a bin; 11 and 12 do not.)
    //
    // Keyed on the PROJECTED extent, like `footprint_diversity` — see `MoleculeFootprint::plo`.
    // The sort moved to `plo`/`phi` before this predicate did, which left two defects at once:
    // grouping still ran on the error-sensitive matched footprint, and the `break` was an
    // early exit off a key the array was no longer ordered by. `lo` is not monotone in `plo`
    // (a mismatch moves the matched boundary by up to k against a +-2 window), so the scan
    // could stop before reaching a genuine duplicate. Both directions under-merged, which
    // UNDERSTATES dup_ratio — the direction that lets a duplicate stack through `highdup`.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| (footprints[i].plo, footprints[i].phi));

    let mut parent: Vec<usize> = (0..n).collect();
    for a in 0..n {
        let i = order[a];
        for &j in &order[a + 1..] {
            // Sorted by `plo`, so once the gap exceeds the window nothing later can be within it.
            if footprints[j].plo - footprints[i].plo > DUP_WINDOW {
                break;
            }
            if (footprints[j].phi - footprints[i].phi).abs() > DUP_WINDOW {
                continue;
            }
            if !umi_same_molecule(&footprints[i].umi, &footprints[j].umi) {
                continue;
            }
            let (ri, rj) = (uf_find(&mut parent, i), uf_find(&mut parent, j));
            if ri != rj {
                parent[ri] = rj;
            }
        }
    }
    let distinct: HashSet<usize> = (0..n).map(|i| uf_find(&mut parent, i)).collect();
    (distinct.len(), n)
}

fn uf_find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

/// One of a junction contig's FURTHER boundaries (audit 6, C6-024): a gene-to-gene transition of
/// its k-mer label track other than its junction (`junction_pos`), such as the reciprocal
/// junction an `A::B::A'` contig carries after its own. `pos` is the offset of the first k-mer to
/// its right on the contig as stored (the `junction_pos` convention); `left_is_a` says whether
/// gene A's block is on its left. `walls` are the walls a contig of that junction alone carries:
/// read by the same wall walk over the two blocks that meet there, oriented gene A first (reverse
/// complemented when gene B's block is the left one, as the assembler stores a contig of that
/// junction), so they compare with any contig's [`Walls`] directly
/// (`contig_geometry::further_boundaries`). `interval` is that walk's junction interval, in
/// offsets of the contig AS STORED (`ContigGeometry::junction_interval`), what a molecule must
/// cover to span this boundary ([`SpanTarget`]); `None` when the walls were not both read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FurtherBoundary {
    pub pos: usize,
    pub left_is_a: bool,
    pub walls: Walls,
    pub interval: Option<(usize, usize)>,
}

/// A further boundary of a call's representative contig that ANOTHER call of the pair is: the
/// same walls on the same sides as that call's junction (C6-024). That call writes it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CarriedElsewhere {
    pub boundary: FurtherBoundary,
    /// The carrying call's `isoform_idx`.
    pub by: usize,
}

/// Build merged junction calls for one pair, sorted by spanning support (dominant first).
/// `walls(i)` is contig `i`'s [`Walls`] from its own sequence; reads contribute only which
/// molecules span which contig, never where they aligned. `further(i)` is contig `i`'s further
/// boundaries ([`FurtherBoundary`]), each with its own walls. `interval(i)` is its junction
/// interval in contig offsets and the overlap of its walls there
/// (`ContigGeometry::junction_interval`, `junction_overlap`): the interval is what a molecule must
/// cover to span the contig's junction ([`SpanTarget`], `junction_pos` when it is `None`), and
/// both are carried to the representative's row. `independent(i)` is contig `i`'s independent
/// molecules, the number its verdict's support floor reads (`ContigEvidence::independent`): it
/// chooses among a cluster's complete contigs which one represents it, and nothing else.
#[allow(clippy::too_many_arguments)]
pub fn junction_calls(
    contigs: &[FusionContig],
    reads: &[ReadMeta],
    k: usize,
    // `--junction-straddle-max-insert`: the longest molecule a straddling pair may imply.
    max_insert: i64,
    walls: &dyn Fn(usize) -> Walls,
    further: &dyn Fn(usize) -> Vec<FurtherBoundary>,
    interval: &dyn Fn(usize) -> (Option<(usize, usize)>, Option<i64>),
    independent: &dyn Fn(usize) -> usize,
) -> Vec<JunctionCall> {
    // Junction contigs: a located A→B transition with both genes present, length >= k.
    let jc: Vec<usize> = (0..contigs.len())
        .filter(|&i| {
            let c = &contigs[i];
            c.junction_pos.is_some()
                && c.seq.len() >= k
                && c.kmer_genes.contains(&KmerGene::A)
                && c.kmer_genes.contains(&KmerGene::B)
        })
        .collect();
    if jc.is_empty() {
        return Vec::new();
    }
    let n = jc.len();
    // The junctions merging considers: each junction contig's own (nodes 0..n), then every
    // further boundary of every junction contig (nodes n..), each with its walls and the junction
    // contig it lies on. Spanning molecules: each junction contig's across its junction here,
    // a further boundary's across it once it has joined a junction (below).
    let mut owner: Vec<usize> = (0..n).collect();
    let mut bps: Vec<Walls> = jc.iter().map(|&i| walls(i)).collect();
    // And of those, the straddling pairs: fragments no read of which covers the junction on its
    // own (`n_straddling`, a disclosure; nothing gates on it).
    let (mut spans, mut straddles): (Vec<HashSet<&str>>, Vec<HashSet<&str>>) = jc
        .iter()
        .map(|&i| {
            let target = SpanTarget::of(contigs[i].junction_pos.unwrap(), interval(i).0);
            spanning_names(&contigs[i].seq, target, reads, k, max_insert)
        })
        .unzip();
    let mut boundary: Vec<Option<FurtherBoundary>> = vec![None; n];
    for (o, &i) in jc.iter().enumerate() {
        for fb in further(i) {
            owner.push(o);
            bps.push(fb.walls);
            spans.push(HashSet::new());
            straddles.push(HashSet::new());
            boundary.push(Some(fb));
        }
    }

    // The merge key. When BOTH contigs have both walls, the walls decide alone: the same walls on
    // the same sides are one junction (a high-depth junction routinely partitions its reads
    // across several contigs, so shared molecules alone would over-split it into false
    // isoforms), and different walls, or the same walls on opposite sides, are two junctions
    // however many molecules they share.
    //
    // It used to be walls OR shared molecules, which let molecules overrule two walls that
    // disagree: a second join of a complex derivative, carrying the first junction's sequence
    // reverse-complemented a few dozen bases from its own, shares most of its spanning molecules
    // with that junction's contig and was merged into it, though its own walls sit elsewhere and
    // on the other strand. And without the side, a balanced reciprocal's two derivatives (walls
    // a base apart) merged on position alone — see [`Walls`].
    //
    // **A known wall always vetoes** (audit 6, C6-013). When either contig lacks a wall, a wall
    // BOTH of them place, with its side, must still agree (within `MERGE_WALL_TOL`, same side), or
    // they are two junctions; shared molecules (Jaccard >= `MERGE_JACCARD`) speak only for the
    // wall one of them lacks. It used to be molecules alone whenever either contig was
    // incomplete, so the rule above held only between two complete wall sets: the same second
    // join, with its gene-A wall unplaced, was merged on molecules though its gene-B wall
    // disagrees in position and side.
    //
    // **A contig joins at most one cluster, by one comparison** (audit 6, C6-049). The key used
    // to be applied to every pair and closed by union-find, and it is not transitive: a contig
    // with no walls holding half the molecules of each of two junctions whose walls disagree
    // joined both, and the two were reported as one, judged on the longer; complete contigs
    // chained too (walls 1000, 1002, 1004: each within the tolerance of the next, the ends
    // not). The rule, by what a contig places:
    //
    // 1. A COMPLETE contig (both walls, both sides) is compared with the ANCHORS, the complete
    //    contigs that opened a cluster, and joins the first whose walls it shares
    //    (`same_junction`), or opens a cluster of its own. They are taken longest first (on an
    //    equal length the later ordinal), so a cluster's anchor is its longest complete contig
    //    and every complete member shares the anchor's walls; it is never compared with the
    //    anchor's other members. Two anchors always disagree, so no later step can put them in
    //    one cluster. The anchor decides membership only: the representative (below) is the
    //    complete member with the most independent molecules, which need not be the anchor, and
    //    never an incomplete contig admitted in step 2, however long.
    // 2. Any OTHER contig (a wall or both unplaced) joins the cluster of the ONE complete contig
    //    it shares the most spanning molecules with: Jaccard >= `MERGE_JACCARD`, no wall it
    //    places disagreeing with a complete contig of that cluster ([`Walls::disagrees`]); the
    //    highest Jaccard, then the most molecules shared, then the lower ordinal.
    // 3. A contig no complete contig admits merges as before with the other incomplete contigs,
    //    on shared molecules (Jaccard >= `MERGE_JACCARD`), closed over such pairs: wall-less
    //    contigs chain among themselves as they always did, and may still join a complete
    //    contig's cluster through a contig it admitted. But a pair is refused when merging it
    //    would put two walls that disagree in one cluster (a wall placed by a contig of one
    //    against a wall placed by a contig of the other), so this closure never joins two
    //    junctions either. Pairs are taken strongest first (Jaccard, then molecules shared, then
    //    the lower ordinals): a contig between two such clusters joins the one it shares most
    //    with.
    //
    // Every merge here is one the pairwise key allows, so these clusters only ever split what
    // the union-find closure joined. Merging runs after second-pass crediting and reads nothing
    // it decides, so it moves junction rows, representatives and VCF records, never the
    // evidence BAM.
    let mut parent: Vec<usize> = (0..bps.len()).collect();
    {
        // Jaccard of two contigs' spanning molecules and how many they share, when it reaches
        // `MERGE_JACCARD`.
        let share = |i: usize, j: usize| molecule_share(&spans[i], &spans[j]);
        let complete: Vec<bool> = bps[..n].iter().map(Walls::complete).collect();

        // 1. Complete contigs, against the anchors.
        let mut by_len: Vec<usize> = (0..n).filter(|&i| complete[i]).collect();
        by_len.sort_by_key(|&i| std::cmp::Reverse((contigs[jc[i]].seq.len(), i)));
        let mut anchors: Vec<usize> = Vec::new();
        for i in by_len {
            match anchors.iter().find(|&&a| bps[a].same_junction(&bps[i])) {
                Some(&a) => parent[i] = a,
                None => anchors.push(i),
            }
        }

        // 2. Every other contig, into the cluster of its best complete contig. Each decides on
        // the complete contigs alone, so no admission depends on another.
        let vetoed = |u: usize, anchor: usize| {
            (0..n).any(|m| complete[m] && parent[m] == anchor && bps[u].disagrees(&bps[m]))
        };
        let choice: Vec<(usize, Option<usize>)> = (0..n)
            .filter(|&u| !complete[u])
            .map(|u| {
                let best = (0..n)
                    .filter(|&c| complete[c] && !vetoed(u, parent[c]))
                    .filter_map(|c| share(u, c).map(|(jac, inter)| (jac, inter, c)))
                    .max_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)).then(y.2.cmp(&x.2)));
                (u, best.map(|(_, _, c)| parent[c]))
            })
            .collect();
        let mut unadmitted = vec![false; n];
        for &(u, anchor) in &choice {
            match anchor {
                Some(a) => parent[u] = a,
                None => unadmitted[u] = true,
            }
        }

        // 3. The rest, on shared molecules, never joining two clusters whose walls disagree.
        let mut members: Vec<Vec<usize>> = vec![Vec::new(); n];
        for i in 0..n {
            members[parent[i]].push(i);
        }
        let mut pairs: Vec<(f64, usize, usize, usize)> = Vec::new();
        for u in (0..n).filter(|&u| unadmitted[u]) {
            for v in (0..n).filter(|&v| !complete[v] && v != u && !(unadmitted[v] && v < u)) {
                if let Some((jac, inter)) = share(u, v) {
                    pairs.push((jac, inter, u.min(v), u.max(v)));
                }
            }
        }
        pairs.sort_by(|x, y| {
            y.0.total_cmp(&x.0)
                .then(y.1.cmp(&x.1))
                .then((x.2, x.3).cmp(&(y.2, y.3)))
        });
        for (_, _, u, v) in pairs {
            let (ru, rv) = (uf_find(&mut parent, u), uf_find(&mut parent, v));
            if ru == rv
                || members[ru]
                    .iter()
                    .any(|&x| members[rv].iter().any(|&y| bps[x].disagrees(&bps[y])))
            {
                continue;
            }
            let moved = std::mem::take(&mut members[ru]);
            members[rv].extend(moved);
            parent[ru] = rv;
        }
    }

    // **Every boundary is offered** (audit 6, C6-024). A further boundary of a junction contig
    // (the reciprocal junction of an `A::B::A'` contig: the assembler walks the fusion junction
    // into a stretch both derivatives carry and out through the other join) joins the junction
    // of another contig whose walls it shares, both complete and agreeing (`same_junction`), and
    // only then: it has no row of its own to be judged on, so it is matched to write one join
    // once, and a match the walls cannot make leaves it as it was (written by its own contig).
    // It joins ONE junction: matching junctions of two clusters it joins neither, so further
    // boundaries never merge junctions and never change which contig represents a junction or
    // any contig verdict: those are what the contigs' own junctions decide above. They do enlarge
    // the matched junction's `n_spanning` (the fragments crossing the further boundary join its
    // union, below), and the junction gate (`junction_passes`) reads that count, so a further
    // boundary can move a junction's `junction_pass`. Merging used to key on each
    // contig's first A->B transition alone, so a standalone contig of that other join was a
    // junction of its own AND the `A::B::A'` contig's second VCF boundary: one join written twice.
    // One that matches its own contig's junction is no further junction, and joins nothing.
    for f in n..bps.len() {
        let Some(fb) = boundary[f] else {
            continue;
        };
        if !bps[f].complete() {
            continue;
        }
        let own = uf_find(&mut parent, owner[f]);
        let mut roots: Vec<usize> = (0..n)
            .filter(|&p| bps[p].complete() && bps[f].same_junction(&bps[p]))
            .map(|p| uf_find(&mut parent, p))
            .collect();
        roots.sort_unstable();
        roots.dedup();
        if let [r] = roots[..] {
            if r != own {
                parent[f] = r;
                let target = SpanTarget::of(fb.pos, fb.interval);
                (spans[f], straddles[f]) =
                    spanning_names(&contigs[jc[owner[f]]].seq, target, reads, k, max_insert);
            }
        }
    }
    let mut clusters: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in 0..bps.len() {
        let r = uf_find(&mut parent, i);
        clusters.entry(r).or_default().push(i);
    }

    // One call per cluster that holds a junction contig's own junction: a further boundary
    // matched to no such junction is written by its own contig's call, as before. Its
    // representative is one of those junction contigs, so the call's junction is its
    // representative's own A->B transition, as every per-junction output reads it.
    let mut calls: Vec<(usize, usize, JunctionCall)> = clusters
        .iter()
        .filter(|(_, cl)| cl.iter().any(|&i| i < n))
        .map(|(&root, cl)| {
            let mut union: HashSet<&str> = HashSet::new();
            // Fragments a read of which covers one of the cluster's junction copies on its own:
            // a straddling pair of one member that reads through another's is no straddler.
            let mut split: HashSet<&str> = HashSet::new();
            for &i in cl {
                union.extend(spans[i].iter().copied());
                split.extend(spans[i].difference(&straddles[i]).copied());
            }
            // Representative = the cluster's COMPLETE junction contig with the most independent
            // molecules, the longest on a tie (then the later ordinal); the longest junction
            // contig when none is complete (audit 6 SPAN-2, audit 7 D1-1). It supplies the call's
            // walls, interval and `contig_idx`, and the junction is judged on its verdict, so it
            // must be a contig that placed the junction, and the one its evidence rests on:
            // - a longer member admitted on shared molecules without gene A's (or B's) wall used
            //   to represent, the call then reporting that wall NA, writing no wall record and
            //   taking that contig's verdict (`shortarm` on a two-k-mer arm) though a complete
            //   contig placed both walls;
            // - of two complete contigs of one junction (the repool rebuilding a second allele
            //   that shares the join), the LONGER used to represent, so the call was judged on
            //   the read-to-contig competition's share of the longer one (2 molecules,
            //   `lowfrag`) while the other carried 5.
            // The molecules RANK the members; they never decide which passes: the verdict is
            // still the chosen contig's own. Only which member represents changes, never the
            // membership or `n_spanning`, and nothing here feeds the evidence BAM.
            let len = |i: usize| contigs[jc[i]].seq.len();
            let members = cl.iter().copied().filter(|&i| i < n);
            let rep = members
                .clone()
                .filter(|&i| bps[i].complete())
                .max_by_key(|&i| (independent(jc[i]), len(i)))
                .or_else(|| members.max_by_key(|&i| len(i)))
                .unwrap();
            let w = bps[rep];
            let (iv, overlap) = interval(jc[rep]);
            let merged: HashSet<usize> = cl.iter().map(|&i| owner[i]).collect();
            let complete_members: Vec<usize> = cl
                .iter()
                .copied()
                .filter(|&i| i < n && i != rep && bps[i].complete())
                .map(|i| jc[i])
                .collect();
            (
                root,
                rep,
                JunctionCall {
                    isoform_idx: 0,
                    n_isoforms: 0,
                    contig_idx: jc[rep],
                    contig_len: contigs[jc[rep]].seq.len(),
                    junction: contigs[jc[rep]].junction_pos.unwrap(),
                    n_spanning: union.len(),
                    n_straddling: union.len() - split.len(),
                    spanning: union.iter().map(|s| (*s).to_string()).collect(),
                    n_contigs_merged: merged.len(),
                    complete_members,
                    n_independent: independent(jc[rep]),
                    // Set by the caller, which has the index (`assemble::build_junctions`).
                    panel_unique_arm: None,
                    bp_a: w.a,
                    bp_b: w.b,
                    fwd_a: w.fwd_a,
                    fwd_b: w.fwd_b,
                    interval: iv,
                    overlap,
                    carried_elsewhere: Vec::new(),
                    // Set by the caller, which has the geometry (`assemble::build_junctions`).
                    readings_ci: None,
                },
            )
        })
        .collect();
    // Dominant first: most spanning support, then longest contig, then contig ordinal — the last
    // key makes the isoform ordering deterministic even on a full tie (clusters iterate in
    // HashMap order).
    calls.sort_by(|(_, _, a), (_, _, b)| {
        b.n_spanning
            .cmp(&a.n_spanning)
            .then(b.contig_len.cmp(&a.contig_len))
            .then(a.contig_idx.cmp(&b.contig_idx))
    });
    let ni = calls.len();
    let call_of: HashMap<usize, usize> = calls
        .iter()
        .enumerate()
        .map(|(ci, (root, _, _))| (*root, ci))
        .collect();
    // Each representative's further boundaries that another call is.
    let carried: Vec<Vec<CarriedElsewhere>> = calls
        .iter()
        .enumerate()
        .map(|(ci, &(_, rep, _))| {
            (n..bps.len())
                .filter(|&f| owner[f] == rep)
                .filter_map(|f| {
                    let by = *call_of.get(&uf_find(&mut parent, f))?;
                    let boundary = boundary[f]?;
                    (by != ci).then_some(CarriedElsewhere { boundary, by })
                })
                .collect()
        })
        .collect();
    calls
        .into_iter()
        .zip(carried)
        .enumerate()
        .map(|(i, ((_, _, mut c), carried_elsewhere))| {
            c.isoform_idx = i;
            c.n_isoforms = ni;
            c.carried_elsewhere = carried_elsewhere;
            c
        })
        .collect()
}

/// The per-junction gate behind `junction_pass`: the junction's OWN contig verdict is PASS and
/// its representative contig's independent molecules, second-pass recruits included
/// (`JunctionCall::n_independent`, the count that verdict's support floor reads), reach
/// `min_span` (audit 7 C7-004).
///
/// It used to read `n_spanning` (pass-1 fragment names, copies not collapsed), waived when the
/// PAIR had fewer supporting fragments than `min_span`. The waiver's trigger and the floor's
/// subject were two populations, so one more fragment of the pair that did not span this
/// junction could turn the waiver off and fail a junction that had passed: its VCF record went
/// from PASS to `junction_span`. One count makes the gate monotone in the evidence.
///
/// `own_pass` is the junction's own verdict: every caller passes it (`fusions::own_pass` /
/// `own_verdicts`), never the pair's, so a junction does not inherit the pair's PASS. Shared with
/// `fusion_report`, so the junction TSV and the HTML report apply one rule.
///
/// `min_span` is `--min-junction-spanning-molecules` as given (u32). The comparison is made in 64 bits so
/// no value is cast: a floor above 2^31 used to wrap negative through `as i32`.
pub(crate) fn junction_passes(own_pass: bool, n_independent: usize, min_span: u32) -> bool {
    own_pass && n_independent as u64 >= u64::from(min_span)
}

/// Whether `calls` are those of a PASS call none of whose junctions passes the spanning gate.
/// Such a call is written to the VCF through its representative junction
/// (`assemble::representative_junction`, chosen once for every view of the call; when it does
/// not decompose, the next eligible junction that does, critic X-1), with
/// `FILTER=junction_span`, instead of vanishing from it. The gate and the verdict read the same
/// molecules (audit 7 C7-004), so this happens when `--min-junction-spanning-molecules` is set above
/// `--min-contig-molecules` (at the defaults, both 3, a PASS call always has a gated junction).
/// `self_pass[i]` is junction `i`'s own verdict (`fusions::own_verdicts`); a junction with none
/// was never judged and does not pass.
///
/// This used to pick the junction too, the first whose own verdict passes, while the call's
/// card, breakpoints TSV and VAF took the strongest that orients the pair: two junctions under
/// one call. It now answers only whether the call is gate-failed.
pub(crate) fn gate_failed(
    call_is_pass: bool,
    calls: &[JunctionCall],
    self_pass: &[bool],
    min_span: u32,
) -> bool {
    call_is_pass
        && !calls.is_empty()
        && !(0..calls.len()).any(|i| {
            junction_passes(
                self_pass.get(i).copied().unwrap_or(false),
                calls[i].n_independent,
                min_span,
            )
        })
}

/// A junction interval as the outputs spell it: `lo-hi`, 0-based inclusive offsets into the
/// sequence it describes (`NA` when not measured).
pub(crate) fn fmt_interval(iv: Option<(usize, usize)>) -> String {
    iv.map(|(lo, hi)| format!("{lo}-{hi}"))
        .unwrap_or_else(|| "NA".to_string())
}

/// A junction's microhomology for the junction TSV, per boundary between consecutive anatomy
/// segments, in contig order and comma-joined: the number of bases both sides claim and those
/// bases as the contig stores them (`.` where there are none). `NA` for both without a decomposed
/// anatomy. The boundary that IS the junction's A->B transition reads them off the junction's
/// walls (`walls`, [`JunctionCall::contig_walls`]), as its breakpoints are; every other boundary
/// off the segments' overlap (`Anatomy::boundary_shared`, the ranges the VCF writes as `HOMLEN`),
/// which where the anatomy's wall walk placed the boundary is the bases both its walls claim
/// (audit 6 DEC-7 (c), NF-1).
pub(crate) fn fmt_homology(
    anatomy: Option<&crate::fusions::anatomy::Anatomy>,
    contig: Option<&[u8]>,
    walls: Option<&crate::fusions::anatomy::JunctionWalls>,
    frame: &crate::fusions::frame::ContigFrame,
) -> (String, String) {
    let ranges = anatomy
        .map(|a| a.boundary_shared(walls))
        .unwrap_or_default();
    if ranges.is_empty() {
        return ("NA".into(), "NA".into());
    }
    // Per boundary, in the stored contig's order: its length and its bases as written.
    let mut cols: Vec<(String, String)> = ranges
        .iter()
        .map(|r| {
            let seq = match contig.and_then(|c| c.get(r.clone())) {
                Some(b) if !b.is_empty() => {
                    String::from_utf8_lossy(&frame.seq(b)).to_ascii_uppercase()
                }
                _ if r.is_empty() => ".".into(),
                _ => "NA".into(),
            };
            (r.len().to_string(), seq)
        })
        .collect();
    // In the written contig's order (audit 7 C7-062): reversed when it is reverse-complemented.
    if frame.flipped() {
        cols.reverse();
    }
    let (lens, seqs): (Vec<String>, Vec<String>) = cols.into_iter().unzip();
    (lens.join(","), seqs.join(","))
}

/// Write the junction-level fusion calls TSV (`--fusion-junction-calls`): one row per merged
/// junction of each pair, its own contig verdict (`junction_filter`) beside the pair's
/// (`pair_filter`), and the per-junction spanning gate (`junction_pass`, [`junction_passes`]).
/// Writing it changes nothing; the gate itself acts on every run (see `--min-junction-spanning-molecules`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_fusion_junction_calls(
    path: &std::path::Path,
    records: &[FusionRecord],
    // Junction calls computed once in PAIR_KEY gene order and shared with breakpoint
    // attribution, so both agree on which side is A. This module used to assemble and
    // re-derive them for itself, in the REORIENTED order, so the two disagreed.
    junctions: &HashMap<(u32, u32), Vec<JunctionCall>>,
    // Each junction's own verdict, in the same order.
    verdicts: &HashMap<(u32, u32), Vec<crate::fusions::JunctionVerdict>>,
    // Each junction's own breakpoint statistics, same order. Computed per CONTIG over the
    // molecules that claimed it — emit-only; nothing filters on them. They are here because
    // they were being computed and discarded, and they are the one per-contig signal the
    // benchmark has never been able to look at.
    junction_stats: &HashMap<String, Vec<crate::fusion_breakpoints::BreakpointStats>>,
    fusion_label: &HashMap<(u32, u32), String>,
    min_junction_spanning_molecules: u32,
    // `--reference` contig anatomy per PASSing junction, keyed (pair_key, junction index).
    // `None` (no reference) and absent entries alike print NA — the columns are always
    // present so the schema is stable for header-indexed readers.
    anatomy: Option<&HashMap<((u32, u32), usize), crate::fusions::anatomy::Anatomy>>,
    // Per-contig evidence, for the recruit disclosure columns (the FASTA already
    // carries them; a TSV-only reader should not need the FASTA to see them).
    contig_ev: &HashMap<(u32, u32), Vec<crate::fusions::ContigEvidence>>,
    // The assembled contigs, for the shared bases the microhomology columns spell.
    contigs: &HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    // Each junction's own 5'->3' reading: the order every row names its genes in.
    orientations: &crate::fusions::Orientations,
    // The junction contigs' walls, for the extension disclosure (EVB-4).
    geometry: &crate::fusions::Geometry,
) -> Result<()> {
    use std::io::Write;
    let mut w = crate::out_file::OutFile::create(path).with_context(|| {
        format!(
            "failed to create fusion junction calls TSV: {}",
            path.display()
        )
    })?;
    writeln!(
        w,
        "sample_id\tgene_a\tgene_b\tchrom_a\tbreakpoint_a\tchrom_b\tbreakpoint_b\tisoform\t\
         n_isoforms\tcontig_idx\tcontig_len\tjunction_offset\tn_spanning\tn_contigs_merged\t\
         supporting_fragments\tpair_filter\tjunction_filter\tjunction_pass\t\
         bp_a_modal_n\tbp_b_modal_n\tanatomy\tanatomy_chain\tanatomy_detail\t\
         n_recruited\tn_recruit_raw\tjunction_interval\thomology_len\thomology_seq\tcontig_strand\t\
         n_straddling\tinterval_moved_by_extension\trescue_would_pass\tmember_would_pass\tn_independent\t\
         panel_unique_arm\torientation\tfive_prime_gene"
    )?;
    let min_span = min_junction_spanning_molecules;
    let mut n_calls = 0usize;
    let mut n_pass = 0usize;
    for r in records {
        let pk = r.pair_key;
        // Junctions are computed in PAIR_KEY side order. Each row names its genes in ITS OWN
        // junction's 5'->3' order (`JunctionFrame`), swapped at emission; never in the record's
        // order, which is a rollup over the pair's junctions and labels one junction of a
        // reciprocal call backwards.
        let ((gene0, chrom0), (gene1, chrom1)) = r.pair_key_sides();
        let empty_calls: Vec<JunctionCall> = Vec::new();
        let calls = junctions.get(&pk).unwrap_or(&empty_calls);
        let empty_v: Vec<crate::fusions::JunctionVerdict> = Vec::new();
        let vs = verdicts.get(&pk).unwrap_or(&empty_v);
        let empty_bp: Vec<crate::fusion_breakpoints::BreakpointStats> = Vec::new();
        let bps = fusion_label
            .get(&pk)
            .and_then(|l| junction_stats.get(l))
            .unwrap_or(&empty_bp);
        let na = |v: Option<i64>| v.map(|x| x.to_string()).unwrap_or_else(|| "NA".to_string());
        // Fractions need finer resolution than the bp columns: at one decimal a threshold
        // sweep could not separate 0.55 from 0.64.
        for (ji, c) in calls.iter().enumerate() {
            // The junction's OWN verdict, then the per-junction spanning gate. This used to
            // inherit the pair's verdict, which cannot tell a real isoform from the
            // artifact beside it.
            let v = vs.get(ji);
            let rec_ev = contig_ev.get(&pk).and_then(|evs| evs.get(c.contig_idx));
            let jfilter = v.map(|v| v.filter()).unwrap_or_else(|| "NA".to_string());
            let self_pass = crate::fusions::own_pass(verdicts.get(&pk), ji);
            let pass = junction_passes(self_pass, c.n_independent, min_span);
            if pass {
                n_pass += 1;
            }
            let fr = orientations.frame(pk, ji);
            // The representative contig as written: 5'->3' in this row's own gene order
            // (audit 7 C7-062). Every contig-frame column below reads it.
            let cf = fr.contig_frame(c.contig_len);
            let (gene_a, gene_b) = fr.order(gene0, gene1);
            let (chrom_a, chrom_b) = fr.order(chrom0, chrom1);
            let (bp_a, bp_b) = fr.order(c.bp_a, c.bp_b);
            let modal = bps
                .get(ji)
                .map(|b| fr.order(b.bp_a_modal_n, b.bp_b_modal_n));
            let (homology_len, homology_seq) = fmt_homology(
                anatomy.and_then(|m| m.get(&(pk, ji))),
                contigs
                    .get(&pk)
                    .and_then(|v| v.get(c.contig_idx))
                    .map(|ct| ct.seq.as_slice()),
                c.contig_walls(pk).as_ref(),
                &cf,
            );
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t\
                 {}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.sample_id,
                gene_a,
                gene_b,
                chrom_a,
                na(bp_a),
                chrom_b,
                na(bp_b),
                c.isoform_idx,
                c.n_isoforms,
                c.contig_idx,
                c.contig_len,
                // The rule the stored offset follows, read on the written contig: independent of
                // which gene the contig was stored with first.
                contigs
                    .get(&pk)
                    .and_then(|v| v.get(c.contig_idx))
                    .map_or(cf.boundary(c.junction), |ct| {
                        cf.junction(&ct.kmer_genes, c.junction)
                    }),
                c.n_spanning,
                c.n_contigs_merged,
                r.supporting_fragments,
                r.filter,
                jfilter,
                if pass { "true" } else { "false" },
                // Densest-cluster size per side, in the same order as the breakpoints above —
                // a count attached to the wrong arm is worse than no count at all.
                modal
                    .map(|m| m.0.to_string())
                    .unwrap_or_else(|| "NA".to_string()),
                modal
                    .map(|m| m.1.to_string())
                    .unwrap_or_else(|| "NA".to_string()),
                anatomy
                    .and_then(|m| m.get(&(pk, ji)))
                    .map(|a| a.verdict().to_string())
                    .unwrap_or_else(|| "NA".to_string()),
                anatomy
                    .and_then(|m| m.get(&(pk, ji)))
                    .and_then(|a| a.chain())
                    .unwrap_or_else(|| "NA".to_string()),
                anatomy
                    .and_then(|m| m.get(&(pk, ji)))
                    .map(|a| a.detail_in(&cf))
                    .unwrap_or_else(|| "NA".to_string()),
                rec_ev
                    .map(|e| e.n_recruited.to_string())
                    .unwrap_or_else(|| "NA".into()),
                rec_ev
                    .map(|e| e.n_recruit_raw.to_string())
                    .unwrap_or_else(|| "NA".into()),
                fmt_interval(c.interval.map(|iv| cf.interval(iv))),
                homology_len,
                homology_seq,
                fr.contig_strand(),
                c.n_straddling,
                // The walls and interval above are the representative contig's as assembled; 1
                // when its recruits' extension would have moved them (EVB-4).
                u8::from(geometry.moved_by_extension(pk, c.contig_idx)),
                // A `wall_na` junction v0.1.26 passed through the shortarm reference-window
                // rescue (audit 7, D4-1): a disclosure for review, never a verdict.
                v.map_or("NA", |v| if v.rescue_would_pass { "1" } else { "0" }),
                // The representative fails while another complete member passes (F2-3): a
                // disclosure measuring the representative rule's cost, never a verdict.
                v.map_or("NA", |v| if v.member_would_pass { "1" } else { "0" }),
                // The count the junction gate reads (audit 7 C7-004): the representative
                // contig's independent molecules, second-pass recruits included.
                c.n_independent,
                // An arm identified by panel-unique k-mers only: the gene is certain, the locus
                // is not. Named in this row's order.
                panel_unique_label(
                    c.panel_unique_arm.map(|f| {
                        let (x, y) = fr.order(f[0], f[1]);
                        [x, y]
                    }),
                    [gene_a, gene_b],
                ),
                // The frame the contig columns are in (audit 7 C7-062), and the gene on its left
                // when that is 5'->3' (the row's first gene).
                cf.orientation(),
                if cf.five_prime_gene().is_some() {
                    gene_a
                } else {
                    "NA"
                },
            )?;
            n_calls += 1;
        }
    }
    w.commit()
        .context("failed to write fusion junction calls TSV")?;
    tracing::info!(
        junction_calls = n_calls,
        passing = n_pass,
        min_junction_spanning_molecules,
        "junction calls computed"
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    /// Fix review F1-1: credited recruits are molecules by place AND tag. A recruit's footprint
    /// is one read pinned by its < k partner overhang, so distinct recruits share footprints;
    /// unrelated tags are distinct molecules, while untagged copies, a tag one base off and the
    /// same tag at one place stay one (audit 7 C7-003).
    #[test]
    fn recruits_are_molecules_by_place_and_tag() {
        let fp = |plo: i64, umi: &str| MoleculeFootprint {
            lo: plo,
            hi: plo + 140,
            plo,
            phi: plo + 140,
            umi: umi.to_string(),
        };
        let (a, b, c) = ("GATCA-TGACG", "ACGAT-TTCAG", "CCGAT-GATTC");
        // Distinct molecules: one footprint, 2 bases apart, three at 0/1/2 bases.
        assert_eq!(recruit_molecules(&[fp(0, a), fp(0, b)]), 2);
        assert_eq!(recruit_molecules(&[fp(0, a), fp(2, b)]), 2);
        assert_eq!(recruit_molecules(&[fp(0, a), fp(1, b), fp(2, c)]), 3);
        // One molecule: untagged copies, the tag one base off, the same tag.
        assert_eq!(recruit_molecules(&[fp(0, ""), fp(0, "")]), 1);
        assert_eq!(recruit_molecules(&[fp(0, a), fp(0, "GATCA-TGACT")]), 1);
        assert_eq!(recruit_molecules(&[fp(0, a), fp(0, a)]), 1);
        // Apart by more than the copy window: two distinct tags are two.
        assert_eq!(recruit_molecules(&[fp(0, a), fp(3, b)]), 2);
    }

    /// Audit 8 G3-6: one exact tag is one molecule wherever its records sit, as the flood cap
    /// counts it (distinct exact tags plus untagged records), so the credited count can never
    /// exceed the cap's for any tag. Before, one tag at two places more than the copy window
    /// apart counted two, and only a clamp on the totals kept the sum within the cap's.
    #[test]
    fn one_exact_tag_is_one_recruit_molecule_wherever_it_sits() {
        let fp = |plo: i64, umi: &str| MoleculeFootprint {
            lo: plo,
            hi: plo + 140,
            plo,
            phi: plo + 140,
            umi: umi.to_string(),
        };
        let (a, b) = ("GATCA-TGACG", "ACGAT-TTCAG");
        assert_eq!(recruit_molecules(&[fp(0, a), fp(3, a)]), 1);
        assert_eq!(recruit_molecules(&[fp(0, a), fp(50, a), fp(0, b)]), 2);
    }

    /// Every permutation of `items`, by Heap's algorithm.
    fn permutations<T: Clone>(items: &[T]) -> Vec<Vec<T>> {
        fn heap<T: Clone>(k: usize, v: &mut Vec<T>, out: &mut Vec<Vec<T>>) {
            if k <= 1 {
                out.push(v.clone());
                return;
            }
            for i in 0..k {
                heap(k - 1, v, out);
                let j = if k.is_multiple_of(2) { i } else { 0 };
                v.swap(j, k - 1);
            }
        }
        let mut v = items.to_vec();
        let mut out = Vec::new();
        heap(v.len(), &mut v, &mut out);
        out
    }

    /// Audit 8 G3-1 (Mark: A): the recruit count does not depend on the order the recruits
    /// arrive in. The list comes from a hash map, so its order changes from process to process;
    /// a tag-blind recruit (which matches every tag) or the middle of a one-mismatch chain of tags
    /// processed first used to absorb what others left apart, and the verdict at the floor
    /// followed the hash seed. Pinned per set: tagged recruits connected by place and tag are one
    /// molecule (a chain or star of one-base tag differences is one molecule seen through
    /// misreads); an untagged recruit beside a tagged one is that molecule's copy, not one more.
    #[test]
    fn recruit_molecules_does_not_depend_on_input_order() {
        let fp = |plo: i64, umi: &str| MoleculeFootprint {
            lo: plo,
            hi: plo + 140,
            plo,
            phi: plo + 140,
            umi: umi.to_string(),
        };
        let (x, y, z) = ("GATCA-TGACG", "ACCTA-TTGCA", "CCGAT-GATTC");
        // A one-mismatch star: the centre is one base from each arm, the arms two apart.
        let (centre, arm1, arm2) = ("GATCA-TGACG", "GATCA-TGACT", "GATCA-TGATG");
        let sets: Vec<(&str, Vec<MoleculeFootprint>, usize)> = vec![
            (
                "two distinct tags and an untagged copy",
                vec![fp(0, x), fp(0, y), fp(0, "")],
                2,
            ),
            (
                "a one-mismatch star",
                vec![fp(0, centre), fp(0, arm1), fp(0, arm2)],
                1,
            ),
            (
                "three distinct tags and two untagged copies",
                vec![fp(0, x), fp(0, y), fp(0, z), fp(0, ""), fp(0, "")],
                3,
            ),
            ("two distinct tags", vec![fp(0, x), fp(0, y)], 2),
            (
                "one tag family",
                vec![fp(0, centre), fp(0, centre), fp(0, arm1)],
                1,
            ),
            (
                "an untagged library",
                vec![fp(0, ""), fp(0, ""), fp(0, "")],
                1,
            ),
            (
                "three distinct tags at 0/1/2 bases",
                vec![fp(0, x), fp(1, y), fp(2, z)],
                3,
            ),
        ];
        for (what, set, want) in &sets {
            for p in permutations(set) {
                assert_eq!(
                    recruit_molecules(&p),
                    *want,
                    "{what}: order {:?}",
                    p.iter()
                        .map(|f| (f.plo, f.umi.as_str()))
                        .collect::<Vec<_>>()
                );
            }
        }
        // Where the untagged copy sits beside two distinct tags does not decide the count.
        for u in [0, 2] {
            assert_eq!(
                recruit_molecules(&[fp(u, ""), fp(1, x), fp(1, y)]),
                2,
                "untagged at {u}"
            );
        }
    }

    /// The junction TSV's microhomology columns: per boundary, comma-joined; `.` where a
    /// boundary shares nothing; NA without an anatomy to read it from.
    #[test]
    fn homology_columns_list_each_boundary() {
        use crate::fusions::anatomy::{Anatomy, Segment};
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
            segments: vec![seg(0, 12), seg(10, 30), seg(37, 50)],
            unplaced: vec![],
            complexity: vec![],
            linking: None,
            linking_reach: None,
            walled: vec![],
            join_ci: Vec::new(),
            k: 23,
        };
        let contig = b"acgtacgtacGGacgtacgtacgtacgtacgtacgtacgtacgtacgtac";
        let stored = crate::fusions::frame::ContigFrame::stored(contig.len());
        assert_eq!(
            super::fmt_homology(Some(&a), Some(contig), None, &stored),
            ("2,0".to_string(), "GG,.".to_string())
        );
        assert_eq!(
            super::fmt_homology(None, Some(contig), None, &stored),
            ("NA".to_string(), "NA".to_string())
        );
        // Audit 7 C7-062: written 5'->3' from a reverse-stored contig, the boundaries come in the
        // written contig's order and each shared stretch is spelled as written.
        let flipped = crate::fusions::frame::ContigFrame::new(Some(false), contig.len());
        assert_eq!(
            super::fmt_homology(Some(&a), Some(contig), None, &flipped),
            ("0,2".to_string(), ".,CC".to_string())
        );
    }

    /// The error mode this exists for: two copies of one molecule, placed identically on the
    /// contig, that the aligner scattered across the genome and fgbio therefore split into
    /// two families of size 1. Same UMI, same footprint — one molecule of evidence.
    #[test]
    fn same_umi_and_footprint_is_one_molecule() {
        let f = |umi: &str, lo: i64, hi: i64| MoleculeFootprint {
            lo,
            hi,
            plo: lo,
            phi: hi,
            umi: umi.to_string(),
        };
        let (d, t) = dedup_molecules(&[f("ACGT", 10, 200), f("ACGT", 10, 200)]);
        assert_eq!((d, t), (1, 2), "duplicate copies collapse to one molecule");
    }

    /// The UMI count exists to be compared against the POSITION count, so what it must get
    /// right is the case where the two disagree: molecules that look positionally distinct but
    /// carry one tag.
    #[test]
    fn umi_diversity_counts_tags_not_positions() {
        let f = |umi: &str, lo: i64, hi: i64| MoleculeFootprint {
            lo,
            hi,
            plo: lo,
            phi: hi,
            umi: umi.to_string(),
        };
        // Three molecules at three positions, one tag — the failure shape. Position says
        // three, the tag says one, and the tag is the reason to doubt the three.
        let (n, none) =
            umi_diversity(&[f("ACGT", 10, 200), f("ACGT", 40, 230), f("ACGT", 70, 260)]);
        assert_eq!((n, none), (Some(1), 0));
        // Genuinely independent molecules keep their count.
        let (n, _) = umi_diversity(&[f("AAAA", 10, 200), f("CCCC", 40, 230)]);
        assert_eq!(n, Some(2));
    }

    /// Duplex halves are normalised when the footprint is built, so the two strands of ONE
    /// molecule must not count twice here either.
    #[test]
    fn umi_diversity_collapses_the_two_strands_of_a_duplex_molecule() {
        let f = |umi: &str| MoleculeFootprint {
            lo: 10,
            hi: 200,
            plo: 10,
            phi: 200,
            umi: normalise_umi(umi),
        };
        let (n, _) = umi_diversity(&[f("TCA+GAT"), f("GAT+TCA")]);
        assert_eq!(
            n,
            Some(1),
            "one physical molecule observed from both strands"
        );
    }

    /// No UMI anywhere is UNKNOWN, not zero. Zero would say a contig has no independent
    /// support when the question was never asked of it.
    #[test]
    fn umi_diversity_is_none_when_nothing_carries_a_tag() {
        let f = || MoleculeFootprint {
            lo: 10,
            hi: 200,
            plo: 10,
            phi: 200,
            umi: String::new(),
        };
        assert_eq!(umi_diversity(&[f(), f(), f()]), (None, 3));
        // Partially tagged input still answers, and says how much of it was untagged — without
        // which "2 UMIs" over five molecules cannot be read.
        let tagged = MoleculeFootprint {
            umi: "ACGT".to_string(),
            ..f()
        };
        assert_eq!(umi_diversity(&[tagged, f(), f()]), (Some(1), 2));
    }

    /// End jitter must not defeat it. A sequencing error in the terminal k-mer moves the
    /// footprint edge by a base or two; exact-match keying would call those independent and
    /// the whole mechanism would do nothing on sequenced reads.
    #[test]
    fn footprint_jitter_still_groups() {
        let f = |umi: &str, lo: i64, hi: i64| MoleculeFootprint {
            lo,
            hi,
            plo: lo,
            phi: hi,
            umi: umi.to_string(),
        };
        let (d, _) = dedup_molecules(&[f("ACGT", 10, 200), f("ACGT", 11, 201)]);
        assert_eq!(d, 1, "a 1 bp shift is jitter, not a second molecule");
        // The window must hold at EVERY offset. The key used to be `lo / DUP_WINDOW`, which is
        // binning: 10 and 11 share a bin (this test passed), but 11 and 12 do not (it did not
        // catch that). A tolerance that works only at even offsets is not a tolerance.
        for lo in 0..12i64 {
            let (d, _) = dedup_molecules(&[f("ACGT", lo, 200), f("ACGT", lo + 1, 201)]);
            assert_eq!(d, 1, "a 1 bp shift at lo={lo} must still group");
        }
        // And it must still SPLIT beyond the window, or it is not a duplicate test at all.
        let (d, _) = dedup_molecules(&[f("ACGT", 10, 200), f("ACGT", 20, 210)]);
        assert_eq!(d, 2, "10 bp apart is not jitter");
    }

    /// A sequencing error near a read's end must not split one molecule into two.
    ///
    /// This is the case every other test in this module was blind to: they all build fixtures
    /// with `plo: lo, phi: hi`, so the matched and projected extents coincide and grouping on
    /// either gives the same answer. On sequenced reads they need not coincide — one mismatch destroys
    /// every k-mer covering it and moves the MATCHED boundary by up to k (23) against a +-2
    /// window, while the read still sits exactly where it sat.
    ///
    /// Two copies of one molecule: same UMI, same projected extent, one carrying a terminal
    /// error. Grouping on `lo`/`hi` calls them two independent molecules and `dup_ratio` drops
    /// to 0 on what is one molecule of evidence.
    #[test]
    fn a_terminal_sequencing_error_does_not_split_one_molecule() {
        let clean = MoleculeFootprint {
            lo: 10,
            hi: 200,
            plo: 10,
            phi: 200,
            umi: "ACGT".to_string(),
        };
        let erred = MoleculeFootprint {
            // Same read, same place. Its last k-mers failed to match, so the matched
            // footprint ends 23 bases early — 23 >> DUP_WINDOW.
            lo: 10,
            hi: 177,
            plo: 10,
            phi: 200,
            umi: "ACGT".to_string(),
        };
        let (d, t) = dedup_molecules(&[clean, erred]);
        assert_eq!(
            (d, t),
            (1, 2),
            "one molecule read twice, once with a terminal error, is ONE molecule"
        );
    }

    /// The scan's early exit must key off the field the array is sorted by.
    ///
    /// `order` is sorted by `plo`, so a `break` tested on `lo` is unsound: `lo` is not monotone
    /// in `plo`, so one footprint whose k-mers matched far from where it sits ends the inner
    /// scan and every later duplicate is never examined. Three copies of one molecule, the
    /// middle one carrying a long unmatched head — the break fires on it and hides the third.
    #[test]
    fn the_duplicate_scan_does_not_stop_early_on_a_shifted_match() {
        let f = |plo: i64, phi: i64, lo: i64, hi: i64| MoleculeFootprint {
            lo,
            hi,
            plo,
            phi,
            umi: "ACGT".to_string(),
        };
        // All three sit within DUP_WINDOW of each other. The middle one's MATCHED footprint
        // starts 190 bases later, because its leading bases disagreed with the contig.
        let (d, t) = dedup_molecules(&[
            f(10, 110, 10, 110),
            f(11, 111, 200, 300),
            f(12, 112, 12, 112),
        ]);
        assert_eq!(
            (d, t),
            (1, 3),
            "three copies at the same position are one molecule; a shifted match in the \
             middle of the scan must not truncate it"
        );
    }

    /// A UMI misread by one base is one molecule, not two.
    ///
    /// The failure shape: several fragments with identical footprints whose UMIs are a single
    /// base apart. Exact-UMI keying calls them separate molecules, so `dup_ratio` comes out low
    /// enough to clear the ceiling on what is one molecule observed several times.
    #[test]
    fn a_umi_one_base_apart_is_the_same_molecule() {
        let f = |umi: &str| MoleculeFootprint {
            lo: 0,
            hi: 169,
            plo: 0,
            phi: 169,
            umi: normalise_umi(umi),
        };
        let (d, t) = dedup_molecules(&[
            f("CAA+CCA"),
            f("CAA+CCG"),
            f("CAA+CCG"),
            f("CAA+CCG"),
            f("CAA+CCG"),
        ]);
        assert_eq!(t, 5);
        assert_eq!(
            d, 1,
            "same footprint and UMIs within one base = one molecule seen five times"
        );
        // Two mismatches is a different molecule — the tolerance is 1, not "close enough".
        let (d2, _) = dedup_molecules(&[f("CAA+CCA"), f("CAA+GGA")]);
        assert_eq!(d2, 2, "two mismatches is not a misread UMI");
    }

    /// Duplex halves are compared HALF-WISE, not as one sorted string.
    ///
    /// `normalise_umi` sorts the halves PER UMI, so a difference in one half can reorder that
    /// UMI while its neighbour keeps the original order — putting a SHARED half in different
    /// positions and making positional Hamming compare the wrong things.
    ///
    /// `CCG+CCA` and `CCG+CCT` are the discriminating shape: they share `CCG` and differ by
    /// one base in the other half, so they are one molecule. But `CCA` sorts BEFORE `CCG`
    /// while `CCT` sorts after, so only the first gets swapped, and positional Hamming then
    /// compares `CCA` to `CCG` and `CCG` to `CCT` and reports 2. Pairs where BOTH sort the
    /// same way (`CCG+CCA` vs `CCG+CCC`) agree either way and prove nothing — the first
    /// version of this test used one of those and passed with the fix removed.
    #[test]
    fn a_sort_swapped_half_does_not_corrupt_the_distance() {
        let (a, b) = (normalise_umi("CCG+CCA"), normalise_umi("CCG+CCT"));
        assert_eq!(
            a, "CCA-CCG",
            "CCA sorts before the shared CCG, so this one swaps"
        );
        assert_eq!(b, "CCG-CCT", "CCT sorts after it, so this one does not");
        assert!(
            umi_same_molecule(&a, &b),
            "shared half CCG plus one base in the other half is one molecule; positional \
             Hamming on the sorted strings compares CCA to CCG and CCG to CCT and says 2"
        );
        // A shared half is not on its own enough: two tags can share `CCG` while their other
        // halves are entirely different sequences, not misreads.
        let (c, e) = (normalise_umi("CCG+CCC"), normalise_umi("CCG+GGG"));
        assert!(
            !umi_same_molecule(&c, &e),
            "the other half is 3 apart — that is a different tag, not a misread one"
        );
    }

    /// A sequencing error near a read's end must not read as a second molecule OR a second
    /// start position.
    ///
    /// Grouping used to key on the MATCHED k-mer footprint, which is bounded by where k-mers
    /// agree — so one mismatch two bases into a read destroys every k-mer covering it and moves
    /// `anchor_lo` by up to k (23), against a ±2 bp window. It fails both ways round: copies of
    /// one molecule that fail to collapse, and a contig reporting two distinct starts where
    /// every read visibly begins at the same column — the one read with an early mismatch forms
    /// its own group.
    ///
    /// Keying on the PROJECTED extent — where the read sits — is insensitive to that.
    #[test]
    fn a_mismatch_near_a_read_end_is_not_a_second_start() {
        // Same molecule twice, but the second read has an error near its start, so its matched
        // footprint begins 23 bases in while its projected extent is identical.
        let clean = MoleculeFootprint {
            lo: 0,
            hi: 256,
            plo: 0,
            phi: 256,
            umi: "AAA-CCC".to_string(),
        };
        let erred = MoleculeFootprint {
            lo: 25,
            hi: 256,
            plo: 0,
            phi: 256,
            umi: "GGG-TTT".to_string(), // a DIFFERENT tag, so only position can group them
        };
        assert_eq!(
            footprint_diversity(&[clean.clone(), erred.clone()]),
            (1, 1),
            "both reads sit at 0; only their matched footprints differ, and that is error, \
             not shearing"
        );
        // Genuinely different shear points still separate.
        let sheared = MoleculeFootprint {
            lo: 40,
            hi: 256,
            plo: 40,
            phi: 300,
            umi: "GGG-TTT".to_string(),
        };
        assert_eq!(footprint_diversity(&[clean, sheared]), (2, 2));
    }

    /// The measurement behind `--min-distinct-starts`.
    #[test]
    fn footprint_diversity_counts_positions_not_tags() {
        let f = |lo: i64, hi: i64, umi: &str| MoleculeFootprint {
            lo,
            hi,
            plo: lo,
            phi: hi,
            umi: umi.to_string(),
        };
        // The failure shape: several reads, every one starting at 0, two end points.
        // Different UMIs, so dedup keeps them apart — but they occupy ONE start.
        let one_start = [
            f(0, 200, "CCG-CTT"),
            f(0, 146, "CCG-GGG"),
            f(0, 146, "CCC-CCG"),
            f(0, 146, "CCG-GGG"),
            f(0, 146, "CCG-GGG"),
            f(0, 146, "CCG-GGG"),
            f(0, 146, "CCG-GGG"),
        ];
        assert_eq!(
            footprint_diversity(&one_start),
            (2, 1),
            "two footprints but ONE start — a >=2 rule on (start,end) would let this pass, \
             which is why the rule is on starts"
        );
        // Independently sheared molecules tile the contig.
        let tiled = [
            f(0, 150, "AAA-CCC"),
            f(12, 160, "GGG-TTT"),
            f(31, 178, "ACG-TGC"),
        ];
        assert_eq!(footprint_diversity(&tiled), (3, 3));
        // Jitter is not independence: a base of movement must not read as a new position.
        let jitter = [
            f(0, 150, "AAA-CCC"),
            f(1, 151, "GGG-TTT"),
            f(2, 149, "ACG-TGC"),
        ];
        assert_eq!(
            footprint_diversity(&jitter),
            (1, 1),
            "1 bp of end jitter is the same molecule, the same as it is for dedup"
        );
        assert_eq!(footprint_diversity(&[]), (0, 0));
    }

    /// Deep data: a distinct molecule starting at every base must not chain into one group.
    #[test]
    fn densely_tiled_molecules_do_not_chain_into_one() {
        let f = |lo: i64| MoleculeFootprint {
            lo,
            hi: lo + 146,
            plo: lo,
            phi: lo + 146,
            umi: String::new(),
        };
        let tiled: Vec<_> = (0..90).map(f).collect();
        // Representatives every DUP_WINDOW + 1 bases: 0, 3, 6, ..., 87. Single linkage gave 1.
        assert_eq!(footprint_diversity(&tiled), (30, 30));
    }

    /// Adding evidence never lowers the count: a molecule between two groups joins neither.
    #[test]
    fn a_molecule_between_two_groups_does_not_merge_them() {
        let f = |lo: i64| MoleculeFootprint {
            lo,
            hi: lo + 146,
            plo: lo,
            phi: lo + 146,
            umi: String::new(),
        };
        assert_eq!(footprint_diversity(&[f(0), f(4)]).0, 2);
        assert_eq!(
            footprint_diversity(&[f(0), f(2), f(4)]).0,
            2,
            "single linkage gave 1"
        );
    }

    /// The count is certified: no two representatives could be copies of one molecule, and
    /// every other molecule could be a copy of its representative.
    #[test]
    fn representatives_pairwise_differ_and_members_sit_within_the_window() {
        let mut fps = Vec::new();
        let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
        for _ in 0..400 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let lo = (x % 120) as i64;
            let hi = lo + 140 + ((x >> 20) % 12) as i64;
            fps.push(MoleculeFootprint {
                lo,
                hi,
                plo: lo,
                phi: hi,
                umi: String::new(),
            });
        }
        let (both, _) = footprint_group_ids(&fps);
        let reps: HashSet<usize> = both.iter().copied().collect();
        let close = |a: &MoleculeFootprint, b: &MoleculeFootprint| {
            (a.plo - b.plo).abs() <= DUP_WINDOW && (a.phi - b.phi).abs() <= DUP_WINDOW
        };
        for &a in &reps {
            assert_eq!(both[a], a, "a representative represents itself");
            for &b in &reps {
                assert!(
                    a == b || !close(&fps[a], &fps[b]),
                    "representatives {a} and {b} could be copies"
                );
            }
        }
        for (i, &r) in both.iter().enumerate() {
            assert!(
                close(&fps[i], &fps[r]),
                "molecule {i} is not within the window of its representative"
            );
        }
        assert_eq!(footprint_diversity(&fps).0, reps.len());
    }

    /// Tolerating one mismatch must not dissolve the UMI's job.
    #[test]
    fn distinct_umis_are_still_distinct_molecules() {
        let f = |umi: &str| MoleculeFootprint {
            lo: 0,
            hi: 169,
            plo: 0,
            phi: 169,
            umi: normalise_umi(umi),
        };
        let (d, t) = dedup_molecules(&[f("AAA+CCC"), f("GGG+TTT"), f("ACG+TGC")]);
        assert_eq!(
            (d, t),
            (3, 3),
            "unrelated UMIs on one footprint stay separate"
        );
    }

    /// The failure shape, end to end: three fragments, one start/stop, UMIs that are duplex
    /// strand-swaps of each other.
    ///
    /// Without separator-aware normalisation these are three distinct strings, so two survive
    /// deduplication and dup_ratio comes out low enough to clear the ceiling on what is really
    /// a single molecule observed three times.
    #[test]
    fn duplex_swapped_umis_at_one_footprint_are_one_molecule() {
        let f = |umi: &str| MoleculeFootprint {
            lo: 10,
            hi: 200,
            plo: 10,
            phi: 200,
            umi: normalise_umi(umi),
        };
        let (d, t) = dedup_molecules(&[f("TCA+GAT"), f("GAT+TCA"), f("TCA+GAT")]);
        assert_eq!((d, t), (1, 3), "one molecule seen three times");
        let dup = 1.0 - (d as f64 / t as f64);
        assert!(
            dup > 0.6,
            "dup_ratio {dup:.2} must clear the 0.60 ceiling — it was 0.33 while the \
             separator went unrecognised, which is how these reached the output"
        );
    }

    /// Different UMIs are different molecules even at an identical footprint — which is the
    /// common case in capture data, where shearing and probe tiling concentrate endpoints so
    /// independent molecules routinely share them. Without the UMI this would over-merge and
    /// silently destroy real evidence.
    #[test]
    fn different_umis_at_one_footprint_stay_distinct() {
        let f = |umi: &str| MoleculeFootprint {
            lo: 10,
            hi: 200,
            plo: 10,
            phi: 200,
            umi: umi.to_string(),
        };
        let (d, t) = dedup_molecules(&[f("ACGT"), f("TTTT"), f("GGGG")]);
        assert_eq!((d, t), (3, 3));
    }

    /// A duplex UMI is observed in opposite order by the two strands of ONE molecule, so the
    /// halves are sorted before keying. Not normalising would count every duplex molecule
    /// twice.
    /// The separator is not assumed. `-` is what the SAM spec writes, but pipelines emit
    /// `+` too, and a normaliser that knows only one FAILS OPEN — the strands stay distinct
    /// and one molecule is counted as two independent observations — a false positive of
    /// a few fragments sharing one start/stop.
    #[test]
    fn duplex_strands_collapse_whatever_the_separator() {
        for (a, b) in [
            ("TCA+GAT", "GAT+TCA"),
            ("TTTT-AAAA", "AAAA-TTTT"),
            ("TCA_GAT", "GAT_TCA"),
            ("TCA+GAT", "GAT-TCA"), // mixed separators are still one molecule
        ] {
            assert_eq!(
                normalise_umi(a),
                normalise_umi(b),
                "{a} and {b} are the two strands of one molecule"
            );
        }
        // Genuinely different UMIs must NOT collapse.
        assert_ne!(normalise_umi("TCA+GAT"), normalise_umi("TCA+GGG"));
        // A simplex UMI passes through untouched.
        assert_eq!(normalise_umi("ACGT"), "ACGT");
    }

    /// C6-067, today's behaviour pinned (documented on `normalise_umi`): a tag with fewer than
    /// two non-empty parts is returned exactly as given. A one-sided tag keeps its separator, so
    /// its two orders stay two tags; a bare separator stays a non-empty tag; the empty string
    /// stays empty. Changing this changes second-pass credit and so the evidence BAM: a change
    /// here must be a decision, not a side effect.
    #[test]
    fn a_one_part_tag_is_returned_as_given() {
        for t in ["ACGT", "ACGT-", "-ACGT", "+ACGT", "ACGT+", "-", "+-", ""] {
            assert_eq!(normalise_umi(t), t, "{t:?} is returned as given");
        }
        assert_ne!(
            normalise_umi("ACGT-"),
            normalise_umi("-ACGT"),
            "a one-sided tag's two orders are two tags"
        );
        assert!(!normalise_umi("-").is_empty(), "a bare separator is a tag");
        // Two non-empty parts are rejoined canonically; empty parts between them are dropped.
        assert_eq!(normalise_umi("TTT--AAA"), "AAA-TTT");
        assert_eq!(normalise_umi("-TTT-AAA-"), "AAA-TTT");
    }

    #[test]
    fn duplex_umi_strands_collapse() {
        assert_eq!(normalise_umi("TTTT-AAAA"), normalise_umi("AAAA-TTTT"));
        let f = |umi: &str| MoleculeFootprint {
            lo: 10,
            hi: 200,
            plo: 10,
            phi: 200,
            umi: normalise_umi(umi),
        };
        let (d, _) = dedup_molecules(&[f("AAAA-TTTT"), f("TTTT-AAAA")]);
        assert_eq!(d, 1, "two strands of one duplex molecule are one molecule");
    }

    /// With no UMI at all the footprint alone is the key — the contig-space analogue of
    /// coordinate duplicate marking. Correct as a fallback, and strictly better than genome
    /// coordinates for chimeric reads, but it cannot tell coincident independent molecules
    /// apart, which is why the UMI is preferred when present.
    #[test]
    fn without_umis_the_footprint_is_the_key() {
        let f = |lo: i64, hi: i64| MoleculeFootprint {
            lo,
            hi,
            plo: lo,
            phi: hi,
            umi: String::new(),
        };
        let (d, t) = dedup_molecules(&[f(10, 200), f(10, 200), f(500, 700)]);
        assert_eq!((d, t), (2, 3));
    }

    use super::*;

    #[test]
    fn merge_jaccard_constant_is_sane() {
        assert!((0.0..=1.0).contains(&MERGE_JACCARD));
    }

    /// Audit 7 C7-107: a junction contig needs a located A->B transition AND both genes' k-mers
    /// (`junction_calls`' admission, an `&&`). A contig carrying both genes in alternating blocks
    /// with no transition located, and one with a transition but only one gene's k-mers, are
    /// not junctions: no row either way (the predicate loosened to `||` admits both).
    #[test]
    fn a_junction_needs_both_a_located_transition_and_both_genes() {
        let k = 11;
        let seq = synth(17, 120);
        let blocks = |pattern: &[KmerGene]| -> Vec<KmerGene> {
            (0..=seq.len() - k)
                .map(|i| pattern[(i / 30) % pattern.len()])
                .collect()
        };
        let reads: Vec<ReadMeta> = (0..4)
            .map(|i| read_named(&format!("r{i}"), seq[10..110].to_vec()))
            .collect();
        let rows = |c: FusionContig| {
            junction_calls(
                &[c],
                &reads,
                k,
                DEFAULT_STRADDLE_MAX_INSERT as i64,
                &|_| Walls::default(),
                &|_| Vec::new(),
                &|_| (None, None),
                &|_| 0,
            )
            .len()
        };
        let no_transition = FusionContig {
            kmer_genes: blocks(&[KmerGene::A, KmerGene::B]),
            seq: seq.clone(),
            min_coverage: 2,
            junction_pos: None,
            core_len: None,
            twin_of: None,
            assembly_id: None,
        };
        assert_eq!(rows(no_transition), 0, "both genes, no located transition");
        let one_gene = FusionContig {
            kmer_genes: blocks(&[KmerGene::A]),
            seq: seq.clone(),
            min_coverage: 2,
            junction_pos: Some(40),
            core_len: None,
            twin_of: None,
            assembly_id: None,
        };
        assert_eq!(rows(one_gene), 0, "a transition, one gene's k-mers");
        let junction = FusionContig {
            kmer_genes: (0..=seq.len() - k)
                .map(|i| if i < 40 { KmerGene::A } else { KmerGene::B })
                .collect(),
            seq: seq.clone(),
            min_coverage: 2,
            junction_pos: Some(40),
            core_len: None,
            twin_of: None,
            assembly_id: None,
        };
        assert_eq!(rows(junction), 1, "the control: a junction contig is a row");
    }

    /// Audit 7 C7-044: the merge reads a MAJORITY of shared molecules. Two contigs of 10 spanning
    /// molecules each: sharing 1 or 6 is two junctions' overlap (Jaccard 1/19, 6/14), sharing 7
    /// is one junction's (7/13 >= 1/2); nothing shared, or an empty set, never merges.
    #[test]
    fn contigs_merge_on_a_majority_of_shared_molecules() {
        let set = |r: std::ops::Range<usize>| -> HashSet<usize> { r.collect() };
        let a = set(0..10);
        assert!(molecule_share(&a, &set(9..19)).is_none());
        assert!(molecule_share(&a, &set(4..14)).is_none());
        let (jac, inter) = molecule_share(&a, &set(3..13)).expect("7 of 10 shared");
        assert_eq!(inter, 7);
        assert!((jac - 7.0 / 13.0).abs() < 1e-12);
        assert!(molecule_share(&a, &set(10..20)).is_none());
        assert!(molecule_share(&a, &HashSet::new()).is_none());
    }

    /// Deterministic pseudo-random ACGT, so contig and filler share no k-mers by construction.
    fn synth(seed: u64, n: usize) -> Vec<u8> {
        const B: [u8; 4] = *b"ACGT";
        let mut x = seed | 1;
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                B[((x >> 33) & 3) as usize]
            })
            .collect()
    }

    fn read_named(name: &str, seq: Vec<u8>) -> ReadMeta {
        ReadMeta {
            seq,
            name: name.to_string(),
            xv: None,
            rx: None,
            mate: 1,
            chrom: "chr1".to_string(),
            pos: 1,
            mapq: 60,
            flag: 0,
            cigar: "*".to_string(),
            mate_chrom: "*".to_string(),
            mate_pos: 0,
            tlen: 0,
            nm: None,
            sa: None,
            clip: Default::default(),
            fl: String::new(),
        }
    }

    /// A molecule counts as spanning only when its MATCHED k-mers straddle the junction. Reads
    /// used to be enrolled on their projected extent `[off, off + len)`, so a read whose matching
    /// sequence stopped well short of `jx` was counted anyway if it was merely long enough to
    /// reach past it — and `place` will project from as little as ONE k-mer.
    #[test]
    fn spanning_names_requires_matched_kmers_on_both_sides() {
        const K: usize = 15;
        let contig = synth(1, 120);
        let filler = synth(999, 90); // shares no k-mers with `contig`
        let jx = 60;

        let mut spanning_read = contig[..80].to_vec();
        spanning_read.truncate(80);

        // Matches only contig[0..40], then runs off into unrelated sequence. Footprint ends at 40,
        // well short of jx=60 — but the read is 130 bp, so its projected extent covers jx.
        let mut short_anchor = contig[..40].to_vec();
        short_anchor.extend_from_slice(&filler);

        // A single matching k-mer, then unrelated sequence: everything past it is projection.
        let mut one_kmer = contig[..K].to_vec();
        one_kmer.extend_from_slice(&filler);

        let reads = vec![
            read_named("spans", spanning_read),
            read_named("short_anchor", short_anchor),
            read_named("one_kmer", one_kmer),
        ];
        let names = spanning_names(
            &contig,
            SpanTarget::at(jx),
            &reads,
            K,
            DEFAULT_STRADDLE_MAX_INSERT as i64,
        )
        .0;

        assert!(
            names.contains("spans"),
            "a read whose matched k-mers straddle the junction must count"
        );
        assert!(
            !names.contains("short_anchor"),
            "matched sequence stops at 40; only read LENGTH reaches past jx=60"
        );
        assert!(
            !names.contains("one_kmer"),
            "a single-k-mer placement is projection, not observation"
        );
        assert_eq!(names.len(), 1);
    }

    // ── audit 7, D1-2: a straddling pair counts only as one molecule's two ends ──

    fn revcomp(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    }

    /// `name`'s two reads, as sequenced: R1 reading `r1` of the contig and R2 reading `r2`, each
    /// on the contig's own strand (`true`) or its reverse complement.
    fn mates(
        contig: &[u8],
        name: &str,
        r1: (std::ops::Range<usize>, bool),
        r2: (std::ops::Range<usize>, bool),
    ) -> [ReadMeta; 2] {
        let read = |(r, fwd): (std::ops::Range<usize>, bool), mate: u8| {
            let s = &contig[r];
            ReadMeta {
                mate,
                ..read_named(name, if fwd { s.to_vec() } else { revcomp(s) })
            }
        };
        [read(r1, 1), read(r2, 2)]
    }

    /// A 1,400-bp contig whose junction interval is `(699, 700)`, and each fragment's name: does
    /// it span? R1 matches only bases before the junction, R2 only bases after it, so no read of
    /// these pairs covers the junction on its own; the union of the two did, whatever the mates'
    /// strands, order or distance. The D1-2 counter-example is `same_strand`: a pair whose reads
    /// are not the two ends of one molecule counted as a molecule crossing the junction.
    fn straddle_cases() -> (Vec<u8>, SpanTarget, Vec<ReadMeta>) {
        let contig = synth(71, 1_400);
        let target = SpanTarget::of(700, Some((699, 700)));
        let mut reads = Vec::new();
        // One molecule read from both ends: R1 forward on the left, R2 reverse on the right,
        // insert 450.
        reads.extend(mates(
            &contig,
            "proper",
            (450..600, true),
            (750..900, false),
        ));
        // The same with R2 as the left read: the strand still says which end is which.
        reads.extend(mates(
            &contig,
            "proper_r2_left",
            (750..900, false),
            (450..600, true),
        ));
        // (a) Both mates on the contig's strand: not the two ends of one molecule.
        reads.extend(mates(
            &contig,
            "same_strand",
            (450..600, true),
            (750..900, true),
        ));
        reads.extend(mates(
            &contig,
            "same_strand_rc",
            (450..600, false),
            (750..900, false),
        ));
        // Opposite strands facing away from each other: the reverse read is the left one.
        reads.extend(mates(
            &contig,
            "outward",
            (450..600, false),
            (750..900, true),
        ));
        // (c) Proper strands and order, but the implied insert (1,400) exceeds the bound.
        reads.extend(mates(&contig, "far", (0..150, true), (1_250..1_400, false)));
        // (d) A read covering the junction itself: spans whatever its mate is.
        reads.extend(mates(
            &contig,
            "split",
            (600..750, true),
            (900..1_050, true),
        ));
        reads.push(read_named("single", contig[620..770].to_vec()));
        (contig, target, reads)
    }

    #[test]
    fn a_straddling_pair_spans_only_as_one_molecules_two_ends() {
        let (contig, target, reads) = straddle_cases();
        let mut names: Vec<&str> = spanning_names(
            &contig,
            target,
            &reads,
            23,
            DEFAULT_STRADDLE_MAX_INSERT as i64,
        )
        .0
        .into_iter()
        .collect();
        names.sort_unstable();
        assert_eq!(names, ["proper", "proper_r2_left", "single", "split"]);
    }

    /// The insert bound is inclusive: `far` implies a 1,400-base molecule.
    #[test]
    fn the_straddle_insert_bound_is_inclusive() {
        let (contig, target, reads) = straddle_cases();
        let far = |max_insert: i64| {
            spanning_names(&contig, target, &reads, 23, max_insert)
                .0
                .contains("far")
        };
        assert!(far(1_400));
        assert!(!far(1_399));
    }

    /// The junction row: `n_spanning` counts the two consistent straddling pairs with the two
    /// fragments a read of which crosses the junction, and `n_straddling` says which are which.
    #[test]
    fn a_junction_call_discloses_its_straddling_pairs() {
        let (seq, _, reads) = straddle_cases();
        let k = 23;
        let contig = FusionContig {
            kmer_genes: (0..=seq.len() - k)
                .map(|i| if i < 700 { KmerGene::A } else { KmerGene::B })
                .collect(),
            seq,
            min_coverage: 2,
            junction_pos: Some(700),
            core_len: None,
            twin_of: None,
            assembly_id: None,
        };
        let calls = junction_calls(
            &[contig],
            &reads,
            k,
            DEFAULT_STRADDLE_MAX_INSERT as i64,
            &|_| Walls::default(),
            &|_| Vec::new(),
            &|_| (Some((699, 700)), Some(0)),
            &|_| 0,
        );
        assert_eq!(calls.len(), 1);
        assert_eq!((calls[0].n_spanning, calls[0].n_straddling), (4, 2));
    }

    // ── the junction gate ────────────────────────────────────────────────────

    /// The gate that `junction_pass` reports: the junction's own verdict, and its representative
    /// contig's independent molecules (recruits included) at the floor (audit 7 C7-004).
    #[test]
    fn junction_gate_requires_independent_molecules_at_the_floor() {
        assert!(junction_passes(true, 9, 5));
        // Exactly the floor is enough (the comparison is >=).
        assert!(junction_passes(true, 5, 5));
        assert!(!junction_passes(true, 4, 5));
        // A junction its own verdict rejects never passes, however many molecules it has.
        assert!(!junction_passes(false, 99, 5));
    }

    /// Audit 7 C7-004 (D5-1): the gate is monotone in the evidence. It reads the junction's own
    /// molecules, so a fragment of the pair that does not reach the junction cannot move it
    /// (the waiver keyed on the pair's fragments failed a passing junction at 2 -> 3 supporting
    /// fragments, its VCF record going from PASS to `junction_span`), and one more molecule never
    /// fails a passing junction.
    #[test]
    fn more_molecules_never_fail_a_passing_junction() {
        for floor in 0..6u32 {
            for m in 0..10usize {
                assert!(!junction_passes(true, m, floor) || junction_passes(true, m + 1, floor));
            }
        }
    }

    /// MJS-wrap: `--min-junction-spanning-molecules` is a u32 compared without a cast, at full width.
    #[test]
    fn junction_gate_floor_is_exact_across_the_u32_range() {
        for floor in [1u32 << 31, u32::MAX] {
            assert!(!junction_passes(true, 0, floor), "floor {floor}");
            assert!(!junction_passes(false, usize::MAX, floor), "floor {floor}");
        }
        assert!(junction_passes(true, 1usize << 31, 1u32 << 31));
        assert!(!junction_passes(true, (1usize << 31) - 2, i32::MAX as u32));
        // Floor 0 keeps every junction its own verdict passes (a disabled gate, stated).
        assert!(junction_passes(true, 0, 0));
    }

    /// F-014: two junction contigs are one junction when both have both walls and those agree
    /// within `MERGE_WALL_TOL`, EACH ON THE SAME SIDE; shared molecules decide only when a wall is
    /// missing. Illustrative coordinates.
    ///
    /// The failure this closes had two halves. A balanced reciprocal's two derivatives break each
    /// gene in the same place, so their walls sit a base apart and merged on position alone,
    /// hiding the second derivative; and walls OR shared molecules let molecules overrule two
    /// walls that disagree, merging a second join of a complex derivative into the junction whose
    /// sequence it happens to carry.
    #[test]
    fn junction_contigs_merge_on_walls_with_their_sides_and_on_molecules_only_without_a_wall() {
        let k = 11;
        let contig = |seed: u64| {
            let seq = synth(seed, 80);
            FusionContig {
                kmer_genes: (0..=seq.len() - k)
                    .map(|i| if i < 40 { KmerGene::A } else { KmerGene::B })
                    .collect(),
                seq,
                min_coverage: 2,
                junction_pos: Some(40),
                core_len: None,
                twin_of: None,
                assembly_id: None,
            }
        };
        // Two copies of one contig: every spanning molecule spans both (Jaccard 1).
        let shared = [contig(7), contig(7)];
        let reads: Vec<ReadMeta> = (0..4)
            .map(|i| read_named(&format!("r{i}"), shared[0].seq[20..70].to_vec()))
            .collect();
        let w = |a: i64, fa: bool, b: i64, fb: bool| Walls {
            a: Some(a),
            fwd_a: Some(fa),
            b: Some(b),
            fwd_b: Some(fb),
        };
        let n_calls = |contigs: &[FusionContig], reads: &[ReadMeta], ws: [Walls; 2]| {
            junction_calls(
                contigs,
                reads,
                k,
                DEFAULT_STRADDLE_MAX_INSERT as i64,
                &|i| ws[i],
                &|_| Vec::new(),
                &|_| (None, None),
                &|_| 0,
            )
            .len()
        };
        // The reciprocal derivative: walls a base apart, opposite sides — two junctions, although
        // the molecules say "same".
        assert_eq!(
            n_calls(
                &shared,
                &reads,
                [w(1000, true, 5000, true), w(1001, false, 4999, false)]
            ),
            2
        );
        // Assembly jitter of one junction: the same walls (within 2 bp) on the same sides.
        assert_eq!(
            n_calls(
                &shared,
                &reads,
                [w(1000, true, 5000, true), w(1001, true, 5002, true)]
            ),
            1
        );
        // Both walls known and different: two junctions, whatever the molecules share.
        assert_eq!(
            n_calls(
                &shared,
                &reads,
                [w(1000, true, 5000, true), w(1070, true, 5000, true)]
            ),
            2
        );
        // A wall missing on one contig: shared molecules decide (Jaccard 1 here → one junction)
        // for the wall neither knows, once the wall both know agrees (audit 6, C6-013).
        let missing = |a: i64| Walls {
            b: None,
            fwd_b: None,
            ..w(a, true, 0, true)
        };
        assert_eq!(
            n_calls(&shared, &reads, [w(1000, true, 5000, true), missing(1001)]),
            1
        );
        // ... and a known wall that disagrees is two junctions, whatever the molecules share.
        assert_eq!(
            n_calls(&shared, &reads, [w(1000, true, 5000, true), missing(1070)]),
            2
        );
        // C7-044: two contigs with no wall at all merge on their molecules alone (step 3).
        let none = Walls {
            a: None,
            fwd_a: None,
            b: None,
            fwd_b: None,
        };
        assert_eq!(n_calls(&shared, &reads, [none, none]), 1);
        // The same walls on the same sides with NO molecule in common: still one junction.
        let apart = [contig(7), contig(9)];
        let reads2: Vec<ReadMeta> = (0..4)
            .map(|i| read_named(&format!("r{i}"), apart[0].seq[20..70].to_vec()))
            .chain((0..4).map(|i| read_named(&format!("s{i}"), apart[1].seq[20..70].to_vec())))
            .collect();
        assert_eq!(
            n_calls(
                &apart,
                &reads2,
                [w(1000, true, 5000, true), w(1000, true, 5000, true)]
            ),
            1
        );
    }

    // ── audit 6, C6-013 (reviewer T, T-1): a known wall vetoes a molecule merge ──

    /// The two-copy, four-molecule fixture of
    /// `junction_contigs_merge_on_walls_with_their_sides_and_on_molecules_only_without_a_wall`:
    /// every spanning molecule spans both contigs (Jaccard 1), so the walls alone can split them.
    fn n_calls_on_shared_molecules(ws: [Walls; 2]) -> usize {
        calls_on_shared_molecules(ws).len()
    }

    fn calls_on_shared_molecules(ws: [Walls; 2]) -> Vec<JunctionCall> {
        let k = 11;
        let contig = |seed: u64| {
            let seq = synth(seed, 80);
            FusionContig {
                kmer_genes: (0..=seq.len() - k)
                    .map(|i| if i < 40 { KmerGene::A } else { KmerGene::B })
                    .collect(),
                seq,
                min_coverage: 2,
                junction_pos: Some(40),
                core_len: None,
                twin_of: None,
                assembly_id: None,
            }
        };
        let shared = [contig(7), contig(7)];
        let reads: Vec<ReadMeta> = (0..4)
            .map(|i| read_named(&format!("r{i}"), shared[0].seq[20..70].to_vec()))
            .collect();
        junction_calls(
            &shared,
            &reads,
            k,
            DEFAULT_STRADDLE_MAX_INSERT as i64,
            &|i| ws[i],
            &|_| Vec::new(),
            &|_| (None, None),
            &|_| 0,
        )
    }

    const FULL: Walls = Walls {
        a: Some(1000),
        fwd_a: Some(true),
        b: Some(5000),
        fwd_b: Some(true),
    };

    /// `Walls::complete` needs all four parts: each wall WITH its side. Kills the survivors
    /// 60:46 (`(a && b) || (fa && fb)`: a pair of walls without sides is complete) and 60:70
    /// (`(a && b && fa) || fb`: gene B's wall alone is complete).
    #[test]
    fn walls_are_complete_only_with_both_walls_and_both_sides() {
        assert!(FULL.complete());
        assert!(
            !Walls {
                fwd_a: None,
                ..FULL
            }
            .complete(),
            "wall A without its side"
        );
        assert!(
            !Walls {
                fwd_b: None,
                ..FULL
            }
            .complete(),
            "wall B without its side"
        );
        let no_a = Walls {
            a: None,
            fwd_a: None,
            ..FULL
        };
        assert!(!no_a.complete(), "gene A's wall unplaced");
        let no_b = Walls {
            b: None,
            fwd_b: None,
            ..FULL
        };
        assert!(!no_b.complete(), "gene B's wall unplaced");
    }

    /// The mirror of the wall-B-missing case in the merge test above: when GENE A's wall is the
    /// unplaced one and the wall both know agrees, shared molecules decide too. Kills 60:70,
    /// which calls a contig with only gene B's wall complete and so sends it to
    /// `same_junction` (which refuses an unplaced wall) instead of to the molecules.
    #[test]
    fn a_missing_gene_a_wall_falls_back_to_shared_molecules() {
        let no_a = Walls {
            a: None,
            fwd_a: None,
            ..FULL
        };
        assert_eq!(n_calls_on_shared_molecules([FULL, no_a]), 1);
        // The two contigs are the same length, and the merged call is the complete one's, in
        // either order: it carries gene A's wall (SPAN-2; the longest member, the last on a tie,
        // used to represent, so `[FULL, no_a]` reported gene A's wall NA).
        for ws in [[FULL, no_a], [no_a, FULL]] {
            let calls = calls_on_shared_molecules(ws);
            assert_eq!(calls[0].bp_a, Some(1000), "{ws:?}");
            assert_eq!(ws[calls[0].contig_idx], FULL, "{ws:?}");
        }
        assert_eq!(n_calls_on_shared_molecules([no_a, no_a]), 1);
        // Neither wall known on one contig: nothing to veto, the molecules decide.
        assert_eq!(n_calls_on_shared_molecules([FULL, Walls::default()]), 1);
    }

    /// C6-013. F-014's rule, "different walls ... are two junctions however many molecules they
    /// share", used to be applied only when BOTH contigs had both walls. With one wall unplaced
    /// the merge was decided on molecules alone, so a contig whose one known wall disagrees with
    /// the other contig's, in position or in side, was merged into it. A wall both contigs know
    /// vetoes the merge; the molecules speak only for the wall one of them lacks.
    #[test]
    fn a_known_wall_that_disagrees_vetoes_a_molecule_merge() {
        let unplaced_a = |b: i64, fwd_b: bool| Walls {
            a: None,
            fwd_a: None,
            b: Some(b),
            fwd_b: Some(fwd_b),
        };
        // Position and side (the T-1 shape: a second join of a complex derivative).
        assert_eq!(
            n_calls_on_shared_molecules([FULL, unplaced_a(7000, false)]),
            2
        );
        // Position alone, one base past the tolerance.
        assert_eq!(
            n_calls_on_shared_molecules([FULL, unplaced_a(5000 + MERGE_WALL_TOL + 1, true)]),
            2
        );
        // Side alone: a balanced reciprocal's other derivative with gene A's wall unplaced.
        assert_eq!(
            n_calls_on_shared_molecules([FULL, unplaced_a(5000, false)]),
            2
        );
        // Within the tolerance, same side: the molecules decide (one junction).
        assert_eq!(
            n_calls_on_shared_molecules([FULL, unplaced_a(5000 + MERGE_WALL_TOL, true)]),
            1
        );
        // Either contig may be the incomplete one, and both may be: each of them knows gene B's
        // wall only, and those disagree.
        assert_eq!(
            n_calls_on_shared_molecules([unplaced_a(7000, false), FULL]),
            2
        );
        assert_eq!(
            n_calls_on_shared_molecules([unplaced_a(5000, true), unplaced_a(7000, true)]),
            2
        );
        // Gene A's wall known on both and disagreeing, gene B's unplaced on one.
        let unplaced_b = Walls {
            b: None,
            fwd_b: None,
            ..FULL
        };
        assert_eq!(
            n_calls_on_shared_molecules([
                unplaced_b,
                Walls {
                    a: Some(1000),
                    fwd_a: Some(false),
                    ..FULL
                }
            ]),
            2
        );
    }

    // ── audit 6, C6-024: a contig offers each of its boundaries to merging ──

    /// An `A::B::A'`-shaped contig X (its own junction at 40, a further boundary at 80 where gene
    /// B's block meets gene A's again) and standalone contigs (S, ...), each read by four
    /// molecules of its own; X's further boundary is also read by four. Returns the calls for X's
    /// walls `wx`, X's further boundary's walls `wf` and the standalone contigs' walls `ws`.
    fn calls_with_a_further_boundary(wx: Walls, wf: Walls, ws: &[Walls]) -> Vec<JunctionCall> {
        let k = 11;
        let x = FusionContig {
            seq: synth(7, 120),
            kmer_genes: (0..=120 - k)
                .map(|i| {
                    if !(40..80).contains(&i) {
                        KmerGene::A
                    } else {
                        KmerGene::B
                    }
                })
                .collect(),
            min_coverage: 2,
            junction_pos: Some(40),
            core_len: None,
            twin_of: None,
            assembly_id: None,
        };
        let standalone = |seed: u64| FusionContig {
            seq: synth(seed, 80),
            kmer_genes: (0..=80 - k)
                .map(|i| if i < 40 { KmerGene::A } else { KmerGene::B })
                .collect(),
            min_coverage: 2,
            junction_pos: Some(40),
            core_len: None,
            twin_of: None,
            assembly_id: None,
        };
        let mut contigs = vec![x];
        contigs.extend((0..ws.len()).map(|i| standalone(9 + 2 * i as u64)));
        let mut reads: Vec<ReadMeta> = (0..4)
            .map(|i| read_named(&format!("x{i}"), contigs[0].seq[20..60].to_vec()))
            .chain((0..4).map(|i| read_named(&format!("f{i}"), contigs[0].seq[60..100].to_vec())))
            .collect();
        for (c, contig) in contigs.iter().enumerate().skip(1) {
            let tag = if c == 1 {
                "s".to_string()
            } else {
                format!("t{c}_")
            };
            reads.extend(
                (0..4).map(|i| read_named(&format!("{tag}{i}"), contig.seq[20..70].to_vec())),
            );
        }
        let ws: Vec<Walls> = std::iter::once(wx).chain(ws.iter().copied()).collect();
        junction_calls(
            &contigs,
            &reads,
            k,
            DEFAULT_STRADDLE_MAX_INSERT as i64,
            &|i| ws[i],
            &|i| {
                if i == 0 {
                    vec![FurtherBoundary {
                        pos: 80,
                        left_is_a: false,
                        walls: wf,
                        interval: None,
                    }]
                } else {
                    Vec::new()
                }
            },
            &|_| (None, None),
            &|_| 0,
        )
    }

    /// C6-024. A further boundary whose walls are another contig's junction's, on the same sides,
    /// is that junction: one call holding both contigs and the molecules of both (the standalone
    /// contig's and those crossing the further boundary), represented by the contig whose own
    /// junction it is; the other contig's call says which of its boundaries that call carries.
    /// Without the match (a further boundary with a wall unplaced, or walls that disagree) nothing
    /// changes: a further boundary never merges on molecules and never makes a call of its own.
    #[test]
    fn a_further_boundary_with_another_junctions_walls_is_that_junction() {
        let w = |a: i64, fa: bool, b: i64, fb: bool| Walls {
            a: Some(a),
            fwd_a: Some(fa),
            b: Some(b),
            fwd_b: Some(fb),
        };
        // X's own junction (der1 of a balanced translocation) and the other derivative's join,
        // which X's further boundary and S both carry.
        let (der1, der2) = (w(3500, true, 3001, true), w(3501, false, 3090, false));
        let calls = calls_with_a_further_boundary(der1, der2, &[w(3501, false, 3091, false)]);
        assert_eq!(calls.len(), 2);
        let on = |ci: usize| calls.iter().find(|c| c.contig_idx == ci).unwrap();
        let (x, s) = (on(0), on(1));
        assert_eq!(
            (s.bp_a, s.bp_b),
            (Some(3501), Some(3091)),
            "S represents it"
        );
        assert_eq!(s.n_contigs_merged, 2);
        let names = |c: &JunctionCall| {
            let mut v: Vec<String> = c.spanning.iter().cloned().collect();
            v.sort();
            v
        };
        assert_eq!(
            names(s),
            ["f0", "f1", "f2", "f3", "s0", "s1", "s2", "s3"],
            "the union of both contigs' molecules across that join"
        );
        assert_eq!(names(x), ["x0", "x1", "x2", "x3"]);
        assert_eq!((x.n_contigs_merged, x.n_spanning), (1, 4));
        assert_eq!(x.carried_elsewhere.len(), 1);
        assert_eq!(x.carried_elsewhere[0].boundary.pos, 80);
        assert!(!x.carried_elsewhere[0].boundary.left_is_a);
        assert_eq!(x.carried_elsewhere[0].by, s.isoform_idx);
        assert!(s.carried_elsewhere.is_empty());

        // No match: the walls on the other side, beyond the tolerance, or a wall unplaced. Two
        // calls as before, nothing carried, no call for the further boundary on its own.
        for wf in [
            w(3501, true, 3090, true),
            w(3501, false, 3094, false),
            Walls {
                a: None,
                fwd_a: None,
                ..der2
            },
        ] {
            let calls = calls_with_a_further_boundary(der1, wf, &[w(3501, false, 3091, false)]);
            assert_eq!(calls.len(), 2, "{wf:?}");
            assert!(calls.iter().all(|c| c.n_contigs_merged == 1
                && c.n_spanning == 4
                && c.carried_elsewhere.is_empty()));
        }
        // A further boundary that no junction carries is no call.
        let calls = calls_with_a_further_boundary(der1, der2, &[w(9000, true, 9500, true)]);
        assert_eq!(calls.len(), 2);
        assert!(calls.iter().all(|c| c.carried_elsewhere.is_empty()));
        // A further boundary matching two junctions the walls keep apart (3091 and 3088, three
        // bases apart) joins neither: further boundaries never merge junctions, so which contigs
        // represent junctions, and every verdict on them, is unchanged.
        let calls = calls_with_a_further_boundary(
            der1,
            der2,
            &[w(3501, false, 3091, false), w(3501, false, 3088, false)],
        );
        assert_eq!(calls.len(), 3);
        assert!(calls.iter().all(|c| c.n_contigs_merged == 1
            && c.n_spanning == 4
            && c.carried_elsewhere.is_empty()));
    }

    // ── audit 6, C6-049: a contig joins at most one cluster; nothing merges by closure ──

    /// Contigs cut from one synthetic sequence `g`, so a molecule spans every contig whose
    /// junction its read crosses. A contig window `(start, len)` is `g[start..start + len]` with
    /// its junction at `len / 2` (gene A's k-mers before it, gene B's after); a read window
    /// `(start, end, n, tag)` is `n` reads of `g[start..end]` named `{tag}0..`.
    fn windows(
        g: &[u8],
        contigs: &[(usize, usize)],
        reads: &[(usize, usize, usize, &str)],
        k: usize,
    ) -> (Vec<FusionContig>, Vec<ReadMeta>) {
        let contigs = contigs
            .iter()
            .map(|&(s, len)| FusionContig {
                seq: g[s..s + len].to_vec(),
                kmer_genes: (0..=len - k)
                    .map(|i| {
                        if i < len / 2 {
                            KmerGene::A
                        } else {
                            KmerGene::B
                        }
                    })
                    .collect(),
                min_coverage: 2,
                junction_pos: Some(len / 2),
                core_len: None,
                twin_of: None,
                assembly_id: None,
            })
            .collect();
        let reads = reads
            .iter()
            .flat_map(|&(s, e, n, tag)| {
                (0..n).map(move |i| read_named(&format!("{tag}{i}"), g[s..e].to_vec()))
            })
            .collect();
        (contigs, reads)
    }

    const K49: usize = 11;

    fn calls_of(contigs: &[FusionContig], reads: &[ReadMeta], ws: &[Walls]) -> Vec<JunctionCall> {
        junction_calls(
            contigs,
            reads,
            K49,
            DEFAULT_STRADDLE_MAX_INSERT as i64,
            &|i| ws[i],
            &|_| Vec::new(),
            &|_| (None, None),
            &|_| 0,
        )
    }

    fn walls(a: i64, b: i64) -> Walls {
        Walls {
            a: Some(a),
            fwd_a: Some(true),
            b: Some(b),
            fwd_b: Some(true),
        }
    }

    /// Gene B's wall alone.
    fn b_only(b: i64) -> Walls {
        Walls {
            b: Some(b),
            fwd_b: Some(true),
            ..Walls::default()
        }
    }

    fn sorted_names(c: &JunctionCall) -> Vec<String> {
        let mut v: Vec<String> = c.spanning.iter().cloned().collect();
        v.sort();
        v
    }

    /// Three windows of one sequence, junctions 20 bases apart: X (`0..80`, junction at 40),
    /// Y (`25..95`, at 60) and Z (`40..124`, at 82). Molecules `p` cross X's and Y's junctions,
    /// `q` Y's and Z's, `r` all three, `x` X's alone, so X = p+r+x, Y = p+q+r, Z = q+r.
    fn xyz_fixture(
        n: [usize; 4],
        g_seed: u64,
        tags: [&'static str; 4],
    ) -> (Vec<FusionContig>, Vec<ReadMeta>) {
        let g = synth(g_seed, 200);
        windows(
            &g,
            &[(0, 80), (25, 70), (40, 84)],
            &[
                (25, 75, n[0], tags[0]),
                (45, 95, n[1], tags[1]),
                (30, 90, n[2], tags[2]),
                (5, 55, n[3], tags[3]),
            ],
            K49,
        )
    }

    /// The fixture laid out in `order` (indices into X, Y, Z): the calls, and for each the
    /// fixture contig (0 = X, 1 = Y, 2 = Z) that represents it.
    fn xyz_calls(n: [usize; 4], ws: [Walls; 3], order: [usize; 3]) -> Vec<(usize, JunctionCall)> {
        let (contigs, reads) = xyz_fixture(n, 49, ["p", "q", "r", "x"]);
        let c: Vec<FusionContig> = order.iter().map(|&o| contigs[o].clone()).collect();
        let w: Vec<Walls> = order.iter().map(|&o| ws[o]).collect();
        calls_of(&c, &reads, &w)
            .into_iter()
            .map(|call| (order[call.contig_idx], call))
            .collect()
    }

    /// C6-049. X and Z place both walls, 70 bases apart on gene A and the same on gene B: two
    /// junctions. Y places none and holds at least half of each one's molecules. The merge was
    /// union-find over pairs, so Y joined X, Y joined Z, and the closure reported X and Z as ONE
    /// junction, judged on the longer, although their walls say two. A contig without walls now
    /// joins at most one cluster: that of the one complete contig it shares the most molecules
    /// with (Jaccard, then shared molecules, then the lower ordinal).
    #[test]
    fn a_wall_less_contig_does_not_bridge_two_junctions_the_walls_keep_apart() {
        let (x, z) = (walls(1000, 5000), walls(1070, 5000));
        let ws = [x, Walls::default(), z];
        let on = |calls: &[(usize, JunctionCall)], f: usize| -> (usize, Vec<String>) {
            let (_, c) = calls
                .iter()
                .find(|(r, _)| *r == f)
                .expect("a call per walled contig");
            (c.n_contigs_merged, sorted_names(c))
        };
        // Y shares 7/8 with X and 5/8 with Z: X's.
        let calls = xyz_calls([3, 1, 4, 0], ws, [0, 1, 2]);
        assert_eq!(calls.len(), 2, "X and Z are two junctions");
        let (nx, sx) = on(&calls, 0);
        assert_eq!(nx, 2, "Y joins X");
        assert_eq!(sx, ["p0", "p1", "p2", "q0", "r0", "r1", "r2", "r3"]);
        assert_eq!(
            on(&calls, 2),
            (
                1,
                vec![
                    "q0".into(),
                    "r0".into(),
                    "r1".into(),
                    "r2".into(),
                    "r3".into()
                ]
            )
        );
        assert_eq!(
            calls.iter().find(|(r, _)| *r == 0).unwrap().1.bp_a,
            Some(1000)
        );
        assert_eq!(
            calls.iter().find(|(r, _)| *r == 2).unwrap().1.bp_a,
            Some(1070)
        );

        // The mirror: 5/8 with X, 7/8 with Z: Z's.
        let calls = xyz_calls([1, 3, 4, 0], ws, [0, 1, 2]);
        assert_eq!(calls.len(), 2);
        assert_eq!((on(&calls, 0).0, on(&calls, 2).0), (1, 2));

        // An exact tie (6/8 and 6 molecules each): the lower ordinal, whichever contig it is.
        let calls = xyz_calls([2, 2, 4, 0], ws, [0, 1, 2]);
        assert_eq!(calls.len(), 2);
        assert_eq!((on(&calls, 0).0, on(&calls, 2).0), (2, 1), "X is ordinal 0");
        let calls = xyz_calls([2, 2, 4, 0], ws, [2, 1, 0]);
        assert_eq!(calls.len(), 2);
        assert_eq!((on(&calls, 0).0, on(&calls, 2).0), (1, 2), "Z is ordinal 0");

        // Equal Jaccard (10/20 and 6/12), more molecules shared with X (10 to 6): X, though X is
        // the higher ordinal.
        let calls = xyz_calls([6, 2, 4, 8], ws, [2, 1, 0]);
        assert_eq!(calls.len(), 2);
        assert_eq!((on(&calls, 0).0, on(&calls, 2).0), (2, 1));
    }

    /// Three complete contigs whose walls step 2 bases at a time on gene A (1000, 1002, 1004):
    /// each is within `MERGE_WALL_TOL` of the next, the ends are 4 apart. Union-find chained all
    /// three into one junction. Each complete contig is now compared with the cluster's
    /// representative only (the longest complete contig: the anchor), never with its other
    /// members, so the result is set by which contig is longest, not by the input order.
    fn chain_calls(lens: [usize; 3], order: [usize; 3]) -> Vec<(usize, usize, Option<i64>)> {
        let contigs: Vec<FusionContig> = lens
            .iter()
            .enumerate()
            .map(|(i, &len)| {
                let (c, _) = windows(&synth(60 + i as u64, len), &[(0, len)], &[], K49);
                c.into_iter().next().unwrap()
            })
            .collect();
        let ws = [walls(1000, 5000), walls(1002, 5000), walls(1004, 5000)];
        let c: Vec<FusionContig> = order.iter().map(|&o| contigs[o].clone()).collect();
        let w: Vec<Walls> = order.iter().map(|&o| ws[o]).collect();
        let mut out: Vec<(usize, usize, Option<i64>)> = calls_of(&c, &[], &w)
            .iter()
            .map(|call| (order[call.contig_idx], call.n_contigs_merged, call.bp_a))
            .collect();
        out.sort();
        out
    }

    #[test]
    fn walled_contigs_are_compared_with_the_representative_not_chained() {
        const ORDERS: [[usize; 3]; 6] = [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ];
        for order in ORDERS {
            // 1002 longest: both ends are within 2 bases of it, one junction.
            assert_eq!(
                chain_calls([80, 90, 70], order),
                [(1, 3, Some(1002))],
                "{order:?}"
            );
            // 1000 longest: 1002 joins it, 1004 (4 bases from 1000) is a junction of its own,
            // although it is within 2 of 1002.
            assert_eq!(
                chain_calls([90, 80, 70], order),
                [(0, 2, Some(1000)), (2, 1, Some(1004))],
                "{order:?}"
            );
            // 1004 longest: the mirror.
            assert_eq!(
                chain_calls([70, 80, 90], order),
                [(0, 1, Some(1000)), (2, 2, Some(1004))],
                "{order:?}"
            );
        }
    }

    /// Contigs that no complete contig admits merge on shared molecules among themselves as
    /// before (single linkage), and may still join a complete contig's cluster through a member
    /// that wall-less contig shares with; but a merge never puts two walls that disagree into one
    /// cluster. The windows of `xyz_fixture`: U = p+r, V = p+q+r, W = q+r with p = 3, q = 2,
    /// r = 2, so U and W share 2/7 (no merge) and V shares 5/7 with U and 4/7 with W.
    fn leftover_calls(ws: [Walls; 3]) -> Vec<(usize, usize)> {
        let (contigs, reads) = xyz_fixture([3, 2, 2, 0], 51, ["u", "v", "w", "y"]);
        let mut out: Vec<(usize, usize)> = calls_of(&contigs, &reads, &ws)
            .iter()
            .map(|c| (c.contig_idx, c.n_contigs_merged))
            .collect();
        out.sort();
        out
    }

    #[test]
    fn contigs_no_walled_contig_admits_merge_as_before_without_bridging() {
        let none = Walls::default();
        // No walls at all: the chain U - V - W is one junction, as it always was.
        assert_eq!(leftover_calls([none, none, none]), [(2, 3)]);
        // A complete U admits V (5/7), not W (2/7); W joins U's cluster through V. U, the one
        // complete contig, represents it, though W (84 bp) is longer than U (80 bp): SPAN-2
        // moved this pin from W, which the longest-member rule chose.
        assert_eq!(leftover_calls([walls(1000, 5000), none, none]), [(0, 3)]);
        // U and W each place only gene B's wall, 70 bases apart: V joins U (5/7 beats 4/7), and
        // W stays a junction of its own.
        assert_eq!(
            leftover_calls([b_only(5000), none, b_only(5070)]),
            [(0, 2), (2, 1)]
        );
        // The same through a complete U: W's wall disagrees with U's, so W cannot join U's
        // cluster through V.
        assert_eq!(
            leftover_calls([walls(1000, 5000), none, b_only(5070)]),
            [(0, 2), (2, 1)]
        );
        // ... and agreeing, it can (represented by complete U, as above; SPAN-2 moved it from W).
        assert_eq!(
            leftover_calls([walls(1000, 5000), none, b_only(5001)]),
            [(0, 3)]
        );
    }

    /// SPAN-2 (audit 6) / D1-1 (audit 7). A complete contig U (250 bp, both walls) and a LONGER
    /// contig I (300 bp) of the same junction whose gene-A run is not placed (gene B's wall only,
    /// agreeing with U's) share every spanning molecule, so step 2 admits I into U's cluster. The
    /// representative used to be the longest member whatever its walls, so the call was I's:
    /// `breakpoint_a`, `junction_interval` NA, I's own verdict judged, and no wall-derived VCF
    /// record. It is now chosen among the cluster's complete contigs, whatever the input order.
    #[test]
    fn a_longer_wall_less_member_does_not_represent_a_complete_contigs_junction() {
        let g = synth(53, 400);
        // Both junctions at g[175]: U = g[50..300] (junction 125), I = g[25..325] (junction 150).
        let (contigs, reads) = windows(&g, &[(50, 250), (25, 300)], &[(150, 200, 4, "m")], K49);
        let ws = [walls(1000, 5000), b_only(5000)];
        for order in [[0usize, 1], [1, 0]] {
            let c: Vec<FusionContig> = order.iter().map(|&o| contigs[o].clone()).collect();
            let w: Vec<Walls> = order.iter().map(|&o| ws[o]).collect();
            // The interval is read for the complete contig only, as the walls give it.
            let iv = |i: usize| {
                if order[i] == 0 {
                    (Some((124, 125)), Some(0))
                } else {
                    (None, None)
                }
            };
            let calls = junction_calls(
                &c,
                &reads,
                K49,
                DEFAULT_STRADDLE_MAX_INSERT as i64,
                &|i| w[i],
                &|_| Vec::new(),
                &iv,
                &|_| 0,
            );
            assert_eq!(calls.len(), 1, "{order:?}: one junction");
            let call = &calls[0];
            assert_eq!(call.n_contigs_merged, 2, "{order:?}: I joins U");
            assert_eq!(order[call.contig_idx], 0, "{order:?}: U represents");
            assert_eq!(call.contig_len, 250, "{order:?}");
            assert_eq!(call.junction, 125, "{order:?}");
            assert_eq!(
                (call.bp_a, call.bp_b),
                (Some(1000), Some(5000)),
                "{order:?}"
            );
            assert_eq!(call.interval, Some((124, 125)), "{order:?}");
            assert!(
                call.contig_walls((0, 1)).is_some(),
                "{order:?}: a wall record"
            );
            assert_eq!(call.n_spanning, 4, "{order:?}");
        }
    }

    /// SPAN-2 refinement (audit 7 `v3_complete`). Two COMPLETE contigs of one junction, the same
    /// walls: S (250 bp) and the longer L (300 bp), plus an incomplete I (350 bp, gene B's wall
    /// only), all sharing every spanning molecule, so one cluster. The representative is the
    /// complete contig with the most independent molecules (S on 5 against L's 2), the longest
    /// on a tie (L), and never the incomplete one, however many molecules or bases it has. The
    /// molecules choose the representative and nothing else: membership and `n_spanning` do not
    /// move. Every input order.
    #[test]
    fn a_junction_is_represented_by_its_complete_contig_with_the_most_molecules() {
        let g = synth(53, 400);
        // Every junction at g[175]: S = g[50..300], L = g[25..325], I = g[0..350].
        let (contigs, reads) = windows(
            &g,
            &[(50, 250), (25, 300), (0, 350)],
            &[(150, 200, 4, "m")],
            K49,
        );
        let ws = [walls(1000, 5000), walls(1000, 5000), b_only(5000)];
        let orders = [
            [0usize, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ];
        // (S's, L's, I's independent molecules, the contig that represents, its length).
        for (mols, want, want_len) in [
            ([5usize, 2, 9], 0usize, 250usize),
            ([3, 3, 9], 1, 300),
            ([2, 5, 0], 1, 300),
        ] {
            for order in orders {
                let c: Vec<FusionContig> = order.iter().map(|&o| contigs[o].clone()).collect();
                let w: Vec<Walls> = order.iter().map(|&o| ws[o]).collect();
                let calls = junction_calls(
                    &c,
                    &reads,
                    K49,
                    DEFAULT_STRADDLE_MAX_INSERT as i64,
                    &|i| w[i],
                    &|_| Vec::new(),
                    &|_| (None, None),
                    &|i| mols[order[i]],
                );
                assert_eq!(calls.len(), 1, "{mols:?} {order:?}: one junction");
                let call = &calls[0];
                assert_eq!(order[call.contig_idx], want, "{mols:?} {order:?}");
                assert_eq!(call.contig_len, want_len, "{mols:?} {order:?}");
                assert_eq!(
                    (call.bp_a, call.bp_b),
                    (Some(1000), Some(5000)),
                    "{mols:?} {order:?}"
                );
                assert_eq!(
                    (call.n_contigs_merged, call.n_spanning),
                    (3, 4),
                    "{mols:?} {order:?}"
                );
            }
        }
    }

    /// The clusters do not depend on the order the assembler lists the contigs in: the C6-049
    /// bridge, the wall chain and the one-wall bridge together, under shuffled input orders,
    /// give the same calls (each named by its representative, with its contig count and
    /// molecules).
    #[test]
    fn junction_clusters_do_not_depend_on_the_input_order() {
        let (mut contigs, mut reads) = xyz_fixture([3, 1, 4, 0], 49, ["p", "q", "r", "x"]);
        let mut ws = vec![walls(1000, 5000), Walls::default(), walls(1070, 5000)];
        let (c2, r2) = xyz_fixture([3, 2, 2, 0], 51, ["u", "v", "w", "y"]);
        contigs.extend(c2);
        reads.extend(r2);
        ws.extend([b_only(7000), Walls::default(), b_only(7070)]);
        for (i, len) in [90usize, 80, 70].into_iter().enumerate() {
            let (c, _) = windows(&synth(60 + i as u64, len), &[(0, len)], &[], K49);
            contigs.extend(c);
            ws.push(walls(2000 + 2 * i as i64, 6000));
        }
        let n = contigs.len();
        let canon = |perm: &[usize]| {
            let c: Vec<FusionContig> = perm.iter().map(|&o| contigs[o].clone()).collect();
            let w: Vec<Walls> = perm.iter().map(|&o| ws[o]).collect();
            let mut v: Vec<(usize, usize, Vec<String>)> = calls_of(&c, &reads, &w)
                .iter()
                .map(|call| {
                    (
                        perm[call.contig_idx],
                        call.n_contigs_merged,
                        sorted_names(call),
                    )
                })
                .collect();
            v.sort();
            v
        };
        let identity: Vec<usize> = (0..n).collect();
        let want = canon(&identity);
        assert_eq!(
            want.iter().map(|(r, m, _)| (*r, *m)).collect::<Vec<_>>(),
            [(0, 2), (2, 1), (3, 2), (5, 1), (6, 2), (8, 1)]
        );
        let mut x: u64 = 0x2545_f491_4f6c_dd1d;
        for _ in 0..64 {
            let mut perm = identity.clone();
            for i in (1..n).rev() {
                x = x
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                perm.swap(i, ((x >> 33) % (i as u64 + 1)) as usize);
            }
            assert_eq!(canon(&perm), want, "{perm:?}");
        }
    }
}

#[cfg(test)]
mod indel_dedup_tests {
    use super::{dedup_molecules, spanning_molecules, SpanTarget, DEFAULT_STRADDLE_MAX_INSERT};
    use crate::fusion_report::ReadMeta;

    fn read(name: &str, umi: &str, seq: Vec<u8>) -> ReadMeta {
        ReadMeta {
            seq,
            name: name.to_string(),
            xv: None,
            rx: Some(umi.to_string()),
            mate: 1,
            chrom: "chr1".to_string(),
            pos: 0,
            mapq: 60,
            flag: 0,
            cigar: String::new(),
            mate_chrom: "*".to_string(),
            mate_pos: 0,
            tlen: 0,
            nm: None,
            sa: None,
            clip: Default::default(),
            fl: String::new(),
        }
    }

    /// The failure shape, end to end: copies of one molecule, one carrying a
    /// homopolymer deletion, must be ONE molecule after duplicate grouping.
    ///
    /// `place_detailed`'s own tests prove `ext_lo`/`ext_hi` are indel-corrected, but they say
    /// nothing about whether `spanning_molecules` USES them — the whole suite passed with the
    /// consumer reverted to `off + seq.len()`. This is the test that fails when it is.
    ///
    /// Four fragments, one with a 4 bp deletion: `dup_ratio` must read 0.75, not 0.50. The
    /// difference is a 0.60 ceiling rejecting the contig or admitting it.
    #[test]
    fn a_deleted_copy_is_not_an_independent_molecule() {
        // Junction at 76: gene A before, gene B after, with a homopolymer in the A arm.
        let contig: Vec<u8> = b"GCACTCTAGCCTGGATGACAGAGCAAGACACTGTCTCAAAAAAAAAAAAACAAAACAAAAAAAAGAGGACAGAAAACCCTTAGGGTACTAGGGACGACTGAGGAATTCCCAGCTGAAGCAGTGGCAACTCCAAAGTTGGTGCTCCCTACCACC".to_vec();
        let k = 23;
        let jx = 76;

        let clean = contig.clone();
        let mut deleted = contig[..37].to_vec();
        deleted.extend_from_slice(&contig[41..]);

        // Same molecule, same UMI — including the duplex halves swapped, as in the report.
        let reads = vec![
            read("f0", "GCC+GAA", clean.clone()),
            read("f1", "GAA+GCC", deleted),
            read("f2", "GCC+GAA", clean.clone()),
            read("f3", "GAA+GCC", clean),
        ];
        let mols = spanning_molecules(
            &contig,
            SpanTarget::at(jx),
            &reads,
            k,
            DEFAULT_STRADDLE_MAX_INSERT as i64,
        );
        assert_eq!(mols.len(), 4, "all four must span the junction");

        let fps: Vec<_> = mols.iter().map(|(_, f)| f.clone()).collect();
        let (d, t) = dedup_molecules(&fps);
        assert_eq!(
            (d, t),
            (1, 4),
            "four copies of one molecule, one with a 4 bp deletion, are ONE molecule"
        );
        let dup_ratio = 1.0 - (d as f64 / t as f64);
        assert!(
            (dup_ratio - 0.75).abs() < 1e-9,
            "dup_ratio must be 0.75, not the 0.5000 the split produced: got {dup_ratio}"
        );
    }

    /// A read-through fragment's footprint is its INSERT, not its reads: the adapter bases
    /// past the fragment end are not sample DNA and do not say where the molecule lies.
    ///
    /// Synthetic: an 80-base fragment at contig `[20, 100)`, read 110 bases from each end, so
    /// each mate carries 30 bases of adapter. Placed whole, mate 1 projects to 130 and mate 2
    /// to -10, so the molecule keys on the read length instead of on where it ends.
    #[test]
    fn a_read_through_footprint_is_the_insert() {
        let k = 23;
        let mut x = 0x9E37_79B9_u64;
        let mut rand = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"ACGT"[(x & 3) as usize]
                })
                .collect()
        };
        let contig = rand(150);
        let jx = 60;
        let insert = &contig[20..100];
        let (ad1, ad2) = (rand(30), rand(30));
        let clip = crate::fusion_insert::Clip {
            lead: 0,
            trail: 30,
            insert: 80,
        };
        let mut r1 = read("f", "", [insert, &ad1].concat());
        let rc = crate::fusions::revcomp(insert);
        let mut r2 = read("f", "", [&rc[..], &ad2].concat());
        r2.mate = 2;
        r1.clip = clip;
        r2.clip = clip;
        let reads = [r1, r2];
        let mols = spanning_molecules(
            &contig,
            SpanTarget::at(jx),
            &reads,
            k,
            DEFAULT_STRADDLE_MAX_INSERT as i64,
        );
        assert_eq!(mols.len(), 1);
        let f = &mols[0].1;
        assert_eq!(
            (f.plo, f.phi),
            (20, 100),
            "the insert's extent, not the reads'"
        );
    }
}
