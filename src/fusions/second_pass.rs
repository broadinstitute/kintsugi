//! `--second-pass`: recruit junction-crossing fragments that pass 1 cannot see.
//!
//! Pass 1 admits a fragment only when its k-mers name TWO genes. A fragment that
//! crosses the junction but reaches fewer than k bases into the partner gene has zero
//! partner k-mers — it reads as single-gene and is dropped — yet it carries the
//! junction's own genome-novel k-mers (the C track), which exist nowhere in the
//! reference and are manufactured by exactly this breakpoint. Those fragments are
//! junction evidence by construction, and the genotype tool already counts them (same
//! C-k-mer qualifying rule); this pass applies that rule to the sample's OWN assembled contigs and
//! lets the qualifying fragments count toward the support floor.
//!
//! Scope and guards:
//! - Only junction contigs contribute C k-mers, and only from novel runs that reach the
//!   junction ([`c_table`]: the run holds a base of the junction's wall interval, read on the
//!   contig as assembled; the bases either side of `junction_pos` where no interval was read), so
//!   reference-gap novelty (germline insertions elsewhere on the contig) recruits nothing.
//! - A fragment is a recruit only when it SPANS the junction by the rule every spanning count
//!   uses (`fusion_junctions::SpanTarget::covered_by`): its matched contig-space footprint
//!   ([`recruit_footprint`]) contains both ends of the wall interval. The rule is shared, its
//!   inputs are the recruit's own: the footprint of its C-carrying reads only, unclipped, placed
//!   with no read-to-contig competition, on the contig before extension. Asked of the
//!   fragment, not of a novel run: an insertion between the walls whose inner windows are genome
//!   sequence splits the junction's novelty into two runs, neither of which covers the interval,
//!   while the fragments reading across it still do (audit 6, C6-113). A fragment that carries
//!   the junction's novel k-mers but stops short of either end of the interval, or carries a
//!   variant's novelty beside the junction and nothing past it, is not credited: it does not
//!   count toward the floor, extend a contig, enter the evidence BAM or the report, or confirm a
//!   VAF split. The run logs how many there were (`n_not_spanning`).
//! - THE CREDIT GUARD (`--second-pass-min-crossing-windows`, default 5; CRIT-2): spanning is
//!   not enough. A recruit is credited only when one of its reads ALSO holds a block of at
//!   least that many consecutive windows that cross the junction ([`JunctionWalls::crossed_by`]:
//!   windows crossing either wall, covering its UNCERTAINTY REGION, where the walls' own
//!   change-point likelihoods say it may be, with a confidently placed base either side, which
//!   no read of one side alone spells). The spanning test reads the hull of the fragment's matched
//!   k-mers, so one base decides it: a wild-type read of gene B carrying a germline variant beside
//!   the junction (which gives it a qualifying block of the C table) with ONE sequencing error
//!   that turns the base before gene B into gene A's last base matches one window holding the
//!   wall, and that put its footprint across the interval. One error gives such a read at most
//!   one crossing window; a molecule carrying the junction holds one per base it reads past the
//!   far wall base. The run logs the spanning fragments the guard refused
//!   (`n_no_crossing_block`). Known limitation: a read of one side whose own sequence matches the
//!   other side's for that many bases past a wall's region, by chance, still gets through; and
//!   where the two-reference walls are not read (no regions), the point test at `junction_pos`
//!   is all there is.
//! - A fragment qualifies with a contiguous block of at least `min_block` C k-mers on
//!   one read (`--second-pass-min-block`, default 8 — deliberately above the genotype
//!   tool's floor of 5; see the flag's doc). Stray single k-mer matches recruit nothing.
//! - Fragments already counted by pass 1 are excluded by read name (`fusion_qnames`: the
//!   fragments of the candidate pairs that cleared `--min-supporting-fragments`; a fragment of a
//!   pair below that floor can be recruited) — this pass adds evidence, never re-counts it. A
//!   name is not a molecule, though: one molecule can reach the BAM as two records under two
//!   names, so a recruit that is one of the contig's own pass-1 spanning molecules by the
//!   identity molecules have everywhere is that molecule and is not credited (X-1,
//!   [`recounts`]): a tag of that molecule (equal, or one base off, half-wise:
//!   `umi_same_molecule`) on a contig-space extent (its reads' indel-corrected projected
//!   extent) that overlaps the molecule's projected extent or lies within `DUP_WINDOW` (2) bases
//!   of it; or, when either is untagged, both ends within `DUP_WINDOW`.
//! - Credited recruits are counted as MOLECULES (`fusion_junctions::recruit_molecules`): records
//!   that could be copies of one molecule by place (both ends within `DUP_WINDOW`) AND tag
//!   (`umi_same_molecule`) count once (audit 7 C7-003); distinct tags at one place are distinct
//!   molecules (fix review F1-1: the organic min(footprints, tags) collapsed them, a recruit's
//!   footprint being one read pinned by its partner overhang). The count lands in
//!   [`ContigEvidence::n_recruited`], which `independent()` adds AFTER the pass-1 minimum
//!   (*change after v0.1.26, audit 7 C7-003:* recruits were deduplicated by exact tag only, an
//!   untagged recruit counting as itself and a recount needing the exact tag, so one recruit
//!   molecule present as two records cleared the reproducibility floor) — disclosed on the contigs FASTA header, so a
//!   call that cleared the floor only through recruitment is visible. Their distinct
//!   genomic start positions (from the aligner's positions) land in
//!   [`ContigEvidence::n_recruit_starts`] — shown in the HTML report only, NEVER consumed
//!   by any verdict gate: the symmetric samestart credit
//!   was built and removed (it dissolves the one gate holding
//!   back recurrent-chimera contigs — one organic molecule plus a few sub-cap recruits
//!   of the same repeat family).
//! - THE FLOOD GUARD (`--second-pass-max-recruit-molecules`): a contig whose junction C k-mers
//!   land in repeat or low-complexity sequence recruits in bulk, out of proportion to the
//!   molecules spanning its junction, where a real junction's recruits are a small share of
//!   them. The ceiling itself is a fixed count, not a share, so a deep enough true junction can
//!   exceed it (docs/FUSION_FILTER.md, "Known limitation: the flood cap is a fixed count";
//!   audit 7 C7-011, deferred to v0.1.29). A contig with more fragments carrying its junction
//!   than the ceiling — not pass-1 molecules, counted by exact (normalised) tag, one per distinct
//!   tag, an untagged fragment as itself, with no place-based merging — has its recruits discarded
//!   entirely — no floor credit, no start credit, no extension, nothing merged into the
//!   evidence BAM — and discloses the discard as `n_recruit_raw` (that count) beside
//!   `n_recruited=0`. Floods are overwhelmingly gene-anchored
//!   (their reads carry the gene's k-mers beside the C block, exactly as a genuine
//!   recruit does), so a composition rule cannot stop them; a frequency ceiling can.
//!   The ceiling counts the fragments that carry the junction by the credit guard's own test:
//!   a block of at least `--second-pass-min-crossing-windows` junction-crossing windows on one
//!   read, spanning or not: ONE threshold for the cap and the credit, so every credited recruit
//!   is counted. A germline variant's novelty beside the junction is carried by every wild-type
//!   read of its gene; counting those let a variant in a deeply covered gene discard a real
//!   junction's recruits (FIXSPAN-1, NEW-1), and counting every spanning fragment let a
//!   variant's carriers that span through a base both genes spell trip it, and be credited
//!   below it (REV-2, VREV-N1).
//! - THE REPRODUCIBILITY FLOOR (`--second-pass-min-recruit-molecules`, default 2): a recruit is
//!   one-sided evidence, and a single one-sided molecule must not be a call's deciding
//!   fragment. The false rescue this guards is the smallest one, a contig lifted over
//!   the support floor by a single recruit; a genuine rescue is reproduced by more.
//!   Below the floor the recruits are disclosed (`n_recruit_raw`) and otherwise discarded
//!   as a flood is: not drawn, not merged into the evidence BAM, not extending the contig.
//! - ONLY CREDITED RECRUITS ACT (C6-004). The recount, cap and floor decisions are taken
//!   before anything uses a recruit, and a recruit they do not credit does nothing at all:
//!   an uncredited read that extended a contig could change what is judged (its arm runs,
//!   its walls, which contig represents a junction, its anatomy) on evidence the verdict
//!   itself refused.
//!
//! Credited recruits also EXTEND contigs ([`extend_contigs`]): a recruit read that exact-overlaps
//! a contig end by `MIN_EXTEND_OVERLAP` bases carries the junction molecule past the
//! point where pass-1 evidence ran out. The consensus of the agreeing extensions is
//! grafted on (position-by-position; growth stops at the first disagreement), so reads
//! that genuinely continue the contig stop rendering as soft-clipped against an
//! artifact of evidence depth.
//!
//! When `--reads-output` is set, credited recruited records are merged into the evidence BAM
//! (rewritten in coordinate order, re-indexed) carrying `FX` (the pair) plus
//! `XC:Z:A+C|B+C|A+B+C|C-only` — the composition tag that says which of the pair's genes the
//! fragment carried beside the junction, if any.

use std::collections::HashMap;

use anyhow::{Context, Result};
use rust_htslib::bam::{self, Read};

use crate::fusion_index::FusionIndex;
use crate::kmer::kmer_iter;
use crate::reference_kmers::{novel_runs, ReferenceKmers};

use super::reads::{aux_int, read_sa_tag, strip_evidence_tags, umi_tag};

/// One recruited fragment on one contig.
pub(crate) struct Recruit {
    pub(crate) qname: Vec<u8>,
    /// `A+C` / `B+C` / `A+B+C` / `C-only` — which of the PAIR's genes the fragment
    /// carries full k-mers of, beside the junction's C block. (`A+B+C` appears for a
    /// fragment pass 1 did not count for this pair, e.g. one whose pair was below
    /// `--min-supporting-fragments`; there is no MAPQ gate.)
    pub(crate) comp: &'static str,
    /// Longest contiguous C-k-mer block on a single read.
    pub(crate) block: usize,
    /// Longest run of consecutive junction-crossing windows ([`JunctionWalls::crossed_by`]:
    /// windows crossing either wall's uncertainty region) on a single read: the credit guard's
    /// and the flood cap's one measure (CRIT-2). The fragment
    /// carries the junction when it reaches `--second-pass-min-crossing-windows`
    /// ([`carries_junction`]).
    pub(crate) crossing: usize,
}

#[derive(Default)]
pub(crate) struct SecondPass {
    /// (pair_key, contig ordinal) -> the CREDITED recruited fragments, the only ones anything
    /// downstream reads (extension, evidence BAM, report rows). Recounts of a pass-1 molecule
    /// are absent, and so is every recruit of a contig over the flood cap or under the floor.
    pub(crate) recruits: HashMap<((u32, u32), usize), Vec<Recruit>>,
    /// (pair_key, contig ordinal) -> credited recruits counted as molecules by place and tag
    /// (`fusion_junctions::recruit_molecules`, C7-003, F1-1): what the floor sees.
    /// 0 for a flood-capped contig, and 0 for one below the reproducibility floor.
    pub(crate) n_recruited: HashMap<((u32, u32), usize), usize>,
    /// (pair_key, contig ordinal) -> UMI-deduplicated count, BEFORE the flood cap, of the fragments
    /// with a qualifying block of the contig's C k-mers that are not pass-1 molecules and carry
    /// the junction ([`carries_junction`]: a block of `--second-pass-min-crossing-windows`
    /// junction-crossing windows on one read), spanning or not: the count the cap reads, and the
    /// disclosure that distinguishes "recruited nothing" from "recruited a flood". `n_recruited`
    /// counts only the credited ones (spanning, and carrying the junction), after the cap and
    /// floor, so it never exceeds this count on a contig under the cap.
    pub(crate) n_recruit_raw: HashMap<((u32, u32), usize), usize>,
    /// (pair_key, contig ordinal) -> distinct genomic start positions among the recruited
    /// fragments (min mapped position per fragment; unmapped fragments contribute none).
    /// 0 for a flood-capped contig, and 0 for one below the reproducibility floor. Disclosure
    /// only — never consumed by a verdict gate.
    pub(crate) n_recruit_starts: HashMap<((u32, u32), usize), usize>,
    /// Recruits not credited because they are a molecule pass 1 already counted on the same
    /// contig ([`recounts`]: X-1 with the organic identity, C7-003), over every contig.
    pub(crate) n_recounts: usize,
    /// (fragment, contig) matches not credited because the fragment's matched footprint does not
    /// cover the contig's wall interval (C6-113): it carries the contig's novel k-mers without
    /// spanning the junction. Never credited; counted toward the flood cap (`n_recruit_raw`) only
    /// when it carries the junction ([`carries_junction`]). Over every contig; logged.
    pub(crate) n_not_spanning: usize,
    /// (fragment, contig) matches that span the junction but are not credited because no read of
    /// the fragment holds a block of `--second-pass-min-crossing-windows` junction-crossing
    /// windows (the credit guard, CRIT-2): a footprint pulled across the wall interval by one
    /// base, a sequencing error or one the partner gene shares by chance. Neither credited nor
    /// counted toward the flood cap. Recounts excluded. Over every contig; logged.
    pub(crate) n_no_crossing_block: usize,
    /// qname -> read sequences of the recruited fragments' C-carrying reads, for contig extension:
    /// as sequenced, read-through clipped to the insert (X-7, `recruit_clips`).
    pub(crate) read_seqs: HashMap<Vec<u8>, Vec<Vec<u8>>>,
    /// qname -> (FX label, XC composition) for the evidence-BAM merge.
    pub(crate) evidence_tags: HashMap<Vec<u8>, (String, &'static str)>,
    /// Source-order records of recruited fragments, for the evidence-BAM merge.
    pub(crate) records: Vec<bam::Record>,
    /// Recruited reads as report metadata, per pair — so the HTML report can DRAW them
    /// in the pileup (tinted; see the template) instead of silently changing a count.
    pub(crate) report_reads: HashMap<(u32, u32), Vec<crate::fusion_report::ReadMeta>>,
    /// Recruited fragment names per pair, for the report's row tint.
    pub(crate) recruited_names: HashMap<(u32, u32), std::collections::HashSet<String>>,
    /// Per pair, the names of every recruit that SPANS the junction (its matched footprint covers
    /// the wall interval, C6-113) and carries it ([`carries_junction`]) on a contig that is not a flood, credited or not (recounts and
    /// sub-floor recruits included): reads this pass showed cross the junction. Read ONLY by the
    /// junction-VAF confirmation tier (`vaf::junction_evidence`), which asks a sequence question
    /// about one read, not a credit question, so it does not follow C6-004's narrowing of
    /// `recruits` to credited recruits. A fragment that carries the junction's novel k-mers
    /// without spanning is not in it (since C6-113; before, every recruit was), nor, since the
    /// credit guard (CRIT-2), one that spans without a block of
    /// `--second-pass-min-crossing-windows` junction-crossing windows on one read: the same
    /// sequence test credit applies ([`credited`]).
    pub(crate) vaf_confirmed: HashMap<(u32, u32), std::collections::HashSet<String>>,
}

/// The longest run of consecutive read positions on any one read end (`mate` -> positions): a
/// block never chains across mates.
fn longest_block(per_read: &HashMap<u8, Vec<usize>>) -> usize {
    let mut best = 0usize;
    for positions in per_read.values() {
        let mut ps = positions.clone();
        ps.sort_unstable();
        ps.dedup();
        let mut run = 0usize;
        let mut prev: Option<usize> = None;
        for &p in &ps {
            run = match prev {
                Some(q) if p == q + 1 => run + 1,
                _ => 1,
            };
            prev = Some(p);
            best = best.max(run);
        }
    }
    best
}

/// The C table: canonical junction-straddling novel k-mer -> the contigs it belongs to. Canonical
/// hashes, so read strand is free. Built once; typically a few hundred k-mers per PASS-bearing
/// sample.
///
/// **Which runs.** Novelty elsewhere on the contig is reference gap and recruits nothing, so a
/// novel run enters the table only when its bases `[offset, offset + len)` hold at least one base
/// of the junction's `fusion_junctions::SpanTarget`: the wall interval read on the contig as
/// assembled (`geometry`), or, where no interval was read, the bases either side of
/// `junction_pos` (audit 6, C6-113). Read against the walls, an index gap or a germline variant
/// that moves `junction_pos` into gene B does not move which runs enter.
///
/// **Not a spanning test.** A run is not asked to cover the interval: with N bases inserted
/// between the walls the interval is N + 2 bases wide, and when the insert is genome sequence its
/// inner windows are in the reference filter, so the junction's novelty is two runs (gene A into
/// the insert, the insert into gene B), neither of which covers it once N >= k - 2. Asking that
/// of the run recruited nothing at such a junction. The spanning rule is a molecule's, and
/// [`run`] asks it of each recruit's own matched footprint: a fragment ending inside a
/// microhomology, or reading only one side of an insert, holds a table k-mer and still is not
/// credited.
///
/// **Which windows cross.** Each entry also says whether its window crosses the junction
/// ([`JunctionWalls::crossed_by`]), the question the credit guard and the flood cap both ask
/// ([`carries_junction`]): the runs admitted here can hold a germline variant's novelty beside
/// the junction, which every wild-type read of that gene carries, and only fragments carrying
/// the junction itself are credited or counted.
pub(super) fn c_table(
    assembled: &HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    k: usize,
    ref_kmers: &ReferenceKmers,
    geometry: &super::contig_geometry::Geometry,
) -> HashMap<u64, Vec<CEntry>, crate::fusion_index::KmerBuild> {
    // Keyed by canonical k-mer and only ever looked up (`get`), never iterated, so the hasher
    // cannot change an output; the k-mer hasher is far cheaper than SipHash per lookup.
    let mut ctable: HashMap<u64, Vec<CEntry>, crate::fusion_index::KmerBuild> = HashMap::default();
    for (&pk, contigs) in assembled {
        for (ci, contig) in contigs.iter().enumerate() {
            let Some(jx) = contig.junction_pos else {
                continue;
            };
            let g = geometry.contig(pk, ci);
            let target = crate::fusion_junctions::SpanTarget::of(jx, g.junction_interval);
            let walls = JunctionWalls::of(jx, g.wall_regions);
            for run in novel_runs(&contig.seq, k, ref_kmers) {
                let (lo, hi) = (run.offset as i64, (run.offset + run.seq.len()) as i64);
                if !target.overlapped_by(lo, hi) {
                    continue;
                }
                for (kmer, i) in kmer_iter(run.seq.as_bytes(), k) {
                    ctable.entry(kmer).or_default().push(CEntry {
                        contig: (pk, ci),
                        crosses: walls.crossed_by((run.offset + i) as i64, k),
                    });
                }
            }
        }
    }
    ctable
}

/// One contig a C-table k-mer belongs to ([`c_table`]), and whether the window crosses that
/// contig's junction ([`JunctionWalls::crossed_by`]): a block of these on one read is what the
/// credit guard requires and the flood cap counts ([`carries_junction`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct CEntry {
    pub(super) contig: ((u32, u32), usize),
    pub(super) crosses: bool,
}

/// What a window must cover to CROSS a junction contig's junction (CRIT-2): each wall's
/// uncertainty region with one confidently placed base either side (`Regions`), or, where no
/// region was read (the two-reference walls were not: `ContigGeometry::wall_regions` is `None`),
/// the point test's two bases either side of `junction_pos` (`Point`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum JunctionWalls {
    /// `a`: the bases from gene A's earliest candidate last base through the first base past its
    /// latest candidate; `b`: from the last base before gene B's earliest candidate first base
    /// through its latest candidate first base. Inclusive contig offsets.
    Regions { a: (i64, i64), b: (i64, i64) },
    /// `[junction_pos - 1, junction_pos]`.
    Point(i64, i64),
}

impl JunctionWalls {
    pub(super) fn of(junction_pos: usize, regions: Option<super::kmer_wall::WallRegions>) -> Self {
        match regions {
            Some(r) => JunctionWalls::Regions {
                a: (r.a_last.0 as i64, r.a_last.1 as i64 + 1),
                b: (r.b_first.0 as i64 - 1, r.b_first.1 as i64),
            },
            None => JunctionWalls::Point(junction_pos as i64 - 1, junction_pos as i64),
        }
    }

    /// Whether the k-base window starting at contig offset `start` CROSSES the junction: it
    /// crosses EITHER wall, covering that wall's whole uncertainty region plus one confidently
    /// placed base on each side, a base of the gene before the region and the first base past it
    /// that the gene confidently does not spell. THE CREDIT GUARD'S AND THE FLOOD CAP'S RULE
    /// (CRIT-2; FIXSPAN-1, NEW-1, REV-2, VREV-N1).
    ///
    /// **The region.** Each wall's region is where the wall may be: every candidate position the
    /// walks' own change-point model supports within a factor of 100 of the best
    /// (`kmer_wall::SUPPORT_LN100`, `kmer_wall::WallRegions`, read with the walls). A clean wall's
    /// region is its gene's last few bases (a run of matches moves the change point at a cost of
    /// one match each); exact microhomology's is the shared bases; a short stretch next to a
    /// germline variant cluster, which is as well explained by "the gene with variants" as by
    /// "inserted bases", is the whole stretch; next to a germline insertion a few bases from the
    /// junction, it holds both "the gene with the insertion" and "the gene from past it" (the
    /// indel readings, `kmer_wall` module doc, step 5). A window covering it holds a base the gene's
    /// reference certainly spells and one it certainly does not, whichever of the candidate
    /// positions the wall really sits at, so no read of one gene's locus spells it (but by
    /// chance: below). The credit no longer depends on where inside an uncertain stretch the
    /// wall walk happened to stop.
    ///
    /// **Why the region, not the walls.** A germline variant cluster a few bases into gene B
    /// leaves gene B's wall walk two readings nearly equally likely: B with the variants from its
    /// first base, or B from past the cluster with the bases before it inserted. The walk takes
    /// the latter, and a window holding just the two bases of that wall was spelled by every
    /// wild-type read of gene B carrying the cluster (REV-2, VREV-N1). A window covering the
    /// whole interval between the walls (the rule before) closed that, and with it every recruit
    /// across an insert too wide for a window, however confidently both walls were placed. Each
    /// wall's region is narrow across an insert whose walls are confident, so a recruit reading
    /// across either wall carries the junction at any insert length (C6-113).
    ///
    /// A fragment is credited, and counts toward the cap, on a BLOCK of these windows on one read
    /// ([`carries_junction`]), never on one:
    /// - one sequencing error at the base before a gene's wall makes a wild-type read of that
    ///   gene spell one window covering the partner's last base and its own region;
    /// - a gene's flank (or an insert's source locus) can share bases with the sequence across a
    ///   wall by chance: a read of it spells one crossing window per such base (`h` of them, one
    ///   chance in 4^h per site). That is the residual (docs/FUSION_FILTER.md).
    ///
    /// A molecule carrying the junction reads one more crossing window per base it reads past the
    /// region of the wall it crosses.
    pub(super) fn crossed_by(&self, start: i64, k: usize) -> bool {
        // The window's last base is `start + k - 1`; covering `[lo, hi]` is `start <= lo` and
        // `start + k > hi`.
        let covers = |(lo, hi): (i64, i64)| start <= lo && start + k as i64 > hi;
        match *self {
            JunctionWalls::Regions { a, b } => covers(a) || covers(b),
            JunctionWalls::Point(lo, hi) => covers((lo, hi)),
        }
    }
}

/// Whether a candidate CARRIES the junction: a read of it holds at least `min_crossing`
/// consecutive junction-crossing windows (`crossing`, [`JunctionWalls::crossed_by`];
/// `--second-pass-min-crossing-windows`). ONE test for both of its uses: the flood cap counts
/// the candidates that carry the junction, and only one that carries it (and spans it) is
/// credited ([`credited`]), so every credited recruit is counted by the cap.
pub(super) fn carries_junction(crossing: usize, min_crossing: usize) -> bool {
    crossing >= min_crossing
}

/// Whether a candidate that is not a pass-1 molecule is credited on a contig the cap and the
/// floor credit: it SPANS the junction (C6-113, its matched footprint holds both ends of the wall
/// interval) AND carries it ([`carries_junction`], the credit guard, CRIT-2). Spanning alone is
/// decided by the hull of the fragment's matched windows, so one base at the wall decides it.
pub(super) fn credited(spans: bool, crossing: usize, min_crossing: usize) -> bool {
    spans && carries_junction(crossing, min_crossing)
}

/// Scan the BAM once against the junction-straddling C k-mers of every junction contig.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run<HS: std::hash::BuildHasher + Sync>(
    bam_path: &std::path::Path,
    reference: Option<&std::path::Path>,
    index: &FusionIndex<HS>,
    k: usize,
    assembled: &HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    fusion_qnames: &HashMap<Vec<u8>, String>,
    fusion_label: &HashMap<(u32, u32), String>,
    ref_kmers: &ReferenceKmers,
    min_block: usize,
    // `--second-pass-min-crossing-windows`: the block of junction-crossing windows a candidate
    // must hold on one read to be credited, and to count toward the flood cap (CRIT-2).
    min_crossing: usize,
    max_recruits: usize,
    min_recruits: usize,
    want_records: bool,
    // Pass 1's reads per pair (clipped), for the pass-1 molecules a recruit is checked against.
    report_reads: &HashMap<(u32, u32), Vec<crate::fusion_report::ReadMeta>>,
    // Pass 1's UMI census: whether a read-name tag is the sample barcode.
    umi: &super::molecules::UmiCensus,
    // The junction contigs' facts read on `assembled` as it is here, before extension: the wall
    // intervals the C table's runs (`c_table`), each recruit's footprint and the pass-1 molecules
    // (`pass1_molecules`) are measured against.
    geometry: &super::contig_geometry::Geometry,
    // `--junction-straddle-max-insert`, for the pass-1 molecules: the same spanning rule the
    // verdict counted them by.
    straddle_max_insert: i64,
    // The run's read policy: which records are calling reads (`read_policy::ReadPolicy`).
    policy: crate::read_policy::ReadPolicy,
) -> Result<SecondPass> {
    let ctable = c_table(assembled, k, ref_kmers, geometry);
    if ctable.is_empty() {
        return Ok(SecondPass::default());
    }

    // One streaming pass. Per fragment: C-hit read positions per contig (per read end,
    // so a block never chains across mates), plus which pair genes the fragment carries
    // full k-mers of.
    struct FragHits {
        // (pk, ci) -> per-read-end sorted C positions.
        c_hits: HashMap<((u32, u32), usize), HashMap<u8, Vec<usize>>>,
        // The same, junction-crossing windows only (`CEntry::crosses`).
        x_hits: HashMap<((u32, u32), usize), HashMap<u8, Vec<usize>>>,
        genes: std::collections::HashSet<u32>,
    }
    let mut frags: HashMap<Vec<u8>, FragHits> = HashMap::new();
    let mut kept_records: Vec<bam::Record> = Vec::new();

    let mut reader = bam::Reader::from_path(bam_path)
        .with_context(|| format!("second pass: failed to open {}", bam_path.display()))?;
    let tnames: Vec<String> = {
        let hdr = reader.header();
        (0..hdr.target_count())
            .map(|i| String::from_utf8_lossy(hdr.tid2name(i)).into_owned())
            .collect()
    };
    if let Some(fa) = reference {
        reader
            .set_reference(fa)
            .context("second pass: set_reference failed")?;
    }
    crate::reads_input::add_serial_decode_threads(&mut reader, bam_path)?;
    let mut record = bam::Record::new();
    while let Some(r) = reader.read(&mut record) {
        r.context("second pass: error reading BAM record")?;
        let flags = record.flags();
        if !policy.is_calling_read(flags) {
            continue; // secondary, supplementary, QC-fail, duplicates unless kept: copies
        }
        if fusion_qnames.contains_key(record.qname()) {
            continue; // already counted by pass 1 — recruitment adds, never re-counts
        }
        let seq = record.seq().as_bytes();
        if seq.len() < k {
            continue;
        }
        let mut touched = false;
        let mate: u8 = if record.is_first_in_template() {
            1
        } else if record.is_last_in_template() {
            2
        } else {
            0
        };
        for (kmer, pos) in kmer_iter(&seq, k) {
            if let Some(owners) = ctable.get(&kmer) {
                let f = frags
                    .entry(record.qname().to_vec())
                    .or_insert_with(|| FragHits {
                        c_hits: HashMap::new(),
                        x_hits: HashMap::new(),
                        genes: std::collections::HashSet::new(),
                    });
                for e in owners {
                    f.c_hits
                        .entry(e.contig)
                        .or_default()
                        .entry(mate)
                        .or_default()
                        .push(pos);
                    if e.crosses {
                        f.x_hits
                            .entry(e.contig)
                            .or_default()
                            .entry(mate)
                            .or_default()
                            .push(pos);
                    }
                }
                touched = true;
            }
        }
        // Kept when the read itself touched the C table, and only then. Keeping a mate
        // because its fragment had already touched it made the kept set depend on record
        // ORDER (a mate before its fragment's first C read was dropped, one after it kept):
        // coordinate- and name-sorted copies of one BAM recruited different reads, and so
        // extended different contigs. Composition, tags and extension read the C reads.
        if touched {
            kept_records.push(record.clone());
        }
    }

    // Gene composition from the kept records: which of the pair's genes the fragment's
    // C-carrying reads also carry full k-mers of, beside the C block. (A composition TAG;
    // the qualifying decision never depends on it.)
    let mut genes_of: HashMap<Vec<u8>, std::collections::HashSet<u32>> = HashMap::new();
    for rec in &kept_records {
        if !frags.contains_key(rec.qname()) {
            continue;
        }
        let e = genes_of.entry(rec.qname().to_vec()).or_default();
        for (kmer, _) in kmer_iter(&rec.seq().as_bytes(), k) {
            if let Some(&g) = index.kmer_to_gene.get(&kmer) {
                e.insert(g);
            }
        }
    }

    let mut out = SecondPass::default();
    for (qname, f) in &frags {
        for (&(pk, ci), per_read) in &f.c_hits {
            let best = longest_block(per_read);
            if best < min_block {
                continue;
            }
            let genes = genes_of.get(qname).unwrap_or(&f.genes);
            let has_a = genes.contains(&pk.0);
            let has_b = genes.contains(&pk.1);
            let comp = match (has_a, has_b) {
                (true, true) => "A+B+C",
                (true, false) => "A+C",
                (false, true) => "B+C",
                (false, false) => "C-only",
            };
            out.recruits.entry((pk, ci)).or_default().push(Recruit {
                qname: qname.clone(),
                comp,
                block: best,
                crossing: f.x_hits.get(&(pk, ci)).map_or(0, longest_block),
            });
        }
    }

    // Fragment start positions, for the recruits' distinct-start count (`n_recruit_starts`):
    // the minimum mapped position over the fragment's primary records. Shown in the HTML
    // report only; it never feeds the `samestart` gate, which counts organic starts alone
    // (`filters::ContigMetrics::n_starts`). Same idea as the organic n_starts — copies of one
    // molecule share a start, independent molecules tile — measured in genome space.
    let mut frag_start: HashMap<&[u8], (u32, i64)> = HashMap::new();
    for rec in &kept_records {
        if rec.tid() < 0 {
            continue;
        }
        let s = (rec.tid() as u32, rec.pos());
        frag_start
            .entry(rec.qname())
            .and_modify(|e| *e = (*e).min(s))
            .or_insert(s);
    }

    // UMI dedup per contig (distinct tags count once, untagged fragments as themselves),
    // then THE FLOOD CAP: a contig with more deduplicated fragments that carry the junction (a
    // read holding the crossing block, `carries_junction`; spanning or not; pass-1 molecules
    // excluded) than the ceiling is matching repeats, not a junction, and loses its recruits
    // entirely.
    // Everything downstream of this point — evidence tags, report rows, extension, the
    // BAM merge — is built from the survivors only, so a flood contributes nothing but
    // its n_recruit_raw disclosure.
    // Each fragment's molecule tag, by the rule every other molecule counter uses
    // (`molecules::record_umi`: RX, else a sequenced UMI in the name, normalised), with the
    // same barcode guard as pass 1: a name "UMI" that is one value across every record is a
    // sample barcode, and is ignored.
    let frag_umi = fragment_umis(&kept_records, umi);
    let mut keys: Vec<((u32, u32), usize)> = out.recruits.keys().copied().collect();
    keys.sort_unstable();
    // X-1: a recruit that IS a molecule pass 1 already counted on this contig adds nothing. Pass 1
    // excludes a recruit by read NAME, but one molecule can reach the BAM as two records under
    // two names (a consensus caller keys its families on aligned position, and a chimeric
    // molecule has none that is stable), so its second record arrived here as "new" evidence and
    // `independent()` counted it twice. Identity is the tag AND the place: the same normalised
    // UMI, on contig-space footprints that overlap (`recounts`) — measured by k-mer placement on
    // the contig, never by where the aligner put either record.
    let pass1 = pass1_molecules(
        assembled,
        report_reads,
        &keys,
        k,
        geometry,
        straddle_max_insert,
    );
    let mut recruit_seqs: HashMap<&[u8], Vec<Vec<u8>>> = HashMap::new();
    for rec in &kept_records {
        recruit_seqs
            .entry(rec.qname())
            .or_default()
            .push(crate::read_policy::as_sequenced(
                &rec.seq().as_bytes(),
                rec.flags(),
            ));
    }
    let mut n_recounts = 0usize;
    let mut n_not_spanning = 0usize;
    let mut n_no_crossing_block = 0usize;
    // C6-004, THE RULE: only a CREDITED recruit acts as evidence for a call. The recount, flood-cap
    // and floor decisions are all taken HERE, per contig, before anything reads `out.recruits`,
    // and `out.recruits` keeps exactly the recruits they credit: a recount of a pass-1 molecule,
    // and every recruit of a contig over the cap or under the floor, leaves it. What reads it
    // afterwards -- the evidence tags (the evidence-BAM merge), the extension sequences
    // (`extend_contigs`) and the report rows (also the reads anatomy checks junction linking
    // against) -- therefore sees credited recruits only. An uncredited recruit is one-sided
    // evidence the caller itself refused to count; letting it extend a contig let one
    // unreplicated read change what is judged (arm runs, walls, which contig represents a
    // junction, the anatomy) and present a pass-1 molecule as a recruit. The counts stay
    // disclosed: n_recruit_raw (what the cap saw) and n_recounts. The one reader not narrowed to
    // credited recruits is the junction-VAF confirmation tier (`vaf_confirmed`): whether a read
    // crosses the junction is a fact about its sequence, not a credit decision, so it takes every
    // recruit of a contig under the cap that passes the credit's sequence test (spanning and the
    // crossing block, CRIT-2), recounts and sub-floor recruits included.
    for key in keys {
        let list = out.recruits.remove(&key).unwrap_or_default();
        let contig = assembled.get(&key.0).and_then(|v| v.get(key.1));
        let kpos = contig.map(|c| crate::fusion_report::contig_kmer_pos(&c.seq, k));
        let target = contig.and_then(|c| c.junction_pos).map(|jx| {
            crate::fusion_junctions::SpanTarget::of(
                jx,
                geometry.contig(key.0, key.1).junction_interval,
            )
        });
        // C6-113, THE SPANNING RULE, asked of each fragment: its matched footprint on the contig
        // contains both ends of the wall interval, as a pass-1 molecule's must. The C table
        // admits every novel run reaching the interval, so a table hit alone does not show that a
        // fragment crosses the junction.
        //
        // CRIT-2, THE CREDIT GUARD: spanning is decided by the hull of the fragment's matched
        // windows, so one base at the wall decides it. A wild-type read of one gene whose block
        // lies in a germline variant's novelty beside the junction, with one sequencing error (or
        // one base shared by chance) that makes the base before its gene's wall the partner's,
        // matches the one window starting there and spans. A fragment is credited (and so counts
        // toward the floor, extends the contig, is merged and drawn) only when it spans AND a read
        // of it holds a block of `min_crossing` junction-crossing windows (`credited`): one error
        // gives a wild-type read one such window.
        //
        // THE FLOOD CAP'S COUNT, the same test (FIXSPAN-1, NEW-1, REV-2, VREV-N1): a fragment
        // with a qualifying block counts toward the cap when it carries the junction
        // (`carries_junction`, the block of crossing windows the credit requires), spanning or
        // not. ONE threshold, so every credited fragment is counted and the cap bounds exactly
        // what could be credited. A fragment whose block lies only in novelty BESIDE the junction
        // (a germline variant's, merged with the junction's run or a run of its own reaching the
        // interval; a variant inside a templated insert) is a wild-type read of one locus: it
        // neither counts nor is credited. Counting it let a variant carried by more than the
        // ceiling's worth of wild-type molecules discard a real junction's recruits; counting
        // every spanning fragment as well let such carriers count when they span through a base
        // both genes spell (and be credited under the cap). A contig whose junction windows
        // themselves are common in the sample is still a flood.
        let mols = pass1.get(&key).map(Vec::as_slice).unwrap_or(&[]);
        // The credited recruits that are not pass-1 molecules; they stay only if the contig is
        // credited. `hit_*` count the fragments with a block that are not pass-1 molecules and
        // carry the junction (the cap's count); `span_fps` are the credited ones, a subset, as
        // molecules (the floor's and the credit's count, by the organic rule: C7-003).
        let mut fresh: Vec<Recruit> = Vec::with_capacity(list.len());
        let mut names: Vec<String> = Vec::new();
        let mut hit_tags = std::collections::HashSet::new();
        let mut hit_untagged = 0usize;
        let mut span_fps: Vec<crate::fusion_junctions::MoleculeFootprint> = Vec::new();
        let mut starts = std::collections::HashSet::new();
        for r in list {
            let fp = kpos.as_ref().and_then(|kp| {
                recruit_seqs
                    .get(r.qname.as_slice())
                    .and_then(|rs| recruit_footprint(rs, kp, k))
            });
            let spans = matches!(
                (fp, target),
                (Some(f), Some(t)) if t.covered_by(f.matched.0, f.matched.1)
            );
            let carries = carries_junction(r.crossing, min_crossing);
            let credit = credited(spans, r.crossing, min_crossing);
            // The VAF confirmation tier's set: reads shown to carry the junction, by the credit's
            // own sequence test (spanning and the crossing block), recounts and sub-floor recruits
            // included.
            if credit {
                names.push(String::from_utf8_lossy(&r.qname).into_owned());
            }
            let tag = frag_umi.get(r.qname.as_slice());
            if let Some(fp) = fp {
                if recounts(tag.map_or("", String::as_str), fp.extent, mols) {
                    // A pass-1 molecule under another name: counted, and dropped.
                    n_recounts += 1;
                    continue;
                }
            }
            // NORMALISED, like every other molecule counter: the two strands of one
            // duplex molecule carry the UMI halves in opposite qname order, and raw
            // comparison counted one physical molecule as two recruits — the exact
            // single-molecule margin the min-recruits floor exists to exclude.
            if carries {
                match tag {
                    Some(u) => {
                        hit_tags.insert(u.clone());
                    }
                    None => hit_untagged += 1,
                }
            }
            if !spans {
                n_not_spanning += 1;
                continue;
            }
            if !credit {
                n_no_crossing_block += 1;
                continue;
            }
            // A credited recruit spans, so it placed: its footprint is known.
            if let Some(f) = fp {
                span_fps.push(crate::fusion_junctions::MoleculeFootprint {
                    lo: f.matched.0,
                    hi: f.matched.1,
                    plo: f.extent.0,
                    phi: f.extent.1,
                    umi: tag.cloned().unwrap_or_default(),
                });
            }
            if let Some(&s) = frag_start.get(r.qname.as_slice()) {
                starts.insert(s);
            }
            fresh.push(r);
        }
        // What the cap sees: fragments with a block that are NOT pass-1 molecules and carry the
        // junction (a block of junction-crossing windows), spanning or not, deduplicated among
        // themselves by tag (untagged ones count as themselves). What the floor and the credit
        // see: the credited ones, every one of which the cap counted, counted as MOLECULES by
        // place and tag (`fusion_junctions::recruit_molecules`): copies of one molecule (tagged
        // records at one place joined by tags at most one base apart, chains included; an
        // untagged record at a tagged one's place; untagged records at one place) count once
        // (audit 7 C7-003: before, two copies cleared the reproducibility floor), distinct tags at
        // one place are distinct molecules (fix review F1-1: the organic min(footprints, tags)
        // let a recruit's single-read footprint overrule its tag), and the order of this list,
        // which follows a hash map, cannot change the count (audit 8 G3-1). Never more than the
        // cap's count, by construction: one exact tag is one molecule wherever it sits, as the cap
        // counts it, and the credited recruits are among the cap's (audit 8 G3-6: one tag at two
        // places counted twice, and only a clamp on the totals kept the sum within the cap's).
        let n_hits = hit_tags.len() + hit_untagged;
        let n = crate::fusion_junctions::recruit_molecules(&span_fps);
        debug_assert!(
            n <= n_hits,
            "every credited recruit is counted by the flood cap (contig {key:?}: {n} > {n_hits})"
        );
        out.n_recruit_raw.insert(key, n_hits);
        let flood = max_recruits > 0 && n_hits > max_recruits;
        if !flood {
            out.vaf_confirmed.entry(key.0).or_default().extend(names);
        }
        if flood {
            // Flood: garbage evidence, discarded entirely — no credit, no report
            // rows, no extension, nothing merged into the evidence BAM.
            out.n_recruited.insert(key, 0);
            out.n_recruit_starts.insert(key, 0);
        } else if min_recruits > 1 && n < min_recruits {
            // Below the reproducibility floor: real but insufficient evidence. A
            // recruit is one-sided (one gene + the junction), and a single one-sided
            // molecule must not be a call's deciding fragment — measured: every
            // post-cap false positive was 2 organic molecules + exactly 1 recruit.
            // Uncredited, so discarded like a flood (the rule above): no report rows, no
            // extension, nothing merged into the evidence BAM; disclosed as n_recruit_raw
            // beside n_recruited=0.
            out.n_recruited.insert(key, 0);
            out.n_recruit_starts.insert(key, 0);
        } else {
            out.n_recruited.insert(key, n);
            out.n_recruit_starts.insert(key, starts.len());
            if !fresh.is_empty() {
                out.recruits.insert(key, fresh);
            }
        }
    }

    out.n_recounts = n_recounts;
    out.n_not_spanning = n_not_spanning;
    out.n_no_crossing_block = n_no_crossing_block;

    // Evidence-BAM tags and extension sequences, from the credited recruits only.
    // Keys sorted first: a fragment recruited by contigs of TWO pairs gets whichever
    // label or_insert saw first, and HashMap order made that per-process random — a
    // nondeterministic FX/XC tag against the byte-identical output guarantee.
    let mut tag_keys: Vec<_> = out.recruits.keys().copied().collect();
    tag_keys.sort_unstable();
    for key in tag_keys {
        for r in &out.recruits[&key] {
            if let Some(label) = fusion_label.get(&key.0) {
                out.evidence_tags
                    .entry(r.qname.clone())
                    .or_insert_with(|| (label.clone(), r.comp));
            }
        }
    }
    // X-7: extension reads the INSERT, as every pass-1 measurement does, not the whole read. A
    // recruit whose fragment is shorter than its reads reads through into adapter; grafted onto
    // a contig end, the adapter reached the FASTA, KS_CONTIG and the novel k-mers.
    let credited: Vec<&bam::Record> = kept_records
        .iter()
        .filter(|r| out.evidence_tags.contains_key(r.qname()))
        .collect();
    out.read_seqs = extension_seqs(&credited);

    // Report metadata for every credited recruited fragment, per PAIR: the pileup draws these
    // rows (tinted) so a rescued call shows its recruited evidence instead of merely
    // counting it. Built from the kept records; `fl` uses the pair's own genes so the
    // layout track means the same thing it does on pass-1 rows.
    let mut pks_of: HashMap<&[u8], std::collections::HashSet<(u32, u32)>> = HashMap::new();
    for ((pk, _), list) in &out.recruits {
        for r in list {
            pks_of.entry(&r.qname).or_default().insert(*pk);
        }
    }
    for (pk, meta) in recruit_report_rows(&kept_records, &pks_of, &tnames, k, &index.kmer_to_gene) {
        out.recruited_names
            .entry(pk)
            .or_default()
            .insert(meta.name.clone());
        out.report_reads.entry(pk).or_default().push(meta);
    }

    if want_records {
        out.records = kept_records
            .into_iter()
            .filter(|r| out.evidence_tags.contains_key(r.qname()))
            .collect();
    }
    Ok(out)
}

/// Report rows for the credited recruited fragments, one per record and pair: the pileup draws
/// these (tinted) so a rescued call shows its recruited evidence, and the anatomy's linking test
/// reads them. `fl` uses the pair's own genes so the layout track means what it does on pass-1
/// rows. Each row carries its record's read-through clip (`recruit_clips`, the clip extension
/// applies, X-7), so a recruit is read as its insert wherever its row is (audit 7 R1-N6).
fn recruit_report_rows<S1: std::hash::BuildHasher>(
    kept_records: &[bam::Record],
    pks_of: &HashMap<&[u8], std::collections::HashSet<(u32, u32)>>,
    tnames: &[String],
    k: usize,
    kmer_to_gene: &std::collections::HashMap<u64, u32, S1>,
) -> Vec<((u32, u32), crate::fusion_report::ReadMeta)> {
    let described: Vec<&bam::Record> = kept_records
        .iter()
        .filter(|r| pks_of.contains_key(r.qname()))
        .collect();
    let clip_of = recruit_clips(&described);
    let mut rows = Vec::new();
    for rec in described {
        let Some(pks) = pks_of.get(rec.qname()) else {
            continue;
        };
        let name = String::from_utf8_lossy(rec.qname()).into_owned();
        let mate = mate_of(rec);
        let clip = clip_of
            .get(&(name.clone(), mate))
            .copied()
            .unwrap_or_default();
        let tid = rec.tid();
        let chrom = if tid >= 0 {
            tnames
                .get(tid as usize)
                .cloned()
                .unwrap_or_else(|| "*".into())
        } else {
            "*".to_string()
        };
        let mate_chrom = if rec.mtid() >= 0 {
            tnames
                .get(rec.mtid() as usize)
                .cloned()
                .unwrap_or_else(|| "*".into())
        } else {
            "*".to_string()
        };
        for &pk in pks {
            rows.push((
                pk,
                crate::fusion_report::ReadMeta {
                    // The bases as sequenced, like every calling read (`read_policy`).
                    seq: crate::read_policy::as_sequenced(&rec.seq().as_bytes(), rec.flags()),
                    name: name.clone(),
                    xv: aux_int(rec, b"XV"),
                    rx: umi_tag(rec),
                    mate,
                    chrom: chrom.clone(),
                    pos: rec.pos() + 1,
                    mapq: rec.mapq(),
                    flag: rec.flags(),
                    cigar: if rec.tid() >= 0 {
                        rec.cigar().to_string()
                    } else {
                        "*".into()
                    },
                    mate_chrom: mate_chrom.clone(),
                    mate_pos: if rec.mpos() >= 0 { rec.mpos() + 1 } else { 0 },
                    tlen: rec.insert_size(),
                    nm: aux_int(rec, b"NM"),
                    sa: read_sa_tag(rec),
                    clip,
                    fl: super::measure::fusion_layout_track(
                        &crate::read_policy::as_sequenced(&rec.seq().as_bytes(), rec.flags()),
                        k,
                        kmer_to_gene,
                        pk.0,
                        pk.1,
                    ),
                },
            ));
        }
    }
    rows
}

/// Merge recruited records into an already-written, coordinate-ordered evidence BAM,
/// tagging each with `FX` (pair label) and `XC` (composition), then re-index. Each record's
/// input evidence tags are stripped first (`reads::EVIDENCE_TAGS`), so `XC` means recruited by
/// THIS run; other input tags pass through.
pub(crate) fn merge_into_evidence_bam(
    reads_output: &std::path::Path,
    sp: &mut SecondPass,
) -> Result<usize> {
    if sp.records.is_empty() {
        return Ok(0);
    }
    let tmp = reads_output.with_extension("bam.sp_tmp");
    let n = {
        let mut reader = bam::Reader::from_path(reads_output).with_context(|| {
            format!("failed to re-open evidence BAM {}", reads_output.display())
        })?;
        // The header as this run wrote it, `@PG` included: a rewrite within the run adds none.
        let header = bam::Header::from_template(reader.header());
        let mut writer = bam::Writer::from_path(&tmp, &header, bam::Format::Bam)
            .context("failed to create merged evidence BAM")?;
        crate::reads_input::add_write_threads(&mut writer, &tmp)?;
        let sortpos = |r: &bam::Record| -> (u32, i64) {
            let tid = r.tid();
            if tid < 0 {
                (u32::MAX, r.pos())
            } else {
                (tid as u32, r.pos())
            }
        };
        for rec in sp.records.iter_mut() {
            // This run's tags only (`EVIDENCE_TAGS`): a recruit copied from an earlier evidence
            // BAM drops that run's FX/FL/FM/XC/BK. Its BK, if this run's breakends hold it, is
            // set by the breakend merge, which tags every record of the BAM by membership.
            strip_evidence_tags(rec);
            if let Some((label, comp)) = sp.evidence_tags.get(rec.qname()) {
                rec.push_aux(b"FX", bam::record::Aux::String(label))
                    .context("failed to tag recruited record (FX)")?;
                rec.push_aux(b"XC", bam::record::Aux::String(comp))
                    .context("failed to tag recruited record (XC)")?;
            }
        }
        // The evidence BAM is small (fusion fragments only), so buffering it is fine
        // and sidesteps merge lookahead bookkeeping entirely.
        let mut all: Vec<bam::Record> = Vec::new();
        let mut rec2 = bam::Record::new();
        while let Some(r) = reader.read(&mut rec2) {
            r.context("error reading evidence BAM")?;
            all.push(rec2.clone());
        }
        all.append(&mut sp.records);
        all.sort_by_key(sortpos);
        let n = all.len();
        for rec in &all {
            writer
                .write(rec)
                .context("failed to write merged evidence BAM")?;
        }
        crate::out_file::close_bam(writer, &tmp, "merged evidence BAM")?;
        n
    };
    std::fs::rename(&tmp, reads_output).context("failed to replace evidence BAM")?;
    bam::index::build(reads_output, None, bam::index::Type::Bai, 0)
        .with_context(|| format!("failed to re-index {}", reads_output.display()))?;
    Ok(n)
}

/// The pass-1 spanning molecules of each contig in `keys` (pair, contig ordinal): what the support
/// floor counts on that contig, measured the way `measure::contig_evidence_from` measures it — the
/// pair's clipped reads competing among its contigs (`assign_reads_to_contigs`), then the
/// molecules whose matched footprint covers the junction's wall interval, or crosses
/// `junction_pos` where none was read (`spanning_molecules`, `SpanTarget`: one spanning rule,
/// audit 6 C6-113). Measured here, on the contigs as assembled, because the flood cap that
/// consumes it decides which recruits extend a contig; `geometry` is therefore read on the
/// contigs as assembled too, and the verdict reads the same reading after extension
/// (`contig_geometry::Geometry::pre_extension`, EVB-4: one interval everywhere). The
/// marker labels that later thin the floor's set do not exist yet, so a molecule they would
/// exclude is still a molecule a recruit can repeat.
pub(super) fn pass1_molecules(
    assembled: &HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    report_reads: &HashMap<(u32, u32), Vec<crate::fusion_report::ReadMeta>>,
    keys: &[((u32, u32), usize)],
    k: usize,
    geometry: &super::contig_geometry::Geometry,
    straddle_max_insert: i64,
) -> HashMap<((u32, u32), usize), Vec<crate::fusion_junctions::MoleculeFootprint>> {
    let mut by_pair: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    for &(pk, ci) in keys {
        by_pair.entry(pk).or_default().push(ci);
    }
    let mut out = HashMap::new();
    for (pk, cis) in by_pair {
        let (Some(contigs), Some(rd)) = (assembled.get(&pk), report_reads.get(&pk)) else {
            continue;
        };
        let cseqs: Vec<&[u8]> = contigs.iter().map(|c| c.seq.as_slice()).collect();
        let rseqs: Vec<&[u8]> = rd.iter().map(|r| r.clip.apply(&r.seq)).collect();
        let owned = crate::fusion_report::assign_reads_to_contigs(&cseqs, &rseqs, k);
        for ci in cis {
            let Some(c) = contigs.get(ci) else { continue };
            let Some(jx) = c.junction_pos else { continue };
            let target = crate::fusion_junctions::SpanTarget::of(
                jx,
                geometry.contig(pk, ci).junction_interval,
            );
            let mols = crate::fusion_junctions::spanning_molecules(
                &c.seq,
                target,
                owned[ci].iter().map(|&j| &rd[j]),
                k,
                straddle_max_insert,
            );
            out.insert((pk, ci), mols.into_iter().map(|(_, f)| f).collect());
        }
    }
    out
}

/// A recruit's contig-space footprints, each the union over its reads that place on the contig
/// by k-mers (`place_detailed`, either strand, at least `MIN_SPANNING_ANCHOR_KMERS` agreeing), as
/// `fusion_junctions::spanning_molecules_detail` measures a pass-1 molecule's.
#[derive(Clone, Copy, Debug)]
struct RecruitFootprint {
    /// The MATCHED footprint `[anchor_lo, anchor_hi + k)`: contig bases its own k-mers match. The
    /// spanning rule reads this one, as it does for a pass-1 molecule: a read's projected extent
    /// past its last matching k-mer (read-through adapter, a wild-type read continuing into its
    /// own gene past the junction) is projection, not observation.
    matched: (i64, i64),
    /// The indel-corrected extent `[ext_lo, ext_hi)`: the contig interval the reads cover, which
    /// the recount compares with a pass-1 molecule's (`recounts`, a copy's ends).
    extent: (i64, i64),
}

/// [`RecruitFootprint`] of a recruit's C-carrying reads. `None` when none of its reads places.
fn recruit_footprint(
    reads: &[Vec<u8>],
    kpos: &HashMap<u64, i64>,
    k: usize,
) -> Option<RecruitFootprint> {
    reads
        .iter()
        .filter_map(|s| crate::fusion_report::place_detailed(s, kpos, k))
        .filter(|p| p.votes >= crate::fusion_junctions::MIN_SPANNING_ANCHOR_KMERS)
        .map(|p| RecruitFootprint {
            matched: (p.anchor_lo, p.anchor_hi + k as i64),
            extent: (p.ext_lo, p.ext_hi),
        })
        .reduce(|a, b| RecruitFootprint {
            matched: (a.matched.0.min(b.matched.0), a.matched.1.max(b.matched.1)),
            extent: (a.extent.0.min(b.extent.0), a.extent.1.max(b.extent.1)),
        })
}

/// X-1: whether a recruit (normalised tag `umi`, empty when it has none; contig-space footprint
/// `fp`, its reads' indel-corrected extent) is one of the contig's pass-1 molecules `mols`, by
/// the identity molecules have everywhere (audit 7 C7-003):
/// - both tagged: the tags are one molecule's (`fusion_junctions::umi_same_molecule`: equal, or
///   one base apart, half-wise, the 1-edit adjacency the duplicate ratio uses) and the
///   footprints overlap or lie at most `DUP_WINDOW` bases apart (a read's ends are known to
///   that). The recruit is a SECOND RECORD of the molecule, often other reads of it, so its
///   extent need not match the molecule's, only meet it;
/// - either untagged: the place alone, as between pass-1 molecules (`footprint_diversity`): both
///   ends within `DUP_WINDOW`. Overlap alone is not enough there: every junction molecule
///   overlaps every other near the junction.
///
/// Either strand: footprints are contig intervals, whichever strand placed. Not the tag alone:
/// short tags collide by chance, and a recruit sharing a tag with a molecule elsewhere on the
/// contig is not that molecule. Near the junction, though, every molecule overlaps every other, so
/// there the place test always holds and the tag decides: a distinct recruit whose tag lies within
/// one base of any pass-1 molecule's is not credited. That drops evidence, never adds it (known
/// limitation, docs/FUSION_FILTER.md; audit 7 fix review F1-4). *Change after v0.1.26 (audit 7 C7-003):* the tag had to match
/// exactly, so a molecule's second record with a misread UMI was a fresh recruit, and an
/// untagged recruit was never a recount.
pub(crate) fn recounts(
    umi: &str,
    fp: (i64, i64),
    mols: &[crate::fusion_junctions::MoleculeFootprint],
) -> bool {
    let tol = crate::fusion_junctions::DUP_WINDOW;
    mols.iter().any(|m| {
        if umi.is_empty() || m.umi.is_empty() {
            (m.plo - fp.0).abs() <= tol && (m.phi - fp.1).abs() <= tol
        } else {
            crate::fusion_junctions::umi_same_molecule(umi, &m.umi)
                && m.plo <= fp.1 + tol
                && fp.0 <= m.phi + tol
        }
    })
}

/// Minimum exact overlap between a recruit read and a contig end for the read's
/// overhang to extend the contig. Long enough that a chance suffix/prefix match is
/// effectively impossible (4^30), short enough that a read crossing well past the end
/// still qualifies.
const MIN_EXTEND_OVERLAP: usize = 30;
/// Each fragment's molecule tag by the rule every other molecule counter uses
/// (`molecules::record_umi`: `RX`, else a sequenced UMI in the read name, normalised), with
/// pass 1's barcode decision (`molecules::UmiCensus`, raw values over the whole sample): a
/// read-name value it rejects is no tag. Never re-decided on the recruits themselves, whose
/// normalised tags can be one value for no other reason than being one molecule's copies.
/// Fragments with no tag are absent.
fn fragment_umis(
    records: &[bam::Record],
    umi: &super::molecules::UmiCensus,
) -> HashMap<Vec<u8>, String> {
    let mut out: HashMap<Vec<u8>, String> = HashMap::new();
    for r in records {
        let (u, from_name) = super::molecules::record_umi_and_source(r);
        if u.is_empty() || umi.ignores(&u, from_name) {
            continue;
        }
        out.entry(r.qname().to_vec()).or_insert(u);
    }
    out
}

/// Extend junction contigs with the consensus of recruit reads that exact-overlap a
/// contig end.
///
/// A contig stops where its pass-1 evidence stops — with one supporting molecule, at
/// that molecule's edge — while the recruits, found later, can carry the junction
/// molecule further. Without this they render as soft-clipped in the pileup against a
/// boundary that is an artifact of evidence depth, not of the molecule (observed: a
/// 50bp partner arm whose recruits continued it, base-exact, for 59 more bases).
///
/// Rules: only credited recruits of the contig's own junction contribute (`SecondPass::recruits`
/// holds no other: recounts, floods and sub-floor recruits never reach it);
/// a read qualifies at an end with `MIN_EXTEND_OVERLAP` bases of EXACT match; the
/// extension is the position-wise consensus of the qualifying overhangs and stops at
/// the first disagreement — where two recruits diverge, neither is trusted past the
/// divergence. Runs BEFORE contigs are measured, so every downstream consumer (metrics,
/// junction merging, anatomy, the report) sees one contig set.
///
/// Returns (contigs extended, total bases added).
pub(crate) fn extend_contigs<HS: std::hash::BuildHasher + Sync>(
    assembled: &mut HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    sp: &SecondPass,
    index: &FusionIndex<HS>,
    k: usize,
) -> (usize, usize) {
    let mut n_contigs = 0usize;
    let mut n_bp = 0usize;
    let lookup = |kmer: u64| index.kmer_to_gene.get(&kmer).copied();
    for (&(pk, ci), list) in &sp.recruits {
        let Some(contig) = assembled.get_mut(&pk).and_then(|v| v.get_mut(ci)) else {
            continue;
        };
        if contig.junction_pos.is_none() {
            continue;
        }
        let mut reads: Vec<Vec<u8>> = Vec::new();
        for r in list {
            if let Some(seqs) = sp.read_seqs.get(&r.qname) {
                reads.extend(seqs.iter().cloned());
            }
        }
        // By bases, so the extension does not depend on the order recruits were found in.
        reads.sort_unstable();
        let (pre, post) = extend_contig_ends(contig, &reads, k, pk.0, pk.1, &lookup);
        if pre + post > 0 {
            n_contigs += 1;
            n_bp += pre + post;
        }
    }
    (n_contigs, n_bp)
}

/// 1 = first-in-template, 2 = last-in-template, 0 = unpaired: the `mate` every read set keys on.
fn mate_of(rec: &bam::Record) -> u8 {
    if rec.is_first_in_template() {
        1
    } else if rec.is_last_in_template() {
        2
    } else {
        0
    }
}

/// qname -> each record's bases as sequenced, read-through clipped to the insert (X-7): the
/// sequences recruit extension grafts from.
fn extension_seqs(records: &[&bam::Record]) -> HashMap<Vec<u8>, Vec<Vec<u8>>> {
    let clip_of = recruit_clips(records);
    let mut out: HashMap<Vec<u8>, Vec<Vec<u8>>> = HashMap::new();
    for rec in records {
        let seq = crate::read_policy::as_sequenced(&rec.seq().as_bytes(), rec.flags());
        let key = (
            String::from_utf8_lossy(rec.qname()).into_owned(),
            mate_of(rec),
        );
        let clip = clip_of.get(&key).copied().unwrap_or_default();
        out.entry(rec.qname().to_vec())
            .or_default()
            .push(clip.apply(&seq).to_vec());
    }
    out
}

/// Read-through clips for recruited records, keyed by `(qname, mate)` and expressed on the bases
/// AS SEQUENCED. The rule is pass 1's (`assemble::apply_insert_clips`): one derivation, from the
/// fragment's own mate overlap (`fusion_insert::clips`). A fragment without exactly one record per
/// mate, or with no inferable insert, is absent and is left whole: under-trim, never over-trim.
fn recruit_clips(records: &[&bam::Record]) -> HashMap<(String, u8), crate::fusion_insert::Clip> {
    use crate::fusion_insert::{clips, MateRead};
    let owned: Vec<(String, u8, Vec<u8>)> = records
        .iter()
        .map(|r| {
            (
                String::from_utf8_lossy(r.qname()).into_owned(),
                mate_of(r),
                crate::read_policy::as_sequenced(&r.seq().as_bytes(), r.flags()),
            )
        })
        .collect();
    let mates: Vec<MateRead> = owned
        .iter()
        .map(|(name, mate, seq)| MateRead {
            name,
            mate: *mate,
            // Already the bases as sequenced.
            reverse: false,
            seq,
        })
        .collect();
    clips(&mates)
}

/// Extend one contig's ends with the consensus of reads that exact-overlap them — the
/// machinery behind recruit extension (single-read organic tail extension was prototyped and
/// abandoned; there is no `--extend-tails`, see `FusionContig::core_len`). `reads` are the recruits'
/// inserts as sequenced, read-through clipped (`extension_seqs`, X-7); both
/// orientations are tried (the contig is already oriented, the reads are whatever
/// strand the sequencer saw). Sets `core_len` (the pre-extension length) the first
/// time it extends a contig, so the FASTA discloses where assembled-by-two-molecules
/// sequence ends and read-tail sequence begins. Returns (pre_bp, post_bp).
pub(crate) fn extend_contig_ends(
    contig: &mut crate::fusion_assembly::FusionContig,
    read_seqs: &[Vec<u8>],
    k: usize,
    ga: u32,
    gb: u32,
    lookup: &impl Fn(u64) -> Option<u32>,
) -> (usize, usize) {
    let mut reads: Vec<Vec<u8>> = Vec::with_capacity(read_seqs.len() * 2);
    for s in read_seqs {
        reads.push(s.clone());
        reads.push(crate::fusions::revcomp(s));
    }
    let mut post_cands: Vec<Vec<u8>> = Vec::new();
    let mut pre_cands: Vec<Vec<u8>> = Vec::new();
    let c = &contig.seq;
    for r in &reads {
        // 3' end: the largest o where the contig's suffix is the read's prefix,
        // with read sequence left over to extend with.
        let max_o = c.len().min(r.len().saturating_sub(1));
        for o in (MIN_EXTEND_OVERLAP..=max_o).rev() {
            if c[c.len() - o..] == r[..o] {
                post_cands.push(r[o..].to_vec());
                break;
            }
        }
        // 5' end: mirror image.
        for o in (MIN_EXTEND_OVERLAP..=max_o).rev() {
            if r[r.len() - o..] == c[..o] {
                pre_cands.push(r[..r.len() - o].to_vec());
                break;
            }
        }
    }
    let post = consensus_from_anchor(&post_cands);
    // Pre-candidates are anchored at their RIGHT edge (the contig start), so build
    // the consensus over the reversed overhangs and un-reverse it.
    let pre: Vec<u8> = {
        let rev: Vec<Vec<u8>> = pre_cands
            .iter()
            .map(|v| v.iter().rev().copied().collect())
            .collect();
        consensus_from_anchor(&rev).into_iter().rev().collect()
    };
    if pre.is_empty() && post.is_empty() {
        return (0, 0);
    }
    if contig.core_len.is_none() {
        contig.core_len = Some(contig.seq.len());
    }
    contig.extend(&pre, &post, k, ga, gb, lookup);
    (pre.len(), post.len())
}

/// Position-wise consensus of overhangs that share an anchor at index 0. Grows while
/// every candidate covering a position agrees, and stops at the first disagreement —
/// a single covering read is trusted (recruits are qualified junction molecules; organic
/// assembly, by contrast, needs two observations per k-mer), two disagreeing reads are not.
fn consensus_from_anchor(cands: &[Vec<u8>]) -> Vec<u8> {
    let mut out = Vec::new();
    let maxlen = cands.iter().map(|c| c.len()).max().unwrap_or(0);
    for i in 0..maxlen {
        let mut base: Option<u8> = None;
        for c in cands {
            if let Some(&b) = c.get(i) {
                match base {
                    None => base = Some(b),
                    Some(x) if x == b => {}
                    Some(_) => return out,
                }
            }
        }
        match base {
            Some(b) => out.push(b),
            None => break,
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::fragment_umis;
    use rust_htslib::bam;

    fn rec(name: &str, rx: Option<&str>) -> bam::Record {
        let mut r = bam::Record::new();
        r.set(name.as_bytes(), None, b"ACGT", &[30, 30, 30, 30]);
        if let Some(u) = rx {
            r.push_aux(b"RX", bam::record::Aux::String(u)).unwrap();
        }
        r
    }

    fn census(recs: &[bam::Record]) -> crate::fusions::molecules::UmiCensus {
        let mut c = crate::fusions::molecules::UmiCensus::default();
        for r in recs {
            c.observe(r);
        }
        c
    }

    /// C2: recruit dedup takes RX first (normalised, so both strands of a duplex molecule
    /// agree), a sequenced UMI in the name only without RX, and ignores a name "UMI" pass 1
    /// decided is the sample barcode (one raw value across the sample's records).
    #[test]
    fn recruit_tags_read_rx_first_and_ignore_a_name_barcode() {
        let recs = [
            rec("frag1", Some("AAT-CCT")),
            rec("frag2", Some("CCT-AAT")),
            rec("x:1:GGA+TTC", None),
        ];
        let u = fragment_umis(&recs, &census(&recs));
        assert_eq!(
            u[b"frag1".as_slice()],
            u[b"frag2".as_slice()],
            "one duplex molecule"
        );
        assert!(
            u.contains_key(b"x:1:GGA+TTC".as_slice()),
            "name UMI without RX"
        );
        let barcode: Vec<bam::Record> = (0..20)
            .map(|i| rec(&format!("r{i}:ACGTAC+GTACGT"), None))
            .collect();
        assert!(
            fragment_umis(&barcode, &census(&barcode)).is_empty(),
            "a barcode is not a UMI"
        );
        // X-2: the decision is the SAMPLE's, not the recruits'. Twenty recruits of one duplex
        // molecule, both strand orders, keep their (one) tag although it normalises to one
        // value; and a sample whose names vary keeps a recruit set that happens to be one value.
        let family: Vec<bam::Record> = (0..20)
            .map(|i| {
                let u = if i % 2 == 0 { "AAC+CCA" } else { "CCA+AAC" };
                rec(&format!("f{i}:{u}"), None)
            })
            .collect();
        let u = fragment_umis(&family, &census(&family));
        assert_eq!(
            u.len(),
            20,
            "one molecule's copies keep the tag that says so"
        );
        assert_eq!(
            u.values().collect::<std::collections::HashSet<_>>().len(),
            1
        );
        let mut sample = barcode.clone();
        sample.push(rec("q:TTT+GGG", None));
        assert_eq!(
            fragment_umis(&barcode, &census(&sample)).len(),
            20,
            "a sample whose read-name tags vary has no barcode, whatever one subset shows"
        );
    }

    /// X-1, with the organic identity (audit 7 C7-003): a recruit is a pass-1 molecule of its
    /// contig when both carry a tag, the tags are one molecule's (`umi_same_molecule`: equal, or
    /// one base apart, half-wise), and their contig-space footprints overlap (touching within
    /// `DUP_WINDOW` counts; either strand, since footprints are contig intervals). When either is
    /// untagged the place alone decides, as it does between pass-1 molecules: both ends within
    /// `DUP_WINDOW`. The same tag elsewhere on the contig, a different tag at the same place, or
    /// an untagged recruit at another place: a molecule of its own. Illustrative coordinates.
    #[test]
    fn a_recruit_recounts_a_pass1_molecule_by_the_organic_identity() {
        use super::recounts;
        use crate::fusion_junctions::MoleculeFootprint;
        let m = |plo: i64, phi: i64, umi: &str| MoleculeFootprint {
            lo: plo,
            hi: phi,
            plo,
            phi,
            umi: umi.into(),
        };
        let mols = [m(100, 260, "AAA-CCC"), m(400, 560, "GGG-TTT")];
        assert!(
            recounts("AAA-CCC", (60, 170), &mols),
            "overlapping, same tag"
        );
        assert!(
            recounts("AAA-CCC", (262, 300), &mols),
            "touching within the window"
        );
        assert!(
            !recounts("AAA-CCC", (263, 300), &mols),
            "apart: another molecule"
        );
        assert!(
            !recounts("AAA-CCC", (420, 500), &mols),
            "the tag elsewhere on the contig"
        );
        assert!(
            !recounts("CCC-GGG", (60, 170), &mols),
            "another tag at the same place"
        );
        assert!(
            recounts("AAA-CCA", (60, 170), &mols),
            "a tag one base off, overlapping: the molecule's second record with a misread UMI"
        );
        assert!(
            !recounts("AAA-CAA", (420, 500), &mols),
            "a tag one base off, elsewhere: another molecule"
        );
        assert!(
            !recounts("", (60, 170), &[m(100, 260, "")]),
            "untagged, overlapping only: another molecule"
        );
        assert!(
            recounts("", (101, 258), &[m(100, 260, "")]),
            "untagged, both ends within the window: a copy, as between pass-1 molecules"
        );
        assert!(
            recounts("", (100, 260), &mols),
            "untagged at a tagged molecule's place: the place decides"
        );
        assert!(
            !recounts("AAA-CCC", (60, 170), &[m(100, 260, "")]),
            "tagged against an untagged molecule it only overlaps: another molecule"
        );
    }

    use super::consensus_from_anchor;

    fn v(strs: &[&str]) -> Vec<Vec<u8>> {
        strs.iter().map(|s| s.as_bytes().to_vec()).collect()
    }

    /// Agreeing overhangs of different lengths: the consensus is the longest, because a
    /// single covering read is trusted past where its shorter siblings end (observed
    /// case: a 23bp and a 59bp overhang, base-identical on the shared span, should
    /// extend the contig by 59).
    #[test]
    fn agreeing_overhangs_extend_to_the_longest() {
        let c = consensus_from_anchor(&v(&["CCTTATATAGTTAGCCTATAATA", "CCTTATATAGTTAGCC"]));
        assert_eq!(c, b"CCTTATATAGTTAGCCTATAATA");
    }

    /// Disagreement stops growth AT the divergence — the agreed prefix survives, and
    /// neither read is trusted past the point where they contradict each other.
    #[test]
    fn growth_stops_at_the_first_disagreement() {
        let c = consensus_from_anchor(&v(&["AAACGTT", "AAACCTTTTT"]));
        assert_eq!(c, b"AAAC");
    }

    /// X-7: a recruit fragment shorter than its reads reads through into adapter. Extension
    /// grafts from the insert, so the contig gains the fragment's own sequence and no adapter;
    /// the whole reads would have grafted the mate's adapter onto the contig's 5' end.
    #[test]
    fn extension_grafts_the_insert_not_the_read_through() {
        use super::{extend_contig_ends, extension_seqs};
        use crate::fusion_assembly::{FusionContig, KmerGene};
        let gen = |seed: u64, n: usize| -> Vec<u8> {
            let mut x = seed | 1;
            (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"ACGT"[(x & 3) as usize]
                })
                .collect()
        };
        let k = 23;
        let molecule = gen(71, 200);
        let (ad1, ad2) = (gen(73, 30), gen(79, 30));
        // A 120-bp fragment, 150-bp reads: each mate reads 30 bases past the insert.
        let insert = &molecule[..120];
        let seq1 = [insert, &ad1[..]].concat();
        let seq2 = [&crate::fusions::revcomp(insert)[..], &ad2[..]].concat();
        let mk = |seq: &[u8], flags: u16| {
            let mut r = bam::Record::new();
            // Stored reference-forward: a reverse-strand record holds the revcomp.
            let stored = if flags & 0x10 != 0 {
                crate::fusions::revcomp(seq)
            } else {
                seq.to_vec()
            };
            r.set(b"frag", None, &stored, &vec![30u8; stored.len()]);
            r.set_flags(flags);
            r
        };
        let recs = [mk(&seq1, 0x1 | 0x40), mk(&seq2, 0x1 | 0x80 | 0x10)];
        let refs: Vec<&bam::Record> = recs.iter().collect();
        // The contig begins 60 bases into the molecule; the recruit reaches 60 bases before it.
        let contig = || FusionContig {
            seq: molecule[60..].to_vec(),
            min_coverage: 2,
            kmer_genes: vec![KmerGene::Neither; 200 - 60 - k + 1],
            junction_pos: Some(70),
            core_len: None,
            twin_of: None,
            assembly_id: None,
        };
        let lookup = |_: u64| None;
        let mut c = contig();
        let reads: Vec<Vec<u8>> = extension_seqs(&refs).into_values().flatten().collect();
        assert_eq!(
            extend_contig_ends(&mut c, &reads, k, 1, 2, &lookup),
            (60, 0)
        );
        assert_eq!(c.seq, molecule, "extended by the insert alone");
        assert_eq!(c.core_len, Some(140));
        // The hazard the clip removes: the same fragment's whole reads graft the adapter.
        let mut c = contig();
        let whole = vec![seq1.clone(), seq2.clone()];
        extend_contig_ends(&mut c, &whole, k, 1, 2, &lookup);
        assert!(
            c.seq.starts_with(&crate::fusions::revcomp(&ad2)),
            "unclipped, the mate's adapter leads the contig"
        );
    }

    /// A credited read-through recruit's report rows read its INSERT (audit 7 R1-N6): the clip
    /// extension already applies (X-7) is stored on the rows too, so the pileup and the
    /// anatomy's linking test never read the adapter.
    #[test]
    fn a_read_through_recruits_report_rows_carry_the_insert_clip() {
        use super::recruit_report_rows;
        use std::collections::HashMap;
        let gen = |seed: u64, n: usize| -> Vec<u8> {
            let mut x = seed | 1;
            (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"ACGT"[(x & 3) as usize]
                })
                .collect()
        };
        let molecule = gen(71, 200);
        let (ad1, ad2) = (gen(73, 30), gen(79, 30));
        // A 120-bp fragment, 150-bp reads: each mate reads 30 bases past the insert.
        let insert = molecule[..120].to_vec();
        let seq1 = [&insert[..], &ad1[..]].concat();
        let seq2 = [&crate::fusions::revcomp(&insert)[..], &ad2[..]].concat();
        let mk = |seq: &[u8], flags: u16| {
            let mut r = bam::Record::new();
            let stored = if flags & 0x10 != 0 {
                crate::fusions::revcomp(seq)
            } else {
                seq.to_vec()
            };
            r.set(b"frag", None, &stored, &vec![30u8; stored.len()]);
            r.set_flags(flags);
            r.set_tid(-1);
            r.set_mtid(-1);
            r
        };
        let recs = vec![mk(&seq1, 0x1 | 0x40), mk(&seq2, 0x1 | 0x80 | 0x10)];
        let mut pks_of: HashMap<&[u8], std::collections::HashSet<(u32, u32)>> = HashMap::new();
        pks_of.entry(b"frag").or_default().insert((0, 1));
        let rows = recruit_report_rows(&recs, &pks_of, &[], 23, &HashMap::new());
        assert_eq!(rows.len(), 2);
        let mut got: Vec<Vec<u8>> = rows
            .iter()
            .map(|(pk, m)| {
                assert_eq!(*pk, (0, 1));
                m.clip.apply(&m.seq).to_vec()
            })
            .collect();
        got.sort();
        let mut want = vec![insert.clone(), crate::fusions::revcomp(&insert)];
        want.sort();
        assert_eq!(
            got, want,
            "each row reads the 120-bp insert, not the adapter"
        );
    }

    /// A lone overhang is used whole; no candidates means no extension.
    #[test]
    fn single_and_empty_candidate_sets() {
        assert_eq!(consensus_from_anchor(&v(&["GATTACA"])), b"GATTACA");
        assert!(consensus_from_anchor(&[]).is_empty());
    }

    use super::JunctionWalls;

    /// The windows that cross a junction (the credit guard's and the flood cap's rule): those
    /// covering either wall's uncertainty region with one confident base either side
    /// (`kmer_wall::WallRegions`: candidate last bases of gene A, candidate first bases of gene
    /// B). k = 23 throughout.
    #[test]
    fn a_window_crosses_the_junction_when_it_crosses_a_wall_region() {
        let k = 23;
        let walls = |a_last: (usize, usize), b_first: (usize, usize)| {
            JunctionWalls::of(
                0,
                Some(crate::fusions::kmer_wall::WallRegions { a_last, b_first }),
            )
        };
        let crossing =
            |w: JunctionWalls| -> Vec<i64> { (0..300).filter(|&s| w.crossed_by(s, k)).collect() };
        let range = |a: i64, b: i64| -> Vec<i64> { (a..=b).collect() };

        // A clean join, gene A up to 99, gene B from 100, each wall's region its gene's last four
        // bases: windows covering 96..=100 (starting 78..=96) or 99..=103 (81..=99).
        assert_eq!(crossing(walls((96, 99), (100, 103))), range(78, 99));
        // With no region read, the point test at junction_pos 100: the windows holding 99 and 100.
        assert_eq!(crossing(JunctionWalls::of(100, None)), range(78, 99));
        // A one-position region (a wall the evidence pins exactly): the windows holding its two
        // bases, 99 and 100.
        assert_eq!(crossing(walls((99, 99), (100, 100))), range(78, 99));

        // Five bases of microhomology (100-104 both genes spell): gene A's region runs from its
        // last own base, 99, through the shared bases; gene B's from the shared bases' first
        // through its own first base, 105. A window crossing either holds 99 and 105.
        let mh = walls((99, 104), (100, 105));
        assert_eq!(crossing(mh), range(83, 99));
        assert!(!mh.crossed_by(100, k), "gene B's sequence alone");

        // A variant cluster in gene B (its 4th and 8th bases): gene B's region is 100..=108,
        // its wall at 108. Gene B's own reads, starting at 100 or later, cross neither wall.
        let cluster = walls((96, 99), (100, 108));
        assert!((100..=108).all(|s| !cluster.crossed_by(s, k)));
        assert_eq!(crossing(cluster), range(78, 99));

        // A 40-base insert (100-139) between confident walls: windows across gene A's wall
        // (covering 96..=100) or gene B's (covering 139..=143). A window wholly inside the
        // insert crosses neither, so a templated insert's source locus does not; the width of
        // the insert does not matter.
        let ins = walls((96, 99), (140, 143));
        assert_eq!(crossing(ins), [range(78, 96), range(121, 139)].concat());
        assert!((97..=120).all(|s| !ins.crossed_by(s, k)));
    }

    /// CRIT-2 and the one threshold (REV-2 / VREV-N1): credit requires spanning AND the block of
    /// junction-crossing windows; the flood cap counts the block alone, spanning or not. So every
    /// candidate credited is counted, a candidate under the block is neither, and the threshold
    /// moves both together.
    #[test]
    fn every_credited_recruit_is_counted_by_the_flood_cap() {
        use super::{carries_junction, credited};
        for min_crossing in 1..=23usize {
            for crossing in 0..=23usize {
                for spans in [false, true] {
                    let counted = carries_junction(crossing, min_crossing);
                    let credit = credited(spans, crossing, min_crossing);
                    let what = format!("spans {spans}, block {crossing}, threshold {min_crossing}");
                    assert!(!credit || counted, "credited but not counted: {what}");
                    assert_eq!(counted, crossing >= min_crossing, "{what}");
                    assert_eq!(credit, spans && crossing >= min_crossing, "{what}");
                }
            }
        }
        // One sequencing error at the wall base: one crossing window, spanning. Not credited, not
        // counted, at the default.
        assert!(!credited(true, 1, 5) && !carries_junction(1, 5));
        // Five windows: credited if it spans, counted either way. Six refused at eight.
        assert!(credited(true, 5, 5) && carries_junction(5, 5));
        assert!(!credited(false, 5, 5) && carries_junction(5, 5));
        assert!(!credited(true, 6, 8) && !carries_junction(6, 8));
    }
}
