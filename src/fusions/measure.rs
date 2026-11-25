//! Contig evidence measurement: the layout track a read carries against a gene pair,
//! per-fragment support accounting, and `ContigEvidence` — everything measured over the
//! molecules that claimed a contig, computed ONCE and shared by the verdict, the FASTA,
//! the junction TSV and the HTML report.

use std::collections::HashMap;

use anyhow::Result;

use crate::fusion_index::FusionIndex;
use crate::kmer::{kmer_iter, non_acgt_positions, render_layout_track, rescue_layout_track};

use super::pairs::{read_coherence, read_unique_anchored};
use super::scan::StageProgress;
use super::{ContigMarkers, ReadHit};

/// Build the per-k-mer-window layout string for a read against fusion pair (ga, gb).
/// One character per k-mer start position (reference 5'→3', the BAM `SEQ` orientation):
/// `A`/`B` where the window's k-mer maps to gene ga/gb in the index, `N` for a window
/// containing a non-ACGT base (no k-mer is emitted there), and `.` for a k-mer matching
/// neither gene. The exact-match track from [`render_layout_track`] is then passed through
/// [`rescue_layout_track`], which upgrades `.`/`N` windows that are within edit distance 1
/// of a gene k-mer: lowercase `a`/`b` for SNP-rescued windows (bridging the `.` gap a single
/// SNP opens in an otherwise solid block), and CAPITAL `A`/`B` for single-`N` windows that
/// resolve uniquely. Exact `A`/`B` are never altered. Written to the `FL` BAM tag so each
/// evidence read carries its own A→B layout for IGV / samtools inspection. `diagnose-fusion`'s
/// `layout_5to3` applies the same render + rescue, so the two are byte-for-byte identical.
pub(crate) fn fusion_layout_track<S1: std::hash::BuildHasher>(
    seq: &[u8],
    k: usize,
    kmer_to_gene: &std::collections::HashMap<u64, u32, S1>,
    ga: u32,
    gb: u32,
) -> String {
    if seq.len() < k {
        return String::new();
    }
    let n_windows = seq.len() - k + 1;
    let mut a_positions = Vec::new();
    let mut b_positions = Vec::new();
    for (kmer, pos) in kmer_iter(seq, k) {
        if let Some(&g) = kmer_to_gene.get(&kmer) {
            if g == ga {
                a_positions.push(pos);
            } else if g == gb {
                b_positions.push(pos);
            }
        }
    }
    let mut track = render_layout_track(
        n_windows,
        &a_positions,
        &b_positions,
        &non_acgt_positions(seq),
        k,
    )
    .into_bytes();
    rescue_layout_track(&mut track, seq, k, kmer_to_gene, ga, gb);
    String::from_utf8(track).unwrap()
}

/// Per-fusion candidate statistics accumulated during fragment aggregation.
pub(super) struct FusionStats {
    pub(super) count: u32,
    pub(super) n_spanning_reads: u32,
    /// Number of fragments (qnames) where at least one read showed a coherent
    /// A-block→B-block k-mer partition. Incremented once per fragment, not per read.
    pub(super) n_coherent_fragments: u32,
    /// Number of fragments with a genome-unique k-mer anchor on the higher-uniqueness
    /// partner (the unique-anchor specificity filter). 0 unless that filter is active.
    pub(super) n_unique_anchored: u32,
}

/// What one FRAGMENT (qname) contributes to a support count.
///
/// Computed once per fragment by [`fragment_support`] and aggregated twice: pair-wide
/// during pass 1, and again per contig once claims are known. Deriving it in both places
/// independently is the duplicate-computation trap this codebase keeps falling into —
/// assembly ran in three places, junction calls in two — so there is one function.
pub(super) struct FragmentSupport {
    pub(super) n_spanning: u32,
    pub(super) coherent: bool,
    pub(super) unique_anchored: bool,
}

/// Reduce one fragment's reads to the facts every support count is built from.
pub(super) fn fragment_support<HS: std::hash::BuildHasher + Sync>(
    read_hits: &[ReadHit],
    ga: u32,
    gb: u32,
    index: &FusionIndex<HS>,
    k: usize,
    min_anchor: u32,
) -> FragmentSupport {
    let mut n_spanning = 0u32;
    let mut coherent = false;
    for rh in read_hits {
        let (is_spanning, is_coherent) = read_coherence(rh, ga, gb, k, min_anchor);
        if is_spanning {
            n_spanning += 1;
        }
        if is_coherent {
            coherent = true;
        }
    }
    // Unique-anchor filter: is this fragment anchored by a genome-unique k-mer on the
    // higher-uniqueness partner? The anchor side is the gene of the pair with more
    // genome-unique k-mers (a repeat partner cannot anchor, so we require it only on the
    // side that can). Only evaluated when the filter is active.
    let unique_anchored = index
        .gene_unique_total
        .as_ref()
        .map(|tot| {
            let anchor = if tot.get(ga as usize).copied().unwrap_or(0)
                >= tot.get(gb as usize).copied().unwrap_or(0)
            {
                ga
            } else {
                gb
            };
            read_hits.iter().any(|rh| read_unique_anchored(rh, anchor))
        })
        .unwrap_or(false);
    FragmentSupport {
        n_spanning,
        coherent,
        unique_anchored,
    }
}

/// Aggregate per-fragment support onto the contigs each fragment claimed.
///
/// A fragment that claims no contig is an orphan and counts nowhere — the same rule the
/// breakpoint accumulators use, so a contig's support counts and its breakpoint estimates
/// are drawn from exactly one set of molecules.
pub(super) fn orphan_fragments_from(
    claims: &crate::fusion_breakpoints::ClaimMap,
    // qname -> pair key, already restricted to the pairs that survived filtering. Its keys are
    // a subset of pass 1's fragments, so walking them visits exactly the fragments the old walk
    // over every pass-1 fragment counted; the per-label sums do not depend on visiting order.
    qname_to_pair: &HashMap<Vec<u8>, (u32, u32)>,
    fusion_label: &HashMap<(u32, u32), String>,
) -> HashMap<String, i32> {
    let mut orphans: HashMap<String, i32> = HashMap::new();
    for (qname, &(ga, gb)) in qname_to_pair {
        let Some(label) = fusion_label.get(&(ga, gb)) else {
            continue;
        };
        let name = String::from_utf8_lossy(qname);
        // A pair with no A->B contig has no claims entry at all, and every one of its
        // fragments is unassembled — which is the honest reading, not a missing value.
        let claimed = match claims.get(label) {
            Some(js) => js.iter().any(|set| set.contains(name.as_ref())),
            None => false,
        };
        if !claimed {
            *orphans.entry(label.clone()).or_insert(0) += 1;
        }
    }
    orphans
}

/// Everything measured over the molecules that CLAIMED one contig.
///
/// Computed once per contig and shared by every consumer — the contig verdict, the contigs
/// FASTA, the junction TSV and the HTML report. Three of those derived it independently
/// before, each calling `spanning_molecules` again; with the numbers now feeding a FILTER,
/// independent derivations could disagree about whether a contig is a call.
#[derive(Clone, Copy, Default)]
pub(crate) struct ContigEvidence {
    /// Molecules spanning this contig's junction. `None` when it has no junction.
    pub(crate) n_span: Option<usize>,
    /// Of those, how many showed a clean A->B k-mer layout.
    pub(crate) n_coherent: usize,
    /// Distinct molecules after contig-space duplicate grouping.
    pub(crate) n_dedup: Option<usize>,
    /// Fraction that collapsed: `1 - dedup/span`.
    pub(crate) dup_ratio: Option<f64>,
    /// Longest run of consecutive k-mers on each arm. `find_junction` accepts one k-mer per
    /// side, so these say whether the two genes are really present or merely touched.
    pub(crate) run_a: usize,
    pub(crate) run_b: usize,
    /// Distinct footprints, and distinct STARTS, among the spanning molecules — positions
    /// only, UMIs ignored. Copies of one molecule share a footprint; sheared molecules tile.
    pub(crate) n_footprints: usize,
    pub(crate) n_starts: usize,
    /// Distinct normalised UMIs among the spanning molecules — an independent-molecule count
    /// that owes nothing to position, so it survives the position grouping being wrong in
    /// either direction. `None` when NO molecule carries a UMI, which is not the same as zero
    /// and must not be rendered as it.
    ///
    /// Read by `--min-contig-molecules`, through [`ContigEvidence::independent`]
    /// — no longer emit-only. The reason to have both is that they are lower bounds on the same
    /// quantity under different assumptions, so where they DISAGREE is where one of them is
    /// wrong; the floor now takes the smaller rather than trusting position alone.
    pub(crate) n_umis: Option<usize>,
    /// Spanning molecules carrying no UMI at all. Without it `n_umis = 2` over five molecules
    /// is ambiguous — two tagged molecules and three untagged, or two of five tagged.
    pub(crate) n_no_umi: usize,
    /// How much of this contig is sequence the REFERENCE GENOME does not contain, when
    /// `--reference-kmers` supplied a filter to ask. `None` without one — which is not the same
    /// as "nothing novel" and must not be rendered as zero.
    pub(crate) novelty: Option<crate::reference_kmers::Novelty>,
    /// Marker k-mers this contig can be labelled on: novel AND carried by at least one clipped
    /// read of its own. `n_novel - n_marker` is therefore novelty with no read support —
    /// adapter the assembler walked into, or a k-mer the walk produced that no molecule
    /// carries. `0` when no filter was supplied, which is why the three counts below are the
    /// ones to read rather than this alone.
    pub(crate) n_marker: usize,
    /// Fragments claiming this contig, by what its markers say about them. `Unknown` is the
    /// majority on any long contig and means the fragment never observed a marker window (it
    /// reached none, or reached them only where its own bases are no-calls) — NOT that it
    /// failed a test. All three are zero without `--reference-kmers`.
    pub(crate) n_member: usize,
    pub(crate) n_foreign: usize,
    pub(crate) n_unknown: usize,
    /// Spanning molecules EXCLUDED from every count above under `--marker-support`: labelled
    /// `Foreign`, so their called bases contradict the contig at one of its private k-mers. Kept
    /// so the emitted counts disclose the exclusion instead of silently reading smaller than the
    /// pileup. `0` when nothing was excluded — no markers, no foreign spanners, or the flag off.
    pub(crate) n_span_foreign: usize,
    /// Molecules recruited by `--second-pass` and CREDITED: fragments carrying a qualifying
    /// block of this contig's junction C k-mers that pass 1 never admitted (junction-crossing
    /// reads reaching under k bases into the partner gene), whose matched footprint spans the
    /// junction and one of whose reads holds `--second-pass-min-crossing-windows` consecutive
    /// junction-crossing windows (the credit guard, CRIT-2). Counted as molecules by place and
    /// tag (`fusion_junctions::recruit_molecules`, audit 7 C7-003, fix review F1-1);
    /// excluded from every other count here, added by
    /// [`ContigEvidence::independent`] AFTER its position/tag minimum, and disclosed on the FASTA
    /// header. 0 with the flag off, 0 when the contig's recruitment was flood-capped (see
    /// `n_recruit_raw`), and 0 below the reproducibility floor.
    pub(crate) n_recruited: usize,
    /// The flood cap's count, BEFORE `--second-pass-max-recruit-molecules` and the floor: UMI-deduplicated
    /// fragments with a qualifying block of the contig's junction C k-mers that are not pass-1
    /// molecules and carry the junction (a read holding `--second-pass-min-crossing-windows`
    /// consecutive junction-crossing windows, the credit guard's own test), spanning or not. The
    /// disclosure that distinguishes "recruited nothing" from "recruited a flood and was
    /// capped". Every credited recruit is in it. Can exceed `n_recruited` when the cap did not
    /// fire: it also counts fragments that carry the block without spanning (never credited),
    /// and recruits under the floor.
    pub(crate) n_recruit_raw: usize,
    /// Distinct genomic start positions among the recruited molecules, from the aligner's
    /// positions. Shown in the HTML report's evidence panel (display only — the alignment-use
    /// policy keeps it out of every calling output), NEVER consumed by any verdict gate: letting
    /// recruits count toward `samestart` was built and REMOVED —
    /// the blanket credit dissolves the one gate holding back recurrent-chimera contigs
    /// (one organic molecule plus a few sub-cap recruits of its own repeat family).
    /// A verdict-side discriminator for that junk class is the open question; until one
    /// exists, this number is a disclosure, not evidence. 0 when flood-capped.
    pub(crate) n_recruit_starts: usize,
    /// `run_a`/`run_b` re-measured against each gene's padded REFERENCE window
    /// (`--reference`): a contig k-mer counts only where it occurs exactly once in the
    /// gene's own window, never in the partner's, and inside a placement of that window
    /// that survives `anatomy::decompose`'s query-coverage competition (see
    /// `anatomy::arm_ref_runs` for why all three restrictions are load-bearing —
    /// homology, tandem repeats, and low-complexity indel shadows). The index's
    /// k-mer set is depleted at build time, so a real arm lying in a depleted stretch of
    /// its gene can carry almost no INDEXED k-mers; this is the same statistic with the
    /// depletion taken out. Measured only for junction contigs whose weaker indexed run
    /// is under the `shortarm` floor — `None` everywhere else, which is "not measured",
    /// not zero, and must not be rendered as it.
    pub(crate) run_ref_a: Option<usize>,
    pub(crate) run_ref_b: Option<usize>,
    /// Whether the contig's own sequence is ONE locus rather than a junction
    /// (`contig_geometry::one_locus_either`): `Some(true)` when a gene's reference spells it to
    /// the contig's end or explains it across the junction at least as well as the junction does,
    /// `Some(false)` when the junction explains it strictly better and neither gene's reference
    /// runs to the end, `None` when that cannot be read (no `--reference`, or a run not placed
    /// and the other gene's walk says nothing). Feeds the `nobreakpoint` verdict.
    pub(crate) one_locus: Option<bool>,
    /// Whether either of the contig's walls is NA (`contig_geometry::Geometry::wall_na`): the
    /// junction TSV's `breakpoint_a`/`breakpoint_b` for the junction it represents. `None` when
    /// no wall was read (no `--reference`, an index without gene strands), which is not a
    /// missing wall. Feeds the `wall_na` verdict.
    pub(crate) wall_na: Option<bool>,
}

impl ContigEvidence {
    /// Independent molecules for the support floor: the SMALLER of what position says and what
    /// the tag says.
    ///
    /// Both are lower bounds on how many distinct originals a contig rests on, under
    /// assumptions that fail differently — position collapses when independent molecules shear
    /// alike, the tag collapses when two molecules collide on a short UMI — so the smaller is
    /// the honest one. `n_footprints` alone was originally chosen as "the conservative count",
    /// which holds only while position grouping merges copies correctly.
    ///
    /// The failure it closes reads `n_footprints=3, n_umis=1`: one molecule counted three
    /// times, which is exactly what the tag exists to catch. A true call whose tag count reads
    /// below its footprints by a collision or two loses only that difference; the minimum only
    /// bites where the two counts disagree badly, which is where one of them is wrong.
    ///
    /// UNTAGGED MOLECULES COUNT AS THEMSELVES. `n_umis` counts distinct tags among the molecules
    /// that HAVE one; a molecule with no tag cannot be shown to duplicate anything, so it adds
    /// one. Without that, a contig of one tagged and four untagged molecules would score 1.
    ///
    /// With no UMIs anywhere this is `n_footprints` exactly, so untagged data behaves as before.
    pub(crate) fn independent(&self) -> usize {
        // The one rule for a contig's own fragments (`fusion_junctions::independent_count`).
        let base = crate::fusion_junctions::independent_count(
            self.n_footprints,
            self.n_umis,
            self.n_no_umi,
        );
        // Recruited molecules (`--second-pass`) were never in the position/tag sets the
        // minimum is taken over — they are additional evidence, counted after it by place and
        // tag among themselves (`fusion_junctions::recruit_molecules`).
        base + self.n_recruited
    }
}

/// The library's fragment lengths, measured alignment-free on the sample's own junction contigs.
///
/// A fragment is measured when its two mates both place on one junction contig of its pair (the
/// reads the contig's evidence is measured over: read-through clipped, at least
/// `MIN_SPANNING_ANCHOR_KMERS` agreeing, on opposite strands, as a fragment's two ends read): its
/// length is the contig-space extent of the two, from the first mate's start to the other's end.
/// Once per fragment, on the first contig that measures it (pairs and contigs in their fixed
/// order). No `TLEN`: a chimeric fragment's mates align to two loci and its `TLEN` is 0 or
/// nonsense, and these are exactly the fragments a fusion contig carries.
///
/// Contig space censors long fragments (one longer than the contig cannot place both mates), so
/// the median errs short. Its one consumer, the `A::B::A'` linking check (`anatomy::LinkReach`),
/// then errs toward `undetermined`, the honest direction.
#[derive(Default, Debug, Clone)]
pub(crate) struct LibraryFragments {
    seen: std::collections::HashSet<String>,
    lens: Vec<usize>,
}

impl LibraryFragments {
    /// Measure the fragments among one contig's read placements (`spanning_molecules_detail`).
    pub(crate) fn add(&mut self, rows: &[crate::fusion_junctions::ReadPlacement<'_>]) {
        let mut by: HashMap<&str, Vec<&crate::fusion_junctions::ReadPlacement<'_>>> =
            HashMap::new();
        for r in rows.iter().filter(|r| r.placed) {
            by.entry(r.name).or_default().push(r);
        }
        let mut names: Vec<&str> = by.keys().copied().collect();
        names.sort_unstable();
        for n in names {
            let rs = &by[n];
            let [x, y] = rs.as_slice() else { continue };
            if (x.mate, y.mate) != (1, 2) && (x.mate, y.mate) != (2, 1) {
                continue;
            }
            if x.orient == y.orient || self.seen.contains(n) {
                continue;
            }
            let len = x.ext_hi.max(y.ext_hi) - x.ext_lo.min(y.ext_lo);
            if len > 0 {
                self.seen.insert(n.to_string());
                self.lens.push(len as usize);
            }
        }
    }

    pub(crate) fn n(&self) -> usize {
        self.lens.len()
    }

    /// The median length (the lower of the two middle values on an even count); `None` when no
    /// fragment was measured.
    pub(crate) fn median(&self) -> Option<usize> {
        let mut v = self.lens.clone();
        v.sort_unstable();
        (!v.is_empty()).then(|| v[(v.len() - 1) / 2])
    }
}

/// Measure every contig's claimed evidence, once.
#[allow(clippy::too_many_arguments)]
pub(super) fn contig_evidence_from<HS: std::hash::BuildHasher + Sync>(
    assembled: &HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    report_reads: &HashMap<(u32, u32), Vec<crate::fusion_report::ReadMeta>>,
    coherent_qnames: &std::collections::HashSet<String>,
    k: usize,
    ref_kmers: Option<&crate::reference_kmers::ReferenceKmers>,
    // Where to explain these numbers, if asked. Written HERE because this is where they are
    // made: a diagnostic derived from a second walk could disagree with the counts it explains.
    //
    // No contig_filter column: the verdict is computed FROM these metrics, so it does not exist
    // yet. Join to the contigs FASTA on (sample, pair, contig) for it rather than duplicating a
    // derived value that could then disagree.
    molecules_out: Option<&mut dyn std::io::Write>,
    molecules_min_span: usize,
    index: &FusionIndex<HS>,
    sample_id: &str,
    // Marker sets and fragment labels, measured once by `label_all`. Passed in rather than
    // recomputed so the counts written here describe the same labelling the metrics used.
    marks: &HashMap<(u32, u32), Vec<ContigMarkers>>,
    // `--marker-support`: spanning molecules labelled `Foreign` are dropped BEFORE any count
    // is taken. Before dedup deliberately — the floor counts molecules, the labels name
    // fragments, and subtracting fragment tallies from molecule counts would double-remove
    // a foreign fragment that deduplicates with a member one.
    marker_support: bool,
    geometry: &super::contig_geometry::Geometry,
    // The library's fragment lengths, measured from the same read placements (`LibraryFragments`).
    library: &mut LibraryFragments,
    // `--junction-straddle-max-insert`: the longest molecule a straddling pair may imply and
    // still span (`fusion_junctions::SpanTarget`).
    straddle_max_insert: i64,
) -> Result<HashMap<(u32, u32), Vec<ContigEvidence>>> {
    use std::io::Write;
    let no_reads: Vec<crate::fusion_report::ReadMeta> = Vec::new();
    let mut mout = molecules_out;
    if let Some(w) = mout.as_mut() {
        writeln!(
            w,
            "sample_id\tgene_a\tgene_b\tcontig\tqname\tumi\tmate\tplaced\tvotes\toff\t\
             ext_lo\text_hi\tfrag_plo\tfrag_phi\tfrag_umi\tfp_group\tstart_group"
        )?;
    }
    let mut out: HashMap<(u32, u32), Vec<ContigEvidence>> = HashMap::new();
    // Sorted, so the diagnostic is byte-stable across runs rather than in HashMap order.
    let mut pairs: Vec<&(u32, u32)> = assembled.keys().collect();
    pairs.sort_unstable();
    let mut prog = StageProgress::new("contig evidence", pairs.len());
    for pk in pairs {
        prog.tick();
        let contigs = &assembled[pk];
        let rd = report_reads.get(pk).unwrap_or(&no_reads);
        // Contigs compete for reads before anything is measured. Without this every contig
        // of the pair saw every read, so a read whose k-mers built one contig also counted
        // toward another's spanning support and dumped its mismatches there.
        //
        // The reads compete CLIPPED, exactly as in `label_all` and the mismatch measurement. A
        // read-through tail mismatches a contig that runs past the insert end and overhangs one
        // that ends there, so the whole read can prefer a different contig than its insert does;
        // competing whole reads here sent a molecule's support to a contig its labels never
        // examined it against, where `--marker-support` could not see it.
        let cseqs: Vec<&[u8]> = contigs.iter().map(|c| c.seq.as_slice()).collect();
        let rseqs: Vec<&[u8]> = rd.iter().map(|r| r.clip.apply(&r.seq)).collect();
        let owned = crate::fusion_report::assign_reads_to_contigs(&cseqs, &rseqs, k);
        let mut ev: Vec<ContigEvidence> = Vec::with_capacity(contigs.len());
        for (ci, c) in contigs.iter().enumerate() {
            use crate::fusion_assembly::{longest_gene_run, KmerGene};
            // Measured on EVERY contig, junction or not — an arm contig legitimately
            // has a zero-length opposite arm, and the verdict only consults these
            // where there is a junction to have two arms of.
            let run_a = longest_gene_run(&c.kmer_genes, KmerGene::A);
            let run_b = longest_gene_run(&c.kmer_genes, KmerGene::B);
            // On EVERY contig, junction or not: an arm contig made of sequence the
            // genome does not have is exactly as interesting as a junction one, and
            // more likely to be the assembly artifact.
            let novelty = ref_kmers.map(|rk| crate::reference_kmers::contig_novelty(&c.seq, k, rk));
            let cm = marks.get(pk).and_then(|v| v.get(ci));
            let n_marker = cm.map_or(0, |m| m.markers.len());
            let n_member = cm.map_or(0, |m| m.n_member);
            let n_foreign = cm.map_or(0, |m| m.n_foreign);
            let n_unknown = cm.map_or(0, |m| m.n_unknown);
            let Some(jx) = c.junction_pos else {
                ev.push(ContigEvidence {
                    run_a,
                    run_b,
                    novelty,
                    n_marker,
                    n_member,
                    n_foreign,
                    n_unknown,
                    ..Default::default()
                });
                continue;
            };
            // Spanning is covering the junction's wall interval, read from sequence; `jx` only
            // where no interval was read (`SpanTarget`). The same rule the second pass's
            // pass-1 molecules and the junction rows count with (audit 6, C6-113).
            let target = crate::fusion_junctions::SpanTarget::of(
                jx,
                geometry.contig(*pk, ci).junction_interval,
            );
            let (mols, reads) = crate::fusion_junctions::spanning_molecules_detail(
                &c.seq,
                target,
                owned[ci].iter().map(|&j| &rd[j]),
                k,
                straddle_max_insert,
            );
            library.add(&reads);
            // `--marker-support`: a molecule whose bases contradict the contig at one of its
            // private k-mers is evidence AGAINST it and must not be counted as a molecule
            // vouching for it. Same rule as the mismatch rate's `--marker-metrics` filter,
            // applied to the molecule set every count below derives from — so the verdict,
            // the FASTA, the TSV and the report all describe the same population.
            let n_all = mols.len();
            let mols: Vec<_> = mols
                .into_iter()
                .filter(|(n, _)| ContigMarkers::counts(cm, marker_support, n))
                .collect();
            let n_span_foreign = n_all - mols.len();
            let n_coherent = mols
                .iter()
                .filter(|(n, _)| coherent_qnames.contains(*n))
                .count();
            // One locus or a junction, from the contig's own sequence (`contig_geometry`).
            let one_locus = geometry.contig(*pk, ci).one_locus;
            let wall_na = geometry.wall_na(*pk, ci);
            let fps: Vec<_> = mols.iter().map(|(_, f)| f.clone()).collect();
            // From the SAME molecule set every other number here uses.
            let (n_umis, n_no_umi) = crate::fusion_junctions::umi_diversity(&fps);
            let (d, t) = crate::fusion_junctions::dedup_molecules(&fps);
            let (n_footprints, n_starts) = crate::fusion_junctions::footprint_diversity(&fps);

            // Bounded, not sampled: contigs BELOW the threshold are skipped wholesale, so a
            // contig that appears at all appears completely. A row limit would truncate one
            // contig's rows mid-way and the recomputed counts would silently disagree.
            if t >= molecules_min_span {
                if let Some(w) = mout.as_mut() {
                    // The group IDs come from the same helper the counts do, so the rows explain
                    // the numbers rather than offering a second opinion about them.
                    let (fp_g, st_g) = crate::fusion_junctions::footprint_group_ids(&fps);
                    // Positions in the contig as written (audit 7 C7-062): `off` is the read's
                    // leading base and the extents half-open spans of the written contig.
                    let cf = super::frame::ContigFrame::new(
                        geometry.contig(*pk, ci).five_prime,
                        c.seq.len(),
                    );
                    let mol_at: HashMap<&str, usize> = mols
                        .iter()
                        .enumerate()
                        .map(|(mi, (n, _))| (*n, mi))
                        .collect();
                    for r in &reads {
                        // A read whose molecule did not span the junction has no roll-up to show;
                        // `-` rather than a number, because 0 is a position.
                        let m = mol_at.get(r.name).map(|&mi| (&fps[mi], fp_g[mi], st_g[mi]));
                        // A read with no placement (`orient` `.`) has no position to move.
                        let (off, ext_lo, ext_hi) = if r.orient == '.' {
                            (r.off, r.ext_lo, r.ext_hi)
                        } else {
                            let (lo, hi) = cf.span((r.ext_lo, r.ext_hi));
                            (cf.read_start(r.off, r.len), lo, hi)
                        };
                        let (plo, phi, mumi, fg, sg) = match m {
                            Some((f, fg, sg)) => {
                                let (plo, phi) = cf.span((f.plo, f.phi));
                                (
                                    plo.to_string(),
                                    phi.to_string(),
                                    f.umi.clone(),
                                    fg.to_string(),
                                    sg.to_string(),
                                )
                            }
                            None => (
                                "-".into(),
                                "-".into(),
                                String::new(),
                                "-".into(),
                                "-".into(),
                            ),
                        };
                        writeln!(
                        w,
                        "{sample_id}\t{}\t{}\t{ci}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{plo}\t{phi}\t{mumi}\t{fg}\t{sg}",
                        index.gene_names[pk.0 as usize],
                        index.gene_names[pk.1 as usize],
                        r.name,
                        r.umi,
                        r.mate,
                        u8::from(r.placed),
                        r.votes,
                        off,
                        ext_lo,
                        ext_hi,
                    )?;
                    }
                }
            }

            ev.push(ContigEvidence {
                // `--second-pass` fills the recruit fields in later, in mod.rs
                n_recruited: 0,
                n_recruit_raw: 0,
                n_recruit_starts: 0,
                n_span: Some(t),
                n_coherent,
                n_dedup: Some(d),
                dup_ratio: (t > 0).then(|| 1.0 - (d as f64 / t as f64)),
                run_a,
                run_b,
                n_footprints,
                n_starts,
                n_umis,
                n_no_umi,
                novelty,
                n_marker,
                n_member,
                n_foreign,
                n_unknown,
                n_span_foreign,
                one_locus,
                wall_na,
                // Filled in later, in mod.rs, and only for junction contigs whose weaker
                // indexed run is under the shortarm floor — the window fetch is not free.
                run_ref_a: None,
                run_ref_b: None,
            });
        }
        out.insert(*pk, ev);
    }
    prog.finish();
    Ok(out)
}

#[cfg(test)]
mod independent_molecule_tests {
    use super::ContigEvidence;

    fn ev(n_footprints: usize, n_umis: Option<usize>, n_no_umi: usize) -> ContigEvidence {
        ContigEvidence {
            n_footprints,
            n_umis,
            n_no_umi,
            ..Default::default()
        }
    }

    /// The failure shape: a contig reading `n_footprints=3, n_umis=1`. One molecule counted
    /// three times.
    #[test]
    fn one_molecule_counted_three_times_scores_one() {
        assert_eq!(ev(3, Some(1), 0).independent(), 1);
    }

    /// And the calls it must not touch: a deep contig whose tag count reads one or two lower
    /// (two molecules colliding on a short UMI) loses the difference and stays far above any
    /// floor. Synthetic values.
    #[test]
    fn a_deep_true_call_loses_only_the_difference() {
        assert_eq!(ev(50, Some(48), 0).independent(), 48);
        assert_eq!(ev(30, Some(29), 0).independent(), 29);
    }

    /// The common case: more tags than positions, because molecules sharing a
    /// footprint still carry distinct UMIs. Position is then the binding constraint and the
    /// count is unchanged from before this existed.
    #[test]
    fn more_tags_than_positions_changes_nothing() {
        assert_eq!(ev(6, Some(40), 0).independent(), 6);
    }

    /// An untagged molecule cannot be shown to duplicate anything, so it counts as itself.
    /// Without this a contig of one tagged and four untagged molecules would score 1 and be
    /// rejected on evidence that was never in conflict.
    #[test]
    fn untagged_molecules_count_as_themselves() {
        assert_eq!(ev(5, Some(1), 4).independent(), 5);
        // Partially tagged, and the tag still binds where it genuinely says less.
        assert_eq!(ev(5, Some(1), 1).independent(), 2);
    }

    /// No UMI anywhere degrades to the previous behaviour exactly — untagged data must not
    /// change at all.
    #[test]
    fn untagged_data_behaves_as_it_did_before() {
        assert_eq!(ev(4, None, 4).independent(), 4);
        assert_eq!(ev(0, None, 0).independent(), 0);
    }
}
