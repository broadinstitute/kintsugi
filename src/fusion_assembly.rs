//! De Bruijn assembly of a fusion's supporting reads into a junction contig.
//!
//! # Why this exists
//!
//! The caller reports *where* a junction is (a breakpoint coordinate) and *which* reads cross
//! it, but never the junction *sequence*. A reference-spliced contig — reference up to
//! `breakpoint_a` concatenated with reference from `breakpoint_b` — is cheap but assumes a clean
//! cut, so it silently invents any microhomology or inserted bases at the join. Assembling the
//! reads themselves recovers what actually sits between the two genes. The motivating case is a
//! suspected 3-way / insertion event (`A::?::B`) whose true junction is unknown: a reference
//! splice would be confidently wrong there.
//!
//! # The trick: assemble at the index's k
//!
//! Contigs are built with the same k the index uses, so **every contig k-mer can be looked up to
//! its gene** via the same `kmer_to_gene` map the scan uses. The junction is then simply the
//! position where the per-k-mer gene label flips A→B — no separate breakpoint search, and the
//! same labelling the `FL` read track already uses.
//!
//! # Algorithm and its honest limits
//!
//! A greedy de Bruijn walk over canonical k-mers: count, for each k-mer, the supporting
//! OBSERVATIONS that carry it (see [`MIN_KMER_COVERAGE`]), seed at the first unused k-mer in
//! seed order, and extend both directions one base at a time, taking the next k-mer when it is
//! the only out-edge or strictly better covered than every other, and stopping at an exact
//! coverage tie, at a winner already used (by this contig, which stops a loop, or an earlier one),
//! or where no out-edge has coverage >= 2 (the only coverage floor; there is no separate cliff
//! threshold). By default (`--seed-novel-first`) the seed order puts k-mers the reference
//! genome does not contain first, then orders by coverage, highest first; with
//! `--seed-novel-first false` it is coverage order alone, starting at the highest-coverage k-mer
//! (see [`assemble_fusion_seeding_novel_first`]). [`assemble_fusion`] always seeds in coverage
//! order; the breakend path draws its arm contigs with it.
//! Assembly is strand-agnostic (canonical k-mers); the finished contig is oriented once, at the
//! end, by index lookup.
//!
//! This is deliberately NOT a repeat-resolving assembler. At a repeat (DUX4 lives in the D4Z4
//! macrosatellite) the walk stops at the first exact tie or used k-mer rather than guessing, so a repeat-embedded
//! side yields a short or truncated arm. That is the correct failure — a greedy walk that pushed
//! through a repeat would fabricate sequence. The clean case (a real junction with an insertion)
//! is exactly what it handles well.

use crate::kmer::kmer_iter;
use std::collections::{HashMap, HashSet};

/// Minimum k-mer coverage for a node to be walkable. 1 would chase single-read error tips; 2
/// requires a k-mer to be seen twice, which means two OBSERVATIONS: two independent molecules, or
/// both mates of one. Not a tuned specificity knob — a floor against singleton error k-mers,
/// below which "assembly" is just transcription of one noisy read.
///
/// # Coverage is counted per observation (C6-010)
///
/// Every coverage value the walk reads — this floor, the seed order, the strict-winner and tie
/// rules at a branch, `min_coverage`, the seam degrees — is the number of distinct observations
/// whose reads carry the k-mer. An observation is one molecule read from one of its two outer
/// ends: copies of one read (an unflagged duplicate, a same-UMI family member, a split family,
/// an untagged copy at the same footprint, the other duplex strand's read of the same end) are
/// ONE observation and add at most one unit per k-mer; a k-mer repeated inside one read counts
/// once. Which reads are one observation is the caller's to say (`observation` on the entry
/// points), by `fusions::molecules::assembly_observations`.
///
/// The two mates of one fragment are TWO observations, overlapping or not — even a fragment
/// shorter than the read length, whose mates (once the adapter read-through is clipped) cover
/// exactly the same bases. They read the molecule from its two ends: two independent
/// sequencing reads of the same bases, which is what "both mates of one" has always meant
/// here. So one molecule read from both ends can carry its own overlap to coverage 2; the copies
/// of one read cannot.
///
/// It used to count READS. An unflagged copy of a read then lifted that read's private k-mers
/// to coverage 2, so one read alone extended a contig arm — and cleared `shortarm`, moved the
/// junction offset and the anatomy — while every molecule count stayed the same: the verdict
/// depended on whether a duplicate was flagged.
const MIN_KMER_COVERAGE: u32 = 2;

/// A gene assigned to one k-mer of the contig, or neither.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum KmerGene {
    A,
    B,
    Neither,
}

/// One assembled contig plus its junction annotation.
#[derive(Clone, Debug)]
pub struct FusionContig {
    /// Assembled sequence, oriented 5'→3' (gene A's k-mers precede gene B's when both are present).
    pub seq: Vec<u8>,
    /// Minimum k-mer coverage along the contig, in OBSERVATIONS (see [`MIN_KMER_COVERAGE`]) — the
    /// weakest link, i.e. how well-supported the least-covered base is. A high value means the
    /// whole contig, junction included, is solid.
    pub min_coverage: u32,
    /// Per-k-mer gene label, length `seq.len() - k + 1`. Index `i` labels the k-mer at `seq[i..i+k]`.
    pub kmer_genes: Vec<KmerGene>,
    /// 0-based sequence offset of the first base of the first gene-B k-mer of the contig's
    /// junction. With `--junction-boundaries` (the default) that is the best-ranked A→B block
    /// boundary (`best_boundary_in`), whatever the unlabelled gap before it and whatever other
    /// transitions the contig carries; with `--junction-boundaries false`, the A→B transition of
    /// a contig whose A and B k-mers are disjoint (`find_junction`). `None` when there is no such
    /// boundary (a single-gene arm, or, under the legacy rule, interleaved blocks).
    pub junction_pos: Option<usize>,
    /// Length of the cov>=2 ASSEMBLED core, set the first time recruit extension grows
    /// the contig — the boundary between sequence vouched for by two observations (coverage
    /// counts observations, see [`MIN_KMER_COVERAGE`]) and sequence carried by extension reads.
    /// `None` while the contig is pure assembly. Disclosed as `len_core` on the FASTA.
    ///
    /// (Single-read ORGANIC tail extension was prototyped and abandoned: measured, it
    /// added a median of about a dozen bases — the cov>=2 contig already sits at the
    /// read-evidence envelope — while inflating the second pass's C table enough to trip
    /// the flood cap on real recruit sets. Aligner-style contig width is reference
    /// padding, which is presentation, not evidence.)
    pub core_len: Option<usize>,
    /// The pair's contig (its ordinal) this one is the RECIPROCAL TWIN of (audit 7 C7-008): the
    /// same sequence reverse-complemented, so that its other join reads A->B and is its junction.
    /// A contig through both joins of a reciprocal translocation (`X | Y | X`, the `A::B::A'`
    /// shape) carries two DNA junctions; a contig has one junction, so it is emitted twice, once
    /// per join, and each join is judged, counted and written as its own ([`reciprocal_twin`]).
    /// `None` on every other contig.
    pub twin_of: Option<usize>,
    /// The contig's ordinal in its pair's contig list AS ASSEMBLED, which the assembly seams
    /// (`Seam::left`/`right`) name it by (audit 8 G3-5). Set once, when the pair is assembled
    /// (`fusions::assemble::assemble_all`), and carried with the contig through every later
    /// change to the list: a reciprocal twin inserted beside it shifts its position, not its ID;
    /// second-pass extension grows it in place. `None` on a contig made after assembly: a twin,
    /// and the contigs repooling rebuilds from a split (the split contig's ID goes with it, so a
    /// seam naming it is written as `contig_rebuilt`, never re-pointed at whatever now sits at
    /// that position).
    pub assembly_id: Option<usize>,
}

impl FusionContig {
    /// Extend the contig with `pre` (prepended) and/or `post` (appended) sequence and rebuild
    /// the per-k-mer gene labels. Used by `--second-pass` contig extension: recruit reads that
    /// exact-overlap a contig end carry the junction molecule past the point where the pass-1
    /// evidence ran out, and grafting their consensus on keeps the pileup honest — reads that
    /// genuinely continue the contig stop rendering as soft-clipped against an artifact of
    /// evidence depth.
    ///
    /// Orientation is never re-decided — extension adds sequence to an already-oriented contig,
    /// it does not re-open the A→B question — and the junction offset shifts by the prepended
    /// length. `min_coverage` is left alone: it describes the assembly walk, and the extension's
    /// provenance is disclosed separately (n_recruited on the FASTA header).
    pub fn extend(
        &mut self,
        pre: &[u8],
        post: &[u8],
        k: usize,
        gene_a: u32,
        gene_b: u32,
        lookup: &impl Fn(u64) -> Option<u32>,
    ) {
        if pre.is_empty() && post.is_empty() {
            return;
        }
        let mut seq = Vec::with_capacity(pre.len() + self.seq.len() + post.len());
        seq.extend_from_slice(pre);
        seq.extend_from_slice(&self.seq);
        seq.extend_from_slice(post);
        let n = if seq.len() >= k { seq.len() - k + 1 } else { 0 };
        self.kmer_genes = (0..n)
            .map(|i| match lookup(canonical(&seq[i..i + k])) {
                Some(g) if g == gene_a => KmerGene::A,
                Some(g) if g == gene_b => KmerGene::B,
                _ => KmerGene::Neither,
            })
            .collect();
        if let Some(jx) = self.junction_pos.as_mut() {
            *jx += pre.len();
        }
        self.seq = seq;
    }
}

/// Assemble the supporting reads of one fusion into junction contigs.
///
/// `reads` are the raw read sequences (as sequenced); mixed strand is fine. `observation[i]`
/// names the observation read `i` belongs to: reads with one id are one observation, and an
/// observation adds at most one to a k-mer's coverage (see [`MIN_KMER_COVERAGE`]). A read
/// `observation` does not name (all of them, for an empty slice) is an observation of its own. `gene_a` / `gene_b` are the fusion
/// pair's gene indices in the index's ordering. `lookup(kmer)` returns the gene index a canonical
/// k-mer maps to, or `None`.
///
/// Returns contigs sorted longest-first. A fusion with too little clean evidence yields an empty
/// vector rather than a garbage contig.
pub fn assemble_fusion<S: AsRef<[u8]>>(
    reads: &[S],
    observation: &[usize],
    k: usize,
    gene_a: u32,
    gene_b: u32,
    lookup: impl Fn(u64) -> Option<u32>,
    boundary_scan: bool,
) -> Vec<FusionContig> {
    assemble_inner(
        reads,
        observation,
        k,
        gene_a,
        gene_b,
        lookup,
        boundary_scan,
        |_| false,
    )
    .0
}

/// As [`assemble_fusion`], but SEEDS THE WALK FROM `is_novel` k-mers FIRST
/// (`--seed-novel-first`).
///
/// # The problem it addresses
///
/// Seeds are otherwise ordered by coverage, and the shared sequence downstream of a breakpoint
/// belongs to BOTH the rearranged allele and the wild-type one. The wild-type is the
/// better-covered of the two, so its walk reaches that sequence first, claims it, and the
/// rearranged walk then terminates against the `used` set — leaving two arms `k-1` apart and no
/// junction contig, on a path that is fully walkable end to end.
///
/// Seeding at a k-mer the reference does not contain starts the walk INSIDE the junction, so it
/// extends outward through both genes in one pass and the junction is never a boundary. The
/// wild-type allele is the one that fragments instead, which costs nothing here: no verdict is
/// computed from a wild-type contig.
///
/// # What it does not fix
///
/// It changes WHICH allele wins the k-mer partition, not the fact that there is one. Where two
/// rearranged alleles share sequence, or where the junction k-mers are not novel (a join whose
/// sequence happens to occur elsewhere in the genome), the same truncation returns. The partition
/// itself is what a `used`-set change would address.
#[allow(clippy::too_many_arguments)]
pub fn assemble_fusion_seeding_novel_first<S: AsRef<[u8]>>(
    reads: &[S],
    observation: &[usize],
    k: usize,
    gene_a: u32,
    gene_b: u32,
    lookup: impl Fn(u64) -> Option<u32>,
    boundary_scan: bool,
    is_novel: impl Fn(u64) -> bool,
) -> Vec<FusionContig> {
    assemble_inner(
        reads,
        observation,
        k,
        gene_a,
        gene_b,
        lookup,
        boundary_scan,
        is_novel,
    )
    .0
}

/// As [`assemble_fusion`], plus the `k-1` adjacencies between the contigs it emitted and the
/// graph degrees at each — see [`Seam`]. Separate entry point so the seam scan costs nothing on
/// the default path; the coverage map it needs dies with the assembly otherwise.
#[allow(clippy::too_many_arguments)]
pub fn assemble_fusion_with_seams<S: AsRef<[u8]>>(
    reads: &[S],
    observation: &[usize],
    k: usize,
    gene_a: u32,
    gene_b: u32,
    lookup: impl Fn(u64) -> Option<u32>,
    boundary_scan: bool,
    // Takes the seeding rule too, so `--fusion-seams-output` reports the seams of the assembly
    // that actually ran rather than of a different one.
    is_novel: impl Fn(u64) -> bool,
) -> (Vec<FusionContig>, Vec<Seam>) {
    let (contigs, cov) = assemble_inner(
        reads,
        observation,
        k,
        gene_a,
        gene_b,
        lookup,
        boundary_scan,
        is_novel,
    );
    let seams = find_seams(&contigs, &cov, k);
    (contigs, seams)
}

/// The assembly itself, handing back the coverage-filtered k-mer set so a caller that wants to
/// ask questions about the GRAPH (rather than about the contigs) can.
#[allow(clippy::too_many_arguments)]
fn assemble_inner<S: AsRef<[u8]>>(
    reads: &[S],
    // Read `i`'s observation; a read past its end is an observation of its own (see
    // `assemble_fusion`).
    observation: &[usize],
    k: usize,
    gene_a: u32,
    gene_b: u32,
    lookup: impl Fn(u64) -> Option<u32>,
    // How each contig's junction is located once assembled — see `annotate`.
    boundary_scan: bool,
    // `--seed-novel-first`: true for a k-mer the reference genome does not contain. Constantly
    // false through `assemble_fusion` and whenever `--seed-novel-first false`, which makes the
    // seed order — and therefore every contig — the plain coverage order exactly.
    is_novel: impl Fn(u64) -> bool,
) -> (Vec<FusionContig>, HashMap<u64, u32>) {
    // 1. Coverage over canonical k-mers, plus one witnessed forward spelling per canonical key so
    //    the walk can emit real bases. (Every occurrence of a canonical k-mer has the same two
    //    spellings — itself and its revcomp — so any witnessed forward form reconstructs correctly.)
    //
    //    THE RULE (C6-010): coverage is the number of distinct OBSERVATIONS carrying the k-mer
    //    (one molecule read from one end; see MIN_KMER_COVERAGE). An observation's k-mers are
    //    the union of its reads' k-mers, and it adds one to each, once — whether one read
    //    carries the k-mer twice or a copy of the read does. Reads are still visited in input
    //    order, so the spelling witnessed for each k-mer is the one it always was.
    let mut cov: HashMap<u64, u32> = HashMap::new();
    let mut fwd_spelling: HashMap<u64, u64> = HashMap::new();
    // (k-mer, observation) pairs already counted. The key keeps named observations (`true`)
    // apart from reads `observation` does not name, which are their own observations (`false`).
    let mut counted: HashSet<(u64, bool, usize)> = HashSet::new();
    for (i, read) in reads.iter().enumerate() {
        let read = read.as_ref();
        let (named, obs) = observation.get(i).map_or((false, i), |&o| (true, o));
        for (canon, pos) in kmer_iter(read, k) {
            if counted.insert((canon, named, obs)) {
                *cov.entry(canon).or_insert(0) += 1;
            }
            fwd_spelling
                .entry(canon)
                .or_insert_with(|| encode_kmer(&read[pos..pos + k]));
        }
    }
    cov.retain(|_, c| *c >= MIN_KMER_COVERAGE);
    if cov.is_empty() {
        return (Vec::new(), cov);
    }

    // 2. Greedy walk from each unused seed, in seed order, until the graph is consumed.
    let mut used: HashSet<u64> = HashSet::new();
    let mut seeds: Vec<(u64, u32)> = cov.iter().map(|(&kmer, &c)| (kmer, c)).collect();
    // Novel first (`--seed-novel-first`, the default), then coverage desc, then key asc so the
    // order is total and the output deterministic. With `is_novel` constantly false
    // (`--seed-novel-first false`) the first key vanishes and this is the coverage order exactly.
    seeds.sort_by(|a, b| {
        is_novel(b.0)
            .cmp(&is_novel(a.0))
            .then(b.1.cmp(&a.1))
            .then(a.0.cmp(&b.0))
    });

    // Per-k-mer gene label, read by the walk only at an exact coverage tie (see
    // `tie_toward_partner`).
    let label = |canon: u64| -> KmerGene {
        match lookup(canon) {
            Some(g) if g == gene_a => KmerGene::A,
            Some(g) if g == gene_b => KmerGene::B,
            _ => KmerGene::Neither,
        }
    };
    let mut contigs = Vec::new();
    for (seed, _) in seeds {
        if used.contains(&seed) {
            continue;
        }
        if let Some((contig, min_cov)) = walk_from(seed, k, &cov, &fwd_spelling, &mut used, &label)
        {
            let annotated = annotate(contig, min_cov, k, gene_a, gene_b, &lookup, boundary_scan);
            contigs.push(annotated);
        }
    }

    // A junction-spanning contig is always more interesting than a single-gene arm of the same
    // length, so break length ties toward the one with a junction.
    contigs.sort_by(|a, b| {
        b.seq
            .len()
            .cmp(&a.seq.len())
            .then(b.junction_pos.is_some().cmp(&a.junction_pos.is_some()))
    });
    (contigs, cov)
}

// ─── Seam diagnostic ──────────────────────────────────────────────────────────
//
// A SEAM is a place where two emitted contigs are `k-1` apart in the graph: the last k-mer of
// one and the first of the other overlap by `k-1`, so they are consecutive nodes and the
// sequence they describe is continuous. Two contigs come back instead of one because the walk
// that got there first consumed the shared node, and `best_extension` then stops rather than
// falling through — see the `used` guard there, which is correct and is not what this
// questions.
//
// The question this answers is what SHOULD have happened at that node, and the graph decides
// it: a node with one predecessor and one successor lies on a non-branching path, and a de
// Bruijn assembler's contract is to emit maximal non-branching paths. Splitting one is a
// traversal artefact. A node with more than one is a genuine branch — a fusion allele beside
// the normal one reads exactly like this — and stopping there is the honest answer, because
// nothing in the graph says which way to go.
//
// So this is the measurement that has to come before any merge: how many of these seams are
// non-branching (mergeable with no threshold and no read-count heuristic), and how many are
// branches (where merging would fabricate). EMIT-ONLY — it computes no verdict and changes no
// contig.

/// One `k-1` adjacency between two emitted contigs, with the graph degrees at the join.
#[derive(Clone, Debug)]
pub struct Seam {
    /// Index into the contig vector of the LEFT contig (the one whose tail is the overlap).
    pub left: usize,
    pub right: usize,
    /// The right contig had to be reverse-complemented for its head to meet the left's tail.
    pub right_rc: bool,
    /// Bases shared. Always `k-1` by construction; carried so the file can be checked.
    pub overlap: usize,
    /// Successors of the LEFT contig's last k-mer, over the same coverage-filtered k-mer set
    /// the walk used. `1` means the only way forward is the right contig.
    pub out_degree: u8,
    /// Predecessors of the RIGHT contig's first k-mer. `1` means the only way back is the left.
    pub in_degree: u8,
    /// Coverage of the two k-mers either side of the join, in observations (see
    /// [`MIN_KMER_COVERAGE`]), so a seam resting on the minimum can be told from one resting on a
    /// hundred observations.
    pub left_cov: u32,
    pub right_cov: u32,
}

impl Seam {
    /// Non-branching in both directions — the graph says these two contigs are one sequence, and
    /// merging asserts nothing the k-mers do not already say.
    pub fn is_unitig_seam(&self) -> bool {
        self.in_degree == 1 && self.out_degree == 1
    }
}

/// Neighbours of a `k-1` anchor that exist in `cov`, and the winner's coverage.
///
/// `to_right`: extend the anchor by one base on the right (successors); otherwise on the left
/// (predecessors). Canonical throughout, matching how `cov` is keyed, so a seam is found
/// whichever strand each contig was assembled on.
fn degree(anchor: &[u8], to_right: bool, k: usize, cov: &HashMap<u64, u32>) -> (u8, u32) {
    let mut n = 0u8;
    let mut best = 0u32;
    for &base in b"ACGT" {
        let mut window = Vec::with_capacity(k);
        if to_right {
            window.extend_from_slice(anchor);
            window.push(base);
        } else {
            window.push(base);
            window.extend_from_slice(anchor);
        }
        if let Some(&c) = cov.get(&canonical(&window)) {
            n += 1;
            best = best.max(c);
        }
    }
    (n, best)
}

/// Every `k-1` adjacency among these contigs, with the degrees at each join.
///
/// Both orientations of the right contig are tested, because two arms of one junction are
/// routinely assembled on opposite strands. Only the FIRST orientation that meets is reported
/// for a given ordered pair — a contig cannot join another twice at the same end.
pub fn find_seams(contigs: &[FusionContig], cov: &HashMap<u64, u32>, k: usize) -> Vec<Seam> {
    if k < 2 {
        return Vec::new();
    }
    let ov = k - 1;
    let mut out = Vec::new();
    for (i, a) in contigs.iter().enumerate() {
        if a.seq.len() < k {
            continue;
        }
        for (j, b) in contigs.iter().enumerate() {
            if i == j || b.seq.len() < k {
                continue;
            }
            for rcb in [false, true] {
                let bseq = if rcb {
                    crate::fusions::revcomp(&b.seq)
                } else {
                    b.seq.clone()
                };
                if a.seq[a.seq.len() - ov..] != bseq[..ov] {
                    continue;
                }
                // The join: the left's last k-mer, and the right's first. They share the `ov`
                // anchor, so the degrees are taken about that anchor.
                let anchor = &a.seq[a.seq.len() - ov..];
                let (out_degree, right_cov) = degree(anchor, true, k, cov);
                let (in_degree, _) = degree(anchor, false, k, cov);
                let left_cov = cov
                    .get(&canonical(&a.seq[a.seq.len() - k..]))
                    .copied()
                    .unwrap_or(0);
                out.push(Seam {
                    left: i,
                    right: j,
                    right_rc: rcb,
                    overlap: ov,
                    out_degree,
                    in_degree,
                    left_cov,
                    right_cov,
                });
                break;
            }
        }
    }
    out
}

/// Greedy bidirectional extension. The seed's forward spelling anchors the frame; extension
/// appends/prepends the neighbour that is the only out-edge or strictly better covered than
/// every other, stopping at an exact coverage tie, at a winner already used (by an earlier contig,
/// or by this one: a loop), or where no out-edge has coverage >= 2. An exact coverage tie is resolved
/// only by [`tie_toward_partner`], which needs to see a gene k-mer behind the contig end; so the
/// two ends are extended in alternation until neither moves, letting a walk seeded inside the
/// junction straddle (the `--seed-novel-first` seed) resolve a tie at one end once the other end
/// has reached its gene. Every other stop is permanent, so where no tie is resolved the second
/// round extends nothing and the contig is what one right-then-left pass produced.
fn walk_from(
    seed: u64,
    k: usize,
    cov: &HashMap<u64, u32>,
    fwd_spelling: &HashMap<u64, u64>,
    used: &mut HashSet<u64>,
    label: &impl Fn(u64) -> KmerGene,
) -> Option<(Vec<u8>, u32)> {
    let mut seq: Vec<u8> = decode_kmer(fwd_spelling[&seed], k);
    let mut min_cov = cov[&seed];
    // The canonical keys on THIS contig. Every k-mer added here is added to `used` too, so in the
    // walk's own checks `local` is a subset of `used`; it matters in the tie look-ahead
    // (`steps_to_gene`), which ignores `used` but must still refuse a loop onto this contig.
    let mut local: HashSet<u64> = HashSet::from([seed]);
    used.insert(seed);

    let step = |seq: &[u8], to_right: bool, used: &HashSet<u64>, local: &HashSet<u64>| {
        let anchor = if to_right {
            &seq[seq.len() - (k - 1)..]
        } else {
            &seq[..k - 1]
        };
        best_extension(anchor, to_right, k, cov, used, local)
            .or_else(|| tie_toward_partner(seq, to_right, k, cov, used, local, label))
    };
    loop {
        let before = seq.len();
        // Extend to the right: current suffix (k-1 bases) + one new base.
        while let Some((base, canon)) = step(&seq, true, used, &local) {
            seq.push(base);
            used.insert(canon);
            local.insert(canon);
            min_cov = min_cov.min(cov[&canon]);
        }
        // Extend to the left: one new base + current prefix (k-1 bases).
        while let Some((base, canon)) = step(&seq, false, used, &local) {
            seq.insert(0, base);
            used.insert(canon);
            local.insert(canon);
            min_cov = min_cov.min(cov[&canon]);
        }
        if seq.len() == before {
            break;
        }
    }

    // A contig no longer than a single k-mer carried no assembly signal.
    if seq.len() > k {
        Some((seq, min_cov))
    } else {
        None
    }
}

/// The out-edges of a `k-1` anchor that have coverage, best-covered first.
fn out_edges(
    anchor: &[u8],
    to_right: bool,
    k: usize,
    cov: &HashMap<u64, u32>,
) -> Vec<(u8, u64, u32)> {
    let mut candidates: Vec<(u8, u64, u32)> = Vec::with_capacity(4);
    for &base in b"ACGT" {
        let mut window = Vec::with_capacity(k);
        if to_right {
            window.extend_from_slice(anchor);
            window.push(base);
        } else {
            window.push(base);
            window.extend_from_slice(anchor);
        }
        let canon = canonical(&window);
        if let Some(&c) = cov.get(&canon) {
            candidates.push((base, canon, c));
        }
    }
    candidates.sort_by_key(|c| std::cmp::Reverse(c.2));
    candidates
}

/// Resolve an EXACT coverage tie at the contig end, when — and only when — the tie is inside a
/// junction straddle and every way forward leads into the partner gene.
///
/// # The case
///
/// A junction contig needs a full partner k-mer after the transition. When half of a fusion's
/// molecules carry one base difference within `k - 1` bases past the junction (a subclonal
/// variant, a shared consensus error), the walk meets two out-edges of equal coverage while its
/// last k-mers still straddle the join, stops there by the tie rule, and no contig of the pair
/// holds both genes: a fusion with enough molecules to pass every gate reads `nocontig`.
///
/// # The rule
///
/// Take a tied edge only if all three hold:
///
/// 1. The contig end lies in a straddle: its last k-mer is neither gene's, and the run of such
///    k-mers at this end is at most `k - 1` long and directly follows a k-mer of one of the
///    pair's genes, X. The walk is already part-way across a transition out of X.
/// 2. EVERY out-edge of the node (not only the tied ones), followed along strict-winner or sole
///    edges for at most `2k` steps, reaches a k-mer of the other gene Y before any k-mer of X.
///    `2k` bounds a single-base difference (unlabelled for `k` k-mers) plus the rest of the
///    straddle (at most `k - 1`). The look-ahead reads the coverage graph only and ignores what
///    earlier walks consumed — that is traversal state, not graph structure — but a branch that
///    ties again, dead-ends, or loops onto this contig does not count as reaching Y.
/// 3. Among the edges TIED at the top coverage, one reaches Y in strictly fewer steps than the
///    other tied edges: the branch whose sequence the index confirms as partner sequence first,
///    i.e. the reference-matching allele when two alleles tie. Equal steps still stop. An edge
///    below the top coverage is never chosen, even when it reaches Y sooner: the rule resolves
///    the tie, it does not override coverage.
///
/// The chosen edge is then taken exactly as a strict winner is, refused if consumed.
///
/// # Why this cannot fabricate a join
///
/// The tie-break never decides WHETHER the walk crosses into the partner: condition 2 requires
/// every way forward to lead there, so a node where one edge stays in X — sequence shared between
/// the two genes, the shape of a greedy walk crossing a shared (k-1)-mer into a join no read
/// makes — still stops. The step taken is one de Bruijn edge with coverage >= 2 that the strict
/// rule would take if its coverage were one higher; it decides only WHICH partner continuation the
/// contig carries, and the other allele's reads still place on it with their one difference. A
/// tie deeper than `k - 1` k-mers into unlabelled sequence (a long insertion, a repeat) is left
/// alone; resolving ties in general needs read threading.
fn tie_toward_partner(
    seq: &[u8],
    to_right: bool,
    k: usize,
    cov: &HashMap<u64, u32>,
    used: &HashSet<u64>,
    local: &HashSet<u64>,
    label: &impl Fn(u64) -> KmerGene,
) -> Option<(u8, u64)> {
    let anchor = if to_right {
        &seq[seq.len() - (k - 1)..]
    } else {
        &seq[..k - 1]
    };
    let candidates = out_edges(anchor, to_right, k, cov);
    match candidates.as_slice() {
        [(_, _, top), (_, _, second), ..] if top == second => {}
        _ => return None,
    }
    // 1. The end's k-mers, from the end inward: a run of at most k-1 unlabelled k-mers, then X.
    let n = seq.len() + 1 - k;
    let kmer_at_end = |i: usize| -> &[u8] {
        if to_right {
            &seq[seq.len() - k - i..seq.len() - i]
        } else {
            &seq[i..i + k]
        }
    };
    let x = (0..k.min(n))
        .map(|i| label(canonical(kmer_at_end(i))))
        .enumerate()
        .find(|(_, g)| *g != KmerGene::Neither)
        .and_then(|(i, g)| (i > 0).then_some(g))?;
    let y = if x == KmerGene::A {
        KmerGene::B
    } else {
        KmerGene::A
    };
    // 2. Every edge reaches Y first, within 2k steps.
    // 3. ... and the soonest is chosen among the edges tied at the top coverage only.
    let top = candidates[0].2;
    let mut best: Option<(usize, u8, u64)> = None;
    let mut best_is_unique = false;
    for &(base, canon, c) in &candidates {
        let steps = steps_to_gene(anchor, base, to_right, k, cov, local, label, x, y)?;
        if c < top {
            continue;
        }
        match best {
            Some((b, _, _)) if steps > b => {}
            Some((b, _, _)) if steps == b => best_is_unique = false,
            _ => {
                best = Some((steps, base, canon));
                best_is_unique = true;
            }
        }
    }
    // A unique soonest tied edge, taken like any other: never a consumed one.
    let (_, base, canon) = best.filter(|_| best_is_unique)?;
    if used.contains(&canon) || local.contains(&canon) {
        return None;
    }
    Some((base, canon))
}

/// Steps along `anchor` + `base` and its strict-winner continuation until a k-mer of gene `y`
/// (`Some(steps)`, the first edge counting 1), or `None` on a k-mer of gene `x`, a tie, a dead end,
/// a loop, or `2k` steps without reaching `y`.
fn steps_to_gene(
    anchor: &[u8],
    base: u8,
    to_right: bool,
    k: usize,
    cov: &HashMap<u64, u32>,
    local: &HashSet<u64>,
    label: &impl Fn(u64) -> KmerGene,
    x: KmerGene,
    y: KmerGene,
) -> Option<usize> {
    let mut window: Vec<u8> = if to_right {
        [anchor, &[base][..]].concat()
    } else {
        [&[base][..], anchor].concat()
    };
    let mut seen: HashSet<u64> = HashSet::new();
    for steps in 1..=2 * k {
        let canon = canonical(&window);
        if local.contains(&canon) || !seen.insert(canon) {
            return None;
        }
        match label(canon) {
            g if g == y => return Some(steps),
            g if g == x => return None,
            _ => {}
        }
        let next_anchor = if to_right {
            window[1..].to_vec()
        } else {
            window[..k - 1].to_vec()
        };
        let next = match out_edges(&next_anchor, to_right, k, cov).as_slice() {
            [(b, _, _)] => *b,
            [(b, _, top), (_, _, second), ..] if top > second => *b,
            _ => return None,
        };
        window = if to_right {
            [&next_anchor[..], &[next][..]].concat()
        } else {
            [&[next][..], &next_anchor[..]].concat()
        };
    }
    None
}

/// The best single-base extension of `anchor` (a k-1 mer) in the given direction.
///
/// Forms the four candidate k-mers, resolves the branch over every out-edge that has coverage,
/// and returns the winner — but only if that winner is still available to this walk.
///
/// **Order matters here, and getting it wrong fabricates sequence.** Ambiguity is a property of
/// the de Bruijn node, not of what this particular walk has already consumed, so `used`/`local`
/// must be applied only AFTER the branch is resolved. This function used to `continue` past
/// used/local candidates while collecting them, which removed them before the branch test could
/// see them: at a node with two out-edges whose dominant edge had been taken by an earlier,
/// higher-coverage contig, the surviving minority edge became the lone candidate and was
/// returned as "unambiguous". The walk then joined two arms that co-occur in no read, and
/// `find_junction` happily reported a junction in the fabricated contig because its A/B blocks
/// are disjoint. Now a consumed dominant edge ENDS the walk instead of demoting it to a sibling.
///
/// Note the deliberate `top > second` rule: a strictly-higher-coverage edge is taken, so only an
/// exact tie stops the walk. That is weaker than "stop at the first branch" — it is a coverage
/// call, not a guess between equals — and it is what the caller's `min_coverage` floor is for.
/// The one tie the walk resolves, inside a junction straddle with every edge leading into the
/// partner gene, is decided separately by [`tie_toward_partner`]; this function still stops.
fn best_extension(
    anchor: &[u8],
    to_right: bool,
    k: usize,
    cov: &HashMap<u64, u32>,
    used: &HashSet<u64>,
    local: &HashSet<u64>,
) -> Option<(u8, u64)> {
    let candidates = out_edges(anchor, to_right, k, cov);
    let (base, canon) = match candidates.as_slice() {
        [] => return None,
        [(base, canon, _)] => (*base, *canon),
        [(base, canon, top), (_, _, second), ..] if top > second => (*base, *canon),
        _ => return None, // ambiguous branch — stop honestly
    };
    // The branch is resolved. If its winner is already spoken for, this walk ends — it must not
    // fall through to a lower-coverage sibling that no read actually joins to this anchor.
    if used.contains(&canon) || local.contains(&canon) {
        return None;
    }
    Some((base, canon))
}

/// Orient the contig 5'→3' by index lookup and locate the A→B junction.
///
/// `boundary_scan` selects how both of those are decided (`--junction-boundaries`):
///
/// - `false` — the rule before the boundary scan, kept for `--junction-boundaries false` (the
///   scan is on by default). Orientation from the mean k-mer index of each gene's windows,
///   then `find_junction`'s global disjointness test.
/// - `true` — enumerate boundaries and take the best one, in whichever orientation supplies
///   it. This subsumes the centroid comparison rather than sitting beside it: a centroid is a
///   proxy for block order and is defeated by any B…A…B sandwich, where one gene has mass at
///   both ends and its mean lands in the middle next to the other's.
fn annotate(
    mut seq: Vec<u8>,
    min_coverage: u32,
    k: usize,
    gene_a: u32,
    gene_b: u32,
    lookup: &impl Fn(u64) -> Option<u32>,
    boundary_scan: bool,
) -> FusionContig {
    let label_at = |seq: &[u8], i: usize| -> KmerGene {
        match lookup(canonical(&seq[i..i + k])) {
            Some(g) if g == gene_a => KmerGene::A,
            Some(g) if g == gene_b => KmerGene::B,
            _ => KmerGene::Neither,
        }
    };
    let n = seq.len() - k + 1;
    if boundary_scan {
        // Orientation by evidence: the contig is strand-agnostic, so a B→A transition in this
        // strand is an A→B transition in the other. Rank the best candidate of each direction
        // and flip only if the reverse one wins outright. Both are ranked on the SAME forward
        // track, which is sound because reverse-complementing reverses the order of the runs
        // without changing their lengths.
        let fwd = (0..n).map(|i| label_at(&seq, i)).collect::<Vec<_>>();
        let best_fwd = best_boundary_in(&fwd, Some(&seq), k, KmerGene::A, KmerGene::B);
        let best_rev = best_boundary_in(&fwd, Some(&seq), k, KmerGene::B, KmerGene::A);
        let flip = match (&best_fwd, &best_rev) {
            (None, Some(_)) => true,
            (Some(f), Some(r)) => {
                boundary_rank(r, boundary_flank(r, Some(&seq), k))
                    > boundary_rank(f, boundary_flank(f, Some(&seq), k))
            }
            // No A→B candidate either way: a single-gene arm, which has no orientation to
            // recover. Keeping its arbitrary strand is what the centroid rule did too.
            _ => false,
        };
        if flip {
            seq = crate::fusions::revcomp(&seq);
        }
        let kmer_genes: Vec<KmerGene> = (0..n).map(|i| label_at(&seq, i)).collect();
        let junction_pos =
            best_boundary_in(&kmer_genes, Some(&seq), k, KmerGene::A, KmerGene::B).map(|b| b.pos);
        return FusionContig {
            seq,
            min_coverage,
            kmer_genes,
            junction_pos,
            core_len: None,
            twin_of: None,
            assembly_id: None,
        };
    }

    // Orientation: the contig is strand-agnostic, so it may read B-then-A. Compare the mean k-mer
    // index of A-labelled windows to B-labelled windows; if A sits after B, reverse-complement so
    // gene A leads. A contig with only one gene present keeps its arbitrary strand (harmless).
    let (mut a_sum, mut a_ct, mut b_sum, mut b_ct) = (0usize, 0usize, 0usize, 0usize);
    for i in 0..n {
        match label_at(&seq, i) {
            KmerGene::A => {
                a_sum += i;
                a_ct += 1;
            }
            KmerGene::B => {
                b_sum += i;
                b_ct += 1;
            }
            KmerGene::Neither => {}
        }
    }
    if a_ct > 0 && b_ct > 0 {
        let a_mean = a_sum as f64 / a_ct as f64;
        let b_mean = b_sum as f64 / b_ct as f64;
        if a_mean > b_mean {
            seq = crate::fusions::revcomp(&seq);
        }
    }

    // Re-label after any flip, and find the junction: the first B k-mer that has an A k-mer before
    // it with no other gene's block in between (the A→B boundary).
    let kmer_genes: Vec<KmerGene> = (0..n).map(|i| label_at(&seq, i)).collect();
    let junction_pos = find_junction(&kmer_genes);

    FusionContig {
        seq,
        min_coverage,
        kmer_genes,
        junction_pos,
        core_len: None,
        twin_of: None,
        assembly_id: None,
    }
}

/// Longest run of CONSECUTIVE k-mers assigned to `gene`.
///
/// `kmers_a`/`kmers_b` count how many k-mers matched a gene; this says whether they were
/// contiguous. The distinction is the difference between a real arm and a coincidence: one
/// k-mer match is 23 bp that happens to occur in the gene body, and `find_junction` accepts
/// `[A, B]` — a single k-mer per side — as a clean A→B transition. A run of `r` k-mers means
/// `r + k - 1` contiguous bases of that gene are present, which chance does not produce.
///
/// The LONGEST run, not the total or the span. A substitution in the arm knocks out up to `k`
/// consecutive k-mers (every window containing it becomes unlabelled), so a real arm with one
/// SNV splits into two runs — taking the max keeps that arm intact, while a stray match at the
/// far end of the contig cannot inflate it the way first-to-last span would.
pub fn longest_gene_run(genes: &[KmerGene], gene: KmerGene) -> usize {
    let (mut best, mut cur) = (0usize, 0usize);
    for &g in genes {
        cur = if g == gene { cur + 1 } else { 0 };
        best = best.max(cur);
    }
    best
}

/// The A→B boundary: the first B k-mer after the last A k-mer, provided the two gene blocks are
/// DISJOINT — every A k-mer precedes every B k-mer. Returns the sequence offset of that B k-mer's
/// first base (= `i`), or `None` when the blocks interleave (homology, not a clean cut: reporting
/// a single junction position there would be misleading).
///
/// The disjointness test must look BEHIND `last_a`, not ahead of the first B. An earlier version
/// tested `genes[first_b_after..].contains(&A)`, which can never fire: `first_b_after > last_a`
/// and `last_a` is by construction the LAST A, so no A exists at or after it. That made the guard
/// dead code and let any contig carrying both genes — including interleaved paralog-homology
/// contigs — report a clean junction. Two things depended on the guard working: `contig_role`'s
/// `"both-nojxn"` classification (which was therefore unreachable in practice), and
/// `fusion_junctions::junction_calls`, which selects junction contigs by `junction_pos.is_some()`
/// and so admitted homology contigs into the per-junction spanning-molecule gate.
fn find_junction(genes: &[KmerGene]) -> Option<usize> {
    let last_a = genes.iter().rposition(|&g| g == KmerGene::A)?;
    let first_b_after = (last_a + 1..genes.len()).find(|&i| genes[i] == KmerGene::B)?;
    // Blocks are disjoint iff no B k-mer sits at or before the last A k-mer.
    if genes[..last_a].contains(&KmerGene::B) {
        return None;
    }
    Some(first_b_after)
}

// ─── Boundary enumeration (--junction-boundaries) ──────────────────────────────
//
// `find_junction` asks ONE GLOBAL question — is every A k-mer before every B k-mer? — and
// answers with `Option<usize>`. That type can express "no junction" or "one junction here",
// and nothing else, so a contig carrying more than one gene transition is unrepresentable
// and comes back `None`.
//
// The failure shape: a real junction with long contiguous runs on both arms, followed
// further along by a second transition back. The whole-contig
// purity test throws the junction away because of what happens elsewhere in the contig.
//
// Enumeration replaces the global test with a LOCAL one, repeated: group the label track into
// per-gene blocks and emit one candidate at every block-to-block transition. The gate then
// applies to each candidate's own flanking evidence, and a contig with a second transition
// keeps the first.

/// A maximal same-gene stretch of the label track. Runs of one gene separated only by
/// unlabelled windows are ONE block: a substitution knocks out up to `k` consecutive k-mers,
/// so a single arm routinely arrives as several runs, and treating each as its own block would
/// measure an arm's support by whichever fragment happened to sit nearest the junction.
struct Block {
    gene: KmerGene,
    /// Index of the block's first labelled k-mer.
    start: usize,
    /// Longest CONTIGUOUS run inside the block — the same statistic `--min-arm-kmer-run`
    /// gates on, computed per block instead of per contig.
    longest: usize,
    /// Every labelled k-mer in the block, contiguous or not.
    total: usize,
}

/// One place where the contig's gene label changes from one gene to the other.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Boundary {
    /// Offset of the first k-mer on the right-hand side — the same convention `find_junction`
    /// returns, so a contig that has a junction under either rule reports the same position.
    pub pos: usize,
    pub left: KmerGene,
    pub right: KmerGene,
    pub left_run: usize,
    pub right_run: usize,
    pub left_total: usize,
    pub right_total: usize,
    /// Unlabelled windows immediately before `pos`. Diagnostic, never a gate: exactly `k - 1`
    /// means the two arms are directly adjacent in the contig (the windows straddling a join
    /// carry bases from both sources and match neither), while a longer gap means unlabelled
    /// sequence sits between them — which is normal on a DNA panel whose breakpoint is
    /// intronic and whose probes only tile exons.
    pub gap: usize,
}

/// Split the label track into maximal same-gene blocks, in order.
fn gene_blocks(genes: &[KmerGene]) -> Vec<Block> {
    let mut out: Vec<Block> = Vec::new();
    let mut i = 0;
    while i < genes.len() {
        let g = genes[i];
        let mut j = i;
        while j < genes.len() && genes[j] == g {
            j += 1;
        }
        if g != KmerGene::Neither {
            let len = j - i;
            match out.last_mut() {
                Some(b) if b.gene == g => {
                    b.longest = b.longest.max(len);
                    b.total += len;
                }
                _ => out.push(Block {
                    gene: g,
                    start: i,
                    longest: len,
                    total: len,
                }),
            }
        }
        i = j;
    }
    out
}

/// Every gene-to-gene transition in the contig, left to right.
///
/// Adjacent blocks always carry different genes by construction, so every adjacent pair is a
/// boundary.
pub fn boundaries(genes: &[KmerGene]) -> Vec<Boundary> {
    gene_blocks(genes)
        .windows(2)
        .map(|w| Boundary {
            pos: w[1].start,
            left: w[0].gene,
            right: w[1].gene,
            left_run: w[0].longest,
            right_run: w[1].longest,
            left_total: w[0].total,
            right_total: w[1].total,
            gap: genes[..w[1].start]
                .iter()
                .rev()
                .take_while(|&&g| g == KmerGene::Neither)
                .count(),
        })
        .collect()
}

/// The rank of a candidate boundary. Every key is the same on either strand of the contig, so
/// the boundary a contig reports does not depend on the strand its seed's first read was
/// sequenced on (audit 7 C7-008):
///
/// 1. the SMALLER of the two arms' longest runs, then the smaller of their totals, for the reason
///    `--min-arm-kmer-run` uses them: a fusion needs both genes genuinely present, and a strong
///    arm cannot vouch for a partner that is not there. Each minimum is taken on its own
///    statistic, so the run and the total can come from different arms;
/// 2. the LARGER of the two longest runs, then the larger total (each independently, as in 1): on
///    a sandwich `X1 | M | X2` whose middle block is the weaker arm on both sides, step 1 ties by
///    construction, and the join with more of its outer gene is the better-evidenced one;
/// 3. the smaller gap (`k - 1`, arms directly adjacent, beats unlabelled sequence between them);
/// 4. `flank`, the boundary's two flanking k-mers, canonical (`boundary_flank`): which of two
///    otherwise identical boundaries, decided by their sequence rather than their position;
/// 5. only then the earlier position in the witnessed frame, for two boundaries flanked by the
///    same k-mers (repeated sequence), so the order stays total.
fn boundary_rank(b: &Boundary, flank: (u64, u64)) -> impl Ord {
    use std::cmp::Reverse;
    (
        b.left_run.min(b.right_run),
        b.left_total.min(b.right_total),
        b.left_run.max(b.right_run),
        b.left_total.max(b.right_total),
        Reverse(b.gap),
        Reverse(flank),
        Reverse(b.pos),
    )
}

/// A boundary's two flanking k-mers, canonical and in ascending order: the left block's last
/// labelled window and the right block's first. Reverse-complementing the contig swaps which is
/// left and which is right and leaves both canonical values unchanged, so the pair is the same on
/// either strand. `(0, 0)` without the sequence (a label-only track).
fn boundary_flank(b: &Boundary, seq: Option<&[u8]>, k: usize) -> (u64, u64) {
    let Some(seq) = seq else {
        return (0, 0);
    };
    let at = |i: usize| seq.get(i..i + k).map(canonical).unwrap_or(0);
    let (l, r) = (at(b.pos.saturating_sub(b.gap + 1)), at(b.pos));
    (l.min(r), l.max(r))
}

/// The best `left → right` transition in the track, if any. With the contig's `seq`, ties the
/// counts leave are broken by the flanking k-mers ([`boundary_rank`]).
fn best_boundary_in(
    genes: &[KmerGene],
    seq: Option<&[u8]>,
    k: usize,
    left: KmerGene,
    right: KmerGene,
) -> Option<Boundary> {
    boundaries(genes)
        .into_iter()
        .filter(|b| b.left == left && b.right == right)
        .max_by_key(|b| boundary_rank(b, boundary_flank(b, seq, k)))
}

/// [`best_boundary_in`] on a label-only track.
#[cfg(test)]
fn best_boundary(genes: &[KmerGene], left: KmerGene, right: KmerGene) -> Option<Boundary> {
    best_boundary_in(genes, None, 0, left, right)
}

/// The reciprocal twin of contig `c` (audit 7 C7-008): when its gene blocks read `X | Y | X` (gene
/// A, gene B, gene A, or the mirror), the same sequence reverse-complemented, labelled again, with
/// its one A->B transition (the join `c` carries as a further boundary) as its junction. `None`
/// for any other contig. `twin_of` is left for the caller, which knows the ordinals.
///
/// Why a twin rather than a second junction on one contig: everything a junction is judged on
/// (its spanning molecules, recruits, extension, walls, verdict) is measured per contig at its
/// `junction_pos`, and a further boundary has none of it. Without the twin, the join a sandwich
/// contig did not elect had no row, no count and no verdict unless another contig carried it,
/// and which join was elected followed the strand of the seed's first read. Twins share their
/// reads (the read competition awards an exact tie to both), so neither takes evidence from the
/// other.
pub(crate) fn reciprocal_twin(
    c: &FusionContig,
    k: usize,
    gene_a: u32,
    gene_b: u32,
    lookup: &impl Fn(u64) -> Option<u32>,
) -> Option<FusionContig> {
    if c.seq.len() < k || c.junction_pos.is_none() {
        return None;
    }
    let blocks: Vec<KmerGene> = gene_blocks(&c.kmer_genes)
        .into_iter()
        .map(|b| b.gene)
        .filter(|&g| g != KmerGene::Neither)
        .collect();
    let mut collapsed: Vec<KmerGene> = Vec::new();
    for g in blocks {
        if collapsed.last() != Some(&g) {
            collapsed.push(g);
        }
    }
    if !(collapsed.len() == 3 && collapsed[0] == collapsed[2]) {
        return None;
    }
    let seq = crate::fusions::revcomp(&c.seq);
    let n = seq.len() - k + 1;
    let kmer_genes: Vec<KmerGene> = (0..n)
        .map(|i| match lookup(canonical(&seq[i..i + k])) {
            Some(g) if g == gene_a => KmerGene::A,
            Some(g) if g == gene_b => KmerGene::B,
            _ => KmerGene::Neither,
        })
        .collect();
    let junction_pos =
        best_boundary_in(&kmer_genes, Some(&seq), k, KmerGene::A, KmerGene::B).map(|b| b.pos)?;
    Some(FusionContig {
        seq,
        min_coverage: c.min_coverage,
        kmer_genes,
        junction_pos: Some(junction_pos),
        core_len: None,
        twin_of: None,
        assembly_id: None,
    })
}

// --- 2-bit sequence helpers (byte-slice ⇄ u64), local to assembly ---

fn base_code(b: u8) -> Option<u64> {
    match b | 0x20 {
        b'a' => Some(0),
        b'c' => Some(1),
        b'g' => Some(2),
        b't' => Some(3),
        _ => None,
    }
}

/// Pack an all-ACGT window into its forward 2-bit encoding. Non-ACGT bases encode as A(0); callers
/// only pass windows drawn from `kmer_iter`, which never yields a window containing a non-ACGT base.
fn encode_kmer(window: &[u8]) -> u64 {
    let mut v = 0u64;
    for &b in window {
        v = (v << 2) | base_code(b).unwrap_or(0);
    }
    v
}

fn decode_kmer(mut v: u64, k: usize) -> Vec<u8> {
    const BASES: [u8; 4] = *b"ACGT";
    let mut out = vec![0u8; k];
    for i in (0..k).rev() {
        out[i] = BASES[(v & 3) as usize];
        v >>= 2;
    }
    out
}

/// Canonical (min of forward and reverse-complement) 2-bit encoding of an ACGT window.
fn canonical(window: &[u8]) -> u64 {
    let k = window.len();
    let fwd = encode_kmer(window);
    let rc = crate::build_fusion_index::reverse_complement(fwd, k);
    fwd.min(rc)
}

#[cfg(test)]
mod tests {
    use super::*;

    // A tiny two-gene "index": k-mers of GENE_A_SEQ map to gene 0, GENE_B_SEQ to gene 1.
    const K: usize = 11;
    const GENE_A: &[u8] = b"AAACCCGGGTTTACGTACGTACG"; // arbitrary, no shared 11-mers with B
    const GENE_B: &[u8] = b"TTGGCCAAGGTTCCAAGGTTCCA";

    fn build_lookup() -> impl Fn(u64) -> Option<u32> {
        let mut m: HashMap<u64, u32> = HashMap::new();
        for (seq, gene) in [(GENE_A, 0u32), (GENE_B, 1u32)] {
            for (canon, _) in kmer_iter(seq, K) {
                m.insert(canon, gene);
            }
        }
        move |kmer| m.get(&kmer).copied()
    }

    fn junction_read() -> Vec<u8> {
        // First half of A followed by second half of B — a clean A→B junction read.
        let mut r = GENE_A[..15].to_vec();
        r.extend_from_slice(&GENE_B[8..]);
        r
    }

    /// Both junction-location rules, so every invariant below is asserted of each. The
    /// boundary scan is meant to be a superset of the disjointness test, not a different
    /// answer to the easy cases.
    const MODES: [bool; 2] = [false, true];

    #[test]
    fn assembles_a_clean_junction_and_places_it() {
        for scan in MODES {
            let r = junction_read();
            // Enough copies to clear MIN_KMER_COVERAGE; one is the reverse complement, to prove
            // strand-agnostic assembly.
            let reads = vec![r.clone(), r.clone(), crate::fusions::revcomp(&r)];
            let contigs = assemble_fusion(&reads, &[], K, 0, 1, build_lookup(), scan);
            assert!(!contigs.is_empty(), "expected at least one contig");
            let c = &contigs[0];
            assert!(
                c.junction_pos.is_some(),
                "clean A->B read should yield a junction (scan={scan}), got labels {:?}",
                c.kmer_genes
            );
            // Oriented A-before-B: the first labelled k-mer is A, the last is B.
            let first = c.kmer_genes.iter().find(|&&g| g != KmerGene::Neither);
            let last = c.kmer_genes.iter().rev().find(|&&g| g != KmerGene::Neither);
            assert_eq!(first, Some(&KmerGene::A), "scan={scan}");
            assert_eq!(last, Some(&KmerGene::B), "scan={scan}");
        }
    }

    #[test]
    fn reverse_complemented_input_orients_the_same_way() {
        for scan in MODES {
            let r = junction_read();
            let fwd = assemble_fusion(
                &[r.clone(), r.clone(), r.clone()],
                &[],
                K,
                0,
                1,
                build_lookup(),
                scan,
            );
            let rc_read = crate::fusions::revcomp(&r);
            let rev = assemble_fusion(
                &[rc_read.clone(), rc_read.clone(), rc_read.clone()],
                &[],
                K,
                0,
                1,
                build_lookup(),
                scan,
            );
            // Both must orient gene A first and agree on the oriented contig sequence.
            assert_eq!(
                fwd[0].seq, rev[0].seq,
                "orientation must be strand-invariant (scan={scan})"
            );
        }
    }

    #[test]
    fn singleton_coverage_assembles_nothing() {
        for scan in MODES {
            // One read, every k-mer coverage 1 < MIN_KMER_COVERAGE → no contig (not a
            // transcription of one noisy read).
            let contigs = assemble_fusion(&[junction_read()], &[], K, 0, 1, build_lookup(), scan);
            assert!(contigs.is_empty(), "scan={scan}");
        }
    }

    /// C6-010: coverage counts observations. Two reads of ONE observation carry every k-mer
    /// once between them, so they assemble nothing, exactly as one read does; the same two reads
    /// as two observations assemble the junction. An observation's k-mers are the union of its
    /// reads', so a third read adds nothing either.
    #[test]
    fn two_reads_of_one_observation_are_coverage_one() {
        for scan in MODES {
            let r = junction_read();
            let rc = crate::fusions::revcomp(&r);
            for (reads, observation, assembles) in [
                (vec![r.clone(), r.clone()], vec![7usize, 7], false),
                (vec![r.clone(), rc.clone()], vec![7, 7], false),
                (vec![r.clone(), rc.clone(), r.clone()], vec![7, 7, 7], false),
                (vec![r.clone(), r.clone()], vec![7, 8], true),
                (vec![r.clone(), rc.clone()], vec![], true),
            ] {
                let contigs = assemble_fusion(&reads, &observation, K, 0, 1, build_lookup(), scan);
                assert_eq!(
                    contigs.iter().any(|c| c.junction_pos.is_some()),
                    assembles,
                    "observations {observation:?} (scan={scan})"
                );
                if assembles {
                    assert!(contigs.iter().all(|c| c.min_coverage == 2), "scan={scan}");
                }
            }
        }
    }

    /// C6-010, end to end through `assembly_observations`: two reads of one molecule from the
    /// SAME end (an unflagged copy, same UMI) are coverage 1 and assemble nothing; the two mates
    /// of one fragment, which read it from OPPOSITE ends, are coverage 2 and assemble the
    /// junction, even when they cover exactly the same bases. Adding the copy to the pair adds
    /// nothing.
    #[test]
    fn one_molecule_read_from_both_ends_is_coverage_two() {
        let asm = |name: &str, mate: u8, seq: Vec<u8>| crate::fusions::AsmRead {
            seq,
            name: name.to_string(),
            mate,
            umi: "AAC+GGT".to_string(),
            clip: Default::default(),
        };
        let r = junction_read();
        let rc = crate::fusions::revcomp(&r);
        for scan in MODES {
            for (label, pool, want_cov) in [
                (
                    "same end",
                    vec![asm("p", 0, r.clone()), asm("q", 0, r.clone())],
                    None,
                ),
                (
                    "both ends",
                    vec![asm("p", 1, r.clone()), asm("p", 2, rc.clone())],
                    Some(2),
                ),
                (
                    "both ends plus a copy",
                    vec![
                        asm("p", 1, r.clone()),
                        asm("p", 2, rc.clone()),
                        asm("q", 0, r.clone()),
                    ],
                    Some(2),
                ),
            ] {
                let obs = crate::fusions::molecules::assembly_observations(&pool, K);
                let seqs: Vec<&[u8]> = pool.iter().map(|a| a.seq.as_slice()).collect();
                let contigs = assemble_fusion(&seqs, &obs, K, 0, 1, build_lookup(), scan);
                let jx = contigs.iter().find(|c| c.junction_pos.is_some());
                assert_eq!(
                    jx.map(|c| c.min_coverage),
                    want_cov,
                    "{label}: observations {obs:?} (scan={scan})"
                );
            }
        }
    }

    /// One read carrying the same k-mers twice (a tandem repeat longer than k) is one observation:
    /// the repeat's k-mers have coverage 1 and nothing assembles from that read alone.
    #[test]
    fn a_repeat_inside_one_read_is_coverage_one() {
        for scan in MODES {
            let unit = &GENE_A[..15];
            let read = [unit, unit].concat();
            let contigs = assemble_fusion(
                std::slice::from_ref(&read),
                &[],
                K,
                0,
                1,
                build_lookup(),
                scan,
            );
            assert!(contigs.is_empty(), "scan={scan}");
            let two = assemble_fusion(&[read.clone(), read], &[], K, 0, 1, build_lookup(), scan);
            assert!(!two.is_empty(), "two observations carry it (scan={scan})");
        }
    }

    #[test]
    fn single_gene_reads_make_an_arm_with_no_junction() {
        for scan in MODES {
            let a = GENE_A.to_vec();
            let contigs = assemble_fusion(
                &[a.clone(), a.clone(), a.clone()],
                &[],
                K,
                0,
                1,
                build_lookup(),
                scan,
            );
            assert!(!contigs.is_empty(), "scan={scan}");
            assert!(
                contigs[0].junction_pos.is_none(),
                "a single-gene arm has no A->B boundary (scan={scan})"
            );
        }
    }

    /// The measurement behind `--min-arm-kmer-run`.
    #[test]
    fn longest_gene_run_takes_the_longest_block_not_the_total_or_the_span() {
        use KmerGene::{Neither as N, A, B};
        assert_eq!(longest_gene_run(&[A, A, A, B, B], A), 3);
        assert_eq!(longest_gene_run(&[A, A, A, B, B], B), 2);
        // TOTAL would say 4 here; the longest contiguous block is 3. A substitution knocks out
        // up to k consecutive k-mers, so a real arm with one SNV looks exactly like this and
        // the max keeps it intact.
        assert_eq!(longest_gene_run(&[A, A, A, N, A], A), 3);
        // SPAN (first-to-last) would say 5; a stray match at the far end of the contig must not
        // be able to vouch for an arm that is not there.
        assert_eq!(longest_gene_run(&[A, N, N, N, A], A), 1);
        // The case that motivated the filter: `find_junction` calls this a clean A->B
        // transition, so it is a junction contig on one k-mer per side.
        assert_eq!(find_junction(&[A, B]), Some(1));
        assert_eq!(longest_gene_run(&[A, B], A), 1);
        assert_eq!(longest_gene_run(&[A, B], B), 1);
        // Absent gene, and the empty case.
        assert_eq!(longest_gene_run(&[A, A, A], B), 0);
        assert_eq!(longest_gene_run(&[], A), 0);
    }

    #[test]
    fn find_junction_accepts_disjoint_blocks() {
        use KmerGene::{Neither as N, A, B};
        // Clean A-block then B-block — the junction is the first B.
        assert_eq!(find_junction(&[A, A, A, B, B, B]), Some(3));
        // Unlabelled windows between the blocks don't break disjointness.
        assert_eq!(find_junction(&[A, A, N, N, B, B]), Some(4));
    }

    #[test]
    fn find_junction_rejects_interleaved_blocks() {
        use KmerGene::{Neither as N, A, B};
        // Interleaved A/B — homology, not a clean cut. Regression: the old guard tested
        // `genes[first_b_after..].contains(&A)`, which can never fire (first_b_after is past
        // the LAST A), so every one of these wrongly reported a junction.
        assert_eq!(find_junction(&[A, A, B, B, A, A, B, B]), None);
        assert_eq!(find_junction(&[A, B, A, B]), None);
        // A single stray B inside the A block still means the blocks are not separable.
        assert_eq!(find_junction(&[A, B, A, A, N, B, B]), None);
    }

    #[test]
    fn find_junction_needs_both_genes() {
        use KmerGene::{Neither as N, A, B};
        assert_eq!(find_junction(&[A, A, A, N]), None); // no B at all
        assert_eq!(find_junction(&[N, B, B, B]), None); // no A at all
        assert_eq!(find_junction(&[B, B, A, A]), None); // B entirely before A
    }

    // ── boundary enumeration (--junction-boundaries) ─────────────────────────

    /// An arm broken by a substitution is still ONE arm. A substitution knocks out up to `k`
    /// consecutive windows, so a real arm routinely arrives as several runs separated by
    /// unlabelled ones; blocking per run would measure the arm by whichever fragment sat
    /// nearest the junction (here 2 k-mers) rather than by the arm (5).
    #[test]
    fn blocks_merge_runs_of_one_gene_across_unlabelled_gaps() {
        use KmerGene::{Neither as N, A, B};
        let track = [A, A, A, A, A, N, N, A, A, N, B, B, B];
        let bs = boundaries(&track);
        assert_eq!(bs.len(), 1, "one gene change, however fragmented the arms");
        assert_eq!(bs[0].pos, 10);
        assert_eq!(
            bs[0].left_run, 5,
            "longest run in the A block, not the last"
        );
        assert_eq!(bs[0].left_total, 7, "every A k-mer, contiguous or not");
        assert_eq!(bs[0].right_run, 3);
    }

    /// The preservation claim the flag rests on: wherever the old rule finds a junction, the
    /// new one finds the SAME one. A globally disjoint track has exactly one block-to-block
    /// transition, and its position is the first k-mer of the right-hand block — which is
    /// precisely "the first B after the last A".
    #[test]
    fn boundary_scan_agrees_with_the_old_rule_wherever_the_old_rule_answers() {
        use KmerGene::{Neither as N, A, B};
        for track in [
            vec![A, A, A, B, B, B],
            vec![A, A, N, N, B, B],
            vec![A, B],
            vec![N, A, A, N, B, N],
        ] {
            let old = find_junction(&track);
            let new = best_boundary(&track, A, B).map(|b| b.pos);
            assert_eq!(old, new, "disagreement on {track:?}");
            assert!(old.is_some(), "fixture must be a case the old rule answers");
        }
    }

    /// The case this was built for: a real junction followed by a second transition back into
    /// the first gene. The old rule sees a B before the last A and reports nothing at all,
    /// discarding a junction with 4 and 3 contiguous k-mers on its arms because of what the
    /// contig does 200 bases later.
    #[test]
    fn a_sandwich_contig_keeps_its_strongest_junction() {
        use KmerGene::{Neither as N, A, B};
        // B-block(4) | A-block(3) | B-block(2) — the shape of the observed FOXO1/PAX3 contig.
        let track = [B, B, B, B, N, A, A, A, N, B, B];
        assert_eq!(
            find_junction(&track),
            None,
            "the old rule cannot represent a two-transition contig"
        );
        let bs = boundaries(&track);
        assert_eq!(bs.len(), 2, "two gene changes");
        assert_eq!((bs[0].left, bs[0].right, bs[0].pos), (B, A, 5));
        assert_eq!((bs[1].left, bs[1].right, bs[1].pos), (A, B, 9));
        // In THIS strand the only A→B transition is the weak trailing one; the strong junction
        // is B→A and becomes A→B once the contig is flipped. Ranking is what decides.
        let fwd = best_boundary(&track, A, B).expect("trailing transition");
        let rev = best_boundary(&track, B, A).expect("leading transition");
        assert!(
            boundary_rank(&rev, (0, 0)) > boundary_rank(&fwd, (0, 0)),
            "4/3 must outrank 3/2, so the contig flips"
        );
    }

    /// Weaker arm first, exactly as `--min-arm-kmer-run` reads a contig: a long arm cannot
    /// vouch for a partner that is barely there.
    #[test]
    fn ranking_is_decided_by_the_weaker_arm() {
        use KmerGene::{Neither as N, A, B};
        // Candidate 1: arms 9 and 1. Candidate 2: arms 2 and 3. The weaker arm makes the
        // second the better junction even though the first has far more k-mers in total.
        let track = [A, A, A, A, A, A, A, A, A, B, N, A, A, N, B, B, B];
        let best = best_boundary(&track, A, B).expect("two A→B transitions");
        assert_eq!(
            best.pos, 14,
            "the balanced junction wins over the lopsided one"
        );
        assert_eq!((best.left_run, best.right_run), (2, 3));
    }

    /// The `gap` field, and why it is recorded but never gated on: `k - 1` unlabelled windows
    /// is what a direct join produces, since exactly the windows straddling it carry bases
    /// from both sources. A longer gap is normal on a DNA panel whose breakpoint is intronic.
    #[test]
    fn gap_records_the_unlabelled_windows_before_the_boundary() {
        use KmerGene::{Neither as N, A, B};
        let track = [A, A, N, N, N, B, B];
        assert_eq!(boundaries(&track)[0].gap, 3);
        let adjacent = [A, A, B, B];
        assert_eq!(boundaries(&adjacent)[0].gap, 0);
    }

    /// Interleaving that is genuinely homology — no transition has support on both sides —
    /// still yields a junction under enumeration, because the scan locates a junction and does
    /// not judge it. `--min-arm-kmer-run` remains the gate that rejects these.
    #[test]
    fn enumeration_locates_but_does_not_judge() {
        use KmerGene::{A, B};
        let track = [A, B, A, B, A, B];
        assert_eq!(find_junction(&track), None);
        let best = best_boundary(&track, A, B).expect("locates a transition");
        assert_eq!(
            (best.left_run, best.right_run),
            (1, 1),
            "one k-mer per arm — the arm-run floor is what must reject this, not the scan"
        );
    }

    #[test]
    fn encode_decode_roundtrips() {
        let w = b"ACGTACGTGGC";
        assert_eq!(decode_kmer(encode_kmer(w), w.len()), w);
    }

    // ── best_extension: branch resolution vs. edge availability ──────────────

    /// Build a coverage map over the four out-edges of `anchor`, one entry per supplied
    /// `(base, coverage)`. Returns the canonical k-mer for each base so tests can mark them
    /// used/local.
    fn out_edges(anchor: &[u8], edges: &[(u8, u32)]) -> (HashMap<u64, u32>, HashMap<u8, u64>) {
        let (mut cov, mut canon_of) = (HashMap::new(), HashMap::new());
        for &(base, c) in edges {
            let mut w = anchor.to_vec();
            w.push(base);
            let canon = canonical(&w);
            cov.insert(canon, c);
            canon_of.insert(base, canon);
        }
        (cov, canon_of)
    }

    /// A consumed dominant edge must END the walk, not demote it to a minority sibling.
    ///
    /// This is the fabrication path: the `used`/`local` filter used to run while candidates were
    /// being collected, so the dominant edge vanished before the branch test and the minority
    /// edge was returned as the lone — hence "unambiguous" — candidate. The resulting contig
    /// joins two arms that co-occur in no read, and nothing downstream can tell: `find_junction`
    /// only rejects interleaved A/B blocks, and reads matching either half align mismatch-free.
    #[test]
    fn consumed_dominant_edge_stops_the_walk_instead_of_taking_the_minority_edge() {
        let anchor = b"ACGTACGTGG"; // k-1 = 10, so each window is an 11-mer
        let (cov, canon_of) = out_edges(anchor, &[(b'A', 10), (b'C', 2)]);

        // Nothing consumed: the dominant edge wins normally.
        let free = HashSet::new();
        assert_eq!(
            best_extension(anchor, true, K, &cov, &free, &free).map(|(b, _)| b),
            Some(b'A'),
            "with both edges available the higher-coverage one is taken"
        );

        // An earlier, higher-coverage contig consumed the dominant edge.
        let mut used = HashSet::new();
        used.insert(canon_of[&b'A']);
        assert_eq!(
            best_extension(anchor, true, K, &cov, &used, &free),
            None,
            "the branch resolves to the consumed edge, so the walk must stop — returning the \
             2x-coverage 'C' edge here fabricates a join present in no read"
        );

        // Same, when the dominant edge was consumed by THIS contig rather than a previous one.
        let mut local = HashSet::new();
        local.insert(canon_of[&b'A']);
        assert_eq!(
            best_extension(anchor, true, K, &cov, &free, &local),
            None,
            "a self-visited dominant edge is a cycle, and must stop the walk too"
        );
    }

    /// A tie is still a branch, and an unconsumed sole edge is still extendable — the
    /// reordering must not have changed either.
    #[test]
    fn best_extension_preserves_tie_and_sole_edge_behaviour() {
        let anchor = b"ACGTACGTGG";
        let free = HashSet::new();

        let (tie, _) = out_edges(anchor, &[(b'A', 5), (b'C', 5)]);
        assert_eq!(
            best_extension(anchor, true, K, &tie, &free, &free),
            None,
            "an exact tie is an unresolvable branch"
        );

        let (sole, _) = out_edges(anchor, &[(b'G', 3)]);
        assert_eq!(
            best_extension(anchor, true, K, &sole, &free, &free).map(|(b, _)| b),
            Some(b'G'),
            "a single out-edge with coverage extends"
        );

        let (none, _) = out_edges(anchor, &[]);
        assert_eq!(best_extension(anchor, true, K, &none, &free, &free), None);
    }

    // ─── Ties in the junction straddle (`tie_toward_partner`) ───────────────────────────────
    //
    // At the production k, on random gene bodies, so the straddle is the full k - 1 k-mers.

    const K23: usize = 23;

    fn dna(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    fn genes() -> (Vec<u8>, Vec<u8>) {
        (dna(300, 7), dna(300, 8))
    }

    /// Audit 7 C7-008: a sandwich contig `X1 | M | X2` (outer blocks one gene, the middle block
    /// the other and the weaker arm on both sides) reports the same join whichever strand it was
    /// assembled on. The two joins tie on the weaker arm's run and total by construction, and
    /// the leftmost-in-the-witnessed-frame tie-break made the reported join follow the strand of
    /// the seed's first read.
    #[test]
    fn a_sandwich_contigs_junction_does_not_depend_on_its_strand() {
        let (a, b) = genes();
        let lookup = lookup23();
        // Equal outer arms (80 bases each), a 50-base middle block: every count ties.
        let seq = [&a[0..80], &b[100..150], &a[200..280]].concat();
        let join = |c: &FusionContig| {
            let p = c.junction_pos.expect("a junction");
            canonical(&c.seq[p..p + K23])
        };
        let fwd = annotate(seq.clone(), 2, K23, 0, 1, &lookup, true);
        let rev = annotate(crate::fusions::revcomp(&seq), 2, K23, 0, 1, &lookup, true);
        assert_eq!(
            join(&fwd),
            join(&rev),
            "the reported join follows the strand"
        );
        // And when the outer arms differ, the stronger one decides, on either strand.
        let seq = [&a[0..120], &b[100..150], &a[200..280]].concat();
        let fwd = annotate(seq.clone(), 2, K23, 0, 1, &lookup, true);
        let rev = annotate(crate::fusions::revcomp(&seq), 2, K23, 0, 1, &lookup, true);
        assert_eq!(join(&fwd), join(&rev));
    }

    fn lookup23() -> impl Fn(u64) -> Option<u32> {
        let (a, b) = genes();
        let mut m: HashMap<u64, u32> = HashMap::new();
        for (seq, gene) in [(&a, 0u32), (&b, 1u32)] {
            for (canon, _) in kmer_iter(seq, K23) {
                m.insert(canon, gene);
            }
        }
        move |kmer| m.get(&kmer).copied()
    }

    fn other(b: u8) -> u8 {
        if b == b'A' {
            b'C'
        } else {
            b'A'
        }
    }

    /// Molecules across A[..300] + B[..]: half of them carry one substitution at fusion position
    /// `300 + d` (d < 0: inside gene A). Each molecule is a 160 bp read starting at its own
    /// offset, so coverage at the variant ties exactly, and every other read is reverse
    /// complemented to keep the assembly strand-agnostic.
    fn tie_reads(n: usize, d: i64) -> Vec<Vec<u8>> {
        let (a, b) = genes();
        let fusion = [&a[..], &b[..]].concat();
        (0..n)
            .map(|m| {
                let mut f = fusion.clone();
                if m % 2 == 1 {
                    let i = (300 + d) as usize;
                    f[i] = other(f[i]);
                }
                let start = 200 + 6 * m;
                let r = f[start..start + 160].to_vec();
                if m % 4 >= 2 {
                    crate::fusions::revcomp(&r)
                } else {
                    r
                }
            })
            .collect()
    }

    fn junction_contig(contigs: &[FusionContig]) -> Option<&FusionContig> {
        contigs.iter().find(|c| c.junction_pos.is_some())
    }

    /// The finding's case: a tie within k - 1 bases of the junction, on either side, in either
    /// seeding order, used to leave arms and no junction contig. The tie-break takes the branch
    /// that reaches a full partner k-mer first and the junction contig carries a real arm.
    #[test]
    fn a_coverage_tie_next_to_the_junction_keeps_the_junction_contig() {
        let novel = |kmer: u64| lookup23()(kmer).is_none();
        for d in [5i64, 12, 20, -5, -12] {
            for n in [4usize, 6] {
                for scan in MODES {
                    let reads = tie_reads(n, d);
                    for seeded in [false, true] {
                        let contigs = if seeded {
                            assemble_fusion_seeding_novel_first(
                                &reads,
                                &[],
                                K23,
                                0,
                                1,
                                lookup23(),
                                scan,
                                novel,
                            )
                        } else {
                            assemble_fusion(&reads, &[], K23, 0, 1, lookup23(), scan)
                        };
                        let c = junction_contig(&contigs).unwrap_or_else(|| {
                            panic!(
                                "d={d} n={n} scan={scan} seeded={seeded}: no junction contig in \
                                 {:?}",
                                contigs.iter().map(|c| c.seq.len()).collect::<Vec<_>>()
                            )
                        });
                        let run_a = longest_gene_run(&c.kmer_genes, KmerGene::A);
                        let run_b = longest_gene_run(&c.kmer_genes, KmerGene::B);
                        assert!(
                            run_a >= 6 && run_b >= 6,
                            "d={d} n={n} scan={scan} seeded={seeded}: arms {run_a}/{run_b}"
                        );
                    }
                }
            }
        }
    }

    /// cov over `reads`, the walk's own filter applied.
    fn cov_of(reads: &[Vec<u8>]) -> HashMap<u64, u32> {
        let mut cov: HashMap<u64, u32> = HashMap::new();
        for r in reads {
            for (canon, _) in kmer_iter(r, K23) {
                *cov.entry(canon).or_insert(0) += 1;
            }
        }
        cov.retain(|_, c| *c >= MIN_KMER_COVERAGE);
        cov
    }

    fn label23() -> impl Fn(u64) -> KmerGene {
        let l = lookup23();
        move |c| match l(c) {
            Some(0) => KmerGene::A,
            Some(1) => KmerGene::B,
            _ => KmerGene::Neither,
        }
    }

    /// The rule itself, at the node: an end whose last k-mer straddles the join with gene A
    /// behind it, and two equally covered partner continuations. It takes the reference-matching
    /// one (the first to spell a gene-B k-mer) and nothing else.
    #[test]
    fn the_tie_break_takes_the_branch_that_reaches_the_partner_first() {
        let (a, b) = genes();
        let reads = tie_reads(4, 5);
        let cov = cov_of(&reads);
        let free = HashSet::new();
        // Contig so far: A, then the junction and 4 bases of B; the next base is the variant.
        let end = [&a[200..300], &b[..5]].concat();
        let got = tie_toward_partner(&end, true, K23, &cov, &free, &free, &label23());
        assert_eq!(got.map(|(base, _)| base), Some(b[5]), "the reference base");
        // Its strict-rule counterpart stops: the tie is real.
        assert_eq!(
            best_extension(&end[end.len() - (K23 - 1)..], true, K23, &cov, &free, &free),
            None
        );
        // The chosen edge is refused when consumed, like any winner.
        let (_, canon) = got.unwrap();
        let used = HashSet::from([canon]);
        assert_eq!(
            tie_toward_partner(&end, true, K23, &cov, &used, &free, &label23()),
            None
        );
    }

    /// The guard against fabricating a join: when one tied edge leads back into the gene the
    /// walk came from (a molecule carrying the same few partner bases and then gene A again, the
    /// shape of sequence shared between the genes), the walk stops as before. The tie-break
    /// chooses between partner continuations, never whether to cross.
    #[test]
    fn a_tie_with_a_way_back_into_the_same_gene_still_stops() {
        let (a, b) = genes();
        let junction = [&a[150..300], &b[..120]].concat();
        let back = [&a[150..300], &b[..5], &a[20..120]].concat();
        let reads = vec![junction.clone(), junction, back.clone(), back];
        let cov = cov_of(&reads);
        let free = HashSet::new();
        let end = [&a[200..300], &b[..5]].concat();
        assert_eq!(
            tie_toward_partner(&end, true, K23, &cov, &free, &free, &label23()),
            None
        );
    }

    /// Condition 3, the guard on two genuine junction families: two partner continuations that
    /// share their first base (two breakpoints into gene B, `B[0..]` and `B[s..]` with
    /// `B[s] == B[0]`) both reach a full gene-B k-mer at the same step, since each reaches one
    /// exactly when its window starts at the shared junction column. Every edge leads into the
    /// partner (condition 2 holds), but no edge is the unique soonest, so the walk stops: the
    /// tie-break chooses an allele, never one of two junctions.
    #[test]
    fn a_tie_with_no_unique_soonest_edge_still_stops_the_walk() {
        let (a, b) = genes();
        // The second breakpoint into B: same first base, a different second base (so the walk
        // branches right after the shared base), and far enough in that the two families' reads
        // share no B k-mer.
        let s = (100..240)
            .find(|&s| b[s] == b[0] && b[s + 1] != b[1])
            .expect("a second start sharing B's first base");
        let one = [&a[150..300], &b[..60]].concat();
        let two = [&a[150..300], &b[s..s + 60]].concat();
        let reads = vec![
            one.clone(),
            crate::fusions::revcomp(&one),
            two.clone(),
            crate::fusions::revcomp(&two),
        ];
        let cov = cov_of(&reads);
        let free = HashSet::new();
        // Contig so far: A, then the one base both families share.
        let end = [&a[200..300], &b[..1]].concat();
        let anchor = &end[end.len() - (K23 - 1)..];
        // The fixture is what it claims: an exact tie of two edges, each reaching gene B (never
        // back into A) in the same number of steps.
        let edges = super::out_edges(anchor, true, K23, &cov);
        assert_eq!(
            edges.iter().map(|e| (e.0, e.2)).collect::<Vec<_>>(),
            {
                let mut v = vec![(b[1], 2), (b[s + 1], 2)];
                v.sort_by_key(|e| b"ACGT".iter().position(|&x| x == e.0));
                v
            },
            "two tied out-edges"
        );
        let label = label23();
        let free_local = HashSet::new();
        let steps: Vec<Option<usize>> = edges
            .iter()
            .map(|&(base, _, _)| {
                steps_to_gene(
                    anchor,
                    base,
                    true,
                    K23,
                    &cov,
                    &free_local,
                    &label,
                    KmerGene::A,
                    KmerGene::B,
                )
            })
            .collect();
        assert_eq!(
            steps,
            vec![Some(K23 - 1); 2],
            "both reach gene B, at the same step"
        );
        assert_eq!(
            best_extension(anchor, true, K23, &cov, &free, &free),
            None,
            "the strict rule stops"
        );
        assert_eq!(
            tie_toward_partner(&end, true, K23, &cov, &free, &free, &label),
            None,
            "no unique soonest edge: the walk stops"
        );
    }

    /// The tie-break resolves the TIE: it chooses among the edges tied at the top coverage, never
    /// an edge the strict rule would not take even with one more read. Fixture: a tri-allelic base
    /// 5 bp into gene B, two variant alleles on 3 molecules each and the reference allele on 2.
    /// The reference edge reaches a gene-B k-mer first, but it is out-covered by both variants,
    /// whose two edges tie and reach B at the same step: the walk stops. With the reference on 3
    /// molecules too, it is one of the tied edges and the unique soonest, and it is taken.
    #[test]
    fn the_tie_break_chooses_among_the_tied_edges_only() {
        let (a, b) = genes();
        let fusion = [&a[..], &b[..]].concat();
        let at = 305; // B[5]
        let alts: Vec<u8> = b"ACGT"
            .iter()
            .copied()
            .filter(|&x| x != fusion[at])
            .collect();
        let reads_for = |n_ref: usize| -> Vec<Vec<u8>> {
            let alleles = std::iter::repeat_n(fusion[at], n_ref)
                .chain(std::iter::repeat_n(alts[0], 3))
                .chain(std::iter::repeat_n(alts[1], 3));
            alleles
                .enumerate()
                .map(|(m, base)| {
                    let mut f = fusion.clone();
                    f[at] = base;
                    let start = 200 + 6 * m;
                    let r = f[start..start + 160].to_vec();
                    if m % 2 == 1 {
                        crate::fusions::revcomp(&r)
                    } else {
                        r
                    }
                })
                .collect()
        };
        let end = [&a[200..300], &b[..5]].concat();
        let anchor = &end[end.len() - (K23 - 1)..];
        let free = HashSet::new();
        let label = label23();

        // [3, 3, 2]: the reference edge is the unique soonest of ALL edges but not a tied one.
        let cov = cov_of(&reads_for(2));
        let edges = super::out_edges(anchor, true, K23, &cov);
        let cov_of_base = |x: u8| edges.iter().find(|e| e.0 == x).map(|e| e.2);
        assert_eq!(
            (
                cov_of_base(b[5]),
                cov_of_base(alts[0]),
                cov_of_base(alts[1])
            ),
            (Some(2), Some(3), Some(3)),
            "fixture: two variant edges tie above the reference edge"
        );
        let steps = |x: u8| {
            steps_to_gene(
                anchor,
                x,
                true,
                K23,
                &cov,
                &free,
                &label,
                KmerGene::A,
                KmerGene::B,
            )
        };
        let (r, v0, v1) = (steps(b[5]), steps(alts[0]), steps(alts[1]));
        assert!(
            r.is_some() && v0.is_some() && r < v0 && v0 == v1,
            "fixture: every edge reaches B, the reference first, the variants together \
             ({r:?}, {v0:?}, {v1:?})"
        );
        assert_eq!(best_extension(anchor, true, K23, &cov, &free, &free), None);
        assert_eq!(
            tie_toward_partner(&end, true, K23, &cov, &free, &free, &label),
            None,
            "the out-covered reference edge is not taken; the tied variants stop the walk"
        );

        // [3, 3, 3]: the reference edge is tied, and the unique soonest: taken.
        let cov = cov_of(&reads_for(3));
        assert_eq!(
            tie_toward_partner(&end, true, K23, &cov, &free, &free, &label).map(|(x, _)| x),
            Some(b[5]),
            "a tied reference edge is still the one taken"
        );
    }

    /// Outside a straddle the rule does not apply: a tie at a gene-labelled k-mer (an allelic
    /// difference inside one gene) and a tie more than k - 1 unlabelled k-mers past the last gene
    /// k-mer both stop as before.
    #[test]
    fn a_tie_outside_the_junction_straddle_still_stops() {
        let (a, b) = genes();
        // Inside gene A: a variant at A[250], both alleles twice.
        let mut alt = a.clone();
        alt[250] = other(alt[250]);
        let reads = vec![
            a[100..300].to_vec(),
            a[110..300].to_vec(),
            alt[100..300].to_vec(),
            alt[110..300].to_vec(),
        ];
        let cov = cov_of(&reads);
        let free = HashSet::new();
        let end = a[150..250].to_vec();
        assert_eq!(
            tie_toward_partner(&end, true, K23, &cov, &free, &free, &label23()),
            None,
            "last k-mer is gene A's: no straddle"
        );
        // An unlabelled insertion of 40 bases at the join, the tie 30 bases into it.
        let ins = dna(40, 99);
        let fusion = [&a[..], &ins[..], &b[..]].concat();
        let mut alt = fusion.clone();
        alt[330] = other(alt[330]);
        let reads = vec![
            fusion[200..420].to_vec(),
            fusion[205..420].to_vec(),
            alt[200..420].to_vec(),
            alt[205..420].to_vec(),
        ];
        let cov = cov_of(&reads);
        let end = fusion[220..330].to_vec();
        assert_eq!(
            tie_toward_partner(&end, true, K23, &cov, &free, &free, &label23()),
            None,
            "30 unlabelled k-mers behind the end: deeper than the straddle"
        );
    }
}
