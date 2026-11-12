//! `kintsugi genotype` — search a sample's reads for a previously-observed fusion
//! junction by its genome-novel k-mers.
//!
//! The caller answers "is there a fusion here?"; this answers "is THIS junction here?" —
//! the follow-up question, asked of a new draw from a patient whose fusion was already
//! called. The de-novo caller still runs on every longitudinal sample (abundant evidence
//! should be CALLED); genotyping exists for the regime below the caller's support floor,
//! where a handful of fragments is the whole signal.
//!
//! No alignment, no assembly, no index: signatures derive from the diagnostic run's
//! outputs (see [`signature`]). Pair signatures come from its novel-runs + junction-calls
//! TSVs (`--novel` / `--junctions`); bridged-fusion signatures come from its breakends TSV
//! (`--breakends`), one per arm of each `bridged` row, the two arms scanned independently
//! and the weaker one reported. Either source suffices alone, and one run can take both.
//! The scan is a canonical k-mer set-membership pass over every read. Fragments group by
//! QNAME — the expected input is a consensus BAM where one qname is one molecule.
//!
//! The verdict is tiered, and the tiers encode the expected failure mode, which is
//! physical rather than informatic: foreign junction material (carryover, index hopping)
//! presents as a contiguous k-mer block on one or two fragments, while coincidental
//! matches present as a stray k-mer or two. So a fragment only QUALIFIES if it carries a
//! contiguous block (`--min-kmer-block`); `detected` needs `--min-fragments` qualifying
//! molecules; fewer is `trace` (real junction sequence, carryover-level support); block-
//! less stray hits are counted but drive nothing.

pub mod arms;
pub mod report;
pub mod signature;

use anyhow::{Context, Result};
use rust_htslib::bam::{self, Read};
use std::collections::{BTreeMap, HashMap};
use std::io::Write;
use tracing::{info, warn};

/// One scanned read that carried at least one signature k-mer.
pub struct ReadHit {
    /// R1/R2, for display.
    pub mate: u8,
    pub seq: String,
    /// (run index, k-mer start in run, k-mer start in read) per matched k-mer.
    pub matches: Vec<(usize, usize, usize)>,
}

/// Everything observed for one fragment (qname) against one signature.
pub struct FragmentHit {
    pub qname: String,
    pub reads: Vec<ReadHit>,
    /// Distinct (run, position) k-mers carried, across all reads of the fragment.
    pub kmer_positions: Vec<(usize, usize)>,
    /// Longest run of CONSECUTIVE k-mer positions within one novel run — the block
    /// length the qualification rule reads. A junction-crossing read yields a block;
    /// a coincidental k-mer collision yields 1.
    pub max_block: usize,
    /// `--reference` tier 2: a read of this fragment that carries NO signature k-mer
    /// but sits in a reconstructed arm — (side: 0=A/1=B, arm k-mers on that read).
    /// Evidence against a coincidental k-mer hit or a one-read chimera, not against
    /// carryover or index hopping, whose molecules carry their mates too (audit 7 C7-038).
    /// `None` without a reference or without such a mate.
    pub mate_arm: Option<(u8, u32)>,
}

/// `--reference` tier 3: a fragment with NO signature k-mer whose two reads sit wholly
/// in OPPOSITE arms — evidence the two loci are joined in one molecule, without any
/// read crossing the junction. Breakpoint-UNspecific by nature: corroboration only,
/// never part of the verdict.
pub struct GapStraddler {
    pub qname: String,
    pub kmers_a: u32,
    pub kmers_b: u32,
}

/// `--reference` recovery: a fragment with NO signature k-mer, at least one of whose
/// reads realigns across the junction boundary (see [`arms::recovery_check`]) — a
/// junction read whose errors destroyed its signature k-mers. Junction-SPECIFIC, unlike
/// the other arm tiers, but still reported as corroboration: promoting recovered reads
/// into the verdict floor deserves its own benchmark first.
pub struct RecoveredFragment {
    pub qname: String,
    pub reads: usize,
    /// Largest boundary crossing among its recovered reads (bases on the weaker side).
    pub cross: usize,
    /// Fewest mismatches among its recovered reads.
    pub mm: u32,
}

/// Scan results for one signature.
pub struct SignatureResult {
    pub fragments: Vec<FragmentHit>,
    /// reads carrying >=1 signature k-mer per (run, position), for the depth stats.
    pub kmer_depth: HashMap<(usize, usize), u32>,
    /// Tier-3 fragments (see [`GapStraddler`]). Empty without `--reference`.
    pub gap_straddlers: Vec<GapStraddler>,
    /// Error-recovered junction fragments. Empty without `--reference`.
    pub recovered: Vec<RecoveredFragment>,
}

pub struct ScanTotals {
    pub records: u64,
    /// Fragments in the BAM: unpaired primaries + first-in-pair primaries. The
    /// per-million rate's denominator — counted without holding qnames in memory.
    pub fragments: u64,
    /// Primary records skipped as duplicate (0x400) or QC-fail (0x200). Kept out of the
    /// hits and out of both totals above: a flagged copy is not another molecule.
    pub skipped_flagged: u64,
    /// Scanned primary records whose CIGAR hard-clips bases (`H`): an aligner removed them
    /// from `SEQ`, so junction bases among them were never scanned (audit 7 C7-097). Counted,
    /// and a `not_detected` verdict is qualified when any exist. 0 for FASTQ input.
    pub hard_clipped: u64,
}

fn longest_block(positions: &mut Vec<(usize, usize)>) -> usize {
    positions.sort_unstable();
    positions.dedup();
    let mut best = 0usize;
    let mut cur = 0usize;
    let mut prev: Option<(usize, usize)> = None;
    for &(run, pos) in positions.iter() {
        cur = match prev {
            Some((pr, pp)) if pr == run && pos == pp + 1 => cur + 1,
            _ => 1,
        };
        best = best.max(cur);
        prev = Some((run, pos));
    }
    best
}

/// Per-fragment arm profile: arm k-mer counts per read slot (unpaired/R1/R2) per side,
/// and whether that slot's read carried any SIGNATURE k-mer (a corroborating mate must
/// not itself be the junction read).
#[derive(Default, Clone)]
struct ArmProfile {
    counts: [[u32; 2]; 3],
    sig_slot: [bool; 3],
}

/// Stream the BAM once, matching every read's canonical k-mers against every signature
/// (and, with `--reference`, against every signature's reconstructed arms).
/// Where the reads come from: a (consensus) BAM, or one/two FASTQ files. The scan is
/// alignment-free either way — this is the only place the container matters.
pub enum ReadInput<'a> {
    /// A BAM or CRAM, with the reference a CRAM is decoded against (`reads_input`).
    Bam(&'a std::path::Path, Option<&'a std::path::Path>),
    Fastq(&'a [std::path::PathBuf]),
}

#[allow(clippy::too_many_arguments)]
pub fn scan(
    input: ReadInput<'_>,
    sigs: &[signature::Signature],
    sig_arms: &[Option<arms::Arms>],
    k: usize,
    min_arm_kmers: u32,
    min_recovery_cross: u32,
    max_recovery_mm: u32,
) -> Result<(Vec<SignatureResult>, ScanTotals)> {
    // k-mer -> every (signature, run, pos) that claims it. Signatures of different
    // junctions share no k-mers in practice, but the map must not assume that.
    let mut owners: HashMap<u64, Vec<(usize, usize, usize)>> = HashMap::new();
    for (si, s) in sigs.iter().enumerate() {
        for (&km, &(run, pos)) in &s.kmers {
            owners.entry(km).or_default().push((si, run, pos));
        }
    }
    // arm k-mer -> every (signature, location) that claims it.
    let mut arm_owners: HashMap<u64, Vec<(usize, arms::ArmKmer)>> = HashMap::new();
    for (si, a) in sig_arms.iter().enumerate() {
        if let Some(a) = a {
            for (&km, &loc) in &a.kmers {
                arm_owners.entry(km).or_default().push((si, loc));
            }
        }
    }

    let mut results: Vec<SignatureResult> = sigs
        .iter()
        .map(|_| SignatureResult {
            fragments: Vec::new(),
            kmer_depth: HashMap::new(),
            gap_straddlers: Vec::new(),
            recovered: Vec::new(),
        })
        .collect();
    // (signature, qname) -> accumulating fragment. BTreeMap: deterministic output order.
    let mut frags: BTreeMap<(usize, String), FragmentHit> = BTreeMap::new();
    // (signature, qname) -> arm profile, for every fragment touching an arm at all.
    let mut arm_prof: BTreeMap<(usize, String), ArmProfile> = BTreeMap::new();
    // (signature, qname) -> (recovered reads, best crossing, fewest mismatches).
    let mut recovered: BTreeMap<(usize, String), (usize, usize, u32)> = BTreeMap::new();

    let mut totals = ScanTotals {
        records: 0,
        fragments: 0,
        skipped_flagged: 0,
        hard_clipped: 0,
    };

    // One read, whatever container it came from — BAM or FASTQ. Early exits that were
    // `continue` in the old loop are plain returns; the drivers below own record
    // counting and format-specific skips.
    let mut handle = |qname: &str, seq: &[u8], mate: u8, paired: bool| {
        // (signature, run, runpos, readpos) hits for THIS record, collected before
        // touching the fragment map so the read sequence is stored at most once.
        let mut hits: Vec<(usize, usize, usize, usize)> = Vec::new();
        // (signature -> per-side arm k-mer counts) for THIS record, plus the arm
        // anchor NEAREST a junction boundary per signature — the placement error
        // recovery aligns from.
        let mut arm_hits: BTreeMap<usize, [u32; 2]> = BTreeMap::new();
        let mut arm_anchor: BTreeMap<usize, (arms::ArmKmer, usize, usize)> = BTreeMap::new();
        for (km, readpos) in crate::kmer::kmer_iter(seq, k) {
            if let Some(v) = owners.get(&km) {
                for &(si, run, pos) in v {
                    hits.push((si, run, pos, readpos));
                }
            }
            if let Some(v) = arm_owners.get(&km) {
                for &(si, loc) in v {
                    arm_hits.entry(si).or_default()[loc.side as usize] += 1;
                    let boundary =
                        sig_arms[si].as_ref().unwrap().templates[loc.pair as usize].boundary;
                    let dist =
                        (loc.tpos as isize + k as isize / 2 - boundary as isize).unsigned_abs();
                    match arm_anchor.get(&si) {
                        Some(&(_, _, best)) if best <= dist => {}
                        _ => {
                            arm_anchor.insert(si, (loc, readpos, dist));
                        }
                    }
                }
            }
        }
        if hits.is_empty() && arm_hits.is_empty() {
            return;
        }
        let slot = match (paired, mate) {
            (false, _) => 0usize, // unpaired
            (true, 1) => 1,
            _ => 2,
        };
        for (&si, &counts) in &arm_hits {
            let p = arm_prof.entry((si, qname.to_string())).or_default();
            p.counts[slot][0] += counts[0];
            p.counts[slot][1] += counts[1];
        }
        // Error recovery: a read with arm k-mers near a boundary but NO signature
        // k-mers may be a junction read whose errors destroyed them — realign it
        // against the fused template from its anchor. Corroboration tier, like the
        // others; recovered fragments are tallied per (signature, qname) below.
        if hits.is_empty() {
            for (&si, &(loc, rpos, _)) in &arm_anchor {
                let arms_si = sig_arms[si].as_ref().unwrap();
                let t = &arms_si.templates[loc.pair as usize];
                if let Some((cross, mm)) = arms::recovery_check(
                    &t.seq,
                    t.boundary,
                    t.wt_agree,
                    seq,
                    loc.tpos as usize,
                    rpos,
                    k,
                    min_recovery_cross as usize,
                    max_recovery_mm,
                ) {
                    let e = recovered.entry((si, qname.to_string())).or_insert((
                        0usize,
                        0usize,
                        u32::MAX,
                    ));
                    e.0 += 1;
                    e.1 = e.1.max(cross);
                    e.2 = e.2.min(mm);
                }
            }
        }
        // A slot that carried any signature k-mer is the junction read, not a mate.
        if !hits.is_empty() {
            let sig_set: std::collections::BTreeSet<usize> =
                hits.iter().map(|&(si, ..)| si).collect();
            for si in sig_set {
                arm_prof
                    .entry((si, qname.to_string()))
                    .or_default()
                    .sig_slot[slot] = true;
            }
        }
        if hits.is_empty() {
            return;
        }
        let mut by_sig: BTreeMap<usize, Vec<(usize, usize, usize)>> = BTreeMap::new();
        for (si, run, pos, readpos) in hits {
            by_sig.entry(si).or_default().push((run, pos, readpos));
        }
        for (si, matches) in by_sig {
            for &(run, pos, _) in &matches {
                *results[si].kmer_depth.entry((run, pos)).or_insert(0) += 1;
            }
            let f = frags
                .entry((si, qname.to_string()))
                .or_insert_with(|| FragmentHit {
                    qname: qname.to_string(),
                    reads: Vec::new(),
                    kmer_positions: Vec::new(),
                    max_block: 0,
                    mate_arm: None,
                });
            f.kmer_positions
                .extend(matches.iter().map(|&(run, pos, _)| (run, pos)));
            f.reads.push(ReadHit {
                mate,
                seq: String::from_utf8_lossy(seq).into_owned(),
                matches,
            });
        }
    };

    match input {
        ReadInput::Bam(bam_path, reference) => {
            // A CRAM decodes with --reference (*change after v0.1.26, audit 6 C6-029:* it was
            // opened with none, so htslib looked a reference up by itself).
            let mut reader = crate::reads_input::open(bam_path, reference)
                .with_context(|| format!("failed to open BAM {}", bam_path.display()))?;
            let mut record = bam::Record::new();
            while let Some(r) = reader.read(&mut record) {
                r.context("BAM read failed")?;
                let flags = record.flags();
                if flags & crate::read_policy::ALIGNER_COPY != 0 {
                    continue; // secondary / supplementary: the aligner's copies, not reads
                }
                // `genotype` has no --keep-duplicate-flagged: it always honours duplicate
                // marking (the default policy, as `fusions` runs by default).
                if !crate::read_policy::ReadPolicy::default().is_calling_read(flags) {
                    // Duplicate / QC-fail: a marked copy is not a new molecule, and the
                    // caller's scan skips duplicates too (by default).
                    totals.skipped_flagged += 1;
                    continue;
                }
                totals.records += 1;
                if flags & 0x1 == 0 || flags & 0x40 != 0 {
                    totals.fragments += 1;
                }
                if record
                    .cigar()
                    .iter()
                    .any(|c| matches!(c, bam::record::Cigar::HardClip(_)))
                {
                    totals.hard_clipped += 1;
                }
                let qname = String::from_utf8_lossy(record.qname()).into_owned();
                let mate: u8 = if flags & 0x80 != 0 { 2 } else { 1 };
                handle(&qname, &record.seq().as_bytes(), mate, flags & 0x1 != 0);
            }
        }
        ReadInput::Fastq(files) => {
            let mut src = crate::fastq::FastqSource::open(files)?;
            let paired = src.paired();
            while let Some((qname, mut seq, _qual, mate)) = src.next_read()? {
                // FASTQ may spell bases in lowercase; a BAM's 4-bit encoding cannot. Uppercase
                // here so every tier sees the read as the BAM path would: the recovery tier
                // compares the read base by base with the uppercased arm template (GS-7).
                seq.make_ascii_uppercase();
                totals.records += 1;
                if !paired || mate == 1 {
                    totals.fragments += 1;
                }
                handle(&qname, &seq, mate, paired);
            }
        }
    }

    for ((si, qname), mut f) in frags {
        f.max_block = longest_block(&mut f.kmer_positions);
        // Tier 2: a slot with arm k-mers and NO signature k-mers is a corroborating
        // mate. The dominant side and its count, from the best such slot.
        if let Some(p) = arm_prof.get(&(si, qname)) {
            f.mate_arm = (0..3)
                .filter(|&i| !p.sig_slot[i])
                .map(|i| {
                    let (a, b) = (p.counts[i][0], p.counts[i][1]);
                    if a >= b {
                        (0u8, a)
                    } else {
                        (1u8, b)
                    }
                })
                .filter(|&(_, n)| n >= min_arm_kmers)
                .max_by_key(|&(_, n)| n);
        }
        results[si].fragments.push(f);
    }
    // Tier 3: fragments with NO signature k-mer whose reads sit wholly in OPPOSITE arms.
    let sig_frag_names: Vec<std::collections::BTreeSet<String>> = results
        .iter()
        .map(|r| r.fragments.iter().map(|f| f.qname.clone()).collect())
        .collect();
    for ((si, qname), p) in &arm_prof {
        if sig_frag_names[*si].contains(qname) {
            continue;
        }
        let pure = |i: usize, side: usize| -> Option<u32> {
            let (own, other) = (p.counts[i][side], p.counts[i][1 - side]);
            (own >= min_arm_kmers && other == 0).then_some(own)
        };
        let best_a = (0..3)
            .filter_map(|i| pure(i, 0).map(|n| (i, n)))
            .max_by_key(|&(_, n)| n);
        let best_b = (0..3)
            .filter_map(|i| pure(i, 1).map(|n| (i, n)))
            .max_by_key(|&(_, n)| n);
        if let (Some((ia, na)), Some((ib, nb))) = (best_a, best_b) {
            if ia != ib {
                results[*si].gap_straddlers.push(GapStraddler {
                    qname: qname.clone(),
                    kmers_a: na,
                    kmers_b: nb,
                });
            }
        }
    }
    // Recovery only ran on reads with zero signature k-mers, but the FRAGMENT may still
    // have a signature hit on its other read — that fragment is already tier-1 evidence
    // and its extra read is mate-level detail, not a recovery.
    for ((si, qname), (reads, cross, mm)) in recovered {
        if sig_frag_names[si].contains(&qname) {
            continue;
        }
        results[si].recovered.push(RecoveredFragment {
            qname,
            reads,
            cross,
            mm,
        });
    }
    Ok((results, totals))
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    Detected,
    Trace,
    NotDetected,
    /// The signature cannot reach the block floor at all: its longest run of consecutive
    /// k-mers is shorter than `--min-kmer-block`, so no fragment could qualify whatever the
    /// sample holds. Not a negative result, and not reported as one.
    Unassessable,
}

impl Verdict {
    pub fn as_str(self) -> &'static str {
        match self {
            Verdict::Detected => "detected",
            Verdict::Trace => "trace",
            Verdict::NotDetected => "not_detected",
            Verdict::Unassessable => "unassessable",
        }
    }
}

/// Per-signature summary the TSV row and the report card are both built from —
/// one derivation, so the two outputs cannot disagree.
pub struct Summary {
    pub verdict: Verdict,
    pub n_qualifying: usize,
    pub n_fragments_hit: usize,
    pub n_reads_hit: usize,
    pub kmers_seen: usize,
    pub kmers_total: usize,
    pub max_block: usize,
    /// Qualifying fragments per million fragments scanned.
    pub rate_per_million: f64,
    /// Reads carrying each signature k-mer (unseen ones as 0), over every k-mer: min, the UPPER
    /// median (the element at n/2 of the sorted depths), max. Reads, not fragments: both mates
    /// and repeated positions count, so three molecules with overlapping mates can show a median
    /// of 6 beside 3 qualifying fragments. The TSV names the unit (`depth_*_reads`, audit 7
    /// C7-095).
    pub depth_min: u32,
    pub depth_median: u32,
    pub depth_max: u32,
    /// `--reference` tier 2: qualifying fragments with a corroborating mate in an arm.
    /// `None` without arms (not measured, distinct from measured-zero).
    pub n_corroborated: Option<usize>,
    /// `--reference` tier 3: gap-straddling fragments. `None` without arms.
    pub n_gap_straddlers: Option<usize>,
    /// `--reference` recovery: error-broken junction fragments realigned across the
    /// boundary. `None` without arms.
    pub n_recovered: Option<usize>,
}

pub fn summarize(
    sig: &signature::Signature,
    res: &SignatureResult,
    totals: &ScanTotals,
    min_fragments: u32,
    min_block: u32,
    has_arms: bool,
) -> Summary {
    let n_qualifying = res
        .fragments
        .iter()
        .filter(|f| f.max_block >= min_block as usize)
        .count();
    // The longest block any fragment could reach: the signature's own longest run of
    // consecutive k-mers (after subtraction). Below the floor, nothing can qualify.
    // An emptied signature (`Signature::emptied`) is unassessable whatever the floor, even 0.
    let best_possible = longest_block(&mut sig.kmers.values().copied().collect::<Vec<_>>());
    let verdict = if sig.kmers.is_empty() || best_possible < min_block as usize {
        Verdict::Unassessable
    } else if n_qualifying >= min_fragments as usize {
        Verdict::Detected
    } else if n_qualifying >= 1 {
        Verdict::Trace
    } else {
        Verdict::NotDetected
    };
    let mut seen: Vec<(usize, usize)> = res.kmer_depth.keys().copied().collect();
    seen.sort_unstable();
    seen.dedup();
    // Depth over EVERY signature k-mer, unseen ones as 0 — a detected verdict with a
    // median of 0 is a partial-signature hit and must read as one.
    let mut depths: Vec<u32> = sig
        .kmers
        .values()
        .map(|rp| res.kmer_depth.get(rp).copied().unwrap_or(0))
        .collect();
    depths.sort_unstable();
    let (dmin, dmed, dmax) = if depths.is_empty() {
        (0, 0, 0)
    } else {
        (depths[0], depths[depths.len() / 2], *depths.last().unwrap())
    };
    Summary {
        verdict,
        n_qualifying,
        n_fragments_hit: res.fragments.len(),
        n_reads_hit: res.fragments.iter().map(|f| f.reads.len()).sum(),
        kmers_seen: seen.len(),
        kmers_total: sig.kmers.len(),
        max_block: res.fragments.iter().map(|f| f.max_block).max().unwrap_or(0),
        rate_per_million: if totals.fragments > 0 {
            n_qualifying as f64 * 1e6 / totals.fragments as f64
        } else {
            0.0
        },
        depth_min: dmin,
        depth_median: dmed,
        depth_max: dmax,
        n_corroborated: has_arms.then(|| {
            res.fragments
                .iter()
                .filter(|f| f.max_block >= min_block as usize && f.mate_arm.is_some())
                .count()
        }),
        n_gap_straddlers: has_arms.then_some(res.gap_straddlers.len()),
        n_recovered: has_arms.then_some(res.recovered.len()),
    }
}

/// One bridged fusion's arms, as indices into the derived signature list.
struct BridgeGroup {
    pair: String,
    bridge_id: String,
    call_verdict: String,
    breakend_ids: [String; 2],
    arm_genes: [String; 2],
    idx: [usize; 2],
}

/// The arms' verdicts in order of strength. `Unassessable` ranks BELOW `NotDetected`: an arm
/// that cannot be assessed makes the bridge unassessable, never not_detected, so the bridge's
/// verdict does not depend on which arm is listed first (GS-3). Sharing rank 0 left the choice
/// to the tie-breaks (qualifying fragments, longest block, then arm order).
fn verdict_rank(v: Verdict) -> u8 {
    match v {
        Verdict::Unassessable => 0,
        Verdict::NotDetected => 1,
        Verdict::Trace => 2,
        Verdict::Detected => 3,
    }
}

/// Which of a bridge's two arm summaries is the WEAKER one — the arm whose numbers the
/// combined row reports. A bridged claim is only as strong as its weaker junction: the
/// arms share no molecules (each fragment crosses at most one junction), so pooling
/// them would count two different one-junction observations as one two-junction proof —
/// the exact inflation the bridge CALLER's per-arm floors exist to prevent. Ranked by
/// verdict tier, then qualifying fragments, then longest block, then signature k-mers seen,
/// then the signature's size, then the arm's gene name: the arms' content, never the order
/// the breakend_ids list them in (audit 7 C7-096: a full tie kept arm 0, and the commonest
/// follow-up outcome, both arms not detected, is a full tie on the first three).
fn weaker_arm(a: &Summary, b: &Summary, genes: [&str; 2]) -> usize {
    let key = |s: &Summary, g: &str| {
        (
            verdict_rank(s.verdict),
            s.n_qualifying,
            s.max_block,
            s.kmers_seen,
            s.kmers_total,
            g.to_string(),
        )
    };
    if key(b, genes[1]) < key(a, genes[0]) {
        1
    } else {
        0
    }
}

pub fn run_genotype(args: &crate::cli::GenotypeArgs) -> Result<()> {
    let k = args.kmer_size as usize;
    let input = match (&args.bam, args.fastq.as_slice()) {
        (Some(b), []) => ReadInput::Bam(b, args.reference.as_deref()),
        (None, files @ [_, ..]) => ReadInput::Fastq(files),
        _ => unreachable!("clap enforces exactly one of --bam / --fastq"),
    };
    // A truncated BAM reads as a complete shorter one (FASTQ is checked as each file opens).
    if let ReadInput::Bam(b, reference) = &input {
        crate::input_check::require_complete(b, "--bam")?;
        // A CRAM decodes against --reference, and only that one: refused here, before any work,
        // without it or when its header names a contig it lacks (`reads_input`, audit 6 C6-029).
        crate::reads_input::require_reference(b, "--bam", *reference)?;
    }
    let input_display = match &input {
        ReadInput::Bam(b, _) => b.display().to_string(),
        ReadInput::Fastq(files) => files
            .iter()
            .map(|f| f.display().to_string())
            .collect::<Vec<_>>()
            .join(" "),
    };
    // The sample by fusions' rules (`sample_identity`; *change after v0.1.27, audit 7 C7-086:* it
    // was the BAM's file stem, so a renamed file relabelled every row, and --sample-id was not
    // checked). BAM: --sample-id, else the header's one `@RG SM`. FASTQ has no header to name it.
    let sample_id = match &input {
        ReadInput::Bam(b, _) => {
            let header = crate::reads_input::header(b)?;
            let text =
                std::str::from_utf8(header.as_bytes()).context("BAM header is not valid UTF-8")?;
            crate::sample_identity::resolve(args.sample_id.as_deref(), text)?.id
        }
        ReadInput::Fastq(_) => match &args.sample_id {
            Some(id) => id.clone(),
            None => anyhow::bail!(
                "--fastq input has no read groups to name the sample: pass --sample-id"
            ),
        },
    };

    // `--reference` identity (X-3), before any work: its per-contig sequence digests, compared
    // with the BAM header's `@SQ` lines (lengths, and `M5` where present). A definite mismatch
    // stops here, as in `fusions`.
    let reference_identity = match &args.reference {
        Some(r) => Some(crate::artifact_identity::check_genotype_reference(
            r,
            args.bam.as_deref(),
        )?),
        None => None,
    };

    // Pair signatures from --novel/--junctions, bridged ones from --breakends. With
    // ONLY --breakends the pair path never runs (clap guarantees at least one source);
    // with both, one scan serves both event classes.
    let mut derivation = if args.novel.is_empty() {
        signature::Derivation {
            signatures: Vec::new(),
            warnings: Vec::new(),
        }
    } else {
        let derived = signature::derive(&signature::DeriveParams {
            novel: &args.novel,
            junctions: &args.junctions,
            contigs: &args.contigs,
            controls: &args.control,
            pair: args.pair.as_deref(),
            contig: args.contig,
            k,
        });
        match derived {
            Ok(d) => d,
            // "This pair has no pair-class signature" is fatal alone but expected when
            // --breakends is also given — an insertion-bridged event NEVER has one, and
            // failing here would make the flags unusable together on exactly the events
            // --breakends exists for. Only the two no-signature shapes are downgraded;
            // unreadable/malformed inputs still fail the run.
            Err(e)
                if !args.breakends.is_empty()
                    && (e.to_string().contains("no junction novel runs matched")
                        || e.to_string().contains("no signature could be derived")) =>
            {
                signature::Derivation {
                    signatures: Vec::new(),
                    warnings: vec![format!(
                        "pair-signature derivation found nothing ({e}); continuing on \
                         --breakends alone"
                    )],
                }
            }
            Err(e) => return Err(e),
        }
    };
    // Bridge bookkeeping: which two entries of `derivation.signatures` are one bridge's
    // arms. The arms scan and summarize like any signature; only the OUTPUT rows differ
    // (one combined row per bridge, reporting the weaker arm).
    let mut bridge_groups: Vec<BridgeGroup> = Vec::new();
    let n_pair_sigs = derivation.signatures.len();
    if !args.breakends.is_empty() {
        let bd =
            signature::derive_bridges(&args.breakends, &args.control, args.pair.as_deref(), k)?;
        derivation.warnings.extend(bd.warnings);
        for b in bd.bridges {
            let idx = derivation.signatures.len();
            let [arm_a, arm_b] = b.sigs;
            derivation.signatures.push(arm_a);
            derivation.signatures.push(arm_b);
            bridge_groups.push(BridgeGroup {
                pair: b.pair,
                bridge_id: b.bridge_id,
                call_verdict: b.call_verdict,
                breakend_ids: b.breakend_ids,
                arm_genes: b.arm_genes,
                idx: [idx, idx + 1],
            });
        }
    }
    if derivation.signatures.is_empty() {
        anyhow::bail!(
            "no signature could be derived from any input: no PASSing junction contig \
             (--novel/--junctions) and no scannable bridged row (--breakends) matched{}",
            args.pair
                .as_deref()
                .map(|p| format!(" --pair {p}"))
                .unwrap_or_default()
        );
    }
    for w in &derivation.warnings {
        warn!("{w}");
    }
    for s in &derivation.signatures {
        info!(
            pair = %s.pair,
            kmers = s.kmers.len(),
            runs = s.runs.len(),
            dropped_kmers = s.n_dropped_kmers,
            subtracted = s.n_subtracted,
            "signature derived"
        );
    }

    // `--reference` tiers: reconstruct each signature's arms before the scan. A tuple
    // that cannot be resolved warns and disables the tiers for that signature only.
    // Bridge-arm signatures skip reconstruction entirely: it is built for a two-gene
    // junction run (gene A flank, gene B flank), and a bridge arm's run is a gene flank
    // against an insert. The scan tiers degrade gracefully — the arm rows simply report NA
    // where pair rows report corroboration.
    let mut warnings = derivation.warnings.clone();
    let sig_arms: Vec<Option<arms::Arms>> = match &args.reference {
        None => derivation.signatures.iter().map(|_| None).collect(),
        Some(fa) => {
            if !bridge_groups.is_empty() {
                warnings.push(
                    "--reference arm tiers are not applied to bridged-arm signatures \
                     (arm reconstruction is built for two-gene junction runs; a bridge \
                     arm's run is a gene flank against an insert); their rows report NA \
                     for the arm-tier columns"
                        .to_string(),
                );
            }
            let mut fasta = crate::build_fusion_index::IndexedFasta::open(fa)?;
            derivation
                .signatures
                .iter()
                .enumerate()
                .map(|(i, sig)| {
                    if i >= n_pair_sigs {
                        None
                    } else {
                        arms::reconstruct(&mut fasta, sig, args.arm_window, k, &mut warnings)
                    }
                })
                .collect()
        }
    };
    for w in warnings.iter().skip(derivation.warnings.len()) {
        warn!("{w}");
    }
    for (sig, a) in derivation.signatures.iter().zip(&sig_arms) {
        if let Some(a) = a {
            info!(
                pair = %sig.pair,
                junctions = a.pairs.len(),
                arm_kmers = a.kmers.len(),
                "arms reconstructed from the reference"
            );
        }
    }

    info!(input = %input_display, "scanning reads...");
    let (results, totals) = scan(
        input,
        &derivation.signatures,
        &sig_arms,
        k,
        args.min_arm_kmers,
        args.min_recovery_cross,
        args.max_recovery_mm,
    )?;
    info!(
        records = totals.records,
        fragments = totals.fragments,
        skipped_duplicate_or_qcfail = totals.skipped_flagged,
        hard_clipped = totals.hard_clipped,
        "scan complete"
    );

    let summaries: Vec<Summary> = derivation
        .signatures
        .iter()
        .zip(&results)
        .zip(&sig_arms)
        .map(|((s, r), a)| {
            summarize(
                s,
                r,
                &totals,
                args.min_fragments,
                args.min_kmer_block,
                a.is_some(),
            )
        })
        .collect();
    for (sig, sm) in derivation.signatures.iter().zip(&summaries) {
        // An emptied signature's reason is already among the derivation's warnings.
        if sm.verdict == Verdict::Unassessable && sig.emptied.is_none() {
            let longest = longest_block(&mut sig.kmers.values().copied().collect::<Vec<_>>());
            let msg = format!(
                "{}: the signature's longest run of consecutive k-mers is {longest}, below \
                 --min-kmer-block {}, so no fragment can qualify; verdict unassessable, not \
                 not_detected",
                sig.pair, args.min_kmer_block
            );
            tracing::warn!("{msg}");
            warnings.push(msg);
        }
        // C7-097 (option C): a negative from an input that lost bases says so.
        if sm.verdict == Verdict::NotDetected && totals.hard_clipped > 0 {
            let msg = format!(
                "{}: not_detected, but {} scanned records have hard-clipped bases (CIGAR H) that \
                 were never scanned; junction bases among them would be missed",
                sig.pair, totals.hard_clipped
            );
            tracing::warn!("{msg}");
            warnings.push(msg);
        }
    }

    // ---- results TSV: provenance as # comments, then one row per signature ----------
    let mut w = crate::out_file::OutFile::create(&args.output)
        .with_context(|| format!("failed to create output TSV {}", args.output.display()))?;
    // The build as `kintsugi --version` gives it (commit and dirty flag beside the version).
    writeln!(w, "# kintsugi genotype v{}", crate::cli::VERSION_LINE)?;
    writeln!(w, "# input: {input_display}")?;
    for (n, j) in args.novel.iter().zip(&args.junctions) {
        writeln!(w, "# novel: {}  junctions: {}", n.display(), j.display())?;
    }
    for b in &args.breakends {
        writeln!(w, "# breakends: {}", b.display())?;
    }
    for g in &bridge_groups {
        writeln!(
            w,
            "# bridge: {} {} = {}({}) + {}({}) — arms scanned separately; the row \
             reports the WEAKER arm, per-arm detail in arm_a/arm_b",
            g.pair,
            g.bridge_id,
            g.breakend_ids[0],
            g.arm_genes[0],
            g.breakend_ids[1],
            g.arm_genes[1]
        )?;
    }
    if args.control.is_empty() {
        writeln!(w, "# controls: NONE (no --control subtraction)")?;
    } else {
        for c in &args.control {
            writeln!(w, "# control: {}", c.display())?;
        }
    }
    writeln!(
        w,
        "# params: k={} min_fragments={} min_kmer_block={}",
        k, args.min_fragments, args.min_kmer_block
    )?;
    writeln!(
        w,
        "# scanned: {} records, {} fragments",
        totals.records, totals.fragments
    )?;
    writeln!(
        w,
        "# skipped: {} duplicate/QC-fail records (flag 0x400/0x200)",
        totals.skipped_flagged
    )?;
    writeln!(
        w,
        "# hard_clipped: {} records with hard-clipped bases (CIGAR H)",
        totals.hard_clipped
    )?;
    if let Some(r) = &args.reference {
        writeln!(
            w,
            "# reference: {} (arm_window={} min_arm_kmers={})",
            r.display(),
            args.arm_window,
            args.min_arm_kmers
        )?;
    }
    if let Some((content, check)) = &reference_identity {
        writeln!(w, "# reference_content: {content}")?;
        writeln!(w, "# reference_content_check: {check}")?;
    }
    for warning in &warnings {
        writeln!(w, "# warning: {warning}")?;
    }
    writeln!(
        w,
        "sample_id\tpair\tverdict\tfrags_qualifying\tfrags_any_hit\treads_hit\t\
         kmers_seen\tkmers_total\tmax_block\trate_per_million\t\
         depth_min_reads\tdepth_median_reads\tdepth_max_reads\t\
         mate_corroborated\tgap_straddlers\trecovered_frags\t\
         source_contigs\tdropped_runs\tdropped_kmers\tsubtracted_kmers\tarm_a\tarm_b"
    )?;
    let opt = |v: Option<usize>| v.map(|n| n.to_string()).unwrap_or_else(|| "NA".into());
    let row = |w: &mut dyn Write,
               pair: &str,
               s: &signature::Signature,
               m: &Summary,
               source: &str,
               subtracted: usize,
               arm_a: &str,
               arm_b: &str|
     -> Result<()> {
        writeln!(
            w,
            "{sample_id}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            pair,
            m.verdict.as_str(),
            m.n_qualifying,
            m.n_fragments_hit,
            m.n_reads_hit,
            m.kmers_seen,
            m.kmers_total,
            m.max_block,
            m.rate_per_million,
            m.depth_min,
            m.depth_median,
            m.depth_max,
            opt(m.n_corroborated),
            opt(m.n_gap_straddlers),
            opt(m.n_recovered),
            source,
            s.n_dropped_runs,
            s.n_dropped_kmers,
            subtracted,
            arm_a,
            arm_b,
        )?;
        Ok(())
    };
    // Pair signatures: one row each, exactly as before --breakends existed.
    for (s, m) in derivation.signatures[..n_pair_sigs].iter().zip(&summaries) {
        let contigs = s
            .source_contigs
            .iter()
            .map(|(c, v)| format!("{c}:{v}"))
            .collect::<Vec<_>>()
            .join(";");
        row(&mut w, &s.pair, s, m, &contigs, s.n_subtracted, "NA", "NA")?;
    }
    // Bridges: ONE row per bridge, never one per arm — every downstream consumer keys
    // rows by (sample, pair), and two rows of one pair would double-count. The row IS
    // the weaker arm's summary (a bridged claim is as strong as its weaker junction),
    // every count of it, `subtracted_kmers` included (audit 7 C7-039: it was the two arms'
    // sum); both arms' numbers ride in arm_a/arm_b so nothing is hidden by the minimum.
    for g in &bridge_groups {
        let arm = |i: usize| -> String {
            let m = &summaries[g.idx[i]];
            format!(
                "{}:{}:q={}:block={}:kmers={}/{}:sub={}",
                g.arm_genes[i],
                m.verdict.as_str(),
                m.n_qualifying,
                m.max_block,
                m.kmers_seen,
                m.kmers_total,
                derivation.signatures[g.idx[i]].n_subtracted
            )
        };
        let wk = weaker_arm(
            &summaries[g.idx[0]],
            &summaries[g.idx[1]],
            [&g.arm_genes[0], &g.arm_genes[1]],
        );
        let s_weak = &derivation.signatures[g.idx[wk]];
        let m_weak = &summaries[g.idx[wk]];
        let source = format!(
            "{}:{}+{}:bridged",
            g.bridge_id, g.breakend_ids[0], g.breakend_ids[1]
        );
        row(
            &mut w,
            &g.pair,
            s_weak,
            m_weak,
            &source,
            s_weak.n_subtracted,
            &arm(0),
            &arm(1),
        )?;
    }
    w.commit()?;
    info!(output = %args.output.display(), "genotype results TSV written");

    if let Some(html) = &args.html_report {
        // The same weaker-arm choice the TSV rows made, re-expressed for the page — one
        // rollup per bridge so the report cannot lead with a green arm card while the
        // verdict of record is the other arm's `trace`.
        let bridge_json: Vec<report::BridgeJson> = bridge_groups
            .iter()
            .map(|g| {
                let wk = weaker_arm(
                    &summaries[g.idx[0]],
                    &summaries[g.idx[1]],
                    [&g.arm_genes[0], &g.arm_genes[1]],
                );
                report::BridgeJson {
                    pair: g.pair.clone(),
                    bridge_id: g.bridge_id.clone(),
                    call_verdict: g.call_verdict.clone(),
                    verdict: summaries[g.idx[wk]].verdict.as_str(),
                    n_qualifying: summaries[g.idx[wk]].n_qualifying,
                    rate_per_million: summaries[g.idx[wk]].rate_per_million,
                    weaker: wk,
                    sig_idx: g.idx,
                    arms: (0..2)
                        .map(|i| report::BridgeArmJson {
                            gene: g.arm_genes[i].clone(),
                            breakend_id: g.breakend_ids[i].clone(),
                            verdict: summaries[g.idx[i]].verdict.as_str(),
                            n_qualifying: summaries[g.idx[i]].n_qualifying,
                            rate_per_million: summaries[g.idx[i]].rate_per_million,
                            max_block: summaries[g.idx[i]].max_block,
                            kmers_seen: summaries[g.idx[i]].kmers_seen,
                            kmers_total: summaries[g.idx[i]].kmers_total,
                        })
                        .collect(),
                }
            })
            .collect();
        report::write_report(
            html,
            &sample_id,
            args,
            &derivation,
            &sig_arms,
            &warnings,
            &results,
            &summaries,
            &totals,
            k,
            &bridge_json,
        )?;
        info!(output = %html.display(), "genotype HTML report written");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn frag(positions: &[(usize, usize)]) -> FragmentHit {
        let mut f = FragmentHit {
            qname: "q".into(),
            reads: Vec::new(),
            kmer_positions: positions.to_vec(),
            max_block: 0,
            mate_arm: None,
        };
        f.max_block = longest_block(&mut f.kmer_positions);
        f
    }

    /// A signature whose longest run of consecutive k-mers is below the block floor can never
    /// qualify a fragment: its verdict is unassessable, not not_detected.
    #[test]
    fn a_signature_shorter_than_the_block_floor_is_unassessable() {
        let totals = ScanTotals {
            records: 0,
            fragments: 0,
            skipped_flagged: 0,
            hard_clipped: 0,
        };
        let res = result_of(Vec::new());
        assert!(summarize(&sig_of(4), &res, &totals, 3, 5, false).verdict == Verdict::Unassessable);
        assert!(summarize(&sig_of(5), &res, &totals, 3, 5, false).verdict == Verdict::NotDetected);
        assert_eq!(Verdict::Unassessable.as_str(), "unassessable");
    }

    /// Block length is consecutive positions WITHIN one run — two runs do not chain,
    /// and duplicate positions (both mates covering one k-mer) do not inflate.
    #[test]
    fn block_length_is_per_run_and_deduplicated() {
        assert_eq!(frag(&[(0, 3), (0, 4), (0, 5)]).max_block, 3);
        assert_eq!(frag(&[(0, 3), (0, 3), (0, 4)]).max_block, 2);
        assert_eq!(frag(&[(0, 3), (1, 4), (1, 5)]).max_block, 2);
        assert_eq!(frag(&[(0, 3), (0, 5), (0, 7)]).max_block, 1);
        assert_eq!(frag(&[]).max_block, 0);
    }

    fn sig_of(n_kmers: usize) -> signature::Signature {
        signature::Signature {
            pair: "A::B".into(),
            runs: Vec::new(),
            kmers: (0..n_kmers as u64).map(|i| (i, (0, i as usize))).collect(),
            source_contigs: Vec::new(),
            n_dropped_runs: 0,
            n_dropped_kmers: 0,
            n_subtracted: 0,
            breakpoints: Vec::new(),
            provenance: Default::default(),
            emptied: None,
        }
    }

    fn result_of(frags: Vec<FragmentHit>) -> SignatureResult {
        let mut kmer_depth = HashMap::new();
        for f in &frags {
            for &rp in &f.kmer_positions {
                *kmer_depth.entry(rp).or_insert(0) += 1;
            }
        }
        SignatureResult {
            fragments: frags,
            kmer_depth,
            gap_straddlers: Vec::new(),
            recovered: Vec::new(),
        }
    }

    fn summary_of(verdict: Verdict, q: usize, block: usize) -> Summary {
        Summary {
            verdict,
            n_qualifying: q,
            n_fragments_hit: q,
            n_reads_hit: q,
            kmers_seen: 0,
            kmers_total: 10,
            max_block: block,
            rate_per_million: 0.0,
            depth_min: 0,
            depth_median: 0,
            depth_max: 0,
            n_corroborated: None,
            n_gap_straddlers: None,
            n_recovered: None,
        }
    }

    /// The weaker arm decides the bridge row: verdict tier first, then qualifying
    /// fragments, then block length, then k-mers seen and signature size, then the gene name
    /// (C7-096): a full tie is broken by the arms' content, the same in either order.
    #[test]
    fn the_weaker_arm_is_the_bridge_verdict() {
        let det = |q, b| summary_of(Verdict::Detected, q, b);
        assert_eq!(
            weaker_arm(&det(5, 8), &summary_of(Verdict::Trace, 2, 8), G),
            1,
            "verdict tier outranks counts"
        );
        assert_eq!(
            weaker_arm(&summary_of(Verdict::NotDetected, 0, 0), &det(9, 9), G),
            0
        );
        assert_eq!(weaker_arm(&det(3, 8), &det(7, 8), G), 0, "fewer qualifying");
        assert_eq!(weaker_arm(&det(7, 4), &det(7, 9), G), 0, "shorter block");
        // A full tie: the gene name decides, so the same gene in either order.
        assert_eq!(weaker_arm(&det(7, 9), &det(7, 9), ["GENEB", "GENEA"]), 1);
        assert_eq!(weaker_arm(&det(7, 9), &det(7, 9), ["GENEA", "GENEB"]), 0);
    }

    /// Two arm genes for the weaker-arm tests; their names decide only a full tie.
    const G: [&str; 2] = ["GENEA", "GENEB"];

    /// GS-3: an unassessable arm is the weaker arm against every other verdict, in either
    /// order and whatever the other numbers, so a bridge with one is unassessable — never
    /// not_detected. Unassessable and not_detected once shared a rank, which left the verdict
    /// to the tie-breaks: (unassessable, not_detected) read unassessable and the reverse order
    /// not_detected, and an unassessable arm with a longer block lost to a not_detected one.
    #[test]
    fn an_unassessable_arm_makes_the_bridge_unassessable_in_either_order() {
        let u = |b| summary_of(Verdict::Unassessable, 0, b);
        for other in [
            summary_of(Verdict::NotDetected, 0, 0),
            summary_of(Verdict::NotDetected, 0, 4),
            summary_of(Verdict::Trace, 1, 9),
            summary_of(Verdict::Detected, 7, 9),
        ] {
            for ub in [0, 3] {
                let pick = |a: &Summary, b: &Summary| [a, b][weaker_arm(a, b, G)].verdict;
                assert!(pick(&u(ub), &other) == Verdict::Unassessable);
                assert!(pick(&other, &u(ub)) == Verdict::Unassessable);
            }
        }
    }

    /// GS-4: a signature with no k-mer left is unassessable at any block floor, 0 included:
    /// with nothing to scan for, no count of fragments says anything.
    #[test]
    fn an_emptied_signature_is_unassessable_at_any_floor() {
        let mut sig = sig_of(0);
        sig.emptied = Some("every k-mer subtracted".into());
        let totals = ScanTotals {
            records: 10,
            fragments: 10,
            skipped_flagged: 0,
            hard_clipped: 0,
        };
        for floor in [0, 1, 5] {
            let m = summarize(&sig, &result_of(Vec::new()), &totals, 3, floor, false);
            assert!(m.verdict == Verdict::Unassessable, "floor {floor}");
            assert_eq!(m.kmers_total, 0);
        }
    }

    /// The verdict boundaries: 3 qualifying fragments = detected, 1-2 = trace, and a
    /// stray single k-mer (block 1 < floor) drives NOTHING no matter how many fragments
    /// carry it — the coincidental-match noise floor has exactly this shape.
    #[test]
    fn verdict_tiers_and_the_block_gate() {
        let sig = sig_of(20);
        let totals = ScanTotals {
            records: 1000,
            fragments: 500,
            skipped_flagged: 0,
            hard_clipped: 0,
        };
        let block: Vec<(usize, usize)> = (3..9).map(|p| (0, p)).collect();
        for (n_block_frags, stray, expect) in [
            (3, 0, Verdict::Detected),
            (2, 0, Verdict::Trace),
            (1, 0, Verdict::Trace),
            (0, 0, Verdict::NotDetected),
            (0, 5, Verdict::NotDetected), // five stray-k-mer fragments: still nothing
            (2, 9, Verdict::Trace),       // strays cannot promote trace to detected
        ] {
            let mut frags: Vec<FragmentHit> = (0..n_block_frags).map(|_| frag(&block)).collect();
            frags.extend((0..stray).map(|_| frag(&[(0, 15)])));
            let m = summarize(&sig, &result_of(frags), &totals, 3, 5, false);
            assert!(
                m.verdict == expect,
                "block_frags={n_block_frags} stray={stray}: got {}",
                m.verdict.as_str()
            );
        }
    }

    /// The rate divides QUALIFYING fragments by fragments scanned.
    #[test]
    fn rate_counts_only_qualifying_fragments() {
        let sig = sig_of(20);
        let totals = ScanTotals {
            records: 0,
            fragments: 2_000_000,
            skipped_flagged: 0,
            hard_clipped: 0,
        };
        let block: Vec<(usize, usize)> = (0..6).map(|p| (0, p)).collect();
        let frags = vec![frag(&block), frag(&block), frag(&[(0, 15)])];
        let m = summarize(&sig, &result_of(frags), &totals, 3, 5, false);
        assert_eq!(m.n_qualifying, 2);
        assert!((m.rate_per_million - 1.0).abs() < 1e-9);
    }

    /// Depth stats cover every signature k-mer, unseen as zero: a hit on half the
    /// signature must not report a healthy median.
    #[test]
    fn depth_counts_unseen_kmers_as_zero() {
        let sig = sig_of(10);
        let block: Vec<(usize, usize)> = (0..3).map(|p| (0, p)).collect();
        let m = summarize(
            &sig,
            &result_of(vec![frag(&block)]),
            &ScanTotals {
                records: 1,
                fragments: 1,
                skipped_flagged: 0,
                hard_clipped: 0,
            },
            3,
            2,
            false,
        );
        assert_eq!(m.kmers_seen, 3);
        assert_eq!(m.depth_min, 0);
        assert_eq!(m.depth_median, 0);
        assert_eq!(m.depth_max, 1);
    }

    // ---- F-006: a germline variant near the breakpoint is not the junction ----------------

    fn pseudo(n: usize, mut seed: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                seed = seed
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[((seed >> 33) % 4) as usize]
            })
            .collect()
    }

    fn other(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        }
    }

    const K: usize = 23;
    /// Breakpoint in each gene's coordinates (gene A ends before it, gene B starts at it) and
    /// the contig window around it: the contig is A[50..150] + B[150..250], junction at 100.
    const BP: usize = 150;
    const JX: usize = 100;

    /// The diagnostic run's outputs for a junction A[..BP] + B[BP..] in a patient carrying a
    /// germline SNV `d` bases from the breakpoint (gene A side: `d` bases before it; gene B
    /// side: the `d`-th base after it), written as `fusions` would: every run of genome-novel
    /// contig k-mers in the novel TSV, the junction with its (clean) interval in the junction
    /// TSV. Returns the patient's two alleles and the derived signature.
    fn snv_signature(
        dir: &std::path::Path,
        d: usize,
        a_side: bool,
    ) -> (Vec<u8>, Vec<u8>, signature::Signature) {
        use std::collections::HashSet;
        let a_ref = pseudo(300, 7);
        let mut b_ref = pseudo(300, 8);
        // A clean break: neither gene's continuation matches the other's first base, so no
        // chance microhomology widens the interval the walls would read.
        b_ref[BP] = other(a_ref[BP]);
        b_ref[BP - 1] = other(a_ref[BP - 1]);
        let (mut a, mut b) = (a_ref.clone(), b_ref.clone());
        if a_side {
            a[BP - d] = other(a[BP - d]);
        } else {
            b[BP + d - 1] = other(b[BP + d - 1]);
        }
        let contig: Vec<u8> = [&a[BP - JX..BP], &b[BP..BP + 100]].concat();
        let reference: HashSet<u64> = crate::kmer::kmer_iter(&a_ref, K)
            .chain(crate::kmer::kmer_iter(&b_ref, K))
            .map(|(h, _)| h)
            .collect();
        let b_kmers: HashSet<u64> = crate::kmer::kmer_iter(&b_ref, K).map(|(h, _)| h).collect();
        let windows: Vec<(u64, usize)> = crate::kmer::kmer_iter(&contig, K).collect();
        // Maximal runs of novel windows.
        let mut runs: Vec<(usize, usize)> = Vec::new(); // (first start, last start)
        for &(h, pos) in &windows {
            if reference.contains(&h) {
                continue;
            }
            match runs.last_mut() {
                Some((_, last)) if *last + 1 == pos => *last = pos,
                _ => runs.push((pos, pos)),
            }
        }
        let mut novel = String::from(
            "sample_id\tgene_a\tgene_b\tcontig\trole\tcontig_filter\toffset\tn_kmers\tseq\n",
        );
        for &(first, last) in &runs {
            let seq = std::str::from_utf8(&contig[first..last + K]).unwrap();
            novel.push_str(&format!(
                "DX\tGENEA\tGENEB\t0\tjunction\tPASS\t{first}\t{}\t{seq}\n",
                last - first + 1
            ));
        }
        // The caller's k-mer junction offset: the first gene-B-labelled window, which a
        // gene-B-side SNV moves past the variant. The interval is the walls' (clean break).
        let jx_offset = windows
            .iter()
            .find(|(h, pos)| *pos >= JX && b_kmers.contains(h))
            .unwrap()
            .1;
        let junctions = format!(
            "sample_id\tgene_a\tgene_b\tchrom_a\tbreakpoint_a\tchrom_b\tbreakpoint_b\tisoform\t\
             n_isoforms\tcontig_idx\tcontig_len\tjunction_offset\tn_spanning\tn_contigs_merged\t\
             supporting_fragments\tpair_filter\tjunction_filter\tjunction_pass\tbp_a_modal_n\t\
             bp_b_modal_n\tjunction_interval\n\
             DX\tGENEA\tGENEB\tchr1\t1000\tchr2\t2000\t0\t1\t0\t200\t{jx_offset}\t9\t1\t9\tPASS\t\
             PASS\ttrue\t9\t9\t{}-{JX}\n",
            JX - 1
        );
        let (np, jp) = (dir.join("dx.novel.tsv"), dir.join("dx.junctions.tsv"));
        std::fs::write(&np, novel).unwrap();
        std::fs::write(&jp, junctions).unwrap();
        let d = signature::derive(&signature::DeriveParams {
            novel: std::slice::from_ref(&np),
            junctions: std::slice::from_ref(&jp),
            contigs: &[],
            controls: &[],
            pair: None,
            contig: None,
            k: K,
        })
        .unwrap();
        let sig = d.signatures.into_iter().next().unwrap();
        (a, b, sig)
    }

    fn verdict_of(dir: &std::path::Path, sig: &signature::Signature, reads: &[Vec<u8>]) -> Verdict {
        let fq = dir.join("followup.fq");
        let mut text = String::new();
        for (i, r) in reads.iter().enumerate() {
            let q = "I".repeat(r.len());
            text.push_str(&format!(
                "@m{i}\n{}\n+\n{q}\n",
                std::str::from_utf8(r).unwrap()
            ));
        }
        std::fs::write(&fq, text).unwrap();
        let files = [fq];
        let sigs = std::slice::from_ref(sig);
        let (res, totals) = scan(ReadInput::Fastq(&files), sigs, &[None], K, 1, 1, 0).unwrap();
        summarize(sig, &res[0], &totals, 3, 5, false).verdict
    }

    /// Six wild-type molecules from the patient's variant allele (no fusion) used to read
    /// `detected`: the variant's windows are novel and contiguous with the junction's, and
    /// the run-level rule took them all. With only junction-spanning windows in the
    /// signature they read `not_detected`, for an SNV 5 to 22 bases from the breakpoint on
    /// either side — while six molecules of the fusion itself, carrying the same SNV, still
    /// read `detected`.
    #[test]
    fn a_germline_snv_near_the_breakpoint_is_not_the_fusion() {
        for a_side in [true, false] {
            for d in [5usize, 9, 16, 22] {
                let dir = tempfile::tempdir().unwrap();
                let (a, b, sig) = snv_signature(dir.path(), d, a_side);
                let at = format!(
                    "SNV {d} bases from the breakpoint, gene {}",
                    if a_side { "A" } else { "B" }
                );
                // Every signature window spans the junction (covers contig 99 and 100).
                for &(run, pos) in sig.kmers.values() {
                    let s = sig.runs[run].offset + pos;
                    assert!(s < JX && s + K > JX, "{at}: window at {s}");
                }
                assert_eq!(sig.kmers.len(), K - 1, "{at}");
                // The run the old rule took whole carried the variant's windows too, d of
                // which a wild-type molecule shares: a block over the floor.
                assert_eq!(sig.runs.len(), 1, "{at}");
                assert_eq!(sig.runs[0].seq.len() - K + 1, K - 1 + d, "{at}");
                assert_eq!(sig.runs[0].junction_in_run + sig.runs[0].offset, JX, "{at}");

                let wild = if a_side { &a } else { &b };
                let wt: Vec<Vec<u8>> = (0..6)
                    .map(|i| wild[60 + 3 * i..200 + 3 * i].to_vec())
                    .collect();
                // The run-level rule this replaces: every k-mer of the crossing run.
                let r = &sig.runs[0];
                let whole = signature::Signature {
                    pair: sig.pair.clone(),
                    runs: vec![signature::SignatureRun {
                        contig: r.contig,
                        offset: r.offset,
                        seq: r.seq.clone(),
                        junction_in_run: r.junction_in_run,
                        junction_known: true,
                        view: r.view.clone(),
                    }],
                    kmers: crate::kmer::kmer_iter(r.seq.as_bytes(), K)
                        .map(|(h, pos)| (h, (0, pos)))
                        .collect(),
                    source_contigs: Vec::new(),
                    n_dropped_runs: 0,
                    n_dropped_kmers: 0,
                    n_subtracted: 0,
                    breakpoints: Vec::new(),
                    provenance: Default::default(),
                    emptied: None,
                };
                let v = verdict_of(dir.path(), &whole, &wt);
                assert!(
                    v == Verdict::Detected,
                    "{at}: the old rule read {}",
                    v.as_str()
                );
                let v = verdict_of(dir.path(), &sig, &wt);
                assert!(
                    v == Verdict::NotDetected,
                    "{at}: wild-type reads {}",
                    v.as_str()
                );

                let fusion: Vec<u8> = [&a[..BP], &b[BP..]].concat();
                let fx: Vec<Vec<u8>> = (0..6)
                    .map(|i| fusion[80 + 3 * i..220 + 3 * i].to_vec())
                    .collect();
                let v = verdict_of(dir.path(), &sig, &fx);
                assert!(v == Verdict::Detected, "{at}: fusion reads {}", v.as_str());
            }
        }
    }

    /// The block floor still reads the signature that survives the window rule: a junction
    /// whose interval leaves fewer spanning windows than `--min-kmer-block` is
    /// unassessable, not not_detected.
    #[test]
    fn a_signature_the_window_rule_leaves_below_the_floor_is_unassessable() {
        let dir = tempfile::tempdir().unwrap();
        let (_, _, mut sig) = snv_signature(dir.path(), 9, true);
        // Keep the four windows nearest gene B only, as an interval reaching far into B would.
        sig.kmers
            .retain(|_, &mut (_, pos)| pos >= sig.runs[0].seq.len() - K + 1 - 4);
        let totals = ScanTotals {
            records: 0,
            fragments: 0,
            skipped_flagged: 0,
            hard_clipped: 0,
        };
        let res = result_of(Vec::new());
        assert!(summarize(&sig, &res, &totals, 3, 5, false).verdict == Verdict::Unassessable);
    }
}
