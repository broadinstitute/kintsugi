use std::collections::HashMap;

use anyhow::{bail, Context, Result};
use rust_htslib::bam;
use tracing::info;

use crate::cli::FusionsArgs;
use crate::fusion_index::{load_index_with, KmerBuild};
use crate::fusion_noise::{compute_chimera_noise, write_fusion_qc_json};

// ─── Read → gene assignment ───────────────────────────────────────────────────

/// One record in the ASSEMBLY read set, with the identity needed to pair it with its mate.
///
/// This used to be a bare `Vec<u8>`. Read-through trimming needs to know which two records are
/// the two ends of one molecule, and this set is not index-parallel with `report_reads`. Today
/// both take the same records (calling reads only, the run's `ReadPolicy::is_calling_read`: no
/// secondary, supplementary, QC-fail or, by default, duplicate-flagged record) in the same order, but nothing ties them
/// together: `report_reads` later gains the second pass's recruits and this set does not. So
/// the identity travels with the sequence rather than being looked up positionally.
pub(crate) struct AsmRead {
    /// The bases as sequenced (`read_policy::as_sequenced`). Untrimmed: assembly consumes the whole read, and the
    /// clip is applied only where the read is MEASURED against a contig, and where its observation
    /// is decided (`molecules::assembly_observations` reads the insert).
    pub(crate) seq: Vec<u8>,
    pub(crate) name: String,
    /// 1 = first-in-template, 2 = last-in-template, 0 = unpaired.
    pub(crate) mate: u8,
    /// The molecule tag the molecule counts read: `RX`, else a sequenced UMI in the read name
    /// that the sample's barcode census admits, normalised (`normalise_umi`, so both strands of
    /// a duplex molecule agree); empty when the read carries none. With `name`, it says which
    /// reads are one molecule for assembly coverage (`molecules::assembly_molecules`, refined to
    /// observations by `molecules::assembly_observations`).
    pub(crate) umi: String,
    /// Read-through clip inferred from this fragment's mate overlap; empty when none was
    /// inferable. Stored rather than recomputed per consumer — the same measurement derived
    /// twice is how the mismatch rate and the pileup drift apart.
    pub(crate) clip: crate::fusion_insert::Clip,
}

pub(crate) struct ReadHit {
    gene_idx: u32,
    gene1_kmer_count: u32,
    gene1_kmer_min: u32,
    gene1_kmer_max: u32,
    /// Count of this read's gene1 k-mers that are genome-unique (genome_copies==1).
    /// 0 unless the unique-anchor filter is active (`index.unique_kmers.is_some()`).
    gene1_unique_count: u32,
    // Second-best gene on this read (if any k-mer hit a different gene).
    // Used by the junction-coherence filter to detect spanning reads.
    gene2_idx: Option<u32>,
    gene2_kmer_count: u32,
    gene2_kmer_min: u32,
    gene2_kmer_max: u32,
    /// Genome-unique k-mer count for gene2 (see `gene1_unique_count`).
    gene2_unique_count: u32,
    /// The record's mate side (`read_policy::mate_of`): pass 1 checks that no read name carries
    /// two primary records for one mate (audit 6 C6-047).
    mate: u8,
    /// The record's consensus family size (`scan::family_size`: `XV`, else `AD`+`BD`, else 1),
    /// CAPPED at 65,535 (`scan::capped_family`), set by pass 1 for qc.json's per-gene raw fragment
    /// counts (`coverage`, `on_target_raw_fragments`). Never read by calling. A `u16` beside `mate`
    /// so it sits in the padding the record already had: a `u32` here padded the record from 72 to
    /// 80 bytes, which a deep library's hundreds of millions of gene-assigned reads turn into
    /// gigabytes of peak memory (`a_read_hit_stays_72_bytes`).
    pub(crate) family: u16,
    // kmer_hits is populated only during the second BAM pass for kmer-hits-output;
    // empty during the first pass to avoid gigabytes of per-read detail on deep BAMs.
    pub(crate) kmer_hits: Vec<(u64, u32, usize)>, // (kmer_hash, matched_gene_idx, pos_in_read)
}

#[cfg(test)]
impl ReadHit {
    /// A `ReadHit` carrying only `kmer_hits` — the one field `accumulate_breakpoint_record`
    /// reads. Lets `fusion_breakpoints`' tests drive that function (whose accumulator fields are
    /// private to that module) without reconstructing a full gene assignment here.
    pub(crate) fn for_kmer_hits(kmer_hits: Vec<(u64, u32, usize)>) -> Self {
        ReadHit {
            gene_idx: 0,
            gene1_kmer_count: 0,
            gene1_kmer_min: 0,
            gene1_kmer_max: 0,
            gene1_unique_count: 0,
            gene2_idx: None,
            gene2_kmer_count: 0,
            gene2_kmer_min: 0,
            gene2_kmer_max: 0,
            gene2_unique_count: 0,
            mate: 0,
            family: 1,
            kmer_hits,
        }
    }
}

/// Canonical `GENE_A::GENE_B` label for a normalized `(min_index, max_index)` pair.
/// Uses gene-index order so every output — Parquet, TSV, the `FX` BAM tag, and the
/// kmer-hits TSV — labels the same fusion identically. (The Parquet `gene_a`/`gene_b`
/// columns are filled from `gene_names[key.0]`/`[key.1]`, matching this order.)
pub(crate) fn fusion_pair_label(key: (u32, u32), gene_names: &[String]) -> String {
    format!(
        "{}::{}",
        gene_names[key.0 as usize], gene_names[key.1 as usize]
    )
}

// ─── Breakpoint accumulation / consensus (see fusion_breakpoints) ─────────────
//
// SpanningReadData, SingleGeneReadData, BreakpointAccumulator, cigar_clip_bounds,
// seed_breakpoint_accumulators, accumulate_breakpoint_record, BreakpointStats,
// compute_breakpoint_stats, and their supporting median/std/clustering helpers all moved to
// `fusion_breakpoints.rs` (productionization audit item 4). `parallel_breakpoint_scan` below
// still drives them via `crate::fusion_breakpoints::{seed_breakpoint_accumulators,
// accumulate_breakpoint_record}`; `run_breakpoint_pass` calls
// `crate::fusion_breakpoints::compute_breakpoint_stats`.

/// Classify one assembled contig by which gene blocks it carries, for the per-pair summary in the
/// `--fusion-contigs-output` FASTA header. `n_a` / `n_b` are the contig's gene-A / gene-B labelled
/// k-mer counts; `junction` is whether it has a clean A→B transition (`FusionContig::junction_pos`).
///
/// - `"junction"`   — both genes present with a clean single A→B transition (the strong case).
/// - `"both-nojxn"` — both genes present but the blocks interleave (homology, not a clean cut), so
///   `find_junction` refused to report a single position.
/// - `"A-arm"` / `"B-arm"` — only one gene's k-mers. A pair that yields only arms (with the pair's
///   `pair_has_junction=false`) is a real junction whose join failed to bridge in assembly.
/// - `"off-target"` — no panel-gene k-mers at all (spurious / error sequence).
pub(crate) fn contig_role(n_a: usize, n_b: usize, junction: bool) -> &'static str {
    match (n_a > 0, n_b > 0) {
        (true, true) if junction => "junction",
        (true, true) => "both-nojxn",
        (true, false) => "A-arm",
        (false, true) => "B-arm",
        (false, false) => "off-target",
    }
}

pub(crate) mod anatomy;
mod assemble;
mod breakends;
mod contig_geometry;
pub(crate) mod coverage;
pub(crate) mod join_plot;
pub(crate) mod limits;
pub(crate) mod molecules;
mod named;
pub(crate) mod path_plot;
pub(crate) mod run_record;
pub(crate) mod tail_cert;
pub(crate) use breakends::is_primary_contig;
pub(crate) use contig_geometry::{Geometry, Orientations};
mod emit;
#[allow(dead_code)] // wired into the writers in the next steps (audit 7 C7-062)
pub(crate) mod frame;
mod kmer_wall;
mod pairs;
mod reads;
mod second_pass;
pub(crate) mod vcf;
// fusion_report addresses these through crate::fusions::*.
use assemble::{
    apply_insert_clips, assemble_all, build_junctions, claim_map_from, label_all,
    repool_foreign_fragments, representative_contig,
};
pub(crate) use assemble::{ContigMarkers, PairContigMetrics};
mod measure;
// fusion_report and vaf address FusionRecord/FilterSet through crate::fusions::*.
use emit::{
    assemble_and_write_contigs, write_fusion_background, write_fusion_parquet, write_fusion_seams,
    write_fusion_tsv,
};
#[cfg(test)]
pub(crate) use emit::{build_call_rows, BridgedCallRow, NamedCallRow};
pub(crate) use emit::{CallClass, CallRow, FilterSet, FusionRecord};
pub(crate) use named::ShortTails as NamedShortTails;
mod scan;
// Report code addresses these as crate::fusions::{fusion_layout_track, ContigEvidence}.
use measure::{contig_evidence_from, fragment_support, orphan_fragments_from, FusionStats};
pub(crate) use measure::{fusion_layout_track, ContigEvidence};
mod vaf;
use vaf::{compute_call_vafs, vaf_requested, write_fusion_vaf_tsv};
// scan reads the VAF clip floor.
use scan::{
    collect_supporting_reads, pass1_scan, run_breakpoint_pass, write_breakpoints_tsv, OutputPlan,
    StageProgress,
};
pub(super) use vaf::VAF_MIN_CLIP;
// `revcomp` stays addressable as `crate::fusions::revcomp` — four modules outside this
// tree call it there, and the split must not ripple into them.
pub(crate) use pairs::*;
use reads::resolve_pool_pair;
pub(crate) use reads::revcomp;
pub(crate) mod filters;
pub(crate) use filters::*;

// ─── Main entry point ─────────────────────────────────────────────────────────

/// `--fastq`: import the reads to a temporary unaligned BAM beside the output, so the
/// entire pipeline — spills, shard recovery, evidence outputs, the report — runs on it
/// unchanged. This is the documented `samtools import` path, made internal. The temp
/// file must OUTLIVE every pass (inspection outputs re-read the source), so the guard
/// is held for the whole of `detect_fusions` and removes the file on drop.
struct FastqImport(std::path::PathBuf);

impl Drop for FastqImport {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

fn import_fastq_to_ubam(
    files: &[std::path::PathBuf],
    output: &std::path::Path,
) -> Result<FastqImport> {
    let path = crate::run_paths::sidecar(output, "fastq_import.tmp.bam");
    let guard = FastqImport(path.clone());
    // No reference sequences (every record is unmapped), but a real `@HD` line, exactly as
    // `samtools import` writes. An EMPTY header text is not harmless: every BAM built from
    // this one by `Header::from_template` (the evidence BAM, its second-pass and breakend
    // rewrites) would start with a blank line, which htslib rejects.
    // No `@PG` either: this BAM is deleted before the run ends, and the evidence BAM built
    // from it records the run itself (one run, one `@PG`).
    let header = crate::bam_header::unaligned();
    let mut writer = bam::Writer::from_path(&path, &header, bam::Format::Bam)
        .with_context(|| format!("failed to create temporary uBAM {}", path.display()))?;
    let mut src = crate::fastq::FastqSource::open(files)?;
    let paired = src.paired();
    let mut n: u64 = 0;
    let mut record = bam::Record::new();
    while let Some((qname, seq, qual, mate)) = src.next_read()? {
        record.set(qname.as_bytes(), None, &seq, &qual);
        record.set_tid(-1);
        record.set_pos(-1);
        record.set_mtid(-1);
        record.set_mpos(-1);
        // Unmapped (+ mate unmapped when paired), with the template flags the pipeline's
        // fragment logic reads. Exactly what `samtools import` would write.
        record.set_flags(if paired {
            0x1 | 0x4 | 0x8 | if mate == 2 { 0x80 } else { 0x40 }
        } else {
            0x4
        });
        writer.write(&record)?;
        n += 1;
    }
    crate::out_file::close_bam(writer, &path, "temporary uBAM")?;
    info!(records = n, ubam = %path.display(), "FASTQ imported to temporary uBAM");
    Ok(guard)
}

pub fn detect_fusions(args: &FusionsArgs) -> Result<()> {
    // The run's wall time in qc.json's `run_resources` counts from here.
    let run_started = std::time::Instant::now();
    crate::reads_input::set_serial_decode_threads(args.threads as usize);
    let k = args.kmer_size as usize;
    anyhow::ensure!(k > 0 && k <= 31, "--kmer-size must be between 1 and 31");
    // Before anything is read or written (the FASTQ import below writes beside --output):
    // --output ends in `.parquet`, which the sidecars' names replace, and no output may name an
    // input or another output (`run_paths`).
    crate::run_paths::require_calls_suffix(&args.output)?;
    crate::run_paths::refuse_overlapping_paths(args)?;

    // Argument validation, BEFORE the FASTQ import, the index and the filter are read, so a
    // misconfigured run costs a second rather than a whole-library import or a genome-scale
    // localisation (*change after v0.1.27, audit 7 C7-088:* it ran after the FASTQ import).
    if !args.fastq.is_empty() {
        anyhow::ensure!(
                args.fusion_vaf_output.is_none(),
                "--fusion-vaf-output needs alignments (junction VAF counts evidence at the breakpoints in an indexed BAM) — it cannot be computed from FASTQ input"
            );
    }
    //
    // `--marker-metrics` without a filter is INERT, not harmless: markers are contig k-mers the
    // reference does not contain, so with nothing to ask there are no markers, every fragment is
    // `Unknown`, and no fragment is excluded from anything.
    //
    // Refused rather than warned because the failure is invisible in the output. The run
    // succeeds, `n_foreign` reads 0 on every contig, and `contig_mm_rate` comes back
    // un-filtered — indistinguishable from "the marker filter changed nothing on this data",
    // which is a conclusion someone would draw from a benchmark and would be wrong.
    // The fusions WDL once exposed `marker_metrics` for a release with no
    // `reference_kmers` input to pair it with, so every cloud run took this path silently.
    // Same shape as `--marker-metrics` below, and for the same reason: with no filter there are
    // no novel k-mers, so the seed order is unchanged and the run is silently identical to one
    // without the flag — a difference a reader would attribute to the data.
    // Same shape as the marker/seed checks below: explicit `--breakends true` with no
    // reference filter is a configuration error, not a silent no-op — the junction
    // straddle is DEFINED on the filter, so without one there are no candidates and
    // the run would be indistinguishable from "this sample has no breakends".
    if args.breakends == Some(true) && args.reference_kmers.is_none() {
        bail!(
            "--breakends needs --reference-kmers: a breakend candidate is a read whose \
             junction-straddle k-mers are absent from the reference, so with no filter \
             nothing qualifies. Build one with `kintsugi build-reference-kmers --fasta \
             <ref.fa> --output <out.duckdb>`, or drop --breakends."
        );
    }
    // Chaining and naming are CALL CLASSES, so whether they run must not depend on which
    // outputs were requested: each is on whenever its inputs are present, and a run that asks
    // for a class it cannot compute stops here, a second in, instead of silently dropping it.
    let breakends_on = args.breakends.unwrap_or(args.reference_kmers.is_some());
    // The split-read route is gone: breakends are walled and placed by sequence only. Asking
    // for it is an error, not a silent substitution.
    if args.breakend_placement == "sa" {
        bail!(
            "--breakend-placement sa was removed: breakends no longer read the aligner's SA tags, \
             CIGARs or mate fields. Their gene-side wall and foreign placement come from sequence \
             (docs/ALIGNMENT_FREE_BREAKENDS.md). Drop the flag (`kmer` is the only route) and \
             supply --reference-positions and --reference, or turn chaining off with \
             --breakends false."
        );
    }
    if args.bridge_min_partner_molecules.is_some() {
        tracing::warn!(
            "--bridge-min-partner-molecules has no effect: partner corroboration from SA \
             entries (B5b) was removed. The flag is accepted for existing workflows and will \
             be removed."
        );
    }
    // Both sequence inputs of the breakend path are required. Refuse rather than skip chaining
    // (which would drop a call class unasked).
    if breakends_on && args.reference_positions.is_none() {
        bail!(
            "breakend chaining is on (it is whenever --reference-kmers is given), and it places \
             foreign arms by sequence, which needs --reference-positions (build one with \
             `kintsugi build-reference-positions`). Supply it, or pass --breakends false to run \
             without bridged calls."
        );
    }
    if breakends_on && args.reference.is_none() {
        bail!(
            "breakend chaining is on (it is whenever --reference-kmers is given), and it finds \
             each breakend's gene-side wall by comparing the reads with the reference, which \
             needs --reference (the indexed FASTA the fusion index was built from). Supply it, \
             or pass --breakends false to run without bridged calls."
        );
    }
    let names_inputs = [
        ("--reference", args.reference.is_none()),
        ("--reference-kmers", args.reference_kmers.is_none()),
        ("--reference-positions", args.reference_positions.is_none()),
    ];
    // Naming is a call class like chaining, with the same rule: on whenever --reference-kmers
    // is given, and a missing input stops the run here. It used to switch itself off when
    // --reference was absent, with no message, although --reference is otherwise optional, so
    // a run that differed from the default one only by the FASTA lost every named call.
    let names_on = args
        .breakend_names
        .unwrap_or(args.reference_kmers.is_some());
    if names_on {
        let missing: Vec<&str> = names_inputs
            .iter()
            .filter(|(_, m)| *m)
            .map(|(f, _)| *f)
            .collect();
        if !missing.is_empty() {
            bail!(
                "breakend naming is on (it is whenever --reference-kmers is given) and needs {}: \
                 a breakend tail is found by its genome-novel straddle (--reference-kmers), \
                 walled and matched against the reference (--reference), and certified unique \
                 genome-wide (--reference-positions and --reference). Supply them, or pass \
                 --breakend-names false to run without named-breakend calls.",
                missing.join(", ")
            );
        }
    }
    // CRAM decodes against a reference. Without --reference, htslib falls back to REF_PATH /
    // the header's UR: field, possibly a network service: bases from a file nobody named. A
    // CRAM naming a contig --reference lacks is refused too (`reads_input`, audit 6 C6-029).
    if let Some(b) = args.bam.as_deref() {
        crate::reads_input::require_reference(b, "--bam", args.reference.as_deref())?;
    }
    // The contig anatomy, the arm-run rescue, VAF realignment and the join plot read
    // --reference through `IndexedFasta`, which needs a plain FASTA with its `.fai`. Opened
    // here so a compressed reference or a missing index is refused before the scan; some of
    // those readers treat an unreadable reference as "no reference" and would carry on.
    if let Some(fa) = args.reference.as_deref() {
        let fasta = crate::build_fusion_index::IndexedFasta::open(fa)
            .with_context(|| format!("--reference {}", fa.display()))?;
        // The named-tail certificate scans the reference's nuclear primary contigs for a second
        // copy of each tail; with none it would scan nothing and pass every tail. Refused here,
        // before any work, with the positions builder's wording. *Change after v0.1.26 (audit 7
        // D4-2):* reachable with a positions sidecar borrowed from a differently named FASTA.
        if names_on && !fasta.sequences().iter().any(|(n, _)| is_primary_contig(n)) {
            bail!(
                "{} has no primary contigs (chr1-22, X, Y or 1-22, X, Y); the named-tail \
                 certificate scans nothing. Breakend naming is on (it is whenever \
                 --reference-kmers is given): use a reference named that way, or pass \
                 --breakend-names false to run without named-breakend calls.",
                fa.display()
            );
        }
    }
    if args.fusion_novel_kmers_output.is_some() && args.reference_kmers.is_none() {
        bail!(
            "--fusion-novel-kmers-output needs --reference-kmers: a contig k-mer is novel when the \
             reference does not contain it, so with no filter the output would be empty. Build \
             one with `kintsugi build-reference-kmers --fasta <ref.fa> --output <out.duckdb>`."
        );
    }
    if args.second_pass == Some(true) && args.reference_kmers.is_none() {
        bail!(
            "--second-pass needs --reference-kmers: recruits are found by the junction's \
             genome-novel k-mers, which the filter defines. Build one with `kintsugi \
             build-reference-kmers --fasta <ref.fa> --output <out.duckdb>`, or drop \
             --second-pass true (it is on by default whenever the filter is given)."
        );
    }
    if args.seed_novel_first && args.reference_kmers.is_none() {
        bail!(
            "--seed-novel-first needs --reference-kmers: it orders assembly seeds by whether the \
             reference contains them, so with no filter nothing is novel and the seed order is \
             unchanged. Build one with `kintsugi build-reference-kmers --fasta <ref.fa> \
             --output <out.duckdb>`, or pass --seed-novel-first false. It is ON by default."
        );
    }
    if args.marker_metrics && args.reference_kmers.is_none() {
        bail!(
            "--marker-metrics needs --reference-kmers: markers are contig k-mers absent from the \
             reference, so with no filter there are none, and nothing would be excluded. Build \
             one with `kintsugi build-reference-kmers --fasta <ref.fa> --output \
             <out.duckdb>`, or pass --marker-metrics false. It is ON by default."
        );
    }
    if args.marker_support && args.reference_kmers.is_none() {
        bail!(
            "--marker-support needs --reference-kmers: markers are contig k-mers absent from the \
             reference, so with no filter no molecule is labelled foreign, and the support \
             counts would be silently unfiltered. Build one with `kintsugi \
             build-reference-kmers --fasta <ref.fa> --output <out.duckdb>`, or pass \
             --marker-support false. It is ON by default."
        );
    }

    // --reads-output is written, rewritten (the second-pass and breakend merges) and indexed at a
    // staging path beside it, and moved into place with its index only when the run has
    // finished: a failed run never leaves a truncated evidence BAM or a stale index there.
    let reads_stage = args
        .reads_output
        .as_deref()
        .map(crate::out_file::OutPath::create)
        .transpose()?;
    let staged_args: FusionsArgs;
    let args: &FusionsArgs = match &reads_stage {
        Some(st) => {
            staged_args = FusionsArgs {
                reads_output: Some(st.path().to_path_buf()),
                ..args.clone()
            };
            &staged_args
        }
        None => args,
    };

    // A BAM/CRAM that lost its tail reads as a complete shorter file. Checked after the argument
    // checks (they must not wait on a file) and before the identity check (which reads the BAM
    // header), the index, the filter or any pass. FASTQ input is checked as each file opens for
    // the import, which comes after every artifact check (below).
    if args.fastq.is_empty() {
        crate::input_check::require_complete(args.bam(), "--bam")?;
    }

    // Identity before the heavy loads: the artifacts' build fingerprints, and one assembly across
    // the index, the filter, the positions sidecar, --reference and the BAM header. A definite
    // mismatch stops here, a second in; an artifact without a fingerprint warns once. FASTQ input
    // has no header to compare (the import writes none), so it is checked before the import.
    let identity = crate::artifact_identity::check_run(args)?;
    // The sample every output names, from --sample-id or the header's one @RG SM (several are
    // refused without --sample-id), resolved here so a refusal costs no index load; FASTQ input
    // has no header until it is imported, below.
    let bam_sample = if args.fastq.is_empty() {
        Some(crate::sample_identity::resolve_for(args)?)
    } else {
        None
    };

    info!(index = %args.index.display(), "loading fusion k-mer index...");
    let index = load_index_with::<KmerBuild>(
        &args.index,
        k,
        args.max_kmer_copies,
        // No filter gates on genome-unique anchors any more — the rescue tiers that did are
        // gone. `n_unique_anchored` survives as an EMIT-ONLY diagnostic column, so tracking
        // runs only when it is explicitly asked for.
        args.emit_unique_anchor,
        // Explicitly requested: these must hard-error on an index without genome_copies
        // rather than silently degrade.
        args.emit_unique_anchor || args.max_kmer_copies.is_some(),
        args.skip_version_check,
    )?;

    // Breakend chaining keeps a foreign arm inside another panel gene out of chaining (the
    // panel-overlap demotion), which needs the gene spans only a stranded index loads. Refused on
    // a strandless (legacy) index rather than run without it, as naming already is. *Change
    // after v0.1.27 (audit 7 C7-067):* the demotion silently switched off.
    if breakends_on && !index.has_strand {
        bail!(
            "breakend chaining is on (it is whenever --reference-kmers is given), and this fusion \
             index has no gene strand (no gene_strand meta, so no gene spans): chaining could not \
             keep arms inside other panel genes out. Rebuild the index with this kintsugi, or \
             pass --breakends false to run without bridged calls."
        );
    }

    // Validated HERE for the same reason ref_kmers loads just below: a mistyped
    // `--fusion-pool-pair` gene otherwise errors AFTER the first BAM pass, minutes in.
    // The result is discarded; the second pass re-resolves it where it is used.
    resolve_pool_pair(args, &index)?;

    // Loaded HERE, before the BAM work, so a missing file or a k mismatch fails in a second
    // rather than after the scan. The loader refuses a filter built at a different k — one
    // queried at the wrong k answers confidently and wrongly, which is worse than not asking.
    let ref_kmers: Option<crate::reference_kmers::ReferenceKmers> = match args.reference_kmers {
        Some(ref p) => {
            let rk = crate::reference_kmers::ReferenceKmers::open(p, k as u8)?;
            // A filter too small for its consumers hides junction evidence (C7-025): the
            // default configuration refuses it, as it refuses a sidecar at a non-default
            // stride (audit 8 G4-1; Mark: A). The loader has warned either way.
            if let (true, Some(m)) = (
                args.require_artifact_fingerprints,
                rk.run_miss_over_budget(),
            ) {
                anyhow::bail!(
                    "--require-artifact-fingerprints: the reference k-mer filter {} is too small \
                     for its consumers: estimated false-positive rate {:.1}%, so a clean junction \
                     lacks an intact novel run {:.2}% of the time (budget {:.2}%), which hides \
                     recruit, breakend and named evidence. Rebuild it with `kintsugi \
                     build-reference-kmers` at its default --bits-per-kmer, or pass \
                     `--require-artifact-fingerprints false` to run outside the default configuration.",
                    p.display(),
                    rk.est_fpr() * 100.0,
                    m * 100.0,
                    crate::reference_kmers::RUN_MISS_BUDGET * 100.0
                );
            }
            info!(
                path = %p.display(),
                k = rk.k,
                kmers_inserted = rk.n_inserted,
                est_false_positive = format!("{:.1}%", rk.est_fpr() * 100.0),
                "reference k-mer filter loaded — contigs will carry n_novel / novel_run"
            );
            Some(rk)
        }
        None => None,
    };
    // The positions sidecar (docs/ALIGNMENT_FREE_BREAKENDS.md): opened and version-gated
    // here so a wrong file fails before the scan; the breakend path consumes it as that
    // design lands. Read-only and lazy — opening costs nothing until a lookup.
    let ref_positions: Option<crate::reference_positions::ReferencePositions> =
        match args.reference_positions {
            Some(ref p) => {
                let rp = crate::reference_positions::ReferencePositions::open(p, k as u8)?;
                info!(
                    path = %p.display(),
                    k = rp.k,
                    sample_mod = rp.sample_mod,
                    unique_kmers = rp.n_unique,
                    contigs = rp.contig_name(0).map(|_| "primary").unwrap_or("none"),
                    "reference k-mer positions loaded"
                );
                Some(rp)
            }
            None => None,
        };

    // The input's identity for the run record: its SHA-256, read on a thread of its own while the
    // rest of the run reads it (`file_digest`). Started here, once every argument check has passed.
    let input_digest = crate::file_digest::InputDigest::spawn(if args.fastq.is_empty() {
        args.bam.iter().cloned().collect()
    } else {
        args.fastq.clone()
    });

    // `--fastq`: import the reads once, now that every check that needs only the arguments and
    // the artifacts has passed (audit 8 G4-5: the artifact refusals ran after the import), and
    // run the rest of the pipeline on the imported uBAM as if it had been the --bam.
    let fastq_state: Option<(FusionsArgs, FastqImport)> = if args.fastq.is_empty() {
        None
    } else {
        let guard = import_fastq_to_ubam(&args.fastq, &args.output)?;
        let mut owned = args.clone();
        owned.bam = Some(guard.0.clone());
        if owned.threads != 1 {
            tracing::warn!(
                "--fastq runs the serial scan (the parallel scan shards by coordinate index, which an unaligned import does not have); --threads {} ignored",
                owned.threads
            );
            owned.threads = 1;
        }
        Some((owned, guard))
    };
    // The guard rides in the tuple so the temp uBAM outlives every pass (inspection
    // outputs re-read the source) and is removed when detect_fusions returns.
    let args: &FusionsArgs = fastq_state.as_ref().map(|(a, _)| a).unwrap_or(args);
    let sample = match bam_sample {
        Some(s) => s,
        None => crate::sample_identity::resolve_for(args)?,
    };

    let sample_id = sample.id.clone();

    info!(
        sample_id = %sample_id,
        bam = %args.bam().display(),
        "scanning BAM for fusion evidence..."
    );

    // PASS 1: scan the BAM and group gene-assigned reads by qname. `--threads 1`
    // (default) runs the original single-threaded streaming scan; any other value
    // scans reference contigs in parallel and merges the per-task accumulators.
    // Evidence shards outlive pass 1: every later stage reads them instead of
    // re-scanning the source BAM. The TempDir removes them when `detect_fusions`
    // returns, including on the error paths.
    let spill = tempfile::Builder::new()
        .prefix("kintsugi-fusion-evidence-")
        .tempdir()
        .context("failed to create temp dir for fusion evidence shards")?;
    let scan = pass1_scan(args, &index, k, Some(spill.path()))?;
    let qname_to_reads = scan.qname_to_reads;
    // C6-047: one primary record per read (SAM). Pass 1's gene-assigned calling records are
    // grouped by name here (across scan tasks); a name carrying two for one mate is two reads
    // merged into one fragment. Refused here unless --allow-duplicate-primary-records; the
    // evidence pass checks the candidate fragments' other records too.
    let mut duplicate_primaries = crate::read_policy::DuplicatePrimaries::default();
    for (qname, hits) in &qname_to_reads {
        if hits.len() > 1 {
            let mut per_mate = [0u64; 3];
            for h in hits {
                per_mate[h.mate.min(2) as usize] += 1;
            }
            for (mate, n) in per_mate.into_iter().enumerate() {
                duplicate_primaries.note(qname, mate as u8, n);
            }
        }
    }
    if !args.allow_duplicate_primary_records {
        duplicate_primaries.check(false, "among pass 1's gene-assigned reads")?;
    }
    // Total records seen in PASS 1, reused as the denominator for PASS 2/3 ETA logging.
    let reads_processed = scan.reads_processed;
    let reads_assigned = scan.reads_assigned;
    let source_frags = (scan.frags_seen, scan.raw_frags_seen);
    info!(
        reads_processed,
        reads_assigned = scan.reads_assigned,
        source_fragments = source_frags.0,
        source_raw_fragments = source_frags.1,
        "BAM scan complete"
    );
    // Where the molecule tags come from, and pass 1's one decision on a read-name barcode, for
    // every molecule counter below (`molecules::UmiCensus`); disclosed in qc.json.
    let umi_census = scan.umi;
    info!(
        source = umi_census.source(),
        records_rx = umi_census.n_rx,
        records_read_name = umi_census.n_name,
        records_none = umi_census.n_none,
        "UMI source"
    );
    if let Some(v) = umi_census.name_barcode() {
        tracing::warn!(
            value = %v,
            records = umi_census.n_name,
            "every read-name UMI in this sample is the same value -- treating it as a sample \
             barcode, not a UMI, and ignoring it (a UMI's whole job is to vary)"
        );
    }
    // C6-048: one RX value on every record is disclosed, not ignored (`UmiCensus::rx_constant`):
    // the tag still counts molecules, so the warning says what that does to every count.
    if let Some(v) = umi_census.rx_constant() {
        tracing::warn!(
            value = %v,
            records = umi_census.n_rx,
            "every RX tag in this sample is the same value -- molecules are still counted by it, \
             so every molecule count is at most one per tag and support is understated; if this \
             RX is a placeholder rather than a UMI, remove it from the input and rerun"
        );
    }
    // C6-099-DUP: what the read policy did with duplicate-flagged records, counted by pass 1
    // (the pass that reads every record, so no extra pass) and always written to qc.json.
    // Duplicate marking is derived from the aligner's placements of each read and its mate; on
    // ordinary input skipping the marked copies is the point, so the count is only logged. On
    // UMI input the records are typically consensus molecules, and a marked one is a molecule no
    // calling step sees: warned, with the way out. Calls are not changed by the warning.
    // Whether the input carries UMIs is asked of EVERY record pass 1 read, the skipped
    // duplicate-flagged ones included (their own census, merged here only): the calling census
    // alone misses UMIs that sit only on flagged records, the very case the warning is for. The
    // read-name barcode rule applies over the union too, so a barcode is still not a UMI.
    let mut duplicates = crate::fusion_noise::DuplicateFlagQc {
        n_skipped: scan.duplicate_flagged_skipped,
        n_kept: scan.duplicate_flagged_kept,
        keep: args.keep_duplicate_flagged,
        // Set once the evidence pass has checked the candidate fragments (C6-047).
        n_duplicate_primary: 0,
        allow_duplicate_primary: args.allow_duplicate_primary_records,
        n_hard_clipped: scan.hard_clipped,
    };
    if scan.hard_clipped > 0 {
        tracing::warn!(
            n_hard_clipped_records = scan.hard_clipped,
            "{} calling records hard-clip bases (CIGAR H): an aligner removed those bases from \
             the records, so junction bases among them were never scanned and a fusion they \
             carried can be missed (qc.json n_hard_clipped_records). Standard aligners hard-clip \
             supplementary records only; provide input whose primary records keep every base",
            scan.hard_clipped
        );
    }
    info!(
        n_duplicate_flagged_skipped = duplicates.n_skipped,
        n_duplicate_flagged_kept = duplicates.n_kept,
        keep_duplicate_flagged = duplicates.keep,
        "duplicate-flagged records"
    );
    let input_umi_source = {
        let mut all = umi_census.clone();
        all.merge(scan.skipped_duplicate_umi);
        all.source()
    };
    if duplicates.n_skipped > 0 && input_umi_source != "none" {
        tracing::warn!(
            n_duplicate_flagged_skipped = duplicates.n_skipped,
            umi_source = input_umi_source,
            "{} duplicate-flagged (0x400) records were skipped as calling reads, and this input \
             carries UMIs: UMI-consensus input must not be duplicate-marked (the marking comes \
             from the aligner's placements, and each consensus record is already one molecule, \
             so every marked one is a molecule lost to calling). Rerun on input without \
             duplicate marking, or pass --keep-duplicate-flagged to group copies by UMI and \
             footprint instead (off by default; not the default configuration)",
            duplicates.n_skipped
        );
    }
    // What the input held, as measured numbers (qc.json `census` and `gene_coverage`, copied by
    // the run record): no verdict, and no alignment read (`coverage`).
    let coverage = coverage::finish(
        &scan.census,
        coverage::ScanTotals {
            records: reads_processed,
            on_target_reads: reads_assigned,
            source_fragments: source_frags.0,
            source_raw_fragments: source_frags.1,
            duplicate_flags_on_consensus: duplicates.n_skipped > 0 && input_umi_source != "none",
        },
        qname_to_reads.values(),
        &index.gene_names,
    );

    // Aggregate: for each fragment with reads assigned to 2+ different genes,
    // count it as a fusion candidate and accumulate junction-coherence statistics.
    // Also cache qname → pair_key so secondary BAM passes can build fusion_qnames
    // directly without re-running fragment_top_pair on every fragment.
    let mut fusion_counts: HashMap<(u32, u32), FusionStats> = HashMap::new();
    // Molecules showing a clean A-block->B-block k-mer layout. Captured here because pass 1
    // already computes it per fragment; recomputing it later would be a second derivation of
    // a filter input.
    let mut coherent_qnames: std::collections::HashSet<String> = std::collections::HashSet::new();
    let mut qname_to_pair: HashMap<Vec<u8>, (u32, u32)> = HashMap::new();
    let min_anchor = args.min_anchor_kmers;

    let mut prog = StageProgress::new("fragment aggregation", qname_to_reads.len());
    for (qname, read_hits) in &qname_to_reads {
        prog.tick();
        let Some(key) = fragment_top_pair(read_hits) else {
            continue;
        };
        qname_to_pair.insert(qname.clone(), key);
        let (ga, gb) = key;
        let f = fragment_support(read_hits, ga, gb, &index, k, min_anchor);

        let entry = fusion_counts.entry(key).or_insert(FusionStats {
            count: 0,
            n_spanning_reads: 0,
            n_coherent_fragments: 0,
            n_unique_anchored: 0,
        });
        entry.count += 1;
        entry.n_spanning_reads += f.n_spanning;
        if f.coherent {
            entry.n_coherent_fragments += 1;
            // Remember WHICH molecules were coherent, not just how many. The contig
            // coherence filter counts coherent fragments among the molecules that claimed
            // a given contig, so the identities have to survive the aggregation.
            coherent_qnames.insert(String::from_utf8_lossy(qname).into_owned());
        }
        if f.unique_anchored {
            entry.n_unique_anchored += 1;
        }
    }
    prog.finish();

    // Was unique-anchor tracking active this run? Drives whether n_unique_anchored is a
    // real count or NA (the index carries genome_copies and we built per-gene unique totals).
    let unique_tracked = index.gene_unique_total.is_some();

    let mut records: Vec<FusionRecord> = fusion_counts
        .into_iter()
        .filter(|(_, s)| s.count >= args.min_supporting_fragments)
        .map(|((ga, gb), s)| FusionRecord {
            pair_key: (ga, gb),
            sample_id: sample_id.clone(),
            gene_a: index.gene_names[ga as usize].clone(),
            gene_b: index.gene_names[gb as usize].clone(),
            chrom_a: index.gene_chroms[ga as usize].clone(),
            chrom_b: index.gene_chroms[gb as usize].clone(),
            supporting_fragments: s.count as i32,
            n_spanning_reads: s.n_spanning_reads as i32,
            n_coherent_fragments: s.n_coherent_fragments as i32,
            filter: FilterSet::pass(),
            // Set with `filter`, from the junction verdicts.
            filter_reason: String::new(),
            // Set in the 5'->3' reorientation pass once breakpoint stats are known.
            partner_order: "index".to_string(),
            gene_a_is_pair_key_0: true,
            n_unique_anchored: unique_tracked.then_some(s.n_unique_anchored as i32),
            // Set once claims are known, after assembly and junction calling.
            n_unassembled_fragments: 0,
        })
        .collect();

    // Sort by support descending; break ties on the normalized gene-pair key so the
    // output row order is deterministic (fusion_counts is a HashMap).
    records.sort_by(|a, b| {
        b.supporting_fragments
            .cmp(&a.supporting_fragments)
            .then_with(|| a.pair_key.cmp(&b.pair_key))
    });

    // The main Parquet/TSV are written AFTER the second BAM passes, assembly and the
    // junction verdicts below: the `filter` column is the rollup of those verdicts. (The
    // breakpoint-consensus filter this ordering was first made for, `--max-breakpoint-std`,
    // was removed with the other pair-level stages.)

    // Build fusion_label from the post-filter survivors so secondary outputs
    // (reads BAM, kmer-hits TSV, breakpoints TSV) only include evidence for
    // fusions that appear in the Parquet output.
    let fusion_label: HashMap<(u32, u32), String> = records
        .iter()
        .map(|r| (r.pair_key, fusion_pair_label(r.pair_key, &index.gene_names)))
        .collect();

    // Build fusion_qnames once from the cached qname→pair mapping. Filtering by
    // fusion_label ensures only post-filter survivors appear. Both secondary BAM
    // passes share this map, avoiding re-running fragment_top_pair per qname.
    // qname → label, plus qname → (gene_a, gene_b) index pair (same gene-index order
    // as the FX label) used to draw the per-read k-mer layout tag in the evidence BAM.
    let mut fusion_qnames: HashMap<Vec<u8>, String> = HashMap::new();
    let mut fusion_pairs: HashMap<Vec<u8>, (u32, u32)> = HashMap::new();
    for (qname, key) in qname_to_pair {
        if let Some(label) = fusion_label.get(&key) {
            fusion_pairs.insert(qname.clone(), key);
            fusion_qnames.insert(qname, label.clone());
        }
    }
    // Pass 1's per-fragment table has no reader after aggregation (the orphan count walks
    // `fusion_pairs`, whose keys come from it). It is the run's largest structure, so it is
    // freed here, before the concurrent middle stages, on a thread of its own: the drop walks
    // every fragment and frees two blocks each, which is work no output waits on.
    let n_fragments_total = qname_to_reads.len();
    std::thread::spawn(move || drop(qname_to_reads));

    // Second BAM pass (every run): collect the supporting reads of every candidate fragment.
    // Its inspection outputs, the evidence BAM (--reads-output) and the per-fragment TSV
    // (--fusion-fragments-output), keep duplicates (the evidence BAM every record of a matching
    // qname, the fragments TSV every primary record) so the fragment is complete for IGV
    // inspection; its calling buffers (assembly and the junction caller) take calling reads only
    // (`read_policy`), as do pass 1 and the kmer-hits/breakpoints pass below. No pass gates on
    // mapping quality.
    let output_plan = OutputPlan::from_args(args);

    // Pass 1 sharded only what it could assign to a gene. The supporting reads (every calling
    // read of every candidate fragment, mates with no gene hit included) come from one streaming
    // pass over the source, keyed by read name: never fetched by where a record aligned, and the
    // same whichever outputs are requested.
    let evidence_shards = scan.shards.clone();
    // ---- `--breakends`: single-gene breakend detection + chaining (EXPERIMENTAL) ----
    // Insertion-bridged fusions have no two-gene fragment anywhere, so the pair
    // machinery above never sees them; this pass finds each gene::non-gene junction
    // from its straddle novelty and chains the two placed halves into one bridged
    // claim. Each bridged fusion is a call row (calls parquet and TSV, call class
    // `bridged`), a VCF event and a report entry; the breakends TSV discloses every cluster.
    // See docs/BREAKEND_CHAINING.md and breakends.rs.
    let run_breakends = |rp_in: Option<&crate::reference_positions::ReferencePositions>| -> Result<Option<breakends::BreakendReport>> {
      if breakends_on {
        let Some(rk) = ref_kmers.as_ref() else {
            anyhow::bail!("--breakends requires --reference-kmers (validated above)");
        };
        let be_start = std::time::Instant::now();
        let params = breakends::BreakendParams {
            min_fragments: args
                .breakend_min_molecules
                .unwrap_or(args.min_contig_molecules) as usize,
            min_straddle_block: args.breakend_min_straddle_block,
            max_per_gene: args.breakend_max_per_gene,
            bridge_max_span: args.bridge_max_span,
            bridge_min_arm_molecules: args.bridge_min_arm_molecules,
            bridge_min_verified_arm_molecules: args.bridge_min_verified_arm_molecules,
            min_kmer_hits: args.min_kmer_hits,
            min_anchor_kmers: args.min_anchor_kmers,
            umi: umi_census.clone(),
            policy: args.read_policy(),
        };
        let (Some(reference), Some(rp)) = (args.reference.as_deref(), rp_in)
        else {
            anyhow::bail!(
                "--breakends requires --reference and --reference-positions (validated above)"
            );
        };
        let rep = breakends::run(
            args.bam(),
            reference,
            &args.index,
            &index,
            k,
            rk,
            rp,
            &fusion_qnames,
            &params,
            &sample_id,
            args.fusion_breakends_output.as_deref(),
            // Member reads are retained for the evidence BAM AND for the HTML report's
            // bridge pileups — either consumer needs them.
            args.reads_output.is_some() || args.fusion_html_report.is_some(),
        )?;
        info!(
            n_breakends = rep.n_pass(),
            n_bridged = rep.bridges.len(),
            elapsed_s = be_start.elapsed().as_secs(),
            "breakend chaining complete"
        );
        Ok(Some(rep))
    } else {
        Ok(None)
    }
    };

    // ---- `--breakend-names`: name a one-gene breakend's partner from its unique tail ----
    // Its own sequence-only sweep (sequence-defined walls; no alignment field is read), so it
    // takes no slot from the breakend chainer's per-gene cap and never enters chaining.
    let run_named = |rp: Option<&crate::reference_positions::ReferencePositions>| -> Result<Option<named::NameReport>> {
      if names_on {
        let (Some(rk), Some(rp), Some(fa)) = (
            ref_kmers.as_ref(),
            rp,
            args.reference.as_deref(),
        ) else {
            anyhow::bail!("--breakend-names requires its sequence inputs (validated above)");
        };
        let t0 = std::time::Instant::now();
        let rep = named::run(
            args.bam(),
            fa,
            &args.index,
            &index,
            k,
            rk,
            rp,
            &fusion_qnames,
            &named::NameParams {
                margin: args.breakend_name_margin as usize,
                min_molecules: args.breakend_name_min_molecules,
                threads: args.threads.max(1) as usize,
                umi: umi_census.clone(),
                policy: args.read_policy(),
                min_anchor: args.min_anchor_kmers as usize,
                min_block: args.breakend_min_straddle_block,
            },
        )?;
        info!(
            n_named = rep.calls().len(),
            elapsed_s = t0.elapsed().as_secs(),
            "breakend naming complete"
        );
        Ok(Some(rep))
    } else {
        Ok(None)
    }
    };

    // Both stages read only state that exists before the supporting-read sweep (the BAM
    // path, the index, the reference k-mers, `fusion_qnames`, the UMI census and the
    // parameters), and neither reads the other's report nor anything the middle stages
    // write, so they run on scoped threads beside the middle stages and are joined here.
    // A DuckDB connection is not Sync: each stage gets its own read-only handle on the
    // positions sidecar. The named TSV is written once both have returned.
    let open_rp = || -> Result<Option<crate::reference_positions::ReferencePositions>> {
        Ok(match args.reference_positions {
            Some(ref p) => Some(crate::reference_positions::ReferencePositions::open(
                p, k as u8,
            )?),
            None => None,
        })
    };
    let (breakend_res, named_res, mid_res) = std::thread::scope(|sc| {
        let (open_rp, run_breakends, run_named) = (&open_rp, &run_breakends, &run_named);
        let hb = sc.spawn(move || -> Result<Option<breakends::BreakendReport>> {
            let own = if breakends_on { open_rp()? } else { None };
            run_breakends(own.as_ref())
        });
        let hn = sc.spawn(move || -> Result<Option<named::NameReport>> {
            let own = if names_on { open_rp()? } else { None };
            run_named(own.as_ref())
        });
        let mid_res = (|| -> Result<_> {
            let (contig_reads, report_reads) = collect_supporting_reads(
                args,
                &index,
                k,
                &sample_id,
                &fusion_qnames,
                &fusion_pairs,
                reads_processed,
                source_frags,
                &output_plan,
                &umi_census,
                &mut duplicate_primaries,
            )?;
            // Every collected record has been checked: with the opt-in, one warning for them all, and
            // the count qc.json writes.
            duplicate_primaries.check(
                args.allow_duplicate_primary_records,
                "in the collected records",
            )?;
            duplicates.n_duplicate_primary = duplicate_primaries.n_records();
            info!(
                n_duplicate_primary_records = duplicates.n_duplicate_primary,
                allow_duplicate_primary_records = args.allow_duplicate_primary_records,
                "one primary record per read and mate: checked"
            );

            // Assemble ONCE, before anything consumes contigs. Previously each consumer
            // assembled for itself, and assembly ran after every filter had already decided
            // — which is why a contig could only ever be labelled with a verdict, never
            // inform one.
            let mut seams: HashMap<(u32, u32), Vec<crate::fusion_assembly::Seam>> = HashMap::new();
            let assembled = assemble_all(
                &contig_reads,
                &index,
                k,
                args.junction_boundaries,
                args.seed_novel_first
                    .then_some(ref_kmers.as_ref())
                    .flatten(),
                args.fusion_seams_output.is_some().then_some(&mut seams),
            );

            // `--fusion-repool-flips`: split any junction contig whose own pool contradicts it, before
            // anything downstream measures or judges it. Placed HERE, immediately after assembly, so
            // every later stage -- evidence, agreement, markers, verdicts, the report -- sees one contig
            // set and needs no knowledge that repooling happened.
            let mut assembled = assembled;
            // Default-on; `0` disables a seed, both `0` skips the pass entirely and the
            // contig set is byte-identical to the pre-repool caller.
            let repool_flips = (args.fusion_repool_flips > 0).then_some(args.fusion_repool_flips);
            let repool_mm =
                (args.fusion_repool_mismatches > 0).then_some(args.fusion_repool_mismatches);
            // What repooling refused or changed (`assemble::RepoolCounts`), for qc.json: `None` when the
            // pass did not run, so qc.json writes the counts exactly when they were measured, 0 included.
            let mut repool_counts: Option<assemble::RepoolCounts> = None;
            if repool_flips.is_some() || repool_mm.is_some() {
                repool_counts = Some(repool_foreign_fragments(
                    &mut assembled,
                    &contig_reads,
                    &index,
                    k,
                    args.junction_boundaries,
                    args.seed_novel_first
                        .then_some(ref_kmers.as_ref())
                        .flatten(),
                    repool_flips,
                    repool_mm,
                ));
            }

            // ---- `--second-pass`: recruit junction-crossing fragments pass 1 could not see ----
            // Runs HERE, immediately after assembly and repool, because recruits EXTEND contigs
            // (a recruit read exact-overlapping a contig end carries the junction molecule past
            // where pass-1 evidence ran out) — and extension must precede everything that
            // consumes contig sequence: markers, mm/flip stats, junction merging, measurement,
            // anatomy, the report. Only CREDITED recruits extend (C6-004): the recount, flood-cap and
            // floor decisions are taken inside `second_pass::run`, before this extension, and an
            // uncredited recruit never reaches it. The recruits' evidence CREDIT (support floor,
            // distinct starts) is applied later, after `contig_evidence_from`, so the organic metrics
            // stay organic. See second_pass.rs for the recruitment rule and the flood cap.
            let mut sp_opt: Option<second_pass::SecondPass> = None;
            // The reference and the index's gene k-mer positions, for the junction contigs' walls
            // (`contig_geometry`). Opened once and read twice when the second pass runs (audit 6,
            // C6-113): the walls of the contigs as assembled, read here, are the ONE reading the second
            // pass's pass-1 molecules and credit and, after extension, the verdict and every output use
            // (EVB-4, `Geometry::pre_extension`); the read after extension only discloses where it would
            // have differed.
            let mut wall_reader =
                contig_geometry::WallReader::open(&index, &args.index, args.reference.as_deref())?;

            // Reciprocal sandwich contigs carry two junctions: emit each one's twin, so each join is a
            // junction of its own (audit 7 C7-008), where the reference reads the twin's junction as a
            // join. After repool, before anything measures a contig. Without a reference, no twin.
            if args.junction_boundaries {
                if let Some(reader) = wall_reader.as_mut() {
                    let (n_twins, n_one_locus) =
                        assemble::add_reciprocal_twins(&mut assembled, &index, k, reader)?;
                    if n_twins + n_one_locus > 0 {
                        info!(
                    n_twins,
                    n_one_locus,
                    "reciprocal sandwich contigs: each join emitted as its own junction contig \
                     (one-locus candidates not twinned)"
                );
                    }
                }
            }
            // The early read and its junction offsets, carried past extension below.
            let mut early_geometry: Option<(
                contig_geometry::Geometry,
                HashMap<((u32, u32), usize), usize>,
            )> = None;
            // DEFAULT ON when --reference-kmers is supplied (the C track is defined on it);
            // unset + no filter = silently off, explicit `true` + no filter = refused at startup.
            let second_pass_on = match args.second_pass {
                Some(on) => on,
                None => {
                    if ref_kmers.is_none() {
                        info!("second pass: off (no --reference-kmers; pass --second-pass true to make this an error)");
                    }
                    ref_kmers.is_some()
                }
            };
            if second_pass_on {
                let Some(rk) = ref_kmers.as_ref() else {
                    anyhow::bail!(
                        "--second-pass requires --reference-kmers (validated at startup)"
                    );
                };
                // The walls of the contigs as assembled, for the pass-1 molecules (`pass1_molecules`).
                let early_start = std::time::Instant::now();
                let early = match wall_reader.as_mut() {
                    Some(r) => r.analyze(&index, &assembled, k)?,
                    None => contig_geometry::Geometry::default(),
                };
                info!(
                    n_junction_contigs = early.n_contigs(),
                    early_wall_read_ms = early_start.elapsed().as_millis() as u64,
                    "second pass: junction-contig walls read before extension"
                );
                let early_jp: HashMap<((u32, u32), usize), usize> = assembled
                    .iter()
                    .flat_map(|(pk, cs)| {
                        cs.iter()
                            .enumerate()
                            .filter_map(move |(ci, c)| c.junction_pos.map(|j| ((*pk, ci), j)))
                    })
                    .collect();
                let sp_start = std::time::Instant::now();
                let sp = second_pass::run(
                    args.bam(),
                    args.reference.as_deref(),
                    &index,
                    k,
                    &assembled,
                    &fusion_qnames,
                    &fusion_label,
                    rk,
                    args.second_pass_min_block,
                    args.second_pass_min_crossing_windows as usize,
                    args.second_pass_max_recruit_molecules,
                    args.second_pass_min_recruit_molecules,
                    args.reads_output.is_some(),
                    &report_reads,
                    &umi_census,
                    &early,
                    args.junction_straddle_max_insert as i64,
                    args.read_policy(),
                )?;
                early_geometry = Some((early, early_jp));
                let mut comp: HashMap<&'static str, usize> = HashMap::new();
                let mut n_frag = 0usize;
                let mut max_block = 0usize;
                for list in sp.recruits.values() {
                    for r in list {
                        *comp.entry(r.comp).or_insert(0) += 1;
                        n_frag += 1;
                        max_block = max_block.max(r.block);
                    }
                }
                // Contigs over the flood cap. Not "raw > 0 and nothing credited": that also counted a
                // contig under the reproducibility floor, and one whose hits were not credited
                // (FIXSPAN-3, CRIT-3).
                let max_recruits = args.second_pass_max_recruit_molecules;
                let n_flooded = sp
                    .n_recruit_raw
                    .values()
                    .filter(|&&raw| max_recruits > 0 && raw > max_recruits)
                    .count();
                let (n_extended, ext_bp) =
                    second_pass::extend_contigs(&mut assembled, &sp, &index, k);
                info!(
                    n_fragments = n_frag,
                    n_contigs = sp.n_recruited.len(),
                    n_recounts = sp.n_recounts,
                    n_not_spanning = sp.n_not_spanning,
                    n_no_crossing_block = sp.n_no_crossing_block,
                    n_flooded,
                    n_extended,
                    ext_bp,
                    max_block,
                    comp = ?comp,
                    elapsed_s = sp_start.elapsed().as_secs(),
                    "second pass: recruited C-k-mer fragments"
                );
                sp_opt = Some(sp);
            }
            let assembled = assembled;
            Ok((
                contig_reads,
                report_reads,
                seams,
                assembled,
                repool_counts,
                sp_opt,
                wall_reader,
                early_geometry,
                second_pass_on,
            ))
        })();
        let b = hb.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
        let n = hn.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
        (b, n, mid_res)
    });
    let (
        contig_reads,
        mut report_reads,
        seams,
        assembled,
        repool_counts,
        mut sp_opt,
        mut wall_reader,
        mut early_geometry,
        second_pass_on,
    ) = mid_res?;
    let breakend_report = breakend_res?;
    let named_report = named_res?;
    if let (Some(rep), Some(path)) = (
        named_report.as_ref(),
        args.fusion_named_breakends_output.as_deref(),
    ) {
        named::write_tsv(rep, &sample_id, &index, path)?;
        info!(output = %path.display(), "named-breakend TSV written");
    }

    // Read-vs-contig agreement for EVERY contig, computed once here and shared.
    //
    // This used to be derived independently by the FASTA writer and by the report builder,
    // which was tolerable while it was only displayed. It is a FILTER INPUT now
    // (`--max-contig-mm-rate`), so two derivations could disagree about whether a contig is
    // a call — the duplicate-computation trap this codebase keeps falling into, with a
    // verdict attached this time.
    // Marker labels first: `--marker-metrics` gates the mismatch measurement on them, so they
    // have to exist before it runs.
    let contig_marks = label_all(&assembled, &report_reads, k, ref_kmers.as_ref());

    let mut mm_prog = StageProgress::new("read-vs-contig agreement", assembled.len());
    let mut contig_mm: HashMap<(u32, u32), Vec<crate::fusion_report::AlignStats>> = HashMap::new();
    let mut contig_measured: HashMap<(u32, u32), Vec<std::collections::HashSet<String>>> =
        HashMap::new();
    let mut contig_flips: HashMap<(u32, u32), Vec<crate::fusion_report::FlipStats>> =
        HashMap::new();
    for (pk, contigs) in &assembled {
        mm_prog.tick();
        let no_reads: Vec<AsmRead> = Vec::new();
        let reads = contig_reads.get(pk).unwrap_or(&no_reads);
        // Read-through trimmed off: adapter bases are not sample DNA, and counting them as
        // disagreement with the contig is what fails a real call on `mismatch`.
        let sq: Vec<&[u8]> = reads.iter().map(|r| r.clip.apply(&r.seq)).collect();
        // Contigs COMPETE for the reads before any of them is scored. Without this every
        // contig of the pair was handed every read, so a read belonging to one contig
        // dumped its mismatches into all the others — the exact failure best-fit
        // assignment was introduced to end, applied in `contig_evidence_from` and in the
        // report's pileup but missed here, in the one place a verdict reads.
        let cseqs: Vec<&[u8]> = contigs.iter().map(|c| c.seq.as_slice()).collect();
        let owned = crate::fusion_report::assign_reads_to_contigs(&cseqs, &sq, k);
        // Each read's own gene labels, once per PAIR. They do not depend on the contig, and the
        // flip measure now weighs every read against every contig -- deriving them inside that
        // loop would repeat the edit-distance-1 rescue once per contig for one answer.
        let fl_of: Vec<String> = sq
            .iter()
            .map(|s| fusion_layout_track(s, k, &index.kmer_to_gene, pk.0, pk.1))
            .collect();
        let (mut mms, mut names, mut flips) = (Vec::new(), Vec::new(), Vec::new());
        for (ci, c) in contigs.iter().enumerate() {
            // `--marker-metrics`: a fragment placed across one of this contig's private
            // k-mers and carrying the other base did not come from this allele, so its
            // disagreement is not the contig's to answer for. Only `Foreign` is dropped;
            // `Unknown` reads are kept — see `ContigMarkers::excluded`.
            let cm = contig_marks.get(pk).and_then(|v| v.get(ci));
            let keep: Vec<usize> = owned[ci]
                .iter()
                .copied()
                .filter(|&j| ContigMarkers::counts(cm, args.marker_metrics, &reads[j].name))
                .collect();
            let mine: Vec<&[u8]> = keep.iter().map(|&j| sq[j]).collect();
            // The NAMES of the very reads just measured — not a rule for recovering
            // them later. The report draws every read that will fit a contig, which is
            // a superset of this: a read the competition awarded elsewhere still fits,
            // and still gets a row. Without this set the panel shows twenty rows beside
            // a header reading `over 4 read(s)` and no way to tell which four.
            names.push(
                keep.iter()
                    .map(|&j| reads[j].name.clone())
                    .collect::<std::collections::HashSet<String>>(),
            );
            mms.push(crate::fusion_report::contig_align_stats(&c.seq, &mine, k));
            // Gene-label disagreement over EVERY read that places on this contig -- deliberately
            // NOT `keep`, which is the mismatch rate's scope.
            //
            // Those two measures ask opposite questions. The mismatch rate asks how well this
            // contig is supported, so a read belonging to a sibling must not dump its
            // disagreement here. The flip measure asks which reads in this contig's pool do not
            // belong, and scoping it to the competition's winners made it structurally blind:
            // a read whose labels contradict the contig is a poor fit here by construction, so
            // the competition awards it elsewhere and its flips are never counted. Measured on
            // the winners it could read zero flips on a contig whose panel showed fragments
            // visibly contradicting it -- fragments sharing far more k-mers with a sibling
            // than with this contig.
            //
            // Marker-`Foreign` fragments are kept for the same reason: a fragment carrying the
            // wrong base at a contig-private k-mer is a candidate for not belonging, not a
            // nuisance to be filtered before the question is asked.
            let fr: Vec<crate::fusion_report::FlipRead<'_>> = reads
                .iter()
                .enumerate()
                .map(|(j, r)| crate::fusion_report::FlipRead {
                    name: &r.name,
                    seq: sq[j],
                    fl: &fl_of[j],
                })
                .collect();
            flips.push(crate::fusion_report::contig_flip_stats(
                &c.seq,
                c.junction_pos,
                &fr,
                k,
                &index.kmer_to_gene,
                index.unique_kmers.as_ref(),
                pk.0,
                pk.1,
            ));
        }
        contig_mm.insert(*pk, mms);
        contig_measured.insert(*pk, names);
        contig_flips.insert(*pk, flips);
    }
    mm_prog.finish();

    // Which junctions each pair has, and which molecules and breakpoints belong to each
    // — the map that lets breakpoint estimates be attributed instead of pooled.
    // Computed ONCE, in PAIR_KEY gene order, and shared. The junction TSV used to
    // recompute these in the REORIENTED order, so the two disagreed about which side
    // was A — the same duplicate-computation trap as the three assemblies.
    // What each junction contig's own sequence says against the reference (`contig_geometry`):
    // its breakpoints (the junction merge key and the reported breakpoints), whether it is one
    // locus (`nobreakpoint`) and its 5'->3' order. No alignment.
    // Without the second pass, read here on the contigs as assembled. With it, the reading taken
    // before extension, in the extended contigs' offsets (EVB-4, `Geometry::pre_extension`): the
    // walls credit was decided on, read from the assembled core rather than recruit tails. The
    // read here, on the extended contigs (the reader already holds the positions of every k-mer
    // the early read needed and streams the index only for new ones), discloses each contig
    // whose walls or interval extension would have moved.
    let geometry_start = std::time::Instant::now();
    let late = match wall_reader.as_mut() {
        Some(r) => r.analyze(&index, &assembled, k)?,
        None => contig_geometry::Geometry::default(),
    };
    // Whether any wall was read at all: where none was, the missing-wall guard cannot fire and
    // qc.json does not claim it ran.
    let walls_read = wall_reader.is_some();
    drop(wall_reader);
    info!(
        n_junction_contigs = late.n_contigs(),
        late_wall_read_ms = geometry_start.elapsed().as_millis() as u64,
        "junction-contig geometry from sequence"
    );
    // Whether the second pass ran and the two wall readings were compared: qc.json writes the
    // moved count exactly then, 0 included.
    let extension_compared = early_geometry.is_some();
    let geometry = match early_geometry.take() {
        Some((early, early_jp)) => {
            let (g, n_one_locus_changed) =
                contig_geometry::Geometry::pre_extension(early, &early_jp, &late, &assembled);
            info!(
                n_interval_moved_by_extension = g.n_moved_by_extension(),
                n_one_locus_changed_by_extension = n_one_locus_changed,
                "second pass: junction walls read on the contigs as assembled; extension would \
                 have moved these"
            );
            g
        }
        None => late,
    };
    // Every contig's claimed evidence, measured once and shared by the verdict, the FASTA,
    // the junction TSV and the report.
    // Opened before the measurement, so a bad path fails here rather than after it.
    let mut mol_w =
        match args.fusion_molecules_output {
            Some(ref p) => Some(crate::out_file::OutFile::create(p).with_context(|| {
                format!("failed to create fusion molecules TSV: {}", p.display())
            })?),
            None => None,
        };
    // The library's fragment lengths, from the same read placements (`measure::LibraryFragments`).
    let mut library = measure::LibraryFragments::default();
    let mut contig_ev = contig_evidence_from(
        &assembled,
        &report_reads,
        &coherent_qnames,
        k,
        ref_kmers.as_ref(),
        mol_w.as_mut().map(|w| w as &mut dyn std::io::Write),
        args.molecules_min_span,
        &index,
        &sample_id,
        &contig_marks,
        args.marker_support,
        &geometry,
        &mut library,
        args.junction_straddle_max_insert as i64,
    )?;
    if let Some(w) = mol_w {
        w.commit().context("failed to write fusion molecules TSV")?;
        info!(
            output = %args.fusion_molecules_output.as_ref().expect("checked").display(),
            "fusion molecules TSV written"
        );
    }

    // ---- `--second-pass`, part two: apply the recruits' evidence credit ----
    // The recruitment itself (and contig extension) ran right after assembly; HERE,
    // after `contig_evidence_from` has measured the organic evidence, the recruits are
    // credited on top — the support floor (n_recruited, via `independent()`), the
    // disclosures (n_recruit_raw; n_recruit_starts, report display only) — and the
    // credited recruits' reads join the report and the evidence BAM (an uncredited recruit
    // joins neither: C6-004). Applied after measurement so the organic metrics stay organic.
    let mut recruited_names: HashMap<(u32, u32), std::collections::HashSet<String>> =
        HashMap::new();
    // The junction-VAF recruit tier's names: every candidate of a contig under the flood cap that
    // passes the credit's sequence test (it spans the junction and a read holds the crossing
    // block), recounts and sub-floor recruits included (`SecondPass::vaf_confirmed`).
    let mut vaf_recruit_names: HashMap<(u32, u32), std::collections::HashSet<String>> =
        HashMap::new();
    // qname -> XC composition, for the report's recruited-row disclosure.
    let mut recruited_comp: HashMap<String, String> = HashMap::new();
    // The credit first, on its own: junction calling (next) chooses each junction's
    // representative by `independent()`, which counts it.
    if let Some(sp) = sp_opt.as_ref() {
        for (&(pk, ci), &n) in &sp.n_recruited {
            if let Some(ev) = contig_ev.get_mut(&pk).and_then(|v| v.get_mut(ci)) {
                ev.n_recruited = n;
                ev.n_recruit_raw = sp.n_recruit_raw.get(&(pk, ci)).copied().unwrap_or(n);
                ev.n_recruit_starts = sp.n_recruit_starts.get(&(pk, ci)).copied().unwrap_or(0);
            }
        }
    }
    // Junction calling reads the credited evidence (above: a cluster's representative is its
    // complete contig with the most independent molecules, `assemble::build_junctions`) and the
    // pass-1 reads (below: the recruits' reads join `report_reads` only after it), so the
    // spanning sets, the clusters and `n_spanning` are what they were when junctions were
    // called before the evidence was measured.
    let junctions = build_junctions(
        &assembled,
        &report_reads,
        &geometry,
        &contig_ev,
        k,
        args.junction_straddle_max_insert as i64,
        &index.kmer_to_gene,
        index.multi_copy_kmers.as_ref(),
    );
    // Each junction's spanning count, keyed by the contig that REPRESENTS it.
    //
    // `junction_calls` merges contigs that are the same junction assembled twice and reports
    // `n_spanning` as the union over them. The junction verdict already used that; the FASTA's
    // per-contig verdict used the representative contig's own share, so a junction split by
    // assembly jitter could clear the support floor as a junction and fail it as a contig —
    // and every comment claiming the two "cannot disagree about which contigs are calls" was
    // wrong. The symptom: a true fusion passing the junction gate with no PASSing
    // contig.
    //
    // Since the support floor moved to `independent()` — the representative's own molecules at
    // every site — this map is DISPLAY only: the FASTA's `n_span=`. No verdict reads it; see
    // `ContigMetrics::for_contig`.
    let merged_span: HashMap<((u32, u32), usize), usize> = junctions
        .iter()
        .flat_map(|(pk, calls)| calls.iter().map(|c| ((*pk, c.contig_idx), c.n_spanning)))
        .collect();
    let n_merged_by_rep: HashMap<((u32, u32), usize), usize> = junctions
        .iter()
        .flat_map(|(pk, calls)| {
            calls
                .iter()
                .map(|c| ((*pk, c.contig_idx), c.n_contigs_merged))
        })
        .collect();

    // Then the credited recruits' reads join the evidence BAM and the report.
    if let Some(mut sp) = sp_opt.take() {
        if let Some(ref reads_out) = args.reads_output {
            let n = second_pass::merge_into_evidence_bam(reads_out, &mut sp)?;
            if n > 0 {
                info!(total_records = n, output = %reads_out.display(),
                      "evidence BAM rewritten with recruited fragments (XC-tagged)");
            }
        }
        // The pileup draws recruited fragments (tinted) rather than just counting them.
        for (pk, mut reads) in sp.report_reads.drain() {
            let all = report_reads.entry(pk).or_default();
            all.append(&mut reads);
            // The same one order as `collect_supporting_reads` gives, recruits included.
            all.sort_by(|a, b| (&a.seq, &a.name, a.mate).cmp(&(&b.seq, &b.name, b.mate)));
        }
        recruited_names = sp.recruited_names;
        vaf_recruit_names = sp.vaf_confirmed;
        recruited_comp = sp
            .evidence_tags
            .iter()
            .map(|(q, (_, comp))| (String::from_utf8_lossy(q).into_owned(), (*comp).to_string()))
            .collect();
    }

    // Breakend reads into the evidence BAM — AFTER the second-pass merge, so the BAM
    // it appends to is the finalized one. This is what lets `kintsugi fusions
    // --breakends` re-run over the small evidence BAM and reproduce the breakend
    // calls without the full-BAM sweep. It also sets `BK` on every record of the BAM from
    // the breakend membership alone, whichever step wrote the record (pass 1, the second
    // pass or this merge), so `BK` does not move with recruitment. Gated on both the
    // evidence BAM and a breakend result existing; without one, no record carries `BK`
    // (every step strips the input's).
    if let Some(reads_out) = args
        .reads_output
        .as_ref()
        .filter(|_| breakend_report.is_some() || named_report.is_some())
    {
        let n = breakends::write_evidence(
            args.bam(),
            args.reference.as_deref(),
            reads_out,
            breakend_report.as_ref(),
            &index,
            &named_report
                .as_ref()
                .map(|r| named::evidence_tags(r, &index))
                .unwrap_or_default(),
            args.read_policy(),
        )?;
        if n > 0 {
            info!(total_records = n, output = %reads_out.display(),
                  "evidence BAM rewritten with breakend fragments (BK-tagged)");
        }
    }

    let claims = claim_map_from(&junctions, &fusion_label);

    // Every metric a junction decision consults, counted over that junction's OWN claimed
    // fragments. Built from the same claim map the breakpoint accumulators route on, so a
    // contig's support counts and its breakpoint estimates describe one set of molecules.
    let orphan_fragments = orphan_fragments_from(&claims, &fusion_pairs, &fusion_label);
    // Surface the orphans on the record. Counted over the same fragment set and claim map
    // the contig metrics were built from, so `n_unassembled_fragments` and the per-contig
    // counts always agree about which fragments were accounted for.
    for r in records.iter_mut() {
        if let Some(label) = fusion_label.get(&r.pair_key) {
            r.n_unassembled_fragments = orphan_fragments.get(label).copied().unwrap_or(0);
        }
    }

    // Each junction's 5'->3' order from its contig's own sequence (no alignment), before the
    // breakpoint pass: its concordant-mate fallback keys the junction-facing edge on it. Pairs
    // are oriented once their junctions are judged, below.
    let mut orientations = contig_geometry::orient(&junctions, &geometry);
    let (pooled_breakpoint_stats, junction_stats) = run_breakpoint_pass(
        args,
        &index,
        k,
        &sample_id,
        &fusion_qnames,
        &fusion_label,
        reads_processed,
        &output_plan,
        &evidence_shards,
        &claims,
        &orientations,
    )?;

    // ---- reference-confirmed arms (`--reference`) ---------------------------------------
    // `run_a`/`run_b` are measured against the INDEX, whose k-mer set is depleted at build
    // time; a real arm lying in a depleted stretch of its gene can carry almost no indexed
    // k-mers, and `shortarm` would then reject a genuine junction for a measurement
    // artifact of the index, not a property of the DNA. With `--reference`, any junction
    // contig whose weaker INDEXED run is under the floor gets the same statistic
    // re-measured against the two genes' padded reference windows (`anatomy::arm_ref_runs`)
    // and the verdict takes the better measurement per arm — the same floor, asked of the
    // undepleted sequence. Only the arm-reality question is affected: a rescued contig
    // still faces every support, duplication and start-diversity floor. Measured on each
    // junction's representative and complete members (the contigs a verdict or the
    // `member_would_pass` disclosure judges), and only where it can matter, so every other contig — and every run without `--reference` —
    // is byte-identical.
    if args.min_arm_kmer_run > 0 {
        if let Some(ref fa_path) = args.reference {
            let mut ref_fasta = crate::build_fusion_index::IndexedFasta::open(fa_path)?;
            let mut n_measured = 0usize;
            let mut n_cleared = 0usize;
            for r in &records {
                let pk = r.pair_key;
                let (Some(calls), Some(contigs)) = (junctions.get(&pk), assembled.get(&pk)) else {
                    continue;
                };
                // The representative and every complete member: `member_would_pass` judges the
                // members by the verdict's rule, the rescue included (docs audit; it was measured
                // on the representative only).
                for (c, ci) in calls
                    .iter()
                    .flat_map(|c| c.shortarm_rescue_contigs().map(move |ci| (c, ci)))
                {
                    let Some(ev) = contig_ev.get(&pk).and_then(|v| v.get(ci)) else {
                        continue;
                    };
                    if ev.run_a.min(ev.run_b) >= args.min_arm_kmer_run as usize
                        || ev.run_ref_a.is_some()
                    {
                        continue; // the index already clears the floor, or already measured
                    }
                    let Some(contig) = contigs.get(ci) else {
                        continue;
                    };
                    if let Some((ra, rb)) = anatomy::arm_ref_runs(
                        &mut ref_fasta,
                        &index,
                        pk.0,
                        pk.1,
                        &contig.seq,
                        k,
                        args.anatomy_pad,
                        [c.bp_a, c.bp_b],
                    ) {
                        n_measured += 1;
                        if ev.run_a.max(ra).min(ev.run_b.max(rb)) >= args.min_arm_kmer_run as usize
                        {
                            n_cleared += 1;
                        }
                        let e = contig_ev
                            .get_mut(&pk)
                            .and_then(|v| v.get_mut(ci))
                            .expect("read above");
                        e.run_ref_a = Some(ra);
                        e.run_ref_b = Some(rb);
                    }
                }
            }
            info!(
                n_measured,
                n_cleared, "reference-window arm runs measured for shortarm candidates"
            );
        }
    }

    // Each junction's own verdict, for the junction-level output. The pair stages roll
    // these up; the junctions keep their individual answers.
    // The contig filter, built once and used at every verdict site so the contigs FASTA,
    // the junction TSV and the HTML report cannot disagree about which contigs are calls.
    let contig_params = crate::fusions::filters::ContigFilterParams {
        min_fragments: args.min_contig_molecules,
        min_coherent: args.min_coherent_fragments,
        max_dup_ratio: args.max_contig_dup_ratio.0,
        max_mm_rate: args.max_contig_mm_rate.0,
        min_arm_run: args.min_arm_kmer_run,
        min_distinct_starts: args.min_distinct_starts,
        require_breakpoint: args.require_breakpoint,
    };

    // Each junction is judged on its own metrics — the only filtering kintsugi applies — and the
    // pair's verdict is a ROLLUP of its contigs'. See `judge_junctions`.
    let junction_verdicts = judge_junctions(
        &mut records,
        &junctions,
        &contig_ev,
        &contig_mm,
        &contig_params,
    );
    // The missing-wall guard's cost, over every junction row (the junction TSV's): rows failing
    // `wall_na` (each would otherwise pass), and those of them the shortarm reference-window
    // rescue had passed (audit 7, D4-1: to be listed at sign-out, not reported).
    let wall_na_qc = walls_read.then(|| {
        let mut q = crate::fusion_noise::JunctionVerdictQc::default();
        for v in junction_verdicts.values().flatten() {
            q.n_junctions_wall_na += usize::from(v.reason == "wall_na");
            q.n_junctions_rescue_would_pass += usize::from(v.rescue_would_pass);
            q.n_junctions_member_would_pass += usize::from(v.member_would_pass);
        }
        q
    });
    if let Some(q) = wall_na_qc.filter(|q| q.n_junctions_wall_na > 0) {
        info!(
            n_junctions_wall_na = q.n_junctions_wall_na,
            n_junctions_rescue_would_pass = q.n_junctions_rescue_would_pass,
            "junctions that would pass but for a wall NA (FILTER wall_na)"
        );
    }

    // ---- contig anatomy (`--reference`) ------------------------------------------------
    // Decompose every PASSING junction's contig against its two genes' padded reference
    // windows: is the event the simple two-gene junction the pair label implies, or does
    // the contig carry an insertion, an inversion, a far-off-transcript breakend, a third
    // piece? Nothing filters on it — the columns and the report track disclose — but it runs
    // BEFORE the pairs are oriented, because one answer is about orientation: an `A::B::A'`
    // contig that is a junction AND its reciprocal names both genes as the 5' partner, and one
    // that may be either (`undetermined`) names neither; its first A->B transition alone said
    // one of the two, by accident of which way the contig was assembled.
    // Gated to PASSing junctions because anatomy is for reading calls, not for rescuing
    // rejected ones, and the reference fetch per pair is not free.
    let mut anatomy_map: HashMap<((u32, u32), usize), anatomy::Anatomy> = HashMap::new();
    // `--gene-annotation` for naming segments, loaded only with a reference (anatomy needs
    // one); the report's genome-path plot names its display-only segments with the same map.
    let gene_map: Option<anatomy::GeneMap> = if args.reference.is_some() {
        args.gene_annotation
            .as_ref()
            .map(|p| anatomy::load_gene_map(p))
            .transpose()?
    } else {
        None
    };
    // Phase 1: the junctions of every PASS call that pass the junction gate. A PASS call none of
    // whose junctions passes it is decomposed in phase 2, through its representative junction,
    // which is chosen once the pairs are oriented (D1), or, when that does not decompose, the
    // next eligible junction that does (critic X-1).
    let mut anat_fasta = match args.reference {
        Some(ref fa_path) => Some(crate::build_fusion_index::IndexedFasta::open(fa_path)?),
        None => None,
    };
    if let Some(fasta) = anat_fasta.as_mut() {
        for r in &records {
            let pk = r.pair_key;
            let Some(calls) = junctions.get(&pk) else {
                continue;
            };
            let Some(contigs) = assembled.get(&pk) else {
                continue;
            };
            let own = own_verdicts(junction_verdicts.get(&pk), calls.len());
            // The pair's contigs for the linking check's sibling test, built on first use.
            let mut siblings: Option<crate::fusion_report::PairContigs> = None;
            for (ji, c) in calls.iter().enumerate() {
                if !crate::fusion_junctions::junction_passes(
                    own[ji],
                    c.n_independent,
                    args.min_junction_spanning_molecules,
                ) {
                    continue;
                }
                if let Some(a) = decompose_junction(
                    fasta,
                    &index,
                    pk,
                    c,
                    contigs,
                    k,
                    args.anatomy_pad,
                    gene_map.as_ref(),
                    &mut siblings,
                    report_reads.get(&pk).map(Vec::as_slice).unwrap_or(&[]),
                    contig_mm.get(&pk),
                    library.median(),
                ) {
                    anatomy_map.insert((pk, ji), a);
                }
            }
        }
    }
    // Each pair's 5'->3' order from its PASS junctions (`contig_geometry::pair_order`): the one
    // they all name, `reciprocal` when they name both genes (two derivatives, or one contig
    // carrying a junction and its reciprocal), undetermined when they name neither. A reciprocal
    // twin names an order only through a `reciprocal` anatomy (audit 8 ACC-2).
    let twin_junctions: std::collections::HashSet<((u32, u32), usize)> = junctions
        .iter()
        .flat_map(|(pk, calls)| {
            let contigs = assembled.get(pk);
            calls.iter().enumerate().filter_map(move |(ji, c)| {
                contigs
                    .and_then(|v| v.get(c.contig_idx))
                    .is_some_and(|ct| ct.twin_of.is_some())
                    .then_some((*pk, ji))
            })
        })
        .collect();
    orientations.apply_anatomy(&anatomy_map, &twin_junctions);
    let pass: HashMap<(u32, u32), Vec<bool>> = junction_verdicts
        .iter()
        .map(|(pk, vs)| (*pk, vs.iter().map(|v| v.pass()).collect()))
        .collect();
    orientations.orient_pairs(&pass);

    // Each pair's junctions as the pair-level views list them (audit 6 C6-023): every junction
    // that passes the junction gate (the junction TSV's `junction_pass`, the VCF's PASS
    // junctions), strongest first by `assemble::rank_key` (gated, carrying the pair's order,
    // independent molecules, spanning fragments: CRIT-1), led by the pair's representative
    // junction (`assemble::representative_junction`: the first by that rank of the PASS
    // junctions not oriented against it), which is also listed alone when no junction clears the
    // gate. The call card and the breakpoints TSV show every listed junction; the calls TSV, one
    // row per pair, is represented by the first. The representative is chosen HERE, once, from
    // one own-verdict source (`own_verdicts`), and handed to every other view of it (D1): the
    // VCF's call record and `junction_events` for a PASS call none of whose junctions clears the
    // gate, and that call's anatomy (phase 2, below). After the verdicts, which do not read it;
    // nothing it reads comes from an alignment.
    // `ranked`: each pair's eligible junctions in the representative's order, its first the
    // representative; phase 2 falls back along it (X-1).
    #[allow(clippy::type_complexity)]
    let (mut listed_junctions, ranked): (
        HashMap<(u32, u32), Vec<usize>>,
        HashMap<(u32, u32), Vec<usize>>,
    ) = {
        let mut out = HashMap::new();
        let mut ranked = HashMap::new();
        for (pk, calls) in &junctions {
            let pass_j = own_verdicts(junction_verdicts.get(pk), calls.len());
            // What each junction says about the pair's order (`junction_order`), not its raw
            // first A->B transition: a junction whose contig's anatomy is `undetermined` (it may
            // carry either order) or `reciprocal` (both) names none, so it is never "against" the
            // pair (FIXREP-2). The raw transition of such a contig is only which way it happened
            // to be assembled; read as an order it left a gated `undetermined` junction out, and
            // an ungated one represented the call while the VCF wrote the gated one as its PASS
            // record.
            let own: Vec<contig_geometry::FivePrime> = (0..calls.len())
                .map(|ji| match orientations.junction_order(*pk, ji) {
                    contig_geometry::JunctionOrder::FivePrime(o) => Some(o),
                    contig_geometry::JunctionOrder::Both
                    | contig_geometry::JunctionOrder::Undetermined => None,
                })
                .collect();
            let strength: Vec<assemble::JunctionStrength> = calls
                .iter()
                .zip(&pass_j)
                .map(|(jc, &self_pass)| assemble::JunctionStrength {
                    gated_pass: crate::fusion_junctions::junction_passes(
                        self_pass,
                        jc.n_independent,
                        args.min_junction_spanning_molecules,
                    ),
                    n_independent: contig_ev
                        .get(pk)
                        .and_then(|v| v.get(jc.contig_idx))
                        .filter(|e| e.n_span.is_some())
                        .map(|e| e.independent())
                        .unwrap_or(0),
                    n_spanning: jc.n_spanning,
                })
                .collect();
            let pair = orientations.pair(*pk);
            let Some(rep) = assemble::representative_junction(&pass_j, &own, pair, &strength)
            else {
                continue;
            };
            // The representative's order, `rep` first (`ranked_junctions`).
            ranked.insert(
                *pk,
                assemble::ranked_junctions(&pass_j, &own, pair, &strength),
            );
            // Invariant: a pair with an own-PASS junction is represented by one
            // (`breakpoint_junctions`), and a PASS call always has one, so a PASS call's
            // representative is never `wall_na` (or any junction its own verdict rejects) and its
            // VCF call record is never asked of a junction with a wall missing. Checked here in
            // debug builds; in production `n_pass_calls_without_vcf_record` is the backstop.
            debug_assert!(
                !pass_j.contains(&true) || pass_j[rep],
                "invariant violated: a PASS call's representative junction passes its own \
                 verdict, so it is never wall_na (pair {pk:?}, representative {rep}, own \
                 verdicts {pass_j:?})"
            );
            let mut rest: Vec<usize> = (0..calls.len())
                .filter(|&j| j != rep && strength[j].gated_pass)
                .collect();
            // The same rank as the representative's (`assemble::rank_key`, CRIT-1): one rank.
            assemble::sort_by_rank(&mut rest, &own, pair, &strength);
            out.insert(*pk, std::iter::once(rep).chain(rest).collect());
        }
        (out, ranked)
    };
    // Each pair's representative junction, the first listed: the one hand-off of D1. Phase 2 can
    // replace a gate-failed call's (X-1); nothing reads it before.
    let mut representatives: HashMap<(u32, u32), usize> = listed_junctions
        .iter()
        .filter_map(|(pk, l)| Some((*pk, *l.first()?)))
        .collect();

    // Phase 2: a PASS call none of whose junctions passes the gate is still written to the VCF,
    // flagged, through its representative junction, which therefore needs an anatomy too. That
    // anatomy can say its contig carries both orientations, or may carry either, so the pairs are
    // oriented again with it, as when it was decomposed with the others; the representative is
    // not chosen again, with one exception (critic X-1): when it does not decompose against the
    // reference (no anatomy boundary to place a call record), the next eligible junction in the
    // representative's order that does represents the call instead, in every view. A call whose
    // representative decomposes keeps it; when none decomposes it keeps the first, written from
    // its walls. The junctions tried and passed over keep no anatomy (they are not the call's
    // record, as no other own-PASS junction of a gate-failed call is). Until X-1 the call lost its
    // VCF call record whenever its strongest junction could not be decomposed.
    let mut n_representative_fallback = 0usize;
    if let Some(fasta) = anat_fasta.as_mut() {
        let mut added = false;
        for r in &records {
            let pk = r.pair_key;
            let Some(calls) = junctions.get(&pk) else {
                continue;
            };
            let Some(contigs) = assembled.get(&pk) else {
                continue;
            };
            let own = own_verdicts(junction_verdicts.get(&pk), calls.len());
            if !crate::fusion_junctions::gate_failed(
                r.is_pass(),
                calls,
                &own,
                args.min_junction_spanning_molecules,
            ) {
                continue;
            }
            let Some(&first) = representatives.get(&pk) else {
                continue;
            };
            let order: Vec<usize> = std::iter::once(first)
                .chain(
                    ranked
                        .get(&pk)
                        .into_iter()
                        .flatten()
                        .copied()
                        .filter(|&j| j != first),
                )
                .collect();
            let mut siblings: Option<crate::fusion_report::PairContigs> = None;
            // (junction, its anatomy): the first that places a call record, else the first's.
            let mut chosen: Option<(usize, Option<anatomy::Anatomy>)> = None;
            for &ji in &order {
                let Some(c) = calls.get(ji) else { continue };
                let a = decompose_junction(
                    fasta,
                    &index,
                    pk,
                    c,
                    contigs,
                    k,
                    args.anatomy_pad,
                    gene_map.as_ref(),
                    &mut siblings,
                    report_reads.get(&pk).map(Vec::as_slice).unwrap_or(&[]),
                    contig_mm.get(&pk),
                    library.median(),
                );
                // What `vcf::junction_events` asks before naming a call record.
                let places = a.as_ref().is_some_and(|a| {
                    !vcf::junction_boundaries(
                        a,
                        contigs.get(c.contig_idx).map(|ct| ct.seq.as_slice()),
                        c.contig_walls(pk).as_ref(),
                    )
                    .is_empty()
                });
                if places {
                    chosen = Some((ji, a));
                    break;
                }
                if ji == first {
                    chosen = Some((ji, a));
                }
            }
            let Some((ji, a)) = chosen else {
                continue;
            };
            if ji != first {
                n_representative_fallback += 1;
                representatives.insert(pk, ji);
                listed_junctions.insert(pk, vec![ji]);
            }
            if let Some(a) = a {
                anatomy_map.insert((pk, ji), a);
                added = true;
            }
        }
        if added {
            orientations.apply_anatomy(&anatomy_map, &twin_junctions);
            orientations.orient_pairs(&pass);
        }
        info!(
            n_junctions = anatomy_map.len(),
            n_complex = anatomy_map
                .values()
                .filter(|a| a.verdict() == "complex")
                .count(),
            n_reciprocal = anatomy_map
                .values()
                .filter(|a| a.verdict() == "reciprocal")
                .count(),
            n_undetermined = anatomy_map
                .values()
                .filter(|a| a.verdict() == "undetermined")
                .count(),
            n_representative_fallback,
            library_fragments = library.n(),
            library_fragment_median = ?library.median(),
            "contig anatomy computed for PASSing junctions"
        );
    }
    info!(
        n_pairs_oriented = orientations.n_pairs(),
        n_pairs_reciprocal = orientations.n_reciprocal(),
        "partner order from junction-contig sequence"
    );
    // The breakpoints TSV, the report's modal block and the VAF anchors: one row per listed
    // junction, each from that junction's own estimates and naming it; a pair with no junction
    // contig keeps its one pooled row.
    let mut breakpoint_stats: HashMap<String, Vec<crate::fusion_breakpoints::BreakpointStats>> =
        pooled_breakpoint_stats
            .into_iter()
            .map(|(label, s)| (label, vec![s]))
            .collect();
    for (pk, label) in &fusion_label {
        let Some(per) = junction_stats.get(label) else {
            continue;
        };
        let Some(listed) = listed_junctions.get(pk) else {
            continue;
        };
        let rows: Vec<_> = listed
            .iter()
            .filter_map(|&ji| {
                let mut s = per.get(ji).cloned()?;
                s.junction = junctions
                    .get(pk)
                    .and_then(|v| v.get(ji))
                    .map(|jc| (jc.isoform_idx, jc.contig_idx));
                Some(s)
            })
            .collect();
        if !rows.is_empty() {
            breakpoint_stats.insert(label.clone(), rows);
        }
    }

    // The specific reason behind a `lowfrag` rollup: the representative junction's own verdict,
    // the junction the row's other per-junction columns describe (docs audit A5-34). The
    // representatives are final here (phase 2 above replaces only a PASS call's). `filter`
    // keeps its rollup vocabulary.
    for r in records.iter_mut() {
        r.filter_reason = emit::filter_reason(
            &r.filter,
            junction_verdicts.get(&r.pair_key).map(Vec::as_slice),
            representatives.get(&r.pair_key).copied(),
        );
    }

    // Not a filter — it relabels partners into 5'->3' order, from the junction contigs.
    reorient_five_prime_three_prime(&mut records, &orientations);
    for s in breakpoint_stats.values_mut().flatten() {
        s.gene_a_is_5prime = orientations.pair((s.gene_a_idx, s.gene_b_idx));
    }
    write_breakpoints_tsv(args, &index, &breakpoint_stats)?;

    info!(n_fusions = records.len(), "fusion candidates identified");
    // Provenance: the same record goes into the parquet's key-value metadata and a
    // JSON sidecar beside it, so the deliverable of record is auditable on its own.
    // Hand-rolled JSON (string values only) — no timestamps, no new dependencies.
    let provenance = args.provenance(
        second_pass_on,
        breakends_on,
        names_on,
        named_report.as_ref().map(|r| r.short_tails),
        &identity,
        &sample,
        ref_kmers
            .as_ref()
            .map(|rk| (rk.est_fpr(), rk.clean_junction_run_miss())),
    );
    // Every call class, one row per gene pair: the parquet and the calls TSV are both written
    // from these rows, so a bridged or named call reaches the deliverable of record exactly as
    // it reaches the TSV.
    // Each pair's PASS junctions (own verdict, the set that orients it), with their walls and
    // sides, for comparing a named call with the junction it is (`emit::named_is_junction`).
    let pass_sites: HashMap<(u32, u32), Vec<emit::JunctionSite>> = junctions
        .iter()
        .map(|(pk, calls)| {
            let vs = junction_verdicts.get(pk);
            let sites = calls
                .iter()
                .enumerate()
                .filter(|(ji, _)| vs.and_then(|v| v.get(*ji)).is_some_and(|v| v.pass()))
                .map(|(ji, c)| emit::JunctionSite {
                    ji,
                    walls: crate::fusion_junctions::Walls {
                        a: c.bp_a,
                        fwd_a: c.fwd_a,
                        b: c.bp_b,
                        fwd_b: c.fwd_b,
                    },
                    five: orientations.junction(*pk, ji),
                })
                .collect();
            (*pk, sites)
        })
        .collect();
    let call_rows = emit::build_call_rows(
        &records,
        breakend_report
            .as_ref()
            .map(breakends::call_rows)
            .unwrap_or_default(),
        named_report
            .as_ref()
            .map(|r| named::call_rows(r, &index))
            .unwrap_or_default(),
        &sample_id,
        &index.gene_names,
        &index.gene_chroms,
        &pass_sites,
    );
    write_fusion_parquet(&call_rows, &args.output, &provenance)?;
    {
        let esc = |s: &str| {
            let mut out = String::with_capacity(s.len());
            for c in s.chars() {
                match c {
                    '\\' => out.push_str("\\\\"),
                    '"' => out.push_str("\\\""),
                    '\n' => out.push_str("\\n"),
                    '\r' => out.push_str("\\r"),
                    '\t' => out.push_str("\\t"),
                    c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
                    c => out.push(c),
                }
            }
            out
        };
        let body: Vec<String> = provenance
            .iter()
            .map(|(k, v)| format!("  \"{}\": \"{}\"", esc(k), esc(v)))
            .collect();
        let sidecar = crate::run_paths::sidecar(&args.output, "provenance.json");
        crate::out_file::write_atomic(&sidecar, format!("{{\n{}\n}}\n", body.join(",\n")))
            .with_context(|| format!("failed to write {}", sidecar.display()))?;
    }
    info!(output = %args.output.display(), "fusion candidates written");

    // Chimeric-noise annotation + QC summary. Computed from the finished call set and the
    // in-memory index; emit-only, and never alters a `filter` tag. The per-call background goes
    // to --fusion-background-output (it left the calls TSV and the contigs FASTA after v0.1.28,
    // audit 7 C7-015); the summary to the QC JSON when --fusion-qc-output is set.
    //
    // The contig each call is described by (audit 7 C7-013): its representative junction's (the
    // one every pair-level view describes, after phase 2's X-1 fall-back), so the calls TSV's
    // `contig_mm_*` and the chimera background below read the contig the call was judged on. A
    // pair with no representative junction (none eligible) keeps the old rule, junction-bearing
    // then longest (`representative_contig`). Until C7-013 both read that rule for every pair: the
    // longest junction contig, a third representative beside the junction's and the cluster's.
    let call_contig: HashMap<(u32, u32), usize> = assembled
        .iter()
        .filter_map(|(pk, contigs)| {
            let rep = representatives
                .get(pk)
                .and_then(|&j| junctions.get(pk)?.get(j))
                .map(|jc| jc.contig_idx);
            Some((*pk, rep.or_else(|| representative_contig(contigs, k))?))
        })
        .collect();

    // The molecule-scale null needs one number per record: independent molecules on the call's
    // contig (`call_contig`), the same contig `contig_mm_*` describes, so the rate and the thing
    // scored against it refer to the same piece of evidence.
    let mol_counts: Vec<Option<u32>> = records
        .iter()
        .map(|r| {
            let idx = *call_contig.get(&r.pair_key)?;
            // `independent()`, not `n_footprints`: the same count the support floor takes, for
            // the same reason and more sharply here. Position over-counts precisely because a
            // chimeric read has no contiguous placement, so copies of one molecule land apart —
            // and this null is ABOUT chimeric reads, so the population it is scaled to is the
            // one where position is least trustworthy.
            Some(contig_ev.get(&r.pair_key)?.get(idx)?.independent() as u32)
        })
        .collect();
    let (call_backgrounds, mut noise_summary) =
        compute_chimera_noise(&records, &index, &mol_counts, &sample_id);
    if let Some(r) = named_report.as_ref() {
        noise_summary.breakend_name_short_tails_below_k = Some(r.short_tails.below_k);
        noise_summary.breakend_name_short_tails_below_floor = Some(r.short_tails.below_floor);
        noise_summary.breakend_name_placed_local_or_own = Some(r.placed_local_or_own);
        noise_summary.breakend_name_placed_not_panel = Some(r.placed_not_panel);
    }
    info!(
        chimeric_fragment_fraction = noise_summary.chimeric_fragment_fraction,
        n_chimera_calls = noise_summary.n_chimera_calls,
        model_fit = noise_summary.model.fit,
        "chimeric-noise metrics computed"
    );

    // De-novo junction contigs (--fusion-contigs-output), emitted after every filter has run so
    // each contig can be tagged with the fusion's final `filter` outcome.
    // `--fusion-seams-output`. Written before the contigs FASTA so a run that dies later still
    // leaves the measurement, and keyed on the same contig ordinals the FASTA uses.
    if let Some(path) = args.fusion_seams_output.as_deref() {
        write_fusion_seams(path, &seams, &assembled, &index, k, &sample_id, &geometry)?;
    }
    if let Some(path) = args.fusion_background_output.as_deref() {
        write_fusion_background(
            path,
            &records,
            &call_backgrounds,
            &call_contig,
            &contig_ev,
            &assembled,
        )?;
    }

    let contig_len_by_pair = assemble_and_write_contigs(
        &records,
        &contig_reads,
        &assembled,
        &index,
        k,
        &sample_id,
        args.fusion_contigs_output.as_deref(),
        args.fusion_novel_kmers_output.as_deref(),
        ref_kmers.as_ref(),
        args.min_novel_run,
        &contig_params,
        &contig_mm,
        &contig_flips,
        &contig_ev,
        &merged_span,
        &n_merged_by_rep,
        &geometry,
        &call_contig,
    )?;

    // Junction VAF: research-only, computed only when --fusion-vaf-output asks for it (needs an
    // indexed --bam). Skipped otherwise: the calls TSV's VAF columns are NA and the VCF carries
    // no VAF fields. NA too when the BAM cannot be opened for indexed access.
    let vafs = compute_call_vafs(
        args,
        &records,
        &breakpoint_stats,
        &index,
        &vaf_recruit_names,
    );

    // Per-record contig columns (NA unless --fusion-contigs-output or --fusion-novel-kmers-output).
    let call_contig_lens: Vec<Option<i64>> = records
        .iter()
        .map(|r| contig_len_by_pair.get(&r.pair_key).map(|m| m.max_len))
        .collect();
    let call_contig_mms: Vec<Option<crate::fusion_report::AlignStats>> = records
        .iter()
        .map(|r| contig_len_by_pair.get(&r.pair_key).map(|m| m.mm.clone()))
        .collect();

    // Per record, how many of its junctions pass the junction gate (the junction TSV's
    // `junction_pass`): the calls TSV's `n_pass_junctions`, so a reader of the one row per pair
    // knows when the card and the breakpoints TSV list more than one junction.
    let call_n_pass_junctions: Vec<usize> = records
        .iter()
        .map(|r| {
            let Some(calls) = junctions.get(&r.pair_key) else {
                return 0;
            };
            let vs = junction_verdicts.get(&r.pair_key);
            calls
                .iter()
                .enumerate()
                .filter(|(ji, jc)| {
                    crate::fusion_junctions::junction_passes(
                        own_pass(vs, *ji),
                        jc.n_independent,
                        args.min_junction_spanning_molecules,
                    )
                })
                .count()
        })
        .collect();

    // Per record, its representative junction's `panel_unique_arm` (an arm identified by
    // panel-unique k-mers only: gene certain, locus not), genes named in pair-key order; NA with
    // no representative junction or no copy counts in the index.
    let call_panel_unique: Vec<String> = records
        .iter()
        .map(|r| {
            let Some(c) = representatives
                .get(&r.pair_key)
                .and_then(|&ji| junctions.get(&r.pair_key)?.get(ji))
            else {
                return "NA".to_string();
            };
            let ((g0, _), (g1, _)) = r.pair_key_sides();
            crate::fusion_junctions::panel_unique_label(c.panel_unique_arm, [g0, g1])
        })
        .collect();

    if let Some(ref tsv_path) = args.tsv_output {
        write_fusion_tsv(
            &call_rows,
            &vafs.calls,
            &call_contig_lens,
            &call_contig_mms,
            &call_n_pass_junctions,
            &call_panel_unique,
            tsv_path,
        )?;
        info!(output = %tsv_path.display(), "fusion TSV written");
    }

    // Each junction's VCF event (`J<n>`), numbered the way the VCF writer numbers them whether
    // or not a VCF is written: the call card's labels, and the PASS calls the VCF cannot hold.
    let junction_events = vcf::junction_events(
        &records,
        &junctions,
        &junction_verdicts,
        &representatives,
        args.min_junction_spanning_molecules,
        &anatomy_map,
        &assembled,
    );
    // A PASS call no junction of which it is written through decomposed (its junctions that pass
    // the spanning gate; for a gate-failed call, each junction eligible to represent it) has no
    // call record in
    // the VCF (critic X1 of the audit 6 review): counted in qc.json and warned on, not left to
    // the VCF writer's INFO line. Only with --reference: without one there is no anatomy and no
    // VCF to compare with.
    let n_pass_calls_without_vcf_record = if args.reference.is_some() {
        vcf::pass_calls_without_vcf_record(&records, &junction_events)
    } else {
        0
    };
    if n_pass_calls_without_vcf_record > 0 {
        tracing::warn!(
            n_pass_calls_without_vcf_record,
            "PASS calls with no VCF call record: no junction such a call is written through \
             decomposed against the reference (its junctions that pass the spanning gate; for a \
             call none of whose junctions passes it, each junction eligible to represent it, \
             tried strongest first as its representative). Each of those \
             junctions with both walls is written from them as a judged candidate, \
             FILTER=undecomposed, or junction_span for a gate-failed call's representative; one \
             with neither is not written. The calls parquet/TSV lists these calls and qc.json \
             counts them"
        );
    }

    // Measured once, here, for qc.json and the report's Sample QC alike.
    let run_resources = crate::fusion_noise::RunResources::measure(args.threads, run_started);
    if let Some(ref qc_path) = args.fusion_qc_output {
        write_fusion_qc_json(
            &noise_summary,
            &molecules::UmiSourceQc::from(&umi_census),
            duplicates,
            library.n(),
            library.median(),
            n_pass_calls_without_vcf_record,
            extension_compared.then(|| geometry.n_moved_by_extension()),
            repool_counts.as_ref().map(|c| c.splits_lost_junction),
            repool_counts.as_ref().map(|c| c.splits_other_junction_only),
            wall_na_qc,
            breakend_report.as_ref().map(|r| r.n_error_merged),
            &coverage,
            run_resources,
            qc_path,
        )?;
        info!(output = %qc_path.display(), "fusion QC metrics written");
    }

    // The report keys per CONTIG (like all its other per-contig inputs); reduce the
    // per-junction map through each junction's representative contig ordinal.
    let mut anatomy_by_contig: HashMap<((u32, u32), usize), anatomy::Anatomy> = HashMap::new();
    for ((pk, ji), a) in &anatomy_map {
        if let Some(c) = junctions.get(pk).and_then(|v| v.get(*ji)) {
            anatomy_by_contig
                .entry((*pk, c.contig_idx))
                .or_insert_with(|| a.clone());
        }
    }

    if let Some(ref vaf_path) = args.fusion_vaf_output {
        write_fusion_vaf_tsv(&records, &vafs.junctions, vaf_path)?;
        info!(output = %vaf_path.display(), "fusion VAF TSV written");
    }

    if let Some(ref html_path) = args.fusion_html_report {
        let (breakend_entries, bridge_entries) = match breakend_report.as_ref() {
            Some(rep) => breakends::report_entries(rep, &index),
            None => (Vec::new(), Vec::new()),
        };
        // The report's own evidence pileups for the calls the pair path cannot show: each
        // bridged fusion's two arms and each named breakend, assembled from their member reads
        // and rendered by the same machinery as every pair call.
        let evidence_pileups = breakends::evidence_pileups(
            args.bam(),
            args.reference.as_deref(),
            breakend_report.as_ref(),
            named_report.as_ref(),
            &index,
            k,
            ref_kmers.as_ref(),
            args.read_policy(),
        )?;
        // What the QC JSON carries, plus the scan's own read counts, for the report's Sample QC
        // section. Emit-only, like the JSON.
        let report_qc = crate::fusion_report::ReportQc {
            reads_processed,
            reads_assigned,
            source_fragments: source_frags.0,
            noise: crate::fusion_noise::fusion_qc_value(
                &noise_summary,
                &molecules::UmiSourceQc::from(&umi_census),
                duplicates,
                library.n(),
                library.median(),
                n_pass_calls_without_vcf_record,
                extension_compared.then(|| geometry.n_moved_by_extension()),
                repool_counts.as_ref().map(|c| c.splits_lost_junction),
                repool_counts.as_ref().map(|c| c.splits_other_junction_only),
                wall_na_qc,
                breakend_report.as_ref().map(|r| r.n_error_merged),
                &coverage,
                run_resources,
            ),
        };
        crate::fusion_report::write_fusion_html_report(
            html_path,
            &sample_id,
            &provenance,
            &args.index,
            &call_rows,
            &records,
            &breakpoint_stats,
            &contig_reads,
            &report_reads,
            &contig_ev,
            &contig_mm,
            &contig_measured,
            &contig_flips,
            &contig_marks,
            args.marker_metrics,
            &junctions,
            &junction_verdicts,
            &listed_junctions,
            &junction_events,
            &orientations,
            &geometry,
            args.reference.as_deref(),
            &assembled,
            &index,
            k,
            args.min_junction_spanning_molecules,
            &contig_params,
            ref_kmers.as_ref(),
            &anatomy_by_contig,
            crate::fusion_report::PathInputs {
                gene_map: gene_map.as_ref(),
                gene_annotation: args.gene_annotation.as_deref(),
                cytobands: args.cytobands.as_deref(),
                mane_summary: args.mane_summary.as_deref(),
                anatomy_pad: args.anatomy_pad,
                library_fragment: library.median(),
                positions: ref_positions.as_ref(),
                threads: args.threads as usize,
            },
            args.report_pileup_min_fragments,
            &recruited_comp,
            &recruited_names,
            breakend_entries,
            bridge_entries,
            evidence_pileups,
            report_qc,
            named_report
                .as_ref()
                .map(|r| named::report_entries(r, &index))
                .unwrap_or_default(),
        )?;
        info!(output = %html_path.display(), "fusion HTML report written");
    }

    if let Some(ref jc_path) = args.fusion_junction_calls {
        crate::fusion_junctions::write_fusion_junction_calls(
            jc_path,
            &records,
            &junctions,
            &junction_verdicts,
            &junction_stats,
            &fusion_label,
            args.min_junction_spanning_molecules,
            args.reference.as_ref().map(|_| &anatomy_map),
            &contig_ev,
            &assembled,
            &orientations,
            &geometry,
        )?;
        info!(output = %jc_path.display(), "fusion junction calls TSV written");
    }

    // The VCF's records, built once whenever there is a reference: written to --vcf-output when
    // it is given, and read by the run record for each PASS call's breakpoints, so the record's
    // positions and intervals are the VCF's own whether or not a VCF file is written.
    let vcf_inputs = args.reference.as_deref().map(|reference| vcf::VcfInputs {
        sample_id: &sample_id,
        reference,
        provenance: &provenance,
        records: &records,
        junctions: &junctions,
        verdicts: &junction_verdicts,
        representatives: &representatives,
        min_junction_spanning_molecules: args.min_junction_spanning_molecules,
        contig_params: &contig_params,
        contig_mm: &contig_mm,
        anatomy: &anatomy_map,
        contigs: &assembled,
        vafs: &vafs,
        with_vaf: vaf_requested(args),
        breakends: breakend_report.as_ref(),
        include_lone_breakends: args.vcf_breakends,
        index: &index,
        named: named_report.as_ref(),
        name_min_molecules: args.breakend_name_min_molecules,
        name_margin: args.breakend_name_margin,
        contig_ev: &contig_ev,
        geometry: &geometry,
        call_rows: &call_rows,
    });
    let vcf_build = vcf_inputs.as_ref().map(vcf::build_vcf).transpose()?;
    let mut n_readings_cipos: Option<usize> = None;
    if let Some(ref vcf_path) = args.vcf_output {
        // clap enforces `requires = "reference"`; the writer needs it for REF bases, the
        // `##contig` lines and — through the anatomy map — orientation.
        let (inp, built) = vcf_inputs
            .as_ref()
            .zip(vcf_build.as_ref())
            .context("--vcf-output requires --reference")?;
        n_readings_cipos = Some(vcf::write_built(
            vcf_path,
            vcf::vcf_scope(args.vcf_pass_only),
            built,
            inp,
        )?);
        info!(output = %vcf_path.display(), "fusion VCF written");
    }
    // The indel readings at the junction walls (`kmer_wall` module doc, step 5): how many walls'
    // uncertainty regions an admitted reading widened (the second pass's crossing test reads
    // them), and, with a VCF, how many junction boundaries' `CIPOS` the readings widened.
    match n_readings_cipos {
        Some(n) => info!(
            walls_widened = geometry.n_walls_widened(),
            boundaries_cipos = n,
            "indel readings:"
        ),
        None => info!(
            walls_widened = geometry.n_walls_widened(),
            "indel readings: (no VCF)"
        ),
    }

    // The evidence BAM is staged; move it (and its index) into place with the other deliverables.
    if let Some(st) = reads_stage {
        st.commit_bam(&[".bai"])?;
    }

    // The run record, written after every other output (`run_record`): what the run read and
    // what it found, copied from the measurements above.
    let inputs = input_digest.join()?;
    let call_ends = vcf_build.as_ref().map(|b| b.pass_call_ends());
    // The manifest, measured now that every other output is complete.
    let outputs = run_record::manifest(args)?;
    let record_path = crate::run_paths::sidecar(&args.output, "run_record.json");
    let provenance_path = crate::run_paths::sidecar(&args.output, "provenance.json");
    let record = run_record::build(&run_record::RecordInputs {
        provenance: &provenance,
        inputs: &inputs,
        coverage: &coverage,
        call_rows: &call_rows,
        panel_unique: &call_panel_unique,
        provenance_path: &provenance_path,
        call_ends: call_ends.as_deref(),
        gene_names: &index.gene_names,
        outputs: &outputs,
    });
    run_record::write(&record, &record_path)?;
    info!(output = %record_path.display(), "run record written");

    // Every deliverable has been committed (each `OutFile` renamed into place, the parquet
    // with its provenance metadata closed) and nothing below writes a byte. What is left
    // is teardown, and the process exits as soon as this function returns to `main`.
    //
    // Dropping the per-fragment maps is not free: `qname_to_reads` holds one entry per
    // gene-assigned fragment, so on a full-depth BAM its destructor walks tens of millions
    // of buckets and frees two heap blocks for each. When those pages have been compressed
    // or swapped out under memory pressure, every free faults its page back in, and the
    // drop can dominate the run's wall time while RSS climbs. The k-mer
    // index is the same shape at genome scale. The kernel reclaims all of it at exit
    // without touching a page, so these are leaked on purpose rather than freed.
    //
    // Only plain memory is leaked. Values whose `Drop` has an effect outside the process
    // are left to drop normally: the evidence-shard `TempDir` (`spill`) and the `--fastq`
    // temporary uBAM guard still remove their files when this function returns.
    info!(
        n_kmers = index.kmer_to_gene.len(),
        n_fragments = n_fragments_total,
        "all outputs written; leaving in-memory state for the OS to reclaim at exit"
    );
    std::mem::forget((
        index,
        fusion_qnames,
        fusion_pairs,
        coherent_qnames,
        contig_reads,
        report_reads,
    ));
    info!("fusion detection complete");

    Ok(())
}

// ─── De-novo contig assembly + emission ────────────────────────────────────────

/// Decompose one junction's representative contig against its pair's two genes
/// (`anatomy::decompose`, each stretch placed at the copy the junction's walls name), and run the
/// linking check of an `A::B::A'` contig: one molecule only if some fragment links its two
/// junctions; with none, a junction and its reciprocal when the library's fragments could have
/// linked them, else undetermined. By sequence: the pair's reads placed on its contigs, never
/// their alignments. `siblings` is the pair's contigs for the check, built on first use.
#[allow(clippy::too_many_arguments)]
fn decompose_junction<'a, HS: std::hash::BuildHasher + Sync>(
    fasta: &mut crate::build_fusion_index::IndexedFasta,
    index: &crate::fusion_index::FusionIndex<HS>,
    pk: (u32, u32),
    c: &crate::fusion_junctions::JunctionCall,
    contigs: &'a [crate::fusion_assembly::FusionContig],
    k: usize,
    pad: usize,
    gene_map: Option<&anatomy::GeneMap>,
    siblings: &mut Option<crate::fusion_report::PairContigs<'a>>,
    reads: &[crate::fusion_report::ReadMeta],
    mm: Option<&Vec<crate::fusion_report::AlignStats>>,
    library_median: Option<usize>,
) -> Option<anatomy::Anatomy> {
    let contig = contigs.get(c.contig_idx)?;
    // The junction's walls (its TSV breakpoints) place a stretch that has equal copies in its
    // gene's window at the copy the index k-mers name (C6-003).
    let mut a = anatomy::decompose(
        fasta,
        index,
        pk.0,
        pk.1,
        &contig.seq,
        k,
        pad,
        gene_map,
        [c.bp_a, c.bp_b],
    )?;
    if a.linked_junctions().is_some() {
        let sib = siblings.get_or_insert_with(|| {
            crate::fusion_report::PairContigs::new(
                contigs
                    .iter()
                    .enumerate()
                    .map(|(i, c)| (i, c.seq.as_slice())),
                k,
            )
        });
        a.check_linking(
            c.contig_idx,
            &contig.seq,
            reads,
            sib,
            mm.and_then(|v| v.get(c.contig_idx)),
            k,
            library_median,
        );
    }
    Some(a)
}

/// Judge every junction on its own metrics, then roll the verdicts up onto the pair records.
///
/// Returns each pair's junction verdicts in `junctions` order: the junction TSV writes them, and
/// the records' `filter`/`filter_reason` (which the parquet and calls TSV carry) are set from
/// them here. One function for both, so the junction rows and the call rows cannot be judged
/// differently.
pub(crate) fn judge_junctions(
    records: &mut [FusionRecord],
    junctions: &HashMap<(u32, u32), Vec<crate::fusion_junctions::JunctionCall>>,
    contig_ev: &HashMap<(u32, u32), Vec<ContigEvidence>>,
    contig_mm: &HashMap<(u32, u32), Vec<crate::fusion_report::AlignStats>>,
    contig_params: &crate::fusions::filters::ContigFilterParams,
) -> HashMap<(u32, u32), Vec<JunctionVerdict>> {
    let mut junction_verdicts: HashMap<(u32, u32), Vec<JunctionVerdict>> = HashMap::new();
    for r in records.iter() {
        let Some(calls) = junctions.get(&r.pair_key) else {
            continue;
        };
        let mm = contig_mm.get(&r.pair_key);
        let ev = contig_ev.get(&r.pair_key);
        let metrics: Vec<crate::fusions::filters::ContigMetrics> = calls
            .iter()
            .map(|c| {
                // The junction call's REPRESENTATIVE contig carries the per-contig
                // measurements; a merged call's contigs are the same junction assembled
                // twice, so they describe the same evidence.
                let e = ev
                    .and_then(|v: &Vec<ContigEvidence>| v.get(c.contig_idx))
                    .copied()
                    .unwrap_or_default();
                // A junction call has a junction by construction, hence `true`.
                //
                // EVERY metric is the REPRESENTATIVE contig's own. A junction split across
                // contigs has its spanning count unioned (`c.n_spanning`), but footprints are
                // contig coordinates and cannot be unioned across different sequences — so for a
                // merged junction the independent count is the representative's own, which is
                // the conservative reading. `n_merged` says when that applies. The union is not
                // passed in at all: it reaches the outputs as `n_spanning` and the per-junction
                // spanning gate, and nothing else. It once stood in for `n_span` here, where the
                // `nobreakpoint` gate compared it against the representative's own contiguous
                // count — two populations, unequal whenever a sibling contig won a molecule, a
                // merged sibling carried one, or `--marker-support` excluded one, and the gate
                // silently did not fire.
                crate::fusions::filters::ContigMetrics::for_contig(
                    &e,
                    true,
                    mm.and_then(|v: &Vec<crate::fusion_report::AlignStats>| {
                        v.get(c.contig_idx).and_then(|a| a.rate)
                    }),
                )
            })
            .collect();
        let mut v = junction_verdicts_for(&metrics, contig_params);
        // F2-3 (Mark: A): a failing junction's other complete members, each judged on its own
        // metrics by the same rule. A disclosure (`member_would_pass`); the verdict stays the
        // representative's.
        for (ji, c) in calls.iter().enumerate() {
            if v[ji].pass() || c.complete_members.is_empty() {
                continue;
            }
            let members: Vec<crate::fusions::filters::ContigMetrics> = c
                .complete_members
                .iter()
                .map(|&m| {
                    let e = ev.and_then(|v| v.get(m)).copied().unwrap_or_default();
                    crate::fusions::filters::ContigMetrics::for_contig(
                        &e,
                        true,
                        mm.and_then(|v| v.get(m).and_then(|a| a.rate)),
                    )
                })
                .collect();
            v[ji].member_would_pass =
                crate::fusions::filters::member_would_pass(v[ji].reason, &members, contig_params);
        }
        junction_verdicts.insert(r.pair_key, v);
    }

    // The pair's verdict is a ROLLUP of its junctions' own verdicts (each read on the junction's
    // representative contig), not a judgement of its own: PASS when at least one junction
    // passed. The per-junction spanning gate does not enter it. The four pair-level stages that used to run
    // here — chimera, chimera_hub, samelocus, no_unique_anchor — are gone; they judged a
    // pair, which is not the unit that asserts a fusion.
    for r in records.iter_mut() {
        let (n_jx, n_pass) = match junction_verdicts.get(&r.pair_key) {
            Some(v) => (v.len(), v.iter().filter(|j| j.pass()).count()),
            None => (0, 0),
        };
        r.filter = FilterSet::from_contigs(n_jx, n_pass);
        // The specific reason behind a `lowfrag` rollup, provisionally the dominant junction's
        // own verdict: the representative junction is chosen after the verdicts, and `run`
        // replaces this with the representative's once it is (docs audit A5-34).
        r.filter_reason = emit::filter_reason(
            &r.filter,
            junction_verdicts.get(&r.pair_key).map(Vec::as_slice),
            None,
        );
    }
    junction_verdicts
}

// ─── Tests ──────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    /// The per-read record pass 1 keeps for every gene-assigned read stays at 72 bytes: a deep
    /// library holds hundreds of millions of them, so each byte per record is hundreds of MiB of peak
    /// memory. v0.1.31 added a 4-byte `family` that padded it to 80 bytes; `family` is a `u16` in the
    /// padding after `mate` instead (capped, `scan::capped_family`). A field that grows it fails here.
    #[test]
    fn a_read_hit_stays_72_bytes() {
        assert_eq!(std::mem::size_of::<ReadHit>(), 72);
    }

    use super::reads::{gene_contains, junction_first_clip, read_gene_name, read_xv_tag};
    use super::*;
    use crate::fusion_index::FusionIndex;
    use crate::kmer::kmer_iter;

    /// Minimal FusionRecord for exercising the VCF-set filter API (only `filter` matters).
    fn rec(filter: &str) -> FusionRecord {
        FusionRecord {
            pair_key: (0, 1),
            sample_id: String::new(),
            gene_a: String::new(),
            gene_b: String::new(),
            chrom_a: String::new(),
            chrom_b: String::new(),
            supporting_fragments: 0,
            n_spanning_reads: 0,
            n_coherent_fragments: 0,
            filter: FilterSet::from(filter),
            filter_reason: filter.to_string(),
            partner_order: "index".to_string(),
            gene_a_is_pair_key_0: true,
            n_unique_anchored: None,
            n_unassembled_fragments: 0,
        }
    }

    #[test]
    fn fusion_layout_track_blocks_n_and_classifies() {
        // k=4. Read: 4 bp of gene-A sequence, then an N, then 4 bp of gene-B.
        // Build a tiny index mapping the exact k-mers present to gene 0 (A) and 1 (B).
        let seq = b"ACGTNTTGG"; // positions: ACGT | N | TTGG
        let k = 4;
        let mut kmer_to_gene: HashMap<u64, u32> = HashMap::new();
        // gene 0 (A): canonical k-mer of "ACGT"
        for (kmer, _) in kmer_iter(b"ACGT", k) {
            kmer_to_gene.insert(kmer, 0);
        }
        // gene 1 (B): canonical k-mer of "TTGG"
        for (kmer, _) in kmer_iter(b"TTGG", k) {
            kmer_to_gene.insert(kmer, 1);
        }
        let track = fusion_layout_track(seq, k, &kmer_to_gene, 0, 1);
        // 9 bp, k=4 -> 6 windows (starts 0..5).
        // start0 ACGT -> A; starts 1..4 contain the N at index 4 -> N; start5 TTGG -> B.
        assert_eq!(track, "ANNNNB");
    }

    #[test]
    fn junction_first_clip_orients_lead_and_trail() {
        // Leading clip: junction base is the clip's LAST base -> reversed to junction-first.
        assert_eq!(
            junction_first_clip(b"ACGTmatched", true, 4, 0),
            b"TGCA".to_vec()
        );
        // Trailing clip: already junction-first.
        assert_eq!(
            junction_first_clip(b"matchedACGT", false, 0, 4),
            b"ACGT".to_vec()
        );
    }

    // Minimal two-gene index for the fragment-TSV helpers: GENEA chr1:[100,200), GENEB chr2:[5000,5100).
    fn mk_index_2genes(has_strand: bool) -> FusionIndex {
        FusionIndex {
            kmer_to_gene: HashMap::new(),
            gene_names: vec!["GENEA".to_string(), "GENEB".to_string()],
            gene_chroms: vec!["chr1".to_string(), "chr2".to_string()],
            gene_strands: vec!['+', '-'],
            gene_tx_start: vec![100, 5000],
            gene_tx_end: vec![200, 5100],
            has_strand,
            unique_kmers: None,
            gene_unique_total: None,
            multi_copy_kmers: None,
        }
    }

    #[test]
    fn gene_contains_respects_chrom_bounds_and_strand() {
        let idx = mk_index_2genes(true);
        assert!(gene_contains(&idx, 0, "chr1", 150)); // inside
        assert!(gene_contains(&idx, 0, "chr1", 100)); // start inclusive
        assert!(!gene_contains(&idx, 0, "chr1", 200)); // end exclusive
        assert!(!gene_contains(&idx, 0, "chr1", 99)); // before start
        assert!(!gene_contains(&idx, 0, "chr2", 150)); // right coords, wrong chrom
        assert!(gene_contains(&idx, 1, "chr2", 5050));
        assert!(!gene_contains(&idx, 9, "chr1", 150)); // out-of-range gene index

        // Legacy index without tx coords never contains:
        let legacy = mk_index_2genes(false);
        assert!(!gene_contains(&legacy, 0, "chr1", 150));
    }

    #[test]
    fn read_gene_name_localizes_or_returns_question_mark() {
        let idx = mk_index_2genes(true);
        let tnames = vec!["chr1".to_string(), "chr2".to_string()];
        let mut rec = bam::Record::new();
        rec.set_tid(0); // chr1
        rec.set_pos(150);
        // read in GENEA's body, pair (GENEA, GENEB) -> GENEA
        assert_eq!(read_gene_name(&rec, 0, 1, &tnames, &idx), "GENEA");
        // a read on chr2 in GENEB's body -> GENEB even when GENEB is the second of the pair
        rec.set_tid(1);
        rec.set_pos(5050);
        assert_eq!(read_gene_name(&rec, 0, 1, &tnames, &idx), "GENEB");
        // off-locus (neither gene) -> "?"
        rec.set_tid(0);
        rec.set_pos(9999);
        assert_eq!(read_gene_name(&rec, 0, 1, &tnames, &idx), "?");
        // unmapped (tid < 0) -> "?"
        rec.set_tid(-1);
        assert_eq!(read_gene_name(&rec, 0, 1, &tnames, &idx), "?");
    }

    #[test]
    fn read_xv_tag_reads_integer_or_defaults_one() {
        let mut rec = bam::Record::new();
        assert_eq!(read_xv_tag(&rec), 1); // absent -> default 1
        rec.push_aux(b"XV", bam::record::Aux::I32(7)).unwrap();
        assert_eq!(read_xv_tag(&rec), 7);
        let mut rec2 = bam::Record::new();
        rec2.push_aux(b"XV", bam::record::Aux::U8(3)).unwrap();
        assert_eq!(read_xv_tag(&rec2), 3);
    }

    /// Build a ReadHit with the given primary/second gene assignments. Positions
    /// and counts default sensibly; tests override what they exercise.
    fn mk_read(
        gene_idx: u32,
        g1: (u32, u32, u32),                 // (count, min, max)
        gene2: Option<(u32, u32, u32, u32)>, // (idx, count, min, max)
    ) -> ReadHit {
        let (g2_idx, g2_count, g2_min, g2_max) = match gene2 {
            Some((i, c, mn, mx)) => (Some(i), c, mn, mx),
            None => (None, 0, 0, 0),
        };
        ReadHit {
            gene_idx,
            gene1_kmer_count: g1.0,
            gene1_kmer_min: g1.1,
            gene1_kmer_max: g1.2,
            gene1_unique_count: 0,
            gene2_idx: g2_idx,
            gene2_kmer_count: g2_count,
            gene2_kmer_min: g2_min,
            gene2_kmer_max: g2_max,
            gene2_unique_count: 0,
            mate: 0,
            family: 1,
            kmer_hits: Vec::new(),
        }
    }

    #[test]
    fn fusion_pair_label_uses_index_order() {
        let names = vec!["A".to_string(), "B".to_string(), "C".to_string()];
        assert_eq!(fusion_pair_label((0, 2), &names), "A::C");
        assert_eq!(fusion_pair_label((1, 2), &names), "B::C");
    }

    // ── unique-anchor filter predicate ──────────────────────────────────────
    /// ReadHit with explicit unique counts on each side (gene1 = primary).
    fn mk_read_uniq(g1: u32, g1_uniq: u32, g2: Option<u32>, g2_uniq: u32) -> ReadHit {
        ReadHit {
            gene_idx: g1,
            gene1_kmer_count: 5,
            gene1_kmer_min: 0,
            gene1_kmer_max: 4,
            gene1_unique_count: g1_uniq,
            gene2_idx: g2,
            gene2_kmer_count: if g2.is_some() { 5 } else { 0 },
            gene2_kmer_min: 0,
            gene2_kmer_max: 0,
            gene2_unique_count: g2_uniq,
            mate: 0,
            family: 1,
            kmer_hits: Vec::new(),
        }
    }

    #[test]
    fn top_pair_from_two_primary_genes() {
        let reads = vec![mk_read(0, (5, 0, 10), None), mk_read(3, (4, 0, 8), None)];
        assert_eq!(fragment_top_pair(&reads), Some((0, 3)));
    }

    #[test]
    fn top_pair_breaks_ties_by_ascending_index() {
        // Three genes, one primary vote each → top two by ascending index.
        let reads = vec![
            mk_read(5, (3, 0, 6), None),
            mk_read(1, (3, 0, 6), None),
            mk_read(3, (3, 0, 6), None),
        ];
        assert_eq!(fragment_top_pair(&reads), Some((1, 3)));
    }

    #[test]
    fn top_pair_uses_supplemental_votes_when_single_primary() {
        // Single primary gene (0); partner chosen from gene2 k-mer evidence.
        let reads = vec![
            mk_read(0, (8, 0, 20), Some((2, 6, 30, 50))),
            mk_read(0, (7, 0, 18), Some((2, 5, 28, 48))),
        ];
        assert_eq!(fragment_top_pair(&reads), Some((0, 2)));
    }

    #[test]
    fn top_pair_none_for_single_gene_no_partner() {
        let reads = vec![mk_read(0, (4, 0, 9), None)];
        assert_eq!(fragment_top_pair(&reads), None);
    }

    #[test]
    fn coherence_disjoint_blocks_are_coherent() {
        // gene0 k-mers in [0,10], gene1 k-mers in [40,50], k=20 → A ends (30) before B (40).
        let rh = mk_read(0, (5, 0, 10), Some((1, 5, 40, 50)));
        assert_eq!(read_coherence(&rh, 0, 1, 20, 3), (true, true));
    }

    #[test]
    fn coherence_interleaved_blocks_not_coherent() {
        // Overlapping position ranges → homology artifact, spanning but not coherent.
        let rh = mk_read(0, (5, 0, 50), Some((1, 5, 10, 60)));
        assert_eq!(read_coherence(&rh, 0, 1, 20, 3), (true, false));
    }

    #[test]
    fn coherence_requires_anchor_on_both_sides() {
        // gene1 has only 2 k-mers but min_anchor is 3 → spanning, not coherent.
        let rh = mk_read(0, (5, 0, 10), Some((1, 2, 40, 50)));
        assert_eq!(read_coherence(&rh, 0, 1, 20, 3), (true, false));
    }

    #[test]
    fn coherence_false_when_pair_absent() {
        // Read only hit gene0 → not spanning for the (0,1) pair.
        let rh = mk_read(0, (5, 0, 10), None);
        assert_eq!(read_coherence(&rh, 0, 1, 20, 3), (false, false));
        // Read's second gene is not the partner.
        let rh2 = mk_read(0, (5, 0, 10), Some((9, 5, 40, 50)));
        assert_eq!(read_coherence(&rh2, 0, 1, 20, 3), (false, false));
    }

    // ── Filter-stage extraction (item 2 of the productionization refactor) ────────────
    //
    // These tests were written for the five pair-level `apply_*_filter` stages, then reachable
    // only through a full BAM run. Those stages were removed with the pair-level filters
    // (docs/FUSION_FILTER.md, History); what remains below is the shared fixture and tests of
    // the helpers that outlived them (unique anchoring, orphan-fragment accounting, the 5'->3'
    // reorientation).

    /// The `fusion_label` map for a single (0, 1) = "GENEA::GENEB" pair, matching `rec("PASS")`'s
    /// default `pair_key`. Mirrors what `detect_fusions` builds once from `records` and passes to
    /// the stages that take it (`orphan_fragments_from` here) instead of each stage recomputing
    /// `fusion_pair_label(r.pair_key, ..)` itself.
    fn mk_fusion_label() -> HashMap<(u32, u32), String> {
        [((0u32, 1u32), "GENEA::GENEB".to_string())]
            .into_iter()
            .collect()
    }

    /// Every candidate fragment is either claimed by some contig or counted as an orphan —
    /// none may silently vanish.
    ///
    /// This is the accounting the `n_unassembled_fragments` diagnostic exists to expose. Under
    /// contig-first evidence a fragment that places on no contig contributes to nothing,
    /// which is correct but invisible: the pair's `supporting_fragments` still counts it while
    /// every contig's statistics are computed without it. A call can then look well
    /// supported at pair level and be starved at junction level. The orphan count is what
    /// makes that difference readable instead of inferred.
    #[test]
    fn unique_anchor_true_on_primary_side() {
        // anchor gene 0 sits on gene1 with a unique k-mer → anchored.
        let rh = mk_read_uniq(0, 2, Some(1), 0);
        assert!(read_unique_anchored(&rh, 0));
    }

    #[test]
    fn unique_anchor_false_when_zero_unique_kmers() {
        // gene 0 is present but only via multi-copy (repeat) k-mers → not anchored.
        let rh = mk_read_uniq(0, 0, Some(1), 0);
        assert!(!read_unique_anchored(&rh, 0));
    }

    #[test]
    fn unique_anchor_checks_the_gene2_side() {
        // anchor gene 1 sits on the gene2 side with a unique k-mer → anchored.
        let rh = mk_read_uniq(0, 0, Some(1), 3);
        assert!(read_unique_anchored(&rh, 1));
        // ...but gene 0 (primary) has no unique k-mers → not anchored on that side.
        assert!(!read_unique_anchored(&rh, 0));
    }

    #[test]
    fn unique_anchor_false_when_anchor_gene_absent() {
        // anchor gene 7 is on neither side of the read.
        let rh = mk_read_uniq(0, 5, Some(1), 5);
        assert!(!read_unique_anchored(&rh, 7));
    }

    #[test]
    fn every_fragment_is_either_claimed_or_counted_as_an_orphan() {
        let label = "GENEA::GENEB".to_string();
        let fusion_label = mk_fusion_label();

        // Three fragments; only "claimed" places on the pair's single contig.
        let qname_to_reads: HashMap<Vec<u8>, Vec<ReadHit>> = [
            (b"claimed".to_vec(), vec![ReadHit::for_kmer_hits(vec![])]),
            (b"orphan_a".to_vec(), vec![ReadHit::for_kmer_hits(vec![])]),
            (b"orphan_b".to_vec(), vec![ReadHit::for_kmer_hits(vec![])]),
        ]
        .into_iter()
        .collect();
        let qname_to_pair: HashMap<Vec<u8>, (u32, u32)> = qname_to_reads
            .keys()
            .map(|q| (q.clone(), (0u32, 1u32)))
            .collect();

        let mut claims = crate::fusion_breakpoints::ClaimMap::new();
        claims.insert(
            label.clone(),
            vec![["claimed".to_string()].into_iter().collect()],
        );

        let orphans = orphan_fragments_from(&claims, &qname_to_pair, &fusion_label);

        let orphan_total = orphans.get(&label).copied().unwrap_or(0);
        assert_eq!(orphan_total, 2, "two fragments placed nowhere");
        // One fragment claimed the contig, so claimed + orphaned accounts for all three.
        assert_eq!(
            1 + orphan_total,
            qname_to_reads.len() as i32,
            "claimed + orphaned must account for every candidate fragment"
        );
    }

    /// A pair with no A->B contig has EVERY fragment orphaned, rather than no entry at all.
    ///
    /// "Nothing assembled" is a real and highly diagnostic state — it is the strongest
    /// version of the signal this counter exists for — so it must read as
    /// `n_unassembled_fragments == supporting_fragments`, not as a missing value.
    #[test]
    fn a_pair_with_no_contig_orphans_all_of_its_fragments() {
        let label = "GENEA::GENEB".to_string();
        let qname_to_reads: HashMap<Vec<u8>, Vec<ReadHit>> = [
            (b"f1".to_vec(), vec![ReadHit::for_kmer_hits(vec![])]),
            (b"f2".to_vec(), vec![ReadHit::for_kmer_hits(vec![])]),
        ]
        .into_iter()
        .collect();
        let qname_to_pair: HashMap<Vec<u8>, (u32, u32)> = qname_to_reads
            .keys()
            .map(|q| (q.clone(), (0u32, 1u32)))
            .collect();

        // No claims entry for this label at all — nothing assembled.
        let claims = crate::fusion_breakpoints::ClaimMap::new();
        let orphans = orphan_fragments_from(&claims, &qname_to_pair, &mk_fusion_label());
        assert_eq!(
            orphans.get(&label).copied().unwrap_or(0),
            2,
            "a pair that assembled no contig has every fragment unassembled"
        );
    }

    // reorient_five_prime_three_prime (item 3: the gene_a/gene_b swap point) --------------

    #[test]
    fn reorient_swaps_gene_and_chrom_when_gene_b_is_5prime() {
        let orient = contig_geometry::Orientations::with_pairs(&[((0, 1), false)]);
        let mut r = rec("PASS");
        r.gene_a = "GENEA".to_string();
        r.gene_b = "GENEB".to_string();
        r.chrom_a = "chr1".to_string();
        r.chrom_b = "chr2".to_string();
        let mut recs = vec![r];
        reorient_five_prime_three_prime(&mut recs, &orient);
        assert_eq!(recs[0].gene_a, "GENEB");
        assert_eq!(recs[0].gene_b, "GENEA");
        // The swap is recorded on the record itself. `write_fusion_junction_calls` needs to map
        // the displayed A side back to a gene INDEX; recovering that by comparing `gene_a`
        // against `index.gene_names[pair_key.0]` is ambiguous when both partners share a name.
        assert!(
            !recs[0].gene_a_is_pair_key_0,
            "a swap must be recorded, not re-derived from gene names"
        );
        assert_eq!(recs[0].chrom_a, "chr2");
        assert_eq!(recs[0].chrom_b, "chr1");
        assert_eq!(recs[0].partner_order, "5to3");
    }

    #[test]
    fn reorient_leaves_gene_a_when_already_5prime() {
        let orient = contig_geometry::Orientations::with_pairs(&[((0, 1), true)]);
        let mut r = rec("PASS");
        r.gene_a = "GENEA".to_string();
        r.gene_b = "GENEB".to_string();
        let mut recs = vec![r];
        reorient_five_prime_three_prime(&mut recs, &orient);
        assert_eq!(recs[0].gene_a, "GENEA");
        assert_eq!(recs[0].gene_b, "GENEB");
        assert_eq!(recs[0].partner_order, "5to3");
    }

    #[test]
    fn reorient_edge_leaves_index_order_when_undetermined() {
        // No orientation for the pair (its junction contigs did not decide it) -> gene-index
        // order, partner_order stays "index" (rec()'s default).
        let orient = contig_geometry::Orientations::default();
        let mut r = rec("PASS");
        r.gene_a = "GENEA".to_string();
        r.gene_b = "GENEB".to_string();
        let mut recs = vec![r];
        reorient_five_prime_three_prime(&mut recs, &orient);
        assert_eq!(recs[0].gene_a, "GENEA");
        assert_eq!(recs[0].gene_b, "GENEB");
        assert_eq!(recs[0].partner_order, "index");
    }

    /// A pair whose PASS junctions name both genes as the 5' partner (a balanced reciprocal's two
    /// derivatives) is `reciprocal`: both orientations observed, genes kept in gene-index order —
    /// no rule (support, length) picks a "main" derivative.
    #[test]
    fn reorient_marks_a_pair_whose_junctions_name_both_partners_reciprocal() {
        let geometry = contig_geometry::Geometry::with_contigs(&[
            (
                ((0, 1), 0),
                contig_geometry::ContigGeometry {
                    five_prime: Some(true),
                    ..Default::default()
                },
            ),
            (
                ((0, 1), 1),
                contig_geometry::ContigGeometry {
                    five_prime: Some(false),
                    ..Default::default()
                },
            ),
        ]);
        let jc = |ci: usize| crate::fusion_junctions::JunctionCall {
            isoform_idx: ci,
            n_isoforms: 2,
            contig_idx: ci,
            contig_len: 100,
            junction: 50,
            n_spanning: 10,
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
        let junctions = HashMap::from([((0u32, 1u32), vec![jc(0), jc(1)])]);
        let mut o = contig_geometry::orient(&junctions, &geometry);
        o.orient_pairs(&HashMap::from([((0u32, 1u32), vec![true, true])]));
        let mut r = rec("PASS");
        r.gene_a = "GENEA".to_string();
        r.gene_b = "GENEB".to_string();
        let mut recs = vec![r];
        reorient_five_prime_three_prime(&mut recs, &o);
        assert_eq!(
            (recs[0].gene_a.as_str(), recs[0].gene_b.as_str()),
            ("GENEA", "GENEB")
        );
        assert!(recs[0].gene_a_is_pair_key_0);
        assert_eq!(recs[0].partner_order, "reciprocal");
    }
}

/// The `nobreakpoint` gate end to end through the caller's own stages: measured evidence,
/// junction calling, the junction verdicts, the junction TSV, the call rows, and the verdict the
/// HTML report computes for the same contig.
///
/// The gate reads one fact of the junction's representative contig, from its own sequence
/// against the reference (`contig_geometry`): one locus or a junction. These cases check that the
/// fact, carried from the geometry, reaches every place the verdict is written as the same
/// verdict, and that the reads' alignment fields play no part.
#[cfg(test)]
mod breakpoint_gate_population_tests {
    use super::*;
    use crate::fusion_assembly::{FusionContig, KmerGene};
    use crate::fusion_index::FusionIndex;
    use crate::fusion_report::ReadMeta;
    use crate::fusions::filters::{contig_verdict, ContigFilterParams, ContigMetrics};

    const K: usize = 23;

    /// Pseudo-random bases (xorshift); distinct seeds give unrelated sequence.
    pub(super) fn bases(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed | 1;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x & 3) as usize]
            })
            .collect()
    }

    /// GENEA chr1:[100,200), GENEB chr2:[5000,5100).
    pub(super) fn index() -> FusionIndex {
        FusionIndex {
            kmer_to_gene: HashMap::new(),
            gene_names: vec!["GENEA".to_string(), "GENEB".to_string()],
            gene_chroms: vec!["chr1".to_string(), "chr2".to_string()],
            gene_strands: vec!['+', '+'],
            gene_tx_start: vec![100, 5000],
            gene_tx_end: vec![200, 5100],
            has_strand: true,
            unique_kmers: None,
            gene_unique_total: None,
            multi_copy_kmers: None,
        }
    }

    /// A contig from labelled segments. K-mers wholly inside one segment carry its label; a
    /// k-mer straddling two segments is `Neither`, as an unindexed junction k-mer is.
    pub(super) fn contig(segs: &[(&[u8], KmerGene)], junction_pos: Option<usize>) -> FusionContig {
        let mut seq = Vec::new();
        let mut lab = Vec::new();
        for (s, g) in segs {
            seq.extend_from_slice(s);
            lab.extend(std::iter::repeat_n(*g, s.len()));
        }
        let kmer_genes = (0..=seq.len() - K)
            .map(|i| {
                let g = lab[i];
                if lab[i..i + K].iter().all(|&x| x == g) {
                    g
                } else {
                    KmerGene::Neither
                }
            })
            .collect();
        FusionContig {
            seq,
            min_coverage: 2,
            kmer_genes,
            junction_pos,
            core_len: None,
            twin_of: None,
            assembly_id: None,
        }
    }

    /// A read the aligner placed end to end on GENEB (`<len>M`, no clip, no SA) — the
    /// paralog-homology class — or, with `clip`, one it split at GENEB's start.
    fn read(name: &str, umi: &str, seq: Vec<u8>, clip: Option<usize>) -> ReadMeta {
        let (pos, cigar) = match clip {
            None => (5010, format!("{}M", seq.len())),
            Some(c) => (5000, format!("{c}S{}M", seq.len() - c)),
        };
        ReadMeta {
            seq,
            name: name.to_string(),
            xv: None,
            rx: Some(umi.to_string()),
            mate: 1,
            chrom: "chr2".to_string(),
            pos,
            mapq: 60,
            flag: 0,
            cigar,
            mate_chrom: "*".to_string(),
            mate_pos: 0,
            tlen: 0,
            nm: None,
            sa: None,
            clip: Default::default(),
            fl: String::new(),
        }
    }

    const UMIS: [&str; 6] = ["AACGT", "CAGTA", "GTACC", "TTCAG", "ACGGT", "CGTTA"];

    struct Outcome {
        /// The junction verdict, as the junction TSV writes it.
        junction_tsv: String,
        /// The call row's `filter` and `filter_reason` — what the parquet and calls TSV carry.
        call_filter: String,
        call_reason: String,
        /// The verdict the HTML report computes for the representative contig.
        report: String,
        n_merged: usize,
        rep: ContigEvidence,
    }

    fn run(
        contigs: Vec<FusionContig>,
        reads: Vec<ReadMeta>,
        marks: HashMap<(u32, u32), Vec<ContigMarkers>>,
        marker_support: bool,
        geometry: &contig_geometry::Geometry,
    ) -> Outcome {
        let pk = (0u32, 1u32);
        let idx = index();
        let assembled = HashMap::from([(pk, contigs)]);
        let report_reads = HashMap::from([(pk, reads)]);
        let contig_ev = contig_evidence_from(
            &assembled,
            &report_reads,
            &std::collections::HashSet::new(),
            K,
            None,
            None,
            0,
            &idx,
            "S1",
            &marks,
            marker_support,
            geometry,
            &mut Default::default(),
            crate::fusion_junctions::DEFAULT_STRADDLE_MAX_INSERT as i64,
        )
        .unwrap();
        let junctions = build_junctions(
            &assembled,
            &report_reads,
            &contig_geometry::Geometry::default(),
            &contig_ev,
            K,
            crate::fusion_junctions::DEFAULT_STRADDLE_MAX_INSERT as i64,
            &HashMap::new(),
            None,
        );
        let calls = &junctions[&pk];
        assert_eq!(calls.len(), 1, "one junction call");
        let params = ContigFilterParams {
            min_fragments: 3,
            require_breakpoint: true,
            ..Default::default()
        };
        let mut records = vec![FusionRecord {
            pair_key: pk,
            sample_id: "S1".to_string(),
            gene_a: "GENEA".to_string(),
            gene_b: "GENEB".to_string(),
            chrom_a: "chr1".to_string(),
            chrom_b: "chr2".to_string(),
            supporting_fragments: 20,
            n_spanning_reads: 5,
            n_coherent_fragments: 0,
            filter: FilterSet::from("PASS"),
            filter_reason: "PASS".to_string(),
            partner_order: "index".to_string(),
            gene_a_is_pair_key_0: true,
            n_unique_anchored: None,
            n_unassembled_fragments: 0,
        }];
        let verdicts = judge_junctions(
            &mut records,
            &junctions,
            &contig_ev,
            &HashMap::new(),
            &params,
        );
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("j.tsv");
        crate::fusion_junctions::write_fusion_junction_calls(
            &path,
            &records,
            &junctions,
            &verdicts,
            &HashMap::new(),
            &HashMap::new(),
            1,
            None,
            &contig_ev,
            &HashMap::new(),
            &contig_geometry::Orientations::default(),
            &contig_geometry::Geometry::default(),
        )
        .unwrap();
        let tsv = std::fs::read_to_string(&path).unwrap();
        let mut lines = tsv.lines();
        let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let row: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let col = |n: &str| row[hdr.iter().position(|h| *h == n).unwrap()].to_string();
        let rows = emit::build_call_rows(
            &records,
            Vec::new(),
            Vec::new(),
            "S1",
            &idx.gene_names,
            &idx.gene_chroms,
            &HashMap::new(),
        );
        let rep = contig_ev[&pk][calls[0].contig_idx];
        // Exactly the report's construction (fusion_report.rs, the contig-points loop).
        let report =
            contig_verdict(&ContigMetrics::for_contig(&rep, true, None), &params).to_string();
        Outcome {
            junction_tsv: col("junction_filter"),
            call_filter: rows[0].filter.clone(),
            call_reason: rows[0].filter_reason.clone(),
            report,
            n_merged: calls[0].n_contigs_merged,
            rep,
        }
    }

    fn assert_rejected(o: &Outcome) {
        assert_eq!(o.junction_tsv, "nobreakpoint", "junction TSV");
        assert_ne!(o.call_filter, "PASS", "call row filter");
        assert_eq!(o.call_reason, "nobreakpoint", "call row filter_reason");
        assert_eq!(o.report, o.junction_tsv, "the report and the caller agree");
    }

    fn gene_a() -> Vec<u8> {
        bases(1001, 200)
    }
    fn gene_b() -> Vec<u8> {
        bases(2003, 400)
    }

    /// Four molecules the contig owns, each A-then-B in k-mer space, starting at distinct
    /// offsets with distinct UMIs so they are four independent molecules.
    fn own_reads(a: &[u8], b: &[u8], a_end: usize, b_len: usize, clip: bool) -> Vec<ReadMeta> {
        (0..4)
            .map(|i| {
                let a_len = 60 + 5 * i;
                let seq = [&a[a_end - a_len..a_end], &b[..b_len]].concat();
                read(&format!("m{i}"), UMIS[i], seq, clip.then_some(a_len))
            })
            .collect()
    }

    /// One junction contig and its four molecules; `geom` is what its sequence says.
    fn one_contig_case(geom: contig_geometry::ContigGeometry) -> Outcome {
        one_contig_case_in(&contig_geometry::Geometry::with_contigs(&[(
            ((0, 1), 0),
            geom,
        )]))
    }

    /// The contig read against `g`: [`contig_geometry::Geometry::default`] is a run whose walls
    /// were never read (no `--reference`).
    fn one_contig_case_in(g: &contig_geometry::Geometry) -> Outcome {
        let (a, b) = (gene_a(), gene_b());
        let x = contig(
            &[(&a[..100], KmerGene::A), (&b[..50], KmerGene::B)],
            Some(100),
        );
        let reads = own_reads(&a, &b, 100, 50, false);
        run(vec![x], reads, HashMap::new(), false, g)
    }

    fn one_locus() -> contig_geometry::ContigGeometry {
        contig_geometry::ContigGeometry {
            one_locus: Some(true),
            ..Default::default()
        }
    }

    /// (1) One gene's reference spells the contig across the junction: rejected in the junction
    /// TSV, the call row and the report alike.
    #[test]
    fn a_one_locus_contig_is_nobreakpoint_everywhere() {
        let o = one_contig_case(one_locus());
        assert_eq!(o.rep.one_locus, Some(true));
        assert_rejected(&o);
    }

    /// (2) Both references stop at the junction (two walls): a junction, PASS everywhere.
    /// (3) Not decidable because nothing was read (no `--reference`): the gate holds open.
    /// (3) used to be a contig read with no wall and `one_locus` NA, which passed too; since the
    /// missing-wall guard that is (5).
    #[test]
    fn a_junction_and_an_undecidable_contig_pass() {
        let walled = contig_geometry::Geometry::with_contigs(&[(
            ((0, 1), 0),
            contig_geometry::ContigGeometry {
                wall_a: Some(1100),
                wall_b: Some(5001),
                one_locus: Some(false),
                ..Default::default()
            },
        )]);
        for (what, g) in [
            ("two walls", walled),
            ("nothing read", contig_geometry::Geometry::default()),
        ] {
            let o = one_contig_case_in(&g);
            assert_eq!(o.junction_tsv, "PASS", "{what}");
            assert_eq!(o.call_filter, "PASS", "{what}");
            assert_eq!(o.report, "PASS", "{what}");
        }
    }

    /// (5) The missing-wall guard: a contig read against the reference with a wall NA is
    /// `wall_na` in the junction TSV, the call row and the report alike, whether `one_locus`
    /// reads a junction or nothing.
    #[test]
    fn a_contig_read_with_a_wall_na_is_wall_na_everywhere() {
        for geom in [
            contig_geometry::ContigGeometry {
                wall_a: Some(1100),
                one_locus: Some(false),
                ..Default::default()
            },
            contig_geometry::ContigGeometry::default(),
        ] {
            let o = one_contig_case(geom);
            assert_eq!(o.junction_tsv, "wall_na", "{geom:?}");
            assert_ne!(o.call_filter, "PASS", "{geom:?}");
            assert_eq!(o.call_reason, "wall_na", "{geom:?}");
            assert_eq!(o.report, "wall_na", "{geom:?}");
        }
    }

    /// (4) The reads' alignment plays no part: the same molecules read as split at the junction
    /// (a soft clip on every read) are still rejected when the contig is one locus.
    #[test]
    fn split_reads_do_not_hold_a_one_locus_contig_open() {
        let (a, b) = (gene_a(), gene_b());
        let x = contig(
            &[(&a[..100], KmerGene::A), (&b[..50], KmerGene::B)],
            Some(100),
        );
        let reads = own_reads(&a, &b, 100, 50, true);
        let g = contig_geometry::Geometry::with_contigs(&[(((0, 1), 0), one_locus())]);
        assert_rejected(&run(vec![x], reads, HashMap::new(), false, &g));
    }

    /// (5) A merged junction is judged on its representative (the longer contig): two contigs
    /// with the same walls merge, and the representative's one-locus fact decides.
    #[test]
    fn a_merged_junction_is_judged_on_its_representative() {
        let (a, b) = (gene_a(), gene_b());
        let x = contig(
            &[(&a[..120], KmerGene::A), (&b[..100], KmerGene::B)],
            Some(120),
        );
        let x2 = contig(
            &[(&a[20..120], KmerGene::A), (&b[..40], KmerGene::B)],
            Some(100),
        );
        let reads = own_reads(&a, &b, 120, 60, false);
        let walls = |one_locus| contig_geometry::ContigGeometry {
            wall_a: Some(120),
            wall_b: Some(5001),
            one_locus,
            ..Default::default()
        };
        let g = contig_geometry::Geometry::with_contigs(&[
            (((0, 1), 0), walls(Some(true))),
            (((0, 1), 1), walls(Some(false))),
        ]);
        let o = run(vec![x, x2], reads, HashMap::new(), false, &g);
        assert_eq!(o.n_merged, 2, "the same walls are one junction");
        assert_rejected(&o);
    }
}

/// One definition of "the read" for every measurement of a contig: the read-through-clipped
/// insert.
///
/// A short fragment is read past its end into adapter on both mates. Where a contig extends
/// beyond the insert end, those adapter bases land on real contig columns and read as a run of
/// mismatches; where a contig ends at the insert end they overhang and cost nothing. So the
/// WHOLE read prefers a contig for a reason that is not sample DNA, and the clipped insert can
/// prefer another. The marker labels and the mismatch rate compete for the clipped reads; the
/// support counts must compete for the same reads, or a molecule is counted as support on a
/// contig its labels never examined it against.
#[cfg(test)]
mod readthrough_support_tests {
    use super::breakpoint_gate_population_tests::{bases, contig, index};
    use super::*;
    use crate::fusion_assembly::KmerGene;
    use crate::fusion_report::ReadMeta;

    const K: usize = 23;
    /// Fragment length; both reads are longer, so both run into adapter.
    const INSERT: usize = 80;
    const READ_LEN: usize = 110;

    fn mate(name: &str, mate: u8, seq: Vec<u8>) -> ReadMeta {
        ReadMeta {
            seq,
            name: name.to_string(),
            xv: None,
            rx: None,
            mate,
            chrom: "chr1".to_string(),
            pos: 0,
            mapq: 60,
            flag: 0,
            cigar: format!("{READ_LEN}M"),
            mate_chrom: "*".to_string(),
            mate_pos: 0,
            tlen: 0,
            nm: None,
            sa: None,
            clip: Default::default(),
            fl: String::new(),
        }
    }

    /// Synthetic layout. `g` is the molecule's locus, GENEA then GENEB, junction at 100; the
    /// insert is `g[60..140]`, across the junction.
    ///
    /// * contig 0 (`long`) = `g[61..200]`: misses the insert's first base and runs 60 bases past
    ///   its end.
    /// * contig 1 (`short`) = `g[60..140]` with one substitution at the insert's last base:
    ///   ends exactly where the insert ends.
    ///
    /// Each contig loses exactly one of the insert's k-mers (the first, the last), so anchor
    /// votes tie and the mismatch rate decides. The clipped insert fits `long` cleanly and
    /// `short` at 1/80. The whole mate-1 read adds a 30-base adapter tail that lands on
    /// `long`'s extension (~22 mismatches) but overhangs `short`, so unclipped it goes to
    /// `short`.
    fn case() -> (
        HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
        HashMap<(u32, u32), Vec<ReadMeta>>,
    ) {
        let g = [bases(1001, 100), bases(2003, 100)].concat();
        let insert = &g[60..60 + INSERT];
        let mut short_b = g[100..140].to_vec();
        let last = short_b.len() - 1;
        short_b[last] = if short_b[last] == b'A' { b'C' } else { b'A' };
        let long = contig(
            &[(&g[61..100], KmerGene::A), (&g[100..200], KmerGene::B)],
            Some(39),
        );
        let short = contig(
            &[(&g[60..100], KmerGene::A), (&short_b, KmerGene::B)],
            Some(40),
        );
        // As sequenced: each mate reads the insert from its own end, then adapter.
        let adapter_1 = bases(7001, READ_LEN - INSERT);
        let adapter_2 = bases(7013, READ_LEN - INSERT);
        let r1 = [insert, &adapter_1].concat();
        let r2 = [&crate::fusions::reads::revcomp(insert)[..], &adapter_2].concat();
        let pk = (0u32, 1u32);
        let mut report_reads =
            HashMap::from([(pk, vec![mate("frag", 1, r1), mate("frag", 2, r2)])]);
        // The production inference, from the mates' own overlap.
        apply_insert_clips(&mut HashMap::new(), &mut report_reads);
        (HashMap::from([(pk, vec![long, short])]), report_reads)
    }

    #[test]
    fn the_layout_is_the_one_described() {
        let (assembled, report_reads) = case();
        let rd = &report_reads[&(0, 1)];
        for r in rd {
            assert_eq!(r.clip.insert, INSERT, "mate {} clip inferred", r.mate);
            assert_eq!(r.clip.apply(&r.seq).len(), INSERT);
        }
        let cseqs: Vec<&[u8]> = assembled[&(0, 1)]
            .iter()
            .map(|c| c.seq.as_slice())
            .collect();
        let whole: Vec<&[u8]> = rd.iter().map(|r| r.seq.as_slice()).collect();
        let clipped: Vec<&[u8]> = rd.iter().map(|r| r.clip.apply(&r.seq)).collect();
        // Whole reads: mate 1's adapter tips it onto `short`; mate 2's adapter overhangs both.
        assert_eq!(
            crate::fusion_report::assign_reads_to_contigs(&cseqs, &whole, K),
            vec![vec![1], vec![0]]
        );
        // Clipped: both mates fit `long` best and only `long`.
        assert_eq!(
            crate::fusion_report::assign_reads_to_contigs(&cseqs, &clipped, K),
            vec![vec![0, 1], vec![]]
        );
    }

    /// The support counts and the marker labels place the molecule on the same contig.
    #[test]
    fn support_goes_where_the_labels_go() {
        let (assembled, report_reads) = case();
        // Any filter yields labels; the labels' OWNERSHIP is what is compared here.
        let rk = crate::reference_kmers::Builder::new(K as u8, 1024, 10).finish(0);
        let marks = label_all(&assembled, &report_reads, K, Some(&rk));
        let ev = contig_evidence_from(
            &assembled,
            &report_reads,
            &std::collections::HashSet::new(),
            K,
            None,
            None,
            0,
            &index(),
            "S1",
            &marks,
            true,
            &contig_geometry::Geometry::default(),
            &mut Default::default(),
            crate::fusion_junctions::DEFAULT_STRADDLE_MAX_INSERT as i64,
        )
        .unwrap();
        let pk = (0u32, 1u32);
        for ci in 0..2 {
            let labelled = marks[&pk][ci].labels.contains_key("frag");
            let counted = ev[&pk][ci].n_span == Some(1);
            assert_eq!(
                counted, labelled,
                "contig {ci}: counted as support {counted}, labelled {labelled}"
            );
        }
        assert_eq!(ev[&pk][0].n_span, Some(1), "the clipped insert's contig");
        assert_eq!(ev[&pk][1].n_span, Some(0), "never the adapter's");
    }
}

/// The per-junction orientation rule (audit batch 3: F-051, F-053, F-054): every per-junction
/// output names its genes in THAT junction's own 5'->3' order, never the call's; contig offsets and
/// sequences stay in the stored contig's frame, and `contig_strand` says how the two relate.
#[cfg(test)]
mod orientation_rule_tests {
    use super::emit::{JunctionSite, NamedSite};
    use super::*;
    use crate::fusion_junctions::{JunctionCall, Walls};

    const PK: (u32, u32) = (0, 1);

    fn names() -> (Vec<String>, Vec<String>) {
        (
            vec!["G0".into(), "G1".into()],
            vec!["chr0".into(), "chr1".into()],
        )
    }

    /// A PASS record of `PK` in `partner_order`, gene A = `pair_key.1` when `flipped` (what the
    /// pair's 5'->3' reorientation does when gene B is 5').
    fn record(partner_order: &str, flipped: bool) -> FusionRecord {
        let (g, c) = names();
        let (a, b) = if flipped { (1, 0) } else { (0, 1) };
        FusionRecord {
            pair_key: PK,
            sample_id: "S1".into(),
            gene_a: g[a].clone(),
            gene_b: g[b].clone(),
            chrom_a: c[a].clone(),
            chrom_b: c[b].clone(),
            supporting_fragments: 40,
            n_spanning_reads: 40,
            n_coherent_fragments: 40,
            filter: FilterSet::from("PASS"),
            filter_reason: "PASS".into(),
            partner_order: partner_order.into(),
            gene_a_is_pair_key_0: !flipped,
            n_unique_anchored: None,
            n_unassembled_fragments: 0,
        }
    }

    /// Junction `i` of `PK`: walls at 1000+i (gene A, `pair_key.0`) and 5000+i (gene B), each
    /// contig read forward, the A->B transition at offset 50+i.
    fn junction(i: usize) -> JunctionCall {
        JunctionCall {
            isoform_idx: i,
            n_isoforms: 2,
            contig_idx: i,
            contig_len: 200,
            junction: 50 + i,
            n_spanning: 20,
            n_straddling: 0,
            spanning: Default::default(),
            n_contigs_merged: 1,
            complete_members: Vec::new(),
            n_independent: 0,
            panel_unique_arm: None,
            bp_a: Some(1000 + i as i64),
            bp_b: Some(5000 + i as i64),
            fwd_a: Some(true),
            fwd_b: Some(true),
            interval: Some((49 + i, 50 + i)),
            overlap: Some(0),
            carried_elsewhere: Vec::new(),
            readings_ci: None,
        }
    }

    /// The shortarm reference-window rescue is measured on every contig a junction's verdict or
    /// its `member_would_pass` disclosure judges (docs audit, Mark: A): the representative and
    /// each complete member. It was measured on the representative only, so a member that clears
    /// `shortarm` only through the rescue was judged without it and never disclosed.
    #[test]
    fn the_shortarm_rescue_reaches_every_complete_member() {
        let mut j = junction(0);
        j.contig_idx = 2;
        j.complete_members = vec![4, 7];
        assert_eq!(
            j.shortarm_rescue_contigs().collect::<Vec<_>>(),
            vec![2, 4, 7]
        );
        assert_eq!(
            junction(1).shortarm_rescue_contigs().collect::<Vec<_>>(),
            vec![1]
        );
    }

    /// The junction TSV's rows, as (column -> value) maps.
    fn junction_rows(
        records: &[FusionRecord],
        n_junctions: usize,
        orientations: &Orientations,
    ) -> Vec<HashMap<String, String>> {
        let junctions = HashMap::from([(PK, (0..n_junctions).map(junction).collect::<Vec<_>>())]);
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("j.tsv");
        crate::fusion_junctions::write_fusion_junction_calls(
            &path,
            records,
            &junctions,
            &HashMap::new(),
            &HashMap::new(),
            &HashMap::new(),
            1,
            None,
            &HashMap::new(),
            &HashMap::new(),
            orientations,
            &contig_geometry::Geometry::default(),
        )
        .unwrap();
        let tsv = std::fs::read_to_string(&path).unwrap();
        let mut lines = tsv.lines();
        let hdr: Vec<String> = lines
            .next()
            .unwrap()
            .split('\t')
            .map(str::to_string)
            .collect();
        lines
            .map(|l| {
                hdr.iter()
                    .cloned()
                    .zip(l.split('\t').map(str::to_string))
                    .collect()
            })
            .collect()
    }

    fn genes(row: &HashMap<String, String>) -> [&str; 6] {
        [
            "gene_a",
            "gene_b",
            "chrom_a",
            "breakpoint_a",
            "chrom_b",
            "breakpoint_b",
        ]
        .map(|k| row[k].as_str())
    }

    /// (a) A reciprocal call (its PASS junctions name both genes as 5', so the call stays in
    /// gene-index order) writes each junction row in that junction's OWN order: the derivative
    /// whose contig reads gene B first is labelled B::A with B's wall first, not the call's A::B.
    /// Each row's contig-frame columns index its contig as written, 5'->3' in that row's order.
    #[test]
    fn a_reciprocal_calls_junction_rows_each_read_in_their_own_order() {
        let o = Orientations::with_junctions(&[((PK, 0), false), ((PK, 1), true)]);
        let rows = junction_rows(&[record("reciprocal", false)], 2, &o);
        assert_eq!(rows.len(), 2);
        assert_eq!(
            genes(&rows[0]),
            ["G1", "G0", "chr1", "5000", "chr0", "1000"],
            "junction 0 names gene B as 5': it reads B::A"
        );
        assert_eq!(
            rows[0]["contig_strand"], "+",
            "the written contig reads its 5' gene in sense"
        );
        assert_eq!(
            genes(&rows[1]),
            ["G0", "G1", "chr0", "1001", "chr1", "5001"],
            "junction 1 names gene A as 5': it reads A::B"
        );
        assert_eq!(rows[1]["contig_strand"], "+");
        // Offsets index the contig AS WRITTEN, 5'->3' in the row's own order (audit 7 C7-062):
        // junction 0's contig (200 bases, stored A->B with both genes antisense) is written
        // reverse-complemented, so its junction boundary 50 is 150 and its interval 49-50 is
        // 149-150; junction 1's contig is already 5'->3' and unchanged. Before, both rows indexed
        // the stored contig and `contig_strand` `-` warned that row 0 counted from the other end.
        assert_eq!(
            (
                rows[0]["junction_offset"].as_str(),
                rows[0]["junction_interval"].as_str()
            ),
            ("150", "149-150")
        );
        assert_eq!(
            (
                rows[0]["orientation"].as_str(),
                rows[0]["five_prime_gene"].as_str()
            ),
            ("5to3", "G1")
        );
        assert_eq!(
            (
                rows[1]["junction_offset"].as_str(),
                rows[1]["junction_interval"].as_str()
            ),
            ("51", "50-51")
        );

        // A junction that names no 5' partner reads in the contig's own (pair-key) order, even
        // on a call the rollup put gene B first on.
        let rows = junction_rows(
            &[record("5to3", true)],
            2,
            &Orientations::with_junctions(&[((PK, 0), false)]),
        );
        assert_eq!(genes(&rows[0])[..2], ["G1", "G0"]);
        assert_eq!(rows[0]["contig_strand"], "+");
        assert_eq!(
            genes(&rows[1]),
            ["G0", "G1", "chr0", "1001", "chr1", "5001"],
            "no 5' partner: the contig's own order, not the call's"
        );
        assert_eq!(rows[1]["contig_strand"], ".");
        // No 5' partner: the contig as stored, said so.
        assert_eq!(
            (
                rows[1]["junction_offset"].as_str(),
                rows[1]["orientation"].as_str(),
                rows[1]["five_prime_gene"].as_str()
            ),
            ("51", "index", "NA")
        );
    }

    fn named_call(id: &str, five: u32, site: NamedSite) -> NamedCallRow {
        NamedCallRow {
            id: id.into(),
            pair_key: PK,
            partner_label: None,
            five_three: Some((five, 1 - five)),
            orientation_reason: "5to3",
            n_fragments: 9,
            n_molecules: 9,
            margin: 3,
            thin_margin: false,
            tail_len: 100,
            site: Some(site),
        }
    }

    /// A named call on gene A at junction `i`'s walls (`wall_shift` bases off them).
    fn at_junction(i: usize, wall_shift: i64) -> NamedSite {
        NamedSite {
            gene: PK.0,
            wall: 1000 + i as i64 + wall_shift,
            gene_below: true,
            partner_pos: 5000 + i as i64,
            partner_up: true,
            microhomology: 0,
        }
    }

    fn pass_sites(o: &Orientations, n: usize) -> HashMap<(u32, u32), Vec<JunctionSite>> {
        let sites = (0..n)
            .map(|ji| {
                let j = junction(ji);
                JunctionSite {
                    ji,
                    walls: Walls {
                        a: j.bp_a,
                        fwd_a: j.fwd_a,
                        b: j.bp_b,
                        fwd_b: j.fwd_b,
                    },
                    five: o.junction(PK, ji),
                }
            })
            .collect();
        HashMap::from([(PK, sites)])
    }

    /// (b) The call-row-only re-orderings never reach the junction rows. `named_5to3`: a PASS
    /// junction with no 5' partner, a named call AT it naming gene B 5' — the call row takes
    /// B::A, the junction row stays in its contig's own order. Named `reciprocal`: the pair path
    /// reads B::A at junction 0 and a named call at ANOTHER junction reads A::B — the call row goes
    /// back to gene-index order A / B, junction 0's row stays B::A. In both, the junction TSV is
    /// the same bytes the run writes without any named call (it is never given the call rows).
    #[test]
    fn a_call_row_reordering_does_not_leak_into_the_junction_rows() {
        let (g, c) = names();
        // named_5to3.
        let rec = record("index", false);
        let o = Orientations::default();
        let rows = build_call_rows(
            std::slice::from_ref(&rec),
            Vec::new(),
            vec![named_call("NB1", 1, at_junction(0, 0))],
            "S1",
            &g,
            &c,
            &pass_sites(&o, 1),
        );
        assert_eq!(rows[0].partner_order, "named_5to3");
        assert_eq!(
            (rows[0].gene_a.as_str(), rows[0].gene_b.as_str()),
            ("G1", "G0")
        );
        assert_eq!(rows[0].named_junction, Some(0));
        let j = junction_rows(std::slice::from_ref(&rec), 1, &o);
        assert_eq!(
            genes(&j[0])[..2],
            ["G0", "G1"],
            "the junction's own (contig) order"
        );
        assert_eq!(j[0]["contig_strand"], ".");

        // Named reciprocal: pair path B::A at junction 0; the named call is 40 bp away on gene A,
        // a different junction, reading A::B.
        let rec = record("5to3", true);
        let o = Orientations::with_junctions(&[((PK, 0), false)]);
        let rows = build_call_rows(
            std::slice::from_ref(&rec),
            Vec::new(),
            vec![named_call("NB1", 0, at_junction(0, 40))],
            "S1",
            &g,
            &c,
            &pass_sites(&o, 1),
        );
        assert_eq!(rows[0].partner_order, "reciprocal");
        assert_eq!(
            (rows[0].gene_a.as_str(), rows[0].gene_b.as_str()),
            ("G0", "G1")
        );
        assert_eq!(rows[0].named_junction, None, "a different junction");
        let j = junction_rows(std::slice::from_ref(&rec), 1, &o);
        assert_eq!(
            genes(&j[0]),
            ["G1", "G0", "chr1", "5000", "chr0", "1000"],
            "junction 0 keeps its own B::A"
        );
        // Written 5'->3' in that order (audit 7 C7-062; it read `-`, the contig as stored).
        assert_eq!(j[0]["contig_strand"], "+");
    }

    fn revcomp_str(s: &str) -> String {
        String::from_utf8(revcomp(s.as_bytes())).unwrap()
    }

    /// (c) `homology_seq` is in the row's 5'->3' sense: it is spelled on the contig as written
    /// (audit 7 C7-062), which reads the row's first gene first in sense. It is, at both ends,
    /// the VCF's `HOMSEQ` (forward strand at each record) read in that end's gene's sense.
    /// Checked on a contig stored in sense and one stored as the reverse complement of the fusion
    /// (both genes antisense on the contig, so written reverse-complemented). Before, it was on
    /// the stored contig's strand and `contig_strand` `-` told a reader to reverse-complement it.
    #[test]
    fn homology_seq_is_in_the_rows_sense_as_the_vcf_homseq() {
        use super::anatomy::{Anatomy, Segment};
        // Gene A's segment [0, 62), gene B's [60, 120): 2 shared bases at 60..62.
        let seg = |q: (usize, usize), forward: bool, strand: char, gene: &str, idx: u32| Segment {
            q_start: q.0,
            q_end: q.1,
            chrom: format!("chr{idx}"),
            r_start: 10_000,
            r_end: 10_000 + (q.1 - q.0) as i64,
            forward,
            gene: gene.into(),
            gene_idx: idx,
            dist_to_tx: 0,
            strand,
            host: None,
            indels: Vec::new(),
            copies: 1,
        };
        // The shared bases are "CT": not their own reverse complement, so a strand slip shows.
        let mut contig = vec![b'A'; 120];
        contig[60..62].copy_from_slice(b"CT");
        // (gene A forward?, gene A strand, gene B forward?, gene B strand)
        for (fa, sa, fb, sb) in [(true, '+', false, '-'), (true, '-', false, '+')] {
            let a = Anatomy {
                segments: vec![
                    seg((0, 62), fa, sa, "G0", 0),
                    seg((60, 120), fb, sb, "G1", 1),
                ],
                unplaced: vec![],
                complexity: vec![],
                linking: None,
                linking_reach: None,
                walled: vec![],
                join_ci: Vec::new(),
                k: 23,
            };
            // The module rule: both in sense, A is 5'; both antisense, B is.
            let sense = |f: bool, s: char| f == (s == '+');
            let five = match (sense(fa, sa), sense(fb, sb)) {
                (true, true) => true,
                (false, false) => false,
                _ => unreachable!(),
            };
            let o = Orientations::with_junctions(&[((PK, 0), five)]);
            let fr = o.frame(PK, 0);
            let (_, stored) = crate::fusion_junctions::fmt_homology(
                Some(&a),
                Some(&contig),
                None,
                &frame::ContigFrame::stored(contig.len()),
            );
            assert_eq!(stored, "CT", "the stored contig's own strand");
            // What the junction TSV writes: the row's written frame.
            let (_, row_sense) = crate::fusion_junctions::fmt_homology(
                Some(&a),
                Some(&contig),
                None,
                &fr.contig_frame(contig.len()),
            );
            assert_eq!(fr.contig_strand(), "+");
            let b = vcf::junction_boundaries(&a, Some(&contig), None);
            assert_eq!(b.len(), 1);
            for (i, strand) in [(0, sa), (1, sb)] {
                let homseq = b[0].info[i]
                    .iter()
                    .find(|(k, _)| *k == "HOMSEQ")
                    .map(|(_, v)| v.clone())
                    .unwrap();
                let gene_sense = if strand == '+' {
                    homseq
                } else {
                    revcomp_str(&homseq)
                };
                assert_eq!(
                    gene_sense,
                    row_sense,
                    "end {i}, contig_strand {}",
                    fr.contig_strand()
                );
            }
        }
    }
}
