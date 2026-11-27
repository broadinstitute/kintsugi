//! The scanning passes: pass-1 gene assignment over every record (serial or sharded
//! parallel), the pass-2/3 breakpoint/evidence collection over candidate pairs, and the
//! progress reporting they share. Everything here READS the BAM; nothing here decides
//! what a fusion is — candidates and verdicts live upstream and downstream of this seam.

use std::collections::HashMap;

use anyhow::{Context, Result};
use rust_htslib::bam;
use rust_htslib::bam::Read;
use tracing::info;

use crate::cli::FusionsArgs;
use crate::fusion_breakpoints::{
    accumulate_breakpoint_record, compute_breakpoint_stats, seed_breakpoint_accumulators,
    BreakpointAccumulator, BreakpointStats,
};
use crate::fusion_index::{decode_kmer, FusionIndex};

use super::reads::{
    aux_int, qname_umi, read_gene_name, read_sa_tag, read_xv_tag, resolve_pool_pair, rx_umi,
    soft_clip_lengths, strip_evidence_tags, write_pool_record,
};
use super::{apply_insert_clips, assign_gene, fusion_layout_track, AsmRead, ReadHit, VAF_MIN_CLIP};

// ─── Progress reporting ───────────────────────────────────────────────────────

/// Format a number of seconds as a compact human-readable duration (e.g. "1h05m",
/// "7m12s", "43s"). Returns "?" for non-finite or negative inputs.
fn format_duration(secs: f64) -> String {
    if !secs.is_finite() || secs < 0.0 {
        return "?".to_string();
    }
    let total = secs as u64;
    let h = total / 3600;
    let m = (total % 3600) / 60;
    let s = total % 60;
    if h > 0 {
        format!("{h}h{m:02}m")
    } else if m > 0 {
        format!("{m}m{s:02}s")
    } else {
        format!("{s}s")
    }
}

/// Emit a BAM scan progress line. `frac` is the estimated fraction of the file
/// scanned (0.0–1.0): for BAM it comes from the compressed byte offset, for CRAM
/// from the mapped genomic coordinate. When `frac` is `None` we report only
/// throughput.
fn log_scan_progress(
    reads_processed: u64,
    reads_assigned: u64,
    frac: Option<f64>,
    elapsed: std::time::Duration,
) {
    let secs = elapsed.as_secs_f64();
    let reads_per_sec = if secs > 0.0 {
        (reads_processed as f64 / secs) as u64
    } else {
        0
    };

    if let Some(frac) = frac {
        let frac = frac.clamp(0.0, 1.0);
        let eta_secs = if frac > 0.0 {
            secs * (1.0 - frac) / frac
        } else {
            f64::INFINITY
        };
        info!(
            reads_processed,
            reads_assigned,
            percent = format!("{:.1}", frac * 100.0),
            eta = %format_duration(eta_secs),
            reads_per_sec,
            "BAM scan progress"
        );
    } else {
        info!(
            reads_processed,
            reads_assigned, reads_per_sec, "BAM scan progress"
        );
    }
}

/// Shared ETA/throughput arithmetic for the two second-pass BAM scanners
/// (`collect_supporting_reads`'s "second BAM pass progress" and `run_breakpoint_pass`'s
/// "detail pass progress"), which know their pass's total record count up front (unlike PASS
/// 1's `log_scan_progress`, which doesn't always and has its own — deliberately separate —
/// copy of this arithmetic). Returns `(percent_string, eta_secs, per_sec)`; callers still build
/// their own `info!` line (each logs different extra fields alongside), so only the numeric
/// computation — previously copy-pasted at each site — is shared here.
fn scan_progress_rate(
    scanned: u64,
    total: u64,
    elapsed: std::time::Duration,
) -> (String, f64, u64) {
    let secs = elapsed.as_secs_f64();
    let frac = if total > 0 {
        (scanned as f64 / total as f64).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let eta_secs = if frac > 0.0 {
        secs * (1.0 - frac) / frac
    } else {
        f64::INFINITY
    };
    let per_sec = if secs > 0.0 {
        (scanned as f64 / secs) as u64
    } else {
        0
    };
    (format!("{:.1}", frac * 100.0), eta_secs, per_sec)
}

/// How long an analysis stage may run without saying anything.
const STAGE_PROGRESS_INTERVAL: std::time::Duration = std::time::Duration::from_secs(15);

/// Progress for the in-memory stages that run BETWEEN the BAM passes.
///
/// Fragment aggregation, assembly, read-vs-contig agreement, junction calling and contig
/// evidence sit between "BAM scan complete" and the breakpoint pass, and none of them said
/// anything: on a large sample that is a long silence in which a run that is working looks
/// exactly like one that has wedged. The BAM passes have had ETA logging all along
/// (`log_scan_progress`, `scan_progress_rate`); this is the same courtesy for the stages that
/// are not I/O.
///
/// The cadence is TIME-based rather than count-based because the work per pair spans orders of
/// magnitude — a pair with four reads assembles instantly, one with forty thousand does not, so
/// "every N pairs" stays quiet for minutes on precisely the pairs worth reporting. A tick is a
/// clock read and a comparison, and is called per pair (or per fragment), never per read.
pub(super) struct StageProgress {
    stage: &'static str,
    total: usize,
    done: usize,
    start: std::time::Instant,
    last: std::time::Instant,
}

impl StageProgress {
    pub(super) fn new(stage: &'static str, total: usize) -> Self {
        let now = std::time::Instant::now();
        StageProgress {
            stage,
            total,
            done: 0,
            start: now,
            last: now,
        }
    }

    /// Count one unit of work, and log if the interval has elapsed since the last line.
    pub(super) fn tick(&mut self) {
        self.done += 1;
        let now = std::time::Instant::now();
        if now.duration_since(self.last) < STAGE_PROGRESS_INTERVAL {
            return;
        }
        self.last = now;
        let (percent, eta_secs, _) =
            scan_progress_rate(self.done as u64, self.total as u64, self.start.elapsed());
        info!(
            stage = self.stage,
            done = self.done,
            total = self.total,
            percent,
            eta = %format_duration(eta_secs),
            "stage progress"
        );
    }

    /// Log what the stage cost. Emitted even for stages that finish instantly: the point is a
    /// timeline of where a slow run spent its time, and a stage that reports nothing is
    /// indistinguishable from one that never ran.
    pub(super) fn finish(self) {
        info!(
            stage = self.stage,
            total = self.total,
            elapsed = %format_duration(self.start.elapsed().as_secs_f64()),
            "stage complete"
        );
    }
}

// ─── PASS 1: BAM scan (serial + region-parallel drivers) ───────────────────────

/// PASS-1 local accumulator: the per-record state that, in the single-threaded path,
/// lives as locals in `detect_fusions`. Under region-parallel scanning each rayon task
/// owns one and they are merged afterward. Merging is order-independent (see `merge`):
/// the only requirement is that all reads of a fragment (same qname) end up in the same
/// `Vec<ReadHit>` before `fragment_top_pair` runs, which per-qname concatenation
/// guarantees regardless of how reads were sharded across regions.
/// A temp-BAM shard written by one scan task.
///
/// Pass 1 streams every gene-hit record straight out to disk rather than holding
/// sequences in memory. `ReadHit` deliberately carries no sequence — its own comment
/// cites "gigabytes of per-read detail on deep BAMs" — and production already peaks at
/// 33-38 GB against a 48 GB allocation (measured at the time; the memory-scaling notes are
/// not in this repository), so an in-memory
/// evidence store has no headroom. Spilling keeps peak RSS where it is today while
/// still removing the extra passes over the SOURCE bam.
///
/// One shard per task because the parallel driver scans regions concurrently; a single
/// shared writer would serialise them. Shards are concatenated logically by the readers.
pub(super) struct EvidenceSpill {
    /// Opened on this task's first gene-hit record: most regions of an hg38 header (alts,
    /// decoys, unplaced contigs) have none, and every shard otherwise compressed a copy of the
    /// whole header for nothing.
    writer: Option<bam::Writer>,
    header: bam::Header,
    path: std::path::PathBuf,
    n_written: u64,
}

/// When pass 1 spilled but no task wrote a record, leave one empty shard: the later passes read
/// the shards when there are any and the source BAM otherwise, as they did when every task
/// opened a shard up front.
fn ensure_a_shard(
    acc: &mut ScanAccumulator,
    dir: &std::path::Path,
    header: &bam::Header,
) -> Result<()> {
    if acc.shards.is_empty() {
        let path = dir.join("kintsugi_evidence_empty.bam");
        let w = open_shard(&path, header)?;
        crate::out_file::close_bam(w, &path, "evidence shard")?;
        acc.shards.push(path);
    }
    Ok(())
}

/// Open one evidence shard. A temporary file, read back by this run and deleted with it, so it
/// is written at the fastest compression level: the records read back are the same at any level.
fn open_shard(path: &std::path::Path, header: &bam::Header) -> Result<bam::Writer> {
    let mut w = bam::Writer::from_path(path, header, bam::Format::Bam)
        .with_context(|| format!("failed to open evidence shard: {}", path.display()))?;
    w.set_compression_level(bam::CompressionLevel::Fastest)
        .with_context(|| {
            format!(
                "failed to set evidence shard compression: {}",
                path.display()
            )
        })?;
    Ok(w)
}

pub(super) struct ScanAccumulator {
    pub(super) qname_to_reads: HashMap<Vec<u8>, Vec<ReadHit>>,
    pub(super) reads_processed: u64,
    pub(super) reads_assigned: u64,
    /// FRAGMENTS in the source BAM: one count per primary R1-or-unpaired record — the
    /// sequencing census, so the evidence BAM can say how big the haystack was. Counted
    /// over EVERY record pass 1 sees (duplicates included: a PCR copy was sequenced).
    pub(super) frags_seen: u64,
    /// The same census expanded by consensus family size: `XV` when present, else
    /// `AD`+`BD` (duplex strand depths), else 1 — raw sequenced fragments before
    /// consensus collapsing. Equal to `frags_seen` on non-consensus data.
    pub(super) raw_frags_seen: u64,
    /// Where the sample's molecule tags come from, over every calling record, and the one
    /// read-name barcode decision every molecule counter uses (`molecules::UmiCensus`).
    pub(super) umi: super::molecules::UmiCensus,
    /// Records the run's read policy skipped for the duplicate flag alone
    /// (`ReadPolicy::skips_as_duplicate`): qc.json `n_duplicate_flagged_skipped`. Counted here,
    /// in the one pass that reads every record, so the count costs no extra pass.
    pub(super) duplicate_flagged_skipped: u64,
    /// Records admitted as calling reads only because `--keep-duplicate-flagged` keeps
    /// duplicate-flagged ones (`ReadPolicy::keeps_as_duplicate`): qc.json
    /// `n_duplicate_flagged_kept`, so qc.json says what the flag did when it is on.
    pub(super) duplicate_flagged_kept: u64,
    /// The UMI census of the records skipped for the duplicate flag. Never read by a molecule
    /// counter (they read `umi`, calling records only, so no count changes); merged with `umi`
    /// only to decide whether the INPUT carries UMIs for the duplicate-marking warning, which
    /// must fire even when every UMI-tagged record is flagged.
    pub(super) skipped_duplicate_umi: super::molecules::UmiCensus,
    /// Calling records whose CIGAR hard-clips bases (`H`): bases an aligner removed from `SEQ`,
    /// which no k-mer scan sees (qc.json `n_hard_clipped_records`, audit 7 C7-097).
    pub(super) hard_clipped: u64,
    /// The coverage census (qc.json `census` and `gene_coverage`, `coverage.rs`): every record
    /// pass 1 read, sorted into calling reads or the first reason it is not one.
    pub(super) census: super::coverage::ScanCensus,
    /// This task's open shard, if spilling is on.
    pub(super) spill: Option<EvidenceSpill>,
    /// Closed shard paths gathered on merge, in completion order.
    pub(super) shards: Vec<std::path::PathBuf>,
}

impl ScanAccumulator {
    fn new() -> Self {
        ScanAccumulator {
            qname_to_reads: HashMap::new(),
            reads_processed: 0,
            reads_assigned: 0,
            frags_seen: 0,
            raw_frags_seen: 0,
            umi: Default::default(),
            duplicate_flagged_skipped: 0,
            duplicate_flagged_kept: 0,
            skipped_duplicate_umi: Default::default(),
            hard_clipped: 0,
            census: Default::default(),
            spill: None,
            shards: Vec::new(),
        }
    }

    /// Attach a temp-BAM shard so gene-hit records are streamed out as they are seen.
    fn with_spill(
        mut self,
        dir: &std::path::Path,
        tag: usize,
        header: &bam::Header,
    ) -> Result<Self> {
        let path = dir.join(format!("kintsugi_evidence_{tag:04}.bam"));
        self.spill = Some(EvidenceSpill {
            writer: None,
            header: header.clone(),
            path,
            n_written: 0,
        });
        Ok(self)
    }

    /// Close this task's shard and hand its path to the shard list.
    fn finish_spill(&mut self) -> Result<()> {
        if let Some(sp) = self.spill.take() {
            anyhow::ensure!(
                sp.n_written != u64::MAX,
                "failed writing evidence shard {} — the evidence set would be incomplete",
                sp.path.display()
            );
            // A failed close would leave the shard short of its last block, and pass 2 would
            // read the clean prefix as the whole evidence set. A task that wrote nothing has no
            // shard: it would hold no record.
            if let Some(writer) = sp.writer {
                crate::out_file::close_bam(writer, &sp.path, "evidence shard")?;
                self.shards.push(sp.path);
            }
        }
        Ok(())
    }

    /// Fold another accumulator into this one. Per-qname read lists are concatenated
    /// (reuniting mates scanned by different region tasks) and counters sum.
    fn merge(&mut self, mut other: ScanAccumulator) -> Result<()> {
        self.reads_processed += other.reads_processed;
        self.reads_assigned += other.reads_assigned;
        self.frags_seen += other.frags_seen;
        self.raw_frags_seen += other.raw_frags_seen;
        self.umi.merge(std::mem::take(&mut other.umi));
        self.duplicate_flagged_skipped += other.duplicate_flagged_skipped;
        self.duplicate_flagged_kept += other.duplicate_flagged_kept;
        self.skipped_duplicate_umi
            .merge(std::mem::take(&mut other.skipped_duplicate_umi));
        self.hard_clipped += other.hard_clipped;
        self.census.merge(std::mem::take(&mut other.census));
        other.finish_spill()?;
        self.shards.append(&mut other.shards);
        if self.qname_to_reads.is_empty() {
            self.qname_to_reads = other.qname_to_reads;
            return Ok(());
        }
        for (qname, mut hits) in other.qname_to_reads {
            let mine = self.qname_to_reads.entry(qname).or_default();
            mine.reserve_exact(hits.len());
            mine.append(&mut hits);
        }
        Ok(())
    }
}

/// Shared read-eligibility gate + gene assignment: only calling reads (the run's `ReadPolicy`:
/// no secondary, supplementary or QC-fail record, nor a duplicate-flagged one unless
/// `--keep-duplicate-flagged`; unmapped reads are reads like any other). Every BAM-scan
/// pass that needs the pass-1 eligibility rule — pass 1 itself, and the breakpoint/kmer-hits
/// detail pass (both its serial driver in `run_breakpoint_pass` and the parallel driver in
/// `parallel_breakpoint_scan`) — routes through this ONE function so the predicate cannot
/// drift between them. (The separate supporting-reads/contigs/fragments second BAM pass in
/// `collect_supporting_reads` does not use this function: its inspection outputs keep
/// duplicates — the evidence BAM keeps every record of a matching qname (secondary and
/// supplementary included), the fragments TSV every primary record (-F 0x900) — while its
/// calling buffers apply the same `read_policy` rule; see the comment there. No pass gates on
/// mapping quality.) `collect_detail` controls whether per-k-mer hit positions are retained — only the
/// detail passes need them; keeping them in pass 1 would cost gigabytes on a deep BAM.
#[inline]
fn scan_eligible_read_hit<HS: std::hash::BuildHasher + Sync>(
    record: &bam::Record,
    policy: crate::read_policy::ReadPolicy,
    index: &FusionIndex<HS>,
    k: usize,
    min_kmer_hits: u32,
    collect_detail: bool,
) -> Option<ReadHit> {
    // Only reads as sequenced (`read_policy`): an aligner's secondary or supplementary copy, a
    // QC-fail or (unless --keep-duplicate-flagged) a duplicate record is not a read. Mapping
    // quality never gates one: a read's gene is its k-mers'.
    if !policy.is_calling_read(record.flags()) {
        return None;
    }
    let seq = record.seq().as_bytes();
    assign_gene(&seq, index, k, min_kmer_hits, collect_detail)
}

/// A record's consensus family size: `XV` when present, else `AD`+`BD` (duplex strand depths),
/// else 1, and never below 1. The one rule for the source census (`source_raw_fragments`) and the
/// per-gene raw fragment counts (`coverage`), so they cannot disagree.
pub(super) fn family_size(record: &bam::Record) -> u64 {
    let fam = crate::fusions::reads::aux_int(record, b"XV").or_else(|| {
        match (
            crate::fusions::reads::aux_int(record, b"AD"),
            crate::fusions::reads::aux_int(record, b"BD"),
        ) {
            (None, None) => None,
            (a, b) => Some(a.unwrap_or(0) + b.unwrap_or(0)),
        }
    });
    fam.unwrap_or(1).max(1) as u64
}

/// A family size as `ReadHit::family` stores it: at most 65,535 (`u16::MAX`); a larger family is
/// stored as 65,535. Real consensus families are tens to hundreds of reads, so the cap is reached
/// only by malformed tags. It bounds only qc.json's per-gene `on_target_raw_fragments`; the source
/// census (`source_raw_fragments`, `umi_family_size`) reads `family_size` uncapped.
pub(super) fn capped_family(family: u64) -> u16 {
    family.min(u16::MAX as u64) as u16
}

/// Apply the PASS-1 per-record logic to one record, updating `acc`. Single source of
/// truth shared by the serial and parallel drivers so they cannot diverge.
#[inline]
fn scan_record_into<HS: std::hash::BuildHasher + Sync>(
    acc: &mut ScanAccumulator,
    record: &bam::Record,
    policy: crate::read_policy::ReadPolicy,
    index: &FusionIndex<HS>,
    k: usize,
    min_kmer_hits: u32,
) {
    acc.reads_processed += 1;
    // The sequencing census: one FRAGMENT per primary R1-or-unpaired record. Family-size
    // tags ride the fragment's representative read; a fragment with none counts as one.
    {
        let flags = record.flags();
        let primary = flags & (0x100 | 0x800) == 0;
        let representative = flags & 0x1 == 0 || flags & 0x40 != 0; // unpaired, or R1
        if primary && representative {
            acc.frags_seen += 1;
            let fam = family_size(record);
            acc.raw_frags_seen += fam;
            acc.census.note_family(fam);
        }
    }
    // The UMI census, over every calling record: the sample's own answer to "where do the
    // molecule tags come from, and is a read-name tag a barcode", decided once for every counter.
    // The duplicate-flag counts and the skipped records' own census ride the same pass.
    let flags = record.flags();
    acc.census.note_record(flags, policy, record.seq_len());
    if policy.is_calling_read(flags) {
        acc.umi.observe(record);
        // BAM CIGAR op 5 is H.
        if record.raw_cigar().iter().any(|op| op & 0xf == 5) {
            acc.hard_clipped += 1;
        }
        if policy.keeps_as_duplicate(flags) {
            acc.duplicate_flagged_kept += 1;
        }
    } else if policy.skips_as_duplicate(flags) {
        acc.duplicate_flagged_skipped += 1;
        acc.skipped_duplicate_umi.observe(record);
    }
    if let Some(mut rh) = scan_eligible_read_hit(record, policy, index, k, min_kmer_hits, false) {
        rh.mate = crate::read_policy::mate_of(record.flags());
        rh.family = capped_family(family_size(record));
        acc.census.note_on_target(rh.gene_idx);
        // Exact capacity: a Vec's first push reserves room for four 72-byte hits, and a fragment
        // averages about two, so most of this table (one entry per fragment) was spare capacity.
        let hits = acc
            .qname_to_reads
            .entry(record.qname().to_vec())
            .or_default();
        hits.reserve_exact(1);
        hits.push(rh);
        acc.reads_assigned += 1;

        // Stream the record itself out to this task's shard. Only gene-hit records are
        // written here; a candidate fragment's mates that hit NO gene are collected
        // afterwards by read name, in the streaming evidence pass over the source BAM.
        if let Some(sp) = acc.spill.as_mut() {
            // A failed shard write is not recoverable — the evidence set would be
            // silently incomplete and every downstream count wrong — so record it and
            // let the caller surface it rather than dropping the read on the floor.
            if sp.writer.is_none() && sp.n_written != u64::MAX {
                match open_shard(&sp.path, &sp.header) {
                    Ok(w) => sp.writer = Some(w),
                    Err(_) => sp.n_written = u64::MAX, // poison: checked when the shard is closed
                }
            }
            match sp.writer.as_mut().map(|w| w.write(record)) {
                Some(Ok(())) => sp.n_written += 1,
                _ => sp.n_written = u64::MAX, // poison: checked when the shard is closed
            }
        }
    }
}

/// A unit of work for the parallel scan: one complete reference contig, or the unmapped
/// (`*`) bucket. `CompleteTid` returns each record exactly once (no boundary
/// double-counting, unlike a windowed region fetch).
enum ScanRegion {
    Tid(u32),
    Unmapped,
}

impl ScanRegion {
    /// Distinct per work unit, so concurrent tasks cannot collide on a shard path.
    /// Unmapped reads get their own slot above the tid range.
    fn shard_tag(&self) -> usize {
        match self {
            ScanRegion::Tid(t) => *t as usize,
            ScanRegion::Unmapped => usize::MAX,
        }
    }

    fn fetch(&self, reader: &mut bam::IndexedReader) -> Result<()> {
        match self {
            ScanRegion::Tid(tid) => reader.fetch(bam::FetchDefinition::CompleteTid(*tid as i32)),
            ScanRegion::Unmapped => reader.fetch(bam::FetchDefinition::Unmapped),
        }
        .context("failed to fetch region for parallel BAM scan")
    }
}

/// Open an indexed reader for one parallel scan task. A missing/invalid index surfaces
/// here as an error whose message tells the user how to recover. CRAM needs the reference
/// (`reads_input`).
pub(super) fn open_indexed_for_scan(args: &FusionsArgs) -> Result<bam::IndexedReader> {
    crate::reads_input::open_indexed(args.bam(), args.reference.as_deref()).with_context(|| {
        format!(
            "--threads {} requires a BAM/CRAM coordinate index (.bai/.csi/.crai) next to {}; \
             index it (e.g. `samtools index`) or run with --threads 1",
            args.threads,
            args.bam().display()
        )
    })
}

/// PASS 1: scan the BAM and group gene-assigned reads by qname. `--threads 1` (default)
/// uses the original single-threaded streaming scan (byte-identical output, no index
/// required). Any other value scans reference contigs in parallel (one rayon task per
/// contig + one for the unmapped bucket) and merges the per-task accumulators.
pub(super) fn pass1_scan<HS: std::hash::BuildHasher + Sync>(
    args: &FusionsArgs,
    index: &FusionIndex<HS>,
    k: usize,
    spill_dir: Option<&std::path::Path>,
) -> Result<ScanAccumulator> {
    if args.threads == 1 {
        return pass1_scan_serial(args, index, k, spill_dir);
    }

    let n_threads = if args.threads == 0 {
        rayon::current_num_threads()
    } else {
        args.threads as usize
    };

    // Enumerate work units from the header (also probes for the index up front).
    let regions = enumerate_scan_regions(args)?;

    info!(
        threads = n_threads,
        regions = regions.len(),
        "scanning BAM in parallel by reference contig..."
    );

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(n_threads)
        .build()
        .context("failed to build thread pool for parallel BAM scan")?;

    // One indexed reader per pool thread, opened on that thread's first region and reused for
    // the rest: every open reloads the index (and htslib re-checks it, so one stale index
    // timestamp warned once per region: ~3,400 times on an hg38 header). `fetch` re-targets the
    // reader for each region, so reuse changes no record a region reads.
    let readers: Vec<std::sync::Mutex<Option<bam::IndexedReader>>> = (0..n_threads)
        .map(|_| std::sync::Mutex::new(None))
        .collect();
    let locals: Vec<Result<ScanAccumulator>> = pool.install(|| {
        use rayon::prelude::*;
        regions
            .par_iter()
            .with_max_len(1)
            .map(|region| -> Result<ScanAccumulator> {
                let slot = &readers[rayon::current_thread_index().unwrap_or(0) % n_threads];
                let mut slot = slot
                    .lock()
                    .map_err(|_| anyhow::anyhow!("a scan worker's reader lock was poisoned"))?;
                let reader = match &mut *slot {
                    Some(r) => r,
                    empty => empty.insert(open_indexed_for_scan(args)?),
                };
                region.fetch(reader)?;
                let mut acc = ScanAccumulator::new();
                // One shard per region task: a single shared writer would serialise
                // the very parallelism this driver exists for.
                if let Some(dir) = spill_dir {
                    // A temporary shard, deleted before the run ends: no `@PG`.
                    let hdr = bam::Header::from_template(reader.header());
                    acc = acc.with_spill(dir, region.shard_tag(), &hdr)?;
                }
                let mut record = bam::Record::new();
                while let Some(result) = reader.read(&mut record) {
                    result.context("error reading BAM record")?;
                    scan_record_into(
                        &mut acc,
                        &record,
                        args.read_policy(),
                        index,
                        k,
                        args.min_kmer_hits,
                    );
                }
                acc.finish_spill()?;
                Ok(acc)
            })
            .collect()
    });

    let mut merged = ScanAccumulator::new();
    for local in locals {
        merged.merge(local?)?;
    }
    if let Some(dir) = spill_dir {
        let reader = open_indexed_for_scan(args)?;
        let hdr = bam::Header::from_template(reader.header());
        ensure_a_shard(&mut merged, dir, &hdr)?;
    }
    Ok(merged)
}

/// The original single-threaded streaming scan, preserved verbatim (including the
/// progress/ETA logging) so `--threads 1` produces byte-identical output and needs no
/// index.
fn pass1_scan_serial<HS: std::hash::BuildHasher + Sync>(
    args: &FusionsArgs,
    index: &FusionIndex<HS>,
    k: usize,
    spill_dir: Option<&std::path::Path>,
) -> Result<ScanAccumulator> {
    let mut reader = crate::reads_input::open_serial(args.bam(), args.reference.as_deref())?;

    // Total compressed size, used to estimate how far through the file we are.
    let bytes_total = std::fs::metadata(args.bam()).map(|m| m.len()).unwrap_or(0);
    // reader.tell() returns a BGZF virtual offset whose high 48 bits are the compressed
    // byte position — meaningful for BAM but not CRAM. For CRAM we estimate progress from
    // the mapped coordinate against total reference length (assumes coordinate-sorted).
    let is_cram = args
        .bam()
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("cram"));
    let (ref_offsets, total_ref_len) = {
        let header = reader.header();
        let n = header.target_count();
        let mut offsets = Vec::with_capacity(n as usize);
        let mut acc: u64 = 0;
        for tid in 0..n {
            offsets.push(acc);
            acc += header.target_len(tid).unwrap_or(0);
        }
        (offsets, acc)
    };
    let scan_start = std::time::Instant::now();

    let mut acc = ScanAccumulator::new();
    if let Some(dir) = spill_dir {
        // A temporary shard, deleted before the run ends: no `@PG`.
        let hdr = bam::Header::from_template(reader.header());
        acc = acc.with_spill(dir, 0, &hdr)?;
    }
    let mut record = bam::Record::new();
    while let Some(result) = reader.read(&mut record) {
        result.context("error reading BAM record")?;
        scan_record_into(
            &mut acc,
            &record,
            args.read_policy(),
            index,
            k,
            args.min_kmer_hits,
        );

        if acc.reads_processed.is_multiple_of(5_000_000) {
            let frac = if is_cram {
                // Coordinate-based: unmapped reads (tid < 0) cluster at the end of a
                // coordinate-sorted file, so treat them as ~100% complete.
                if total_ref_len > 0 {
                    let tid = record.tid();
                    let pos = if tid >= 0 && (tid as usize) < ref_offsets.len() {
                        ref_offsets[tid as usize] + record.pos().max(0) as u64
                    } else {
                        total_ref_len
                    };
                    Some(pos as f64 / total_ref_len as f64)
                } else {
                    None
                }
            } else if bytes_total > 0 {
                Some((reader.tell() >> 16) as f64 / bytes_total as f64)
            } else {
                None
            };
            log_scan_progress(
                acc.reads_processed,
                acc.reads_assigned,
                frac,
                scan_start.elapsed(),
            );
        }
    }

    acc.finish_spill()?;
    if let Some(dir) = spill_dir {
        let hdr = bam::Header::from_template(reader.header());
        ensure_a_shard(&mut acc, dir, &hdr)?;
    }
    Ok(acc)
}

/// Enumerate parallel scan work units from the BAM header: one `CompleteTid` per
/// reference contig (longest first, so the biggest jobs start early and — with
/// `.with_max_len(1)` — are independently stealable) plus the unmapped bucket last.
/// Opening the reader here also probes for the coordinate index up front.
fn enumerate_scan_regions(args: &FusionsArgs) -> Result<Vec<ScanRegion>> {
    let reader = open_indexed_for_scan(args)?;
    let header = reader.header();
    let n = header.target_count();
    let mut tids: Vec<(u32, u64)> = (0..n)
        .map(|tid| (tid, header.target_len(tid).unwrap_or(0)))
        .collect();
    tids.sort_by_key(|t| std::cmp::Reverse(t.1));
    let mut regions: Vec<ScanRegion> = tids
        .into_iter()
        .map(|(tid, _)| ScanRegion::Tid(tid))
        .collect();
    regions.push(ScanRegion::Unmapped);
    Ok(regions)
}

/// PASS 3 (parallel): accumulate breakpoint evidence by scanning reference contigs in
/// parallel. Used only when breakpoint accumulators are needed AND `--kmer-hits-output`
/// is not set (the k-mer-hits TSV requires a single ordered writer, so that case stays
/// serial). Each task builds a local per-label accumulator map; results merge by label.
/// Accumulate breakpoint evidence in parallel, one task per PASS-1 EVIDENCE SHARD.
///
/// Previously this re-scanned the source BAM by reference contig via an indexed
/// fetch. The shards are already partitioned that way — one per scan task — so
/// they map onto the same work units without touching the source again, and the
/// pass no longer needs an index of its own.
///
/// The shards hold only records pass 1 found eligible, and `scan_eligible_read_hit`
/// applies the same gate again here, so the two passes cannot disagree about which
/// records count.
fn parallel_breakpoint_scan<HS: std::hash::BuildHasher + Sync>(
    args: &FusionsArgs,
    index: &FusionIndex<HS>,
    k: usize,
    fusion_qnames: &HashMap<Vec<u8>, String>,
    fusion_label: &HashMap<(u32, u32), String>,
    target_names: &[String],
    n_threads: usize,
    shards: &[std::path::PathBuf],
    claims: &crate::fusion_breakpoints::ClaimMap,
) -> Result<HashMap<(String, usize), BreakpointAccumulator>> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(n_threads)
        .build()
        .context("failed to build thread pool for parallel detail pass")?;

    let locals: Vec<Result<HashMap<(String, usize), BreakpointAccumulator>>> = pool.install(|| {
        use rayon::prelude::*;
        shards
            .par_iter()
            .with_max_len(1)
            .map(
                |shard| -> Result<HashMap<(String, usize), BreakpointAccumulator>> {
                    let mut reader = crate::reads_input::open(shard, args.reference.as_deref())
                        .with_context(|| {
                            format!("failed to read evidence shard: {}", shard.display())
                        })?;
                    let mut acc_map = seed_breakpoint_accumulators(fusion_label, claims);
                    let mut record = bam::Record::new();
                    while let Some(result) = reader.read(&mut record) {
                        result.context("error reading BAM record in detail pass")?;
                        let Some(label) = fusion_qnames.get(record.qname()) else {
                            continue;
                        };
                        let Some(rh) = scan_eligible_read_hit(
                            &record,
                            args.read_policy(),
                            index,
                            k,
                            args.min_kmer_hits,
                            true,
                        ) else {
                            continue;
                        };
                        accumulate_breakpoint_record(
                            &mut acc_map,
                            claims,
                            label,
                            &record,
                            &rh,
                            target_names,
                            k,
                        );
                    }
                    Ok(acc_map)
                },
            )
            .collect()
    });

    let mut merged = seed_breakpoint_accumulators(fusion_label, claims);
    for local in locals {
        let local = local?;
        for (key, acc) in local {
            if let Some(target) = merged.get_mut(&key) {
                target.merge(acc);
            }
        }
    }
    Ok(merged)
}

// ─── Output plan ────────────────────────────────────────────────────────────

/// Consolidates the "does this run need output X" gates that used to be recomputed at each of
/// their call sites: `want_reads`/`want_frags` (whether the supporting-reads second BAM pass,
/// which runs on every run, writes the evidence BAM and the per-fragment TSV) and
/// `needs_breakpoint_stats` (whether the breakpoints/kmer-hits second BAM pass needs to run).
/// Computed once via `from_args` and threaded to both passes, so the predicates cannot drift
/// out of sync between where they gate a pass and where they gate an individual output inside it.
///
/// `needs_breakpoint_stats` in particular has a real history of drifting when spelled out more
/// than once: when `--min-breakpoint-concentration` was added to the breakpoint-consensus
/// filter (both since removed), it was added to the filter but to neither copy of the "do we
/// need breakpoint stats" predicate (the pass trigger and the accumulator guard), so a run
/// configured with only that flag silently saw an EMPTY `breakpoint_stats` map — every call was
/// tagged filter=chimera with no error, and `--fusion-vaf-output`, missing from the same
/// condition, silently emitted a header-only file. It is now always true. The consumers of `BreakpointStats` are the breakpoints TSV, the junction TSV's
/// `bp_*_modal_n`, `--fusion-vaf-output` and the HTML report's pileup; no verdict reads it.
pub(super) struct OutputPlan {
    pub(super) want_reads: bool,
    pub(super) want_frags: bool,
    pub(super) needs_breakpoint_stats: bool,
}

impl OutputPlan {
    pub(super) fn from_args(args: &FusionsArgs) -> Self {
        OutputPlan {
            want_reads: args.reads_output.is_some(),
            want_frags: args.fusion_fragments_output.is_some(),
            // Always. The breakpoints TSV, the junction TSV's modal counts, the VAF and the
            // report read these stats (no verdict does) — gating them on an output flag would
            // make the reported coordinates depend on which outputs were requested, the same
            // coupling the junction-first rework removed for the call set.
            needs_breakpoint_stats: true,
        }
    }

    /// Whether `collect_supporting_reads`'s second BAM pass runs: always. (It once ran only when
    /// one of the five outputs it can produce was requested.) Junction-first calling needs the
    /// contigs and the primary-read pileup on EVERY run, not only when an output that happens to
    /// display them was requested — otherwise the call set would depend on which flags were passed,
    /// which is exactly the coupling this refactor removes. Kept as a named predicate
    /// because the inspection outputs still branch on the individual flags.
    fn wants_supporting_reads_pass(&self) -> bool {
        true
    }
}

// ─── Second BAM pass #1: supporting reads / contigs / fragments ───────────────

/// Second BAM pass #1 (supporting reads / contigs / fragments): writes the evidence BAM
/// (--reads-output) and per-fragment TSV (--fusion-fragments-output) when asked, and
/// accumulates the raw supporting-read sequences (`contig_reads`, for de-novo assembly) and their
/// pileup metadata (`report_reads`, for the HTML report / junction caller) that calling needs on
/// every run, whatever outputs were requested. One linear BAM scan powers all of these, and it
/// runs on every run (`OutputPlan::wants_supporting_reads_pass` is always
/// true); only the evidence BAM and the per-fragment TSV are gated on their flags.
/// Returns `(contig_reads, report_reads)`.
///
/// NOTE: this pass deliberately splits its records two ways.
///
/// The INSPECTION outputs — the evidence BAM (`--reads-output`) and the per-fragment TSV
/// (`--fusion-fragments-output`) — take every record of a matching qname, duplicates and
/// supplementary alignments included, so the fragment is complete in IGV. (The fragments TSV
/// mirrors the `samtools view -F 0x900` extraction the analysis uses, which excludes
/// secondary/supplementary but NOT duplicates.)
///
/// The QUANTITATIVE buffers — `contig_reads` (de-novo assembly) and `report_reads` (the
/// junction caller's spanning-molecule counts) — take calling reads only (the run's
/// `ReadPolicy`): no secondary or supplementary copy, QC-fail or (by default) duplicate record.
/// They must: `fusion_junctions::junction_calls` reports `n_spanning` as the count of
/// spanning READ NAMES (fragments) bridging a junction, so flagged duplicate records of one
/// molecule would each be counted as a separate fragment and inflate the very signal
/// `--min-junction-spanning-molecules` gates on. (Unflagged copies, such as UMI family members, still
/// each count: `n_spanning` is not an independent-molecule count.) `fusion_assembly`'s `MIN_KMER_COVERAGE = 2` floor is
/// defeated the same way — a single duplicated pair clears "seen twice" on its own.
/// Duplicates are still NOT excluded from the inspection outputs above.
///
/// This pass does not reuse `scan_eligible_read_hit` wholesale; see the module-level doc
/// comment on `scan_eligible_read_hit`.
#[allow(clippy::too_many_arguments)]
pub(super) fn collect_supporting_reads<HS: std::hash::BuildHasher + Sync>(
    args: &FusionsArgs,
    index: &FusionIndex<HS>,
    k: usize,
    sample_id: &str,
    fusion_qnames: &HashMap<Vec<u8>, String>,
    fusion_pairs: &HashMap<Vec<u8>, (u32, u32)>,
    reads_processed: u64,
    // The pass-1 sequencing census (consensus fragments, raw fragments), stamped into
    // the evidence BAM header so the extraction carries its own denominator.
    source_frags: (u64, u64),
    plan: &OutputPlan,
    // Pass 1's UMI census: a read-name "UMI" its barcode decision rejects is no tag.
    umi: &super::molecules::UmiCensus,
    // Several primary records under one read name and mate among the candidate fragments'
    // calling records (audit 6 C6-047), noted here for the caller to check.
    duplicate_primaries: &mut crate::read_policy::DuplicatePrimaries,
) -> Result<(
    HashMap<(u32, u32), Vec<AsmRead>>,
    HashMap<(u32, u32), Vec<crate::fusion_report::ReadMeta>>,
)> {
    // Per-fusion supporting-read sequences, accumulated for de-novo assembly on every run (calling
    // is keyed on the assembled junctions; not only for --fusion-contigs-output).
    let mut contig_reads: HashMap<(u32, u32), Vec<AsmRead>> = HashMap::new();
    // Per-fusion supporting reads with the metadata the HTML report / junction caller need (name, XV
    // family size, mate side, alignment locus). Populated for --fusion-html-report / --fusion-junction-calls.
    let mut report_reads: HashMap<(u32, u32), Vec<crate::fusion_report::ReadMeta>> = HashMap::new();
    // `--fusion-pool-fastq`: one pair's pool, captured HERE rather than reconstructed later.
    // The pool is defined by what gets pushed into `contig_reads` a few lines down, including
    // the duplicate gate, so writing it from anywhere else would be a second definition of the
    // same set -- and only one of the two would keep matching when that gate moves.
    let pool_target: Option<(u32, u32)> = resolve_pool_pair(args, index)?;
    let mut pool_w = match (&args.fusion_pool_fastq, pool_target) {
        (Some(p), Some(_)) => Some(
            crate::out_file::OutFile::create(p)
                .with_context(|| format!("creating fusion pool FASTQ {}", p.display()))?,
        ),
        _ => None,
    };
    // (qname, mate) -> how many records already written, so a mate contributing two records
    // would not emit two entries under one name. Defensive only: the pool takes calling reads
    // (`ReadPolicy::is_calling_read`, below), so a supplementary record never reaches it, and
    // only an input holding two primary records of one mate could trigger it, which the run
    // refuses unless --allow-duplicate-primary-records (C6-047).
    let mut pool_seen: HashMap<(Vec<u8>, u8), usize> = HashMap::new();
    // (qname, mate) -> calling records seen, over every candidate fragment: more than one is
    // several primary records of one read (C6-047; calling records are primary).
    let mut primaries: HashMap<(Vec<u8>, u8), u64> = HashMap::new();
    // A SAMPLE BARCODE suffixed onto every read name has the same BASES+BASES shape as a UMI;
    // misread as one it collapses `independent()` to ~1 on every contig and fails every fusion
    // in the sample on support. Pass 1 decided, over every calling record and on raw values,
    // whether the read-name tags are one (`molecules::UmiCensus`); a rejected value is no tag.
    let name_barcode = umi.name_barcode();
    let mut pool_n = 0usize;
    if plan.wants_supporting_reads_pass() {
        info!(
            n_fragments = fusion_qnames.len(),
            reads_output = ?args.reads_output.as_ref().map(|p| p.display().to_string()),
            fragments_output = ?args.fusion_fragments_output.as_ref().map(|p| p.display().to_string()),
            "scanning fusion-supporting fragments (second BAM pass)..."
        );

        // Where the records come from: the source, streamed once and matched by read name. The
        // quantitative buffers (contig_reads, report_reads) and the inspection outputs see the
        // same records, so which outputs are requested never changes the evidence, and no
        // record is chosen by where it aligned.
        let sources: Vec<std::path::PathBuf> = vec![args.bam().to_path_buf()];

        let reader2 = crate::reads_input::open(args.bam(), args.reference.as_deref())?;

        // tid -> chrom name, for localizing each read to one of the fragment's two genes.
        // Via target_count, NOT target_names(): an unaligned BAM (samtools import, or the
        // --fastq import) has ZERO targets and a NULL target-name array, which
        // target_names() feeds straight into slice::from_raw_parts — an aborting UB check.
        let tnames: Vec<String> = {
            let hdr = reader2.header();
            (0..hdr.target_count())
                .map(|i| String::from_utf8_lossy(hdr.tid2name(i)).into_owned())
                .collect()
        };

        // The evidence BAM is written in coordinate order (sorted below), so its `@HD` says so
        // whatever the input's order.
        let mut header = crate::bam_header::from_template_coordinate_sorted(reader2.header());
        // This run's `@PG` record (who wrote the BAM, with what command), chained to the
        // source's. The second-pass and breakend rewrites copy this header, so the finished
        // BAM carries it once.
        crate::bam_header::push_run_pg(&mut header);
        // The evidence BAM is an EXTRACTION; these lines carry the size of what it was
        // extracted from, so depth arithmetic never needs the source BAM again.
        // source_fragments counts primary R1-or-unpaired records (duplicates included —
        // a PCR copy was sequenced); source_raw_fragments expands each by its consensus
        // family size (XV, else AD+BD, else 1).
        header.push_comment(
            format!(
                "kintsugi source_fragments={} source_raw_fragments={}",
                source_frags.0, source_frags.1
            )
            .as_bytes(),
        );
        // BAM writer only when --reads-output was requested.
        let mut writer = match args.reads_output.as_ref() {
            Some(path) => Some({
                let mut w = bam::Writer::from_path(path, &header, bam::Format::Bam)
                    .with_context(|| format!("failed to create output BAM: {}", path.display()))?;
                crate::reads_input::add_write_threads(&mut w, path)?;
                w
            }),
            None => None,
        };
        // One TSV line per primary read of each fusion-supporting fragment (--fusion-fragments-output).
        let mut frag_rows: Vec<String> = Vec::new();

        // Progress + ETA for the second pass. It re-reads the whole BAM, so the
        // total record count from pass 1 (`reads_processed`) is the denominator.
        let pass2_total = reads_processed;
        let pass2_start = std::time::Instant::now();
        let mut records_scanned: u64 = 0;

        // Matching records are buffered rather than written immediately: this is a
        // single linear scan, and a read's mate (needed for the FM tag below) can sort
        // anywhere else in the file, before or after it. Buffering is bounded by
        // fusion-supporting fragments only, never the whole BAM.
        let mut pending: Vec<bam::Record> = Vec::new();
        // (qname, is_first_in_template) -> this read's own FL track, filled in as each
        // matching record is visited below, then looked up from the OTHER slot to fill
        // in FM once every record has been seen. If a qname has more than one record on
        // the same mate side (secondary/supplementary alignments), the last one scanned
        // wins — evidence-BAM fragments are not expected to carry those.
        let mut own_track: HashMap<(Vec<u8>, bool), String> = HashMap::new();

        for src in &sources {
            let mut reader2 = crate::reads_input::open_serial(src, args.reference.as_deref())
                .with_context(|| format!("failed to open evidence source: {}", src.display()))?;
            for result in reader2.records() {
                let mut record = result.context("error reading BAM record in second pass")?;
                records_scanned += 1;
                if records_scanned.is_multiple_of(5_000_000) {
                    let (percent, eta_secs, records_per_sec) =
                        scan_progress_rate(records_scanned, pass2_total, pass2_start.elapsed());
                    info!(
                        records_scanned,
                        reads_buffered = pending.len(),
                        percent,
                        eta = %format_duration(eta_secs),
                        records_per_sec,
                        "second BAM pass progress (scanning fusion reads)"
                    );
                }
                if let Some(label) = fusion_qnames.get(record.qname()) {
                    let pair = fusion_pairs.get(record.qname()).copied();
                    // Gate for the two QUANTITATIVE buffers only (see the fn doc comment): a
                    // duplicate is another copy of a molecule already counted, and both the
                    // assembler's coverage floor and the junction caller's independent-molecule
                    // count treat it as new evidence otherwise. The inspection outputs below
                    // (evidence BAM, fragments TSV) deliberately still see duplicates. With
                    // --keep-duplicate-flagged the run's policy admits duplicate-flagged records
                    // here too, and molecule identity (UMI and footprint) groups the copies.
                    let quantitative_ok = args.read_policy().is_calling_read(record.flags());
                    if quantitative_ok {
                        *primaries
                            .entry((
                                record.qname().to_vec(),
                                crate::read_policy::mate_of(record.flags()),
                            ))
                            .or_insert(0) += 1;
                    }
                    // The bases as sequenced, for every calling buffer below: an aligner stores a
                    // reverse-strand read reverse-complemented, and the same read unaligned is
                    // stored as sequenced, so restoring makes both the same input (`read_policy`).
                    let sequenced =
                        crate::read_policy::as_sequenced(&record.seq().as_bytes(), record.flags());
                    // The molecule tag, read ONCE for both calling buffers below: the report's
                    // `rx` (raw, as observed) and assembly's molecule grouping (normalised) must
                    // be the same observation. A read-name value the census decided is the
                    // sample barcode is no tag.
                    // A non-empty `RX` only: an empty one is no tag (audit 7 D2-5).
                    let rx = rx_umi(&record).or_else(|| {
                        qname_umi(record.qname()).filter(|u| name_barcode.as_ref() != Some(u))
                    });

                    // Accumulate this supporting read's sequence for de-novo assembly. Every calling
                    // read of a supporting fragment contributes (both mates; never an aligner's
                    // supplementary copy, which would count one molecule's bases twice); assembly is
                    // coverage-driven, so repeated k-mers across DISTINCT molecules raise coverage.
                    // Unconditional: assembly feeds the junctions that calling is now
                    // keyed on, not just the contigs FASTA.
                    {
                        if let Some(pk) = pair.filter(|_| quantitative_ok) {
                            let mate = if record.is_first_in_template() {
                                1u8
                            } else if record.is_last_in_template() {
                                2u8
                            } else {
                                0u8
                            };
                            contig_reads.entry(pk).or_default().push(AsmRead {
                                seq: sequenced.clone(),
                                name: String::from_utf8_lossy(record.qname()).into_owned(),
                                mate,
                                umi: rx
                                    .as_deref()
                                    .map(crate::fusion_junctions::normalise_umi)
                                    .unwrap_or_default(),
                                clip: Default::default(),
                            });
                            // The same record, on its way into the same pool.
                            if let (Some(w), true) = (pool_w.as_mut(), pool_target == Some(pk)) {
                                write_pool_record(w, &record, mate, &mut pool_seen)?;
                                pool_n += 1;
                            }
                        }
                    }

                    // Same supporting reads, with the metadata the HTML report / junction caller need.
                    // Calling reads only (`read_policy`), as for assembly.
                    // Unconditional: junction formation needs the primary-read pileup
                    // to decide which molecules span which junction.
                    if quantitative_ok {
                        if let Some(pk) = pair {
                            let mate = if record.is_first_in_template() {
                                1u8
                            } else if record.is_last_in_template() {
                                2u8
                            } else {
                                0u8
                            };
                            let chrom = if record.tid() >= 0 {
                                tnames
                                    .get(record.tid() as usize)
                                    .cloned()
                                    .unwrap_or_else(|| "*".to_string())
                            } else {
                                "*".to_string()
                            };
                            // XV family size when present; None (not 1) when absent, so the report can
                            // distinguish "singleton consensus" from "no tag" (see `aux_int`).
                            // Genomic BAM alignment fields for the clicked-read detail panel.
                            let cigar = if record.tid() >= 0 {
                                record.cigar().to_string()
                            } else {
                                "*".to_string()
                            };
                            let mate_chrom = if record.mtid() >= 0 {
                                tnames
                                    .get(record.mtid() as usize)
                                    .cloned()
                                    .unwrap_or_else(|| "*".to_string())
                            } else {
                                "*".to_string()
                            };
                            let mate_pos = if record.mpos() >= 0 {
                                record.mpos() + 1
                            } else {
                                0
                            };
                            report_reads.entry(pk).or_default().push(
                                crate::fusion_report::ReadMeta {
                                    seq: sequenced.clone(),
                                    name: String::from_utf8_lossy(record.qname()).into_owned(),
                                    xv: aux_int(&record, b"XV"),
                                    // RX is the RAW observed UMI. Deliberately NOT MI:
                                    // MI is the grouper's molecule assignment, and that
                                    // assignment is keyed on genome position — the very
                                    // thing that fails for chimeric reads, splitting one
                                    // molecule across families. RX is the observation the
                                    // grouper got wrong, so it is what can re-group them.
                                    // The RX tag when present; the QNAME's UMI suffix when
                                    // the pipeline put it there instead. Same downstream
                                    // handling either way: `normalise_umi` collapses the two
                                    // strand orders of one duplex molecule at COUNTING time,
                                    // and the report displays the raw observation.
                                    rx: rx.clone(),
                                    mate,
                                    chrom,
                                    pos: record.pos() + 1,
                                    mapq: record.mapq(),
                                    flag: record.flags(),
                                    cigar,
                                    mate_chrom,
                                    mate_pos,
                                    tlen: record.insert_size(),
                                    nm: aux_int(&record, b"NM"),
                                    sa: read_sa_tag(&record),
                                    clip: Default::default(),
                                    // The `FL` track from the same function that writes the
                                    // evidence BAM's tag, but on the bases as SEQUENCED (the
                                    // orientation `seq` is in), where the tag below is on the
                                    // bases as STORED. So the two are equal on a forward record,
                                    // and on a reverse-strand record this one is the tag reversed
                                    // (docs/OUTPUTS.md, "The frame of FL and FM"; tested by
                                    // the_report_carries_the_same_fl_tag_the_evidence_bam_does).
                                    // Computed here rather than reused from the `want_reads`
                                    // block below because that block only runs with
                                    // --reads-output, and the report must not depend on
                                    // whether an evidence BAM was asked for.
                                    fl: pair
                                        .map(|(ga, gb)| {
                                            fusion_layout_track(
                                                &sequenced,
                                                k,
                                                &index.kmer_to_gene,
                                                ga,
                                                gb,
                                            )
                                        })
                                        .unwrap_or_default(),
                                },
                            );
                        }
                    }

                    // Per-fragment TSV row: one line per PRIMARY, non-supplementary read (matches
                    // the `samtools view -F 0x900` extraction the analysis uses). Independent of
                    // the BAM output and of the FX/FL tags added below.
                    if plan.want_frags && !record.is_secondary() && !record.is_supplementary() {
                        if let Some((ga, gb)) = pair {
                            let chrom = if record.tid() >= 0 {
                                tnames
                                    .get(record.tid() as usize)
                                    .map(|s| s.as_str())
                                    .unwrap_or("*")
                            } else {
                                "*"
                            };
                            let (lead, trail) = soft_clip_lengths(&record.cigar());
                            let is_split = lead >= VAF_MIN_CLIP || trail >= VAF_MIN_CLIP;
                            frag_rows.push(format!(
                                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                                sample_id,
                                index.gene_names[ga as usize],
                                index.gene_names[gb as usize],
                                read_gene_name(&record, ga, gb, &tnames, index),
                                chrom,
                                record.pos(),
                                record.mapq(),
                                read_xv_tag(&record),
                                record.is_first_in_template() as u8,
                                is_split as u8,
                            ));
                        }
                    }

                    if plan.want_reads {
                        // This run's tags only: an input that is an earlier evidence BAM carries
                        // that run's FX/FL/FM/XC/BK, which must not pass for this run's
                        // (`EVIDENCE_TAGS`). Every other tag (RX, the aligner's) passes through.
                        strip_evidence_tags(&mut record);
                        // Tag the read with the fusion it supports, e.g. FX:Z:EWSR1::FLI1.
                        record
                            .push_aux(b"FX", bam::record::Aux::String(label))
                            .context("failed to add FX tag to BAM record")?;
                        // FL: per-k-mer-window layout of this read against the fusion pair, on
                        // the bases as STORED (BAM SEQ), so a reverse-strand record's FL is the
                        // report's `fl` (as sequenced) reversed —
                        // A=gene-A k-mer, B=gene-B k-mer (A/B = first/second gene in FX),
                        // N=window masked by a non-ACGT base, .=k-mer matching neither gene.
                        // Lowercase a/b mark windows rescued to a gene at edit distance 1 (a SNP
                        // under the window); a single-N window that resolves uniquely is promoted to
                        // a capital A/B. See fusion_layout_track / kmer::rescue_layout_track.
                        if let Some((ga, gb)) = pair {
                            let track = fusion_layout_track(
                                &record.seq().as_bytes(),
                                k,
                                &index.kmer_to_gene,
                                ga,
                                gb,
                            );
                            record
                                .push_aux(b"FL", bam::record::Aux::String(&track))
                                .context("failed to add FL tag to BAM record")?;
                            own_track.insert(
                                (record.qname().to_vec(), record.is_first_in_template()),
                                track,
                            );
                        }
                        pending.push(record);
                    }
                }
            }
        }

        info!(
            reads_buffered = pending.len(),
            frag_rows = frag_rows.len(),
            "second BAM pass scan complete"
        );
        // C6-047: several primary records of one read among the candidate fragments (pass 1
        // checked the gene-assigned ones; this sees their mates too). Refused before any
        // buffered record is written; with the opt-in, noted for the caller's one warning.
        let mut seen_here = crate::read_policy::DuplicatePrimaries::default();
        for ((q, m), n) in &primaries {
            seen_here.note(q, *m, *n);
            duplicate_primaries.note(q, *m, *n);
        }
        if !args.allow_duplicate_primary_records {
            seen_here.check(false, "among the candidate fragments' records")?;
        }

        // Evidence BAM (--reads-output): write the buffered reads, adding the mate's FL track
        // as FM, then index. Only runs when a BAM writer was opened.
        if let (Some(mut w), Some(reads_output)) = (writer.take(), args.reads_output.as_ref()) {
            // FM: the MATE's FL track as the mate's record carries it (same alphabet; in the
            // mate's stored frame, not this record's), so a read carries
            // both sides of the fragment's layout without opening its mate's own record —
            // e.g. reading R1's FM alongside R1's FL shows the whole A/B junction across
            // the fragment. Keyed by (qname, the OPPOSITE of this record's own
            // is_first_in_template) against `own_track` filled above. Silently omitted
            // (no FM tag, no error) when the mate wasn't itself fusion-supporting and
            // written to this BAM — e.g. a genuinely single-ended fragment.
            //
            // Sorted by coordinate first (unplaced records last), as the index requires: the
            // scan order is the input's, and an unsorted or name-sorted input would otherwise
            // fail the run here, after the scan. Stable, so a coordinate-sorted input's order
            // is kept exactly.
            pending.sort_by_key(|r| (u32::try_from(r.tid()).unwrap_or(u32::MAX), r.pos()));
            let mut reads_written: u64 = 0;
            for mut record in pending {
                let mate_key = (record.qname().to_vec(), !record.is_first_in_template());
                if let Some(mate_track) = own_track.get(&mate_key) {
                    record
                        .push_aux(b"FM", bam::record::Aux::String(mate_track))
                        .context("failed to add FM tag to BAM record")?;
                }
                w.write(&record).context("failed to write BAM record")?;
                reads_written += 1;
            }
            // Close before indexing.
            crate::out_file::close_bam(w, reads_output, "evidence BAM")?;

            info!(reads_written, output = %reads_output.display(), "BAM written");

            bam::index::build(reads_output, None, bam::index::Type::Bai, 0).with_context(|| {
                format!("failed to index output BAM: {}", reads_output.display())
            })?;
            info!(output = %reads_output.display(), "BAI index written");
        }

        // Per-fragment TSV (--fusion-fragments-output): emit-only substrate for the
        // chimeric-noise / family-size analysis (feeds the townhall chimera plots).
        if let Some(frag_path) = args.fusion_fragments_output.as_ref() {
            use std::io::Write;
            let mut fw = crate::out_file::OutFile::create(frag_path).with_context(|| {
                format!(
                    "failed to create fusion fragments TSV: {}",
                    frag_path.display()
                )
            })?;
            writeln!(
                fw,
                // `pos` here is `record.pos()` — 0-BASED. The k-mer-hits TSV's identically
                // named column is 1-based (`record.pos() + 1`). See the "Coordinate and count
                // conventions" note in docs/OUTPUTS.md.
                "sample_id\tgene_a\tgene_b\tread_gene\tchrom\tpos\tmapq\txv\tis_first\tis_split"
            )?;
            for row in &frag_rows {
                writeln!(fw, "{row}")?;
            }
            fw.commit()
                .context("failed to write fusion fragments TSV")?;
            info!(rows = frag_rows.len(), output = %frag_path.display(), "fusion fragments TSV written");
        }

        // NB: --fusion-contigs-output is filled here (contig_reads) but EMITTED after the consensus
        // filter runs, so each contig's header can carry the fusion's `filter` outcome alongside its
        // assembled-junction status. That pairing is the point: a chimera-tagged call that assembles
        // a clean junction, or a PASS with no spanning contig, is a candidate filter disagreement.
    }
    apply_insert_clips(&mut contig_reads, &mut report_reads);
    if let Some(w) = pool_w {
        w.commit().context("writing fusion pool FASTQ")?;
        let path = args.fusion_pool_fastq.as_ref().expect("checked above");
        info!(
            output = %path.display(),
            pair = %args.fusion_pool_pair.as_deref().unwrap_or(""),
            records = pool_n,
            "fusion pool FASTQ written"
        );
        // Silence is the wrong answer here: an empty file for a pair that assembled nothing
        // looks identical to an empty file for a pair whose name was mistyped, and the second
        // is the likely one.
        if pool_n == 0 {
            tracing::warn!(
                pair = %args.fusion_pool_pair.as_deref().unwrap_or(""),
                "no supporting read reached the pool for this pair -- it may not be a candidate \
                 in this sample"
            );
        }
    }
    // One order for each pair's reads, by their bases first (then name and mate): the order
    // records happen to sit in the file (coordinate-sorted, name-sorted, unaligned) is not a
    // property of the reads, and assembly and every pileup built on these buffers take reads
    // in buffer order.
    for reads in contig_reads.values_mut() {
        reads.sort_by(|a, b| (&a.seq, &a.name, a.mate).cmp(&(&b.seq, &b.name, b.mate)));
    }
    for reads in report_reads.values_mut() {
        reads.sort_by(|a, b| (&a.seq, &a.name, a.mate).cmp(&(&b.seq, &b.name, b.mate)));
    }
    Ok((contig_reads, report_reads))
}

// ─── Second BAM pass #2: breakpoints / kmer-hits ──────────────────────────────

/// The breakpoints TSV (`--fusion-breakpoints-output`), in the pair's 5'->3'
/// order when known (`BreakpointStats::gene_a_is_5prime`, set once the junctions are judged),
/// one row per junction the pair's views list (every junction past the junction gate, the
/// representative first), each read from that junction and named by `isoform`/`contig_idx`.
pub(super) fn write_breakpoints_tsv<HS: std::hash::BuildHasher + Sync>(
    args: &FusionsArgs,
    index: &FusionIndex<HS>,
    breakpoint_stats: &HashMap<String, Vec<BreakpointStats>>,
) -> Result<()> {
    use std::io::Write;
    if let Some(ref bp_path) = args.breakpoints_output {
        let mut w = crate::out_file::OutFile::create(bp_path)
            .with_context(|| format!("failed to create breakpoints TSV: {}", bp_path.display()))?;
        writeln!(w, "fusion\tgene_a\tchrom_a\tbreakpoint_a\tbp_a_n\tbp_a_modal_n\tgene_b\tchrom_b\tbreakpoint_b\tbp_b_n\tbp_b_modal_n\tn_spanning_reads\tisoform\tcontig_idx")?;

        let mut fusions_sorted: Vec<&String> = breakpoint_stats.keys().collect();
        fusions_sorted.sort_unstable();

        let fmt_opt_i64 = |v: Option<f64>| {
            v.map(|x| format!("{}", x as i64))
                .unwrap_or_else(|| "NA".to_string())
        };
        // Concentration is a fraction, so it needs finer resolution than the bp columns'
        // {:.1} — at one decimal a threshold sweep could not separate 0.55 from 0.64.

        // One side's breakpoint columns. Named fields rather than a positional tuple:
        // the 5'/3' swap below has to reorder seven values per side, and transposing two
        // of them silently is exactly the class of bug the order-invariance test in
        // tests/integration.rs exists to catch.
        struct BpSide<'a> {
            gene: &'a str,
            chrom: &'a str,
            bp: Option<f64>,
            n: usize,
            modal_n: usize,
        }

        for (label, s) in fusions_sorted
            .into_iter()
            .flat_map(|l| breakpoint_stats[l].iter().map(move |s| (l, s)))
        {
            let gene_a = index.gene_names[s.gene_a_idx as usize].as_str();
            let gene_b = index.gene_names[s.gene_b_idx as usize].as_str();
            let side_a = BpSide {
                gene: gene_a,
                chrom: &s.chrom_a,
                bp: s.bp_a,
                n: s.bp_a_n,
                modal_n: s.bp_a_modal_n,
            };
            let side_b = BpSide {
                gene: gene_b,
                chrom: &s.chrom_b,
                bp: s.bp_b,
                n: s.bp_b_n,
                modal_n: s.bp_b_modal_n,
            };
            // Present the A/B columns (and the fusion label) in biological 5'->3'
            // order when known, mirroring the fusions output; index order otherwise.
            let flip = s.gene_a_is_5prime == Some(false);
            let (five, three) = if flip {
                (&side_b, &side_a)
            } else {
                (&side_a, &side_b)
            };
            let oriented_label = if flip {
                format!("{}::{}", gene_b, gene_a)
            } else {
                label.clone()
            };
            let (isoform, contig_idx) = match s.junction {
                Some((i, c)) => (i.to_string(), c.to_string()),
                None => ("NA".to_string(), "NA".to_string()),
            };
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                oriented_label,
                five.gene,
                five.chrom,
                fmt_opt_i64(five.bp),
                five.n,
                five.modal_n,
                three.gene,
                three.chrom,
                fmt_opt_i64(three.bp),
                three.n,
                three.modal_n,
                s.n_spanning,
                isoform,
                contig_idx,
            )?;
        }
        w.commit().context("failed to write breakpoints TSV")?;
        info!(output = %bp_path.display(), "breakpoints TSV written");
    }
    Ok(())
}

/// Second BAM pass #2 (breakpoints / kmer-hits): optionally writes the k-mer-hits TSV
/// (--kmer-hits-output) and/or accumulates per-fusion breakpoint evidence (spanning +
/// single-gene reads), reducing it to `BreakpointStats` once here. Every consumer of
/// `BreakpointStats` — the breakpoints TSV, the junction TSV's `bp_*_modal_n`,
/// --fusion-vaf-output and the HTML report's pileup — shares this one BAM scan and reads the
/// returned map, so none of them can silently see a different (or empty) set of stats. No
/// verdict reads it: the breakpoint-consensus filters it once fed (`--max-breakpoint-std`,
/// `--min-breakpoint-distance`, `--min-breakpoint-concentration`) were removed.
///
/// `needs_breakpoint_stats` is named once and reused for the pass trigger and the
/// accumulators because it was previously spelled out twice: --min-breakpoint-concentration
/// was added to the consensus filter but to neither copy, so setting it alone left
/// `breakpoint_stats` empty and tagged EVERY call filter=chimera with no error
/// (--fusion-vaf-output silently emitted a header-only file for the same reason).
pub(super) fn run_breakpoint_pass<HS: std::hash::BuildHasher + Sync>(
    args: &FusionsArgs,
    index: &FusionIndex<HS>,
    k: usize,
    sample_id: &str,
    fusion_qnames: &HashMap<Vec<u8>, String>,
    fusion_label: &HashMap<(u32, u32), String>,
    reads_processed: u64,
    plan: &OutputPlan,
    shards: &[std::path::PathBuf],
    claims: &crate::fusion_breakpoints::ClaimMap,
    orient: &super::contig_geometry::Orientations,
) -> Result<(
    HashMap<String, BreakpointStats>,
    HashMap<String, Vec<BreakpointStats>>,
)> {
    // Per-fusion breakpoint stats, populated by the second BAM pass below on every run.
    // Keyed by fusion label. Holds only the pooled stats of a pair with no junction contig
    // (its single slot), which becomes that pair's one row in the same outputs as the
    // per-junction rows.
    let mut breakpoint_stats: HashMap<String, BreakpointStats> = HashMap::new();
    // The same evidence kept per junction, for the per-junction rows (breakpoints TSV,
    // junction TSV modal counts, report, VAF anchor). No verdict reads either.
    let mut junction_stats: HashMap<String, Vec<BreakpointStats>> = HashMap::new();

    // Combined second BAM pass, run on every run (`needs_breakpoint_stats` is always true):
    // produces the kmer-hits TSV when requested and the breakpoint estimates that the
    // breakpoints TSV, the junction TSV's modal counts, the VAF and the report read. No
    // verdict reads them. All consumers share one BAM scan to avoid re-reading the file.
    if args.kmer_hits_output.is_some() || plan.needs_breakpoint_stats {
        use std::io::Write;

        info!(
            n_fragments = fusion_qnames.len(),
            "writing detail outputs (second BAM pass)..."
        );

        let accumulators_needed = plan.needs_breakpoint_stats;

        // Contig names for chromosome labels — read once from the header.
        let target_names: Vec<String> = {
            let hdr = crate::reads_input::header(args.bam())?;
            (0..hdr.target_count())
                .map(|i| {
                    std::str::from_utf8(hdr.tid2name(i))
                        .unwrap_or("?")
                        .to_string()
                })
                .collect()
        };

        // Breakpoint accumulators: one per candidate pair slot. They feed the breakpoints
        // TSV, the junction TSV's modal counts, the VAF and the report (no verdict; the
        // --max-breakpoint-std / --min-breakpoint-distance filters they once fed were removed).
        let mut accumulators: Option<HashMap<(String, usize), BreakpointAccumulator>> = None;

        // The k-mer-hits TSV needs a single ordered writer, so it forces the serial
        // detail pass. When only breakpoint accumulators are required and threads != 1,
        // scan reference contigs in parallel instead (the consensus stats are medians and counts
        // over the merged accumulators, order-independent; the one floating-point standard
        // deviation, which can differ in its last bits when summed in shard order (C7-093), is
        // read by no output or verdict, only by unit tests).
        if accumulators_needed && args.kmer_hits_output.is_none() && args.threads != 1 {
            let n_threads = if args.threads == 0 {
                rayon::current_num_threads()
            } else {
                args.threads as usize
            };
            info!(
                threads = n_threads,
                n_fragments = fusion_qnames.len(),
                "accumulating breakpoints in parallel by reference contig..."
            );
            accumulators = Some(parallel_breakpoint_scan(
                args,
                index,
                k,
                fusion_qnames,
                fusion_label,
                &target_names,
                n_threads,
                shards,
                claims,
            )?);
        } else {
            // Same rule as the supporting-read collector: shards when they are
            // complete, the source BAM when recovery could not complete them.
            let sources: Vec<std::path::PathBuf> = if shards.is_empty() {
                vec![args.bam().to_path_buf()]
            } else {
                shards.to_vec()
            };

            // kmer-hits TSV writer (optional).
            let mut kmer_hits_writer: Option<crate::out_file::OutFile> = if let Some(ref path) =
                args.kmer_hits_output
            {
                let mut w = crate::out_file::OutFile::create(path).with_context(|| {
                    format!("failed to create kmer hits TSV: {}", path.display())
                })?;
                // `pos` is 1-BASED here (the fragments TSV's same-named column is 0-based);
                // `kmer_pos_in_read` is a 0-based offset into the FULL SEQ, soft clips included;
                // `kmer_seq` is the CANONICAL k-mer, not the read's bases at that offset, so
                // ~half of rows will not match a literal samtools view lookup. See the
                // "Coordinate and count conventions" note in docs/OUTPUTS.md.
                writeln!(w, "fusion\tsample_id\tread_name\tread_end\tchrom\tpos\tgene_matched\tkmer_pos_in_read\tkmer_hash\tkmer_seq")?;
                Some(w)
            } else {
                None
            };

            if accumulators_needed {
                accumulators = Some(seed_breakpoint_accumulators(fusion_label, claims));
            }

            let detail_total = reads_processed;
            let detail_start = std::time::Instant::now();
            let mut rows_written: u64 = 0;
            let mut detail_reads_processed: u64 = 0;
            for src in &sources {
                let mut reader2 = crate::reads_input::open_serial(src, args.reference.as_deref())
                    .with_context(|| {
                    format!("failed to open evidence source: {}", src.display())
                })?;
                for result in reader2.records() {
                    let record = result.context("error reading BAM record in detail pass")?;
                    detail_reads_processed += 1;
                    if detail_reads_processed.is_multiple_of(5_000_000) {
                        let (percent, eta_secs, _) = scan_progress_rate(
                            detail_reads_processed,
                            detail_total,
                            detail_start.elapsed(),
                        );
                        info!(
                            detail_reads_processed,
                            rows_written,
                            percent,
                            eta = %format_duration(eta_secs),
                            rss_mb = crate::mem::current_rss_mb_or_zero(),
                            "detail pass progress"
                        );
                    }
                    let Some(fusion_label_str) = fusion_qnames.get(record.qname()) else {
                        continue;
                    };
                    // Apply the same calling-read gate as the first pass (`read_policy`, via the
                    // shared `scan_eligible_read_hit`; there is no MAPQ gate) so kmer-hits and
                    // breakpoint estimates are consistent with supporting_fragments counts in the
                    // Parquet.
                    let Some(rh) = scan_eligible_read_hit(
                        &record,
                        args.read_policy(),
                        index,
                        k,
                        args.min_kmer_hits,
                        true,
                    ) else {
                        continue;
                    };

                    // kmer-hits TSV rows.
                    if let Some(ref mut w) = kmer_hits_writer {
                        let read_end = if record.flags() & 0x40 != 0 {
                            "R1"
                        } else {
                            "R2"
                        };
                        let tid = record.tid();
                        let chrom_str: &str = if tid >= 0 {
                            target_names
                                .get(tid as usize)
                                .map(|s| s.as_str())
                                .unwrap_or("*")
                        } else {
                            "*"
                        };
                        let pos1 = record.pos() + 1; // 1-based alignment start
                        let read_name = std::str::from_utf8(record.qname()).unwrap_or("?");
                        for &(kmer_hash, gene_idx, kmer_pos_in_read) in &rh.kmer_hits {
                            let gene_name = index
                                .gene_names
                                .get(gene_idx as usize)
                                .map(|s| s.as_str())
                                .unwrap_or("?");
                            let kmer_seq = decode_kmer(kmer_hash, k);
                            writeln!(
                                w,
                                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                                fusion_label_str,
                                sample_id,
                                read_name,
                                read_end,
                                chrom_str,
                                pos1,
                                gene_name,
                                kmer_pos_in_read,
                                kmer_hash as i64,
                                kmer_seq
                            )?;
                            rows_written += 1;
                        }
                    }

                    // Breakpoint accumulation (shared with the parallel path).
                    if let Some(ref mut acc_map) = accumulators {
                        accumulate_breakpoint_record(
                            acc_map,
                            claims,
                            fusion_label_str,
                            &record,
                            &rh,
                            &target_names,
                            k,
                        );
                    }
                }
            }

            if let Some(w) = kmer_hits_writer {
                w.commit().context("failed to write kmer hits TSV")?;
            }
            if let Some(ref path) = args.kmer_hits_output {
                info!(rows_written, output = %path.display(), "kmer hits TSV written");
            }
        }

        // Reduce each CONTIG's own accumulated evidence to breakpoint consensus stats.
        //
        // There is no splitting step here any more. Each accumulator already holds only
        // the molecules that claimed its contig, so this is a straight reduction over a
        // read set that was assembled by k-mer membership — never selected by proximity
        // to the breakpoint it is about to measure.
        //
        // A pair with junctions is represented by one of them in the pair-shaped outputs
        // (breakpoints TSV, report breakpoints, VAF anchor), chosen once the junctions are
        // judged (`assemble::representative_junction`: the first by `assemble::rank_key`
        // among `assemble::breakpoint_junctions`, which are the own-PASS junctions not oriented
        // against the pair, or every junction when none is own-PASS; D1-D3; for a gate-failed
        // call whose representative does not decompose, the next of them that does, X-1); here its
        // junctions' stats are only kept.
        //
        // A pair with no A->B contig has a single pooled slot and keeps its pooled
        // stats.
        if let Some(ref acc_map) = accumulators {
            let mut by_label: HashMap<&String, Vec<(usize, &BreakpointAccumulator)>> =
                HashMap::new();
            for ((label, ji), acc) in acc_map.iter() {
                by_label.entry(label).or_default().push((*ji, acc));
            }
            // The orientation inputs are keyed by gene pair; the accumulators by label.
            let pair_of: HashMap<&String, (u32, u32)> =
                fusion_label.iter().map(|(pk, l)| (l, *pk)).collect();
            for (label, mut slots) in by_label {
                // Junction order is `JunctionCall` order (0 = dominant isoform); the
                // junction TSV and the verdict rollup both index into it.
                slots.sort_unstable_by_key(|(ji, _)| *ji);
                let pk = pair_of.get(label).copied();
                let has_junctions = claims.get(label).is_some_and(|js| !js.is_empty());
                // Each junction's edge choice takes its own contig's orientation; a pooled slot
                // (no junction contig) has none.
                let per: Vec<BreakpointStats> = slots
                    .iter()
                    .map(|(ji, acc)| {
                        let o = pk
                            .filter(|_| has_junctions)
                            .and_then(|pk| orient.junction(pk, *ji));
                        compute_breakpoint_stats(acc, index, o)
                    })
                    .collect();
                if has_junctions {
                    junction_stats.insert(label.clone(), per);
                    continue;
                }
                if let Some(mut rep) = per.into_iter().next() {
                    // The pair's summary carries the PAIR's orientation, the one its call is
                    // reported in, so the breakpoints TSV and the calls cannot disagree. That
                    // needs the junctions' verdicts, so it is set after they are judged
                    // (`Orientations::orient_pairs`), before the TSV is written.
                    rep.gene_a_is_5prime = None;
                    breakpoint_stats.insert(label.clone(), rep);
                }
            }
        }
    }

    Ok((breakpoint_stats, junction_stats))
}
