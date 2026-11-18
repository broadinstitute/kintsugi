//! `kintsugi experimental viral-index`: a type-labelled k-mer index of viral genomes
//! (`viral-count`, in `count.rs`, counts a sample's viral molecules per type against it).
//!
//! Research use only. Not validated. The first piece of a viral mode: presence and typing of a
//! virus (HPV first) by exact k-mers that occur in the viral genomes and nowhere in the human
//! reference. Integration-site calling is a later piece.
//!
//! The index keeps every canonical k-mer of every viral record that the reference k-mer filter
//! says is absent from the human reference. Unlike the fusion index, a k-mer shared between
//! records is KEPT: it still says "virus", and each k-mer lists every type that carries it, so a
//! k-mer carried by one type alone types the virus. Several records can be one type (a type's
//! reference genome and its sub-lineages); their k-mers are pooled under the type.
//!
//! Viral genomes are circular by default: the first k-1 bases are appended to each record, so the
//! k-mers that cross the start/end join of the linearised sequence are indexed too (`--linear`
//! turns this off).
//!
//! The filter's error is one-sided (`reference_kmers.rs`): a false positive drops a k-mer that is
//! truly absent from human, never keeps one that is present. The index can lose viral k-mers to
//! it, at the filter's estimated rate, but it cannot gain human ones beyond what the human
//! reference lacks.
//!
//! Isolation: nothing in the fusion or genotype code depends on this module
//! (`tests/sv_isolation.rs` holds the same rule for `src/viral/`).

pub mod count;
pub mod graph;
pub mod junctions;
pub mod report;
pub mod sites;

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::{BufRead, BufReader, Write};
use std::path::Path;

use anyhow::{bail, Context, Result};
use tracing::info;

use crate::cli::ViralIndexArgs;
use crate::reference_kmers::ReferenceKmers;

/// What this command's log and output files say about its status.
pub const RESEARCH_NOTICE: &str = "Research use only. Not validated.";

/// One viral record: its name and sequence (upper or lower case; non-ACGT breaks k-mers).
pub(crate) struct Record {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Per-type counts, for the summary.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub(crate) struct TypeStats {
    pub records: BTreeSet<String>,
    /// Distinct canonical k-mers in the type's records (circular join included unless linear).
    pub distinct: usize,
    /// Of those, how many the human filter reports present (dropped from the index).
    pub human: usize,
    /// Kept in the index.
    pub kept: usize,
    /// Kept k-mers carried by this type alone.
    pub unique: usize,
}

/// The built index: each kept canonical k-mer with the types and records that carry it.
#[derive(Debug, Default)]
pub(crate) struct ViralIndex {
    pub entries: BTreeMap<u64, (BTreeSet<String>, BTreeSet<String>)>,
    pub types: BTreeMap<String, TypeStats>,
}

/// The type a record belongs to: from the map when given, else the record name up to its first
/// `_` (`HPV16_Ref` and `HPV16_A1` are both `HPV16`), else the whole name.
pub(crate) fn type_of(record: &str, map: Option<&HashMap<String, String>>) -> String {
    if let Some(t) = map.and_then(|m| m.get(record)) {
        return t.clone();
    }
    record.split('_').next().unwrap_or(record).to_string()
}

/// Build the index from records. `in_human` answers "is this canonical k-mer in the human
/// reference" (the reference k-mer filter in a run; any predicate in a test).
pub(crate) fn build(
    records: &[Record],
    k: usize,
    circular: bool,
    type_map: Option<&HashMap<String, String>>,
    in_human: impl Fn(u64) -> bool,
) -> ViralIndex {
    let mut all: BTreeMap<u64, (BTreeSet<String>, BTreeSet<String>)> = BTreeMap::new();
    let mut per_type: BTreeMap<String, BTreeSet<u64>> = BTreeMap::new();
    let mut types: BTreeMap<String, TypeStats> = BTreeMap::new();
    for r in records {
        let t = type_of(&r.name, type_map);
        let mut seq = r.seq.clone();
        if circular && seq.len() >= k {
            seq.extend_from_slice(&r.seq[..k - 1]);
        }
        let set = per_type.entry(t.clone()).or_default();
        for (km, _) in crate::kmer::kmer_iter(&seq, k) {
            set.insert(km);
            let e = all.entry(km).or_default();
            e.0.insert(t.clone());
            e.1.insert(r.name.clone());
        }
        types.entry(t).or_default().records.insert(r.name.clone());
    }
    let human: BTreeSet<u64> = all.keys().copied().filter(|&km| in_human(km)).collect();
    all.retain(|km, _| !human.contains(km));
    for (t, set) in &per_type {
        let s = types.entry(t.clone()).or_default();
        s.distinct = set.len();
        s.human = set.iter().filter(|km| human.contains(km)).count();
        s.kept = s.distinct - s.human;
        s.unique = set
            .iter()
            .filter(|km| all.get(km).is_some_and(|(ts, _)| ts.len() == 1))
            .count();
    }
    ViralIndex {
        entries: all,
        types,
    }
}

fn open_text(path: &Path) -> Result<Box<dyn BufRead>> {
    let f =
        std::fs::File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    if path.extension().is_some_and(|e| e == "gz") {
        Ok(Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(
            f,
        ))))
    } else {
        Ok(Box::new(BufReader::new(f)))
    }
}

/// Read a FASTA (plain or gzip). Refuses an empty file, a duplicate record name and a record
/// with no sequence.
pub(crate) fn read_fasta(path: &Path) -> Result<Vec<Record>> {
    let mut out: Vec<Record> = Vec::new();
    let mut seen = BTreeSet::new();
    for line in open_text(path)?.lines() {
        let line = line.with_context(|| format!("failed to read {}", path.display()))?;
        if let Some(h) = line.strip_prefix('>') {
            let name = h.split_whitespace().next().unwrap_or("").to_string();
            if name.is_empty() {
                bail!("{}: a record has no name", path.display());
            }
            if !seen.insert(name.clone()) {
                bail!("{}: record {name} appears twice", path.display());
            }
            out.push(Record {
                name,
                seq: Vec::new(),
            });
        } else if let Some(r) = out.last_mut() {
            r.seq.extend(line.trim().bytes());
        } else if !line.trim().is_empty() {
            bail!("{}: sequence before the first '>' header", path.display());
        }
    }
    if out.is_empty() {
        bail!("{}: no FASTA records", path.display());
    }
    if let Some(r) = out.iter().find(|r| r.seq.is_empty()) {
        bail!("{}: record {} has no sequence", path.display(), r.name);
    }
    Ok(out)
}

/// Read a two-column TSV `record<TAB>type`; `#` lines and blank lines are skipped.
pub(crate) fn read_type_map(path: &Path) -> Result<HashMap<String, String>> {
    let mut m = HashMap::new();
    for (i, line) in open_text(path)?.lines().enumerate() {
        let line = line.with_context(|| format!("failed to read {}", path.display()))?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let mut f = line.split('\t');
        match (f.next(), f.next(), f.next()) {
            (Some(r), Some(t), None) if !r.is_empty() && !t.is_empty() => {
                if m.insert(r.to_string(), t.to_string()).is_some() {
                    bail!("{} line {}: record {r} listed twice", path.display(), i + 1);
                }
            }
            _ => bail!(
                "{} line {}: expected two tab-separated columns, record and type",
                path.display(),
                i + 1
            ),
        }
    }
    Ok(m)
}

fn decode(km: u64, k: usize) -> String {
    (0..k)
        .map(|i| b"ACGT"[((km >> (2 * (k - 1 - i))) & 3) as usize] as char)
        .collect()
}

/// Read filters a `samtools view` step recorded in the BAM header applied before this run: one
/// line per such step, with only its filtering options (`-f`, `-F`, `-G`, `-q`, and `-L`, `-N`,
/// `-e` named without their argument, which can be a path or a sample name). Steps that filter
/// nothing are left out.
pub(crate) fn input_filters(header_text: &str) -> Vec<String> {
    let mut out = Vec::new();
    for line in header_text.lines().filter(|l| l.starts_with("@PG")) {
        let Some(cl) = line.split('\t').find_map(|f| f.strip_prefix("CL:")) else {
            continue;
        };
        let toks: Vec<&str> = cl.split_whitespace().collect();
        let Some(v) = toks
            .windows(2)
            .position(|w| w[0].ends_with("samtools") && w[1] == "view")
        else {
            continue;
        };
        let mut kept: Vec<String> = Vec::new();
        let mut i = v + 2;
        while i < toks.len() {
            let t = toks[i];
            match t {
                "-f" | "-F" | "-G" | "-q" | "--min-MQ" | "--require-flags" | "--excl-flags" => {
                    if let Some(val) = toks.get(i + 1) {
                        kept.push(format!("{t} {val}"));
                    }
                    i += 2;
                    continue;
                }
                "-L" | "--target-file" => kept.push(format!("{t} <regions file>")),
                "-N" | "--qname-file" => kept.push(format!("{t} <read-name list>")),
                "-e" | "--expr" => kept.push(format!("{t} <expression>")),
                _ => {}
            }
            i += 1;
        }
        if !kept.is_empty() {
            out.push(format!("samtools view {}", kept.join(" ")));
        }
    }
    out
}

/// Totals over the reads a viral command scans.
#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct ReadTotals {
    /// Calling records (not secondary, supplementary, duplicate-flagged or QC-fail).
    pub records: u64,
    /// Fragments among them (read 1 of a pair, or an unpaired read).
    pub fragments: u64,
    /// Duplicate-flagged or QC-fail records skipped.
    pub skipped: u64,
}

/// Seconds between scan progress lines.
const PROGRESS_SECS: f64 = 30.0;

/// One pass over a BAM/CRAM: every calling record's name, sequence and whether it is paired go
/// to `f`, with a progress line every [`PROGRESS_SECS`]. Secondary and
/// supplementary records are the aligner's copies and are skipped silently; duplicate-flagged
/// and QC-fail records are skipped and counted. Shared by every viral command, so a combined run
/// sees exactly the reads each separate command sees.
pub(crate) fn scan_bam(
    bam: &Path,
    reference: Option<&Path>,
    mut f: impl FnMut(&[u8], &[u8], bool),
) -> Result<ReadTotals> {
    use rust_htslib::bam::Read as _;
    crate::input_check::require_complete(bam, "--bam")?;
    crate::reads_input::require_reference(bam, "--bam", reference)?;
    let mut reader = crate::reads_input::open(bam, reference)?;
    let mut rec = rust_htslib::bam::Record::new();
    let mut t = ReadTotals::default();
    // Progress every PROGRESS_SECS: records read, and for a BAM the share of the file read (the
    // high 48 bits of the BGZF virtual offset are the compressed byte position; a CRAM's are
    // not, so a CRAM reports throughput only).
    let is_bam = bam
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("bam"));
    let bytes_total = std::fs::metadata(bam).map(|m| m.len()).unwrap_or(0);
    let start = std::time::Instant::now();
    let mut next_log = PROGRESS_SECS;
    let mut seen: u64 = 0;
    while let Some(r) = reader.read(&mut rec) {
        r.context("BAM read failed")?;
        seen += 1;
        if seen.is_multiple_of(100_000) {
            let secs = start.elapsed().as_secs_f64();
            if secs >= next_log {
                next_log = secs + PROGRESS_SECS;
                let per_sec = (seen as f64 / secs) as u64;
                let frac = (is_bam && bytes_total > 0)
                    .then(|| ((reader.tell() >> 16) as f64 / bytes_total as f64).clamp(0.0, 1.0));
                match frac {
                    Some(f) if f > 0.0 => tracing::info!(
                        records = seen,
                        percent = format!("{:.1}", 100.0 * f),
                        eta_min = format!("{:.1}", secs * (1.0 - f) / f / 60.0),
                        records_per_sec = per_sec,
                        "viral scan progress"
                    ),
                    _ => tracing::info!(
                        records = seen,
                        records_per_sec = per_sec,
                        "viral scan progress"
                    ),
                }
            }
        }
        let flags = rec.flags();
        if flags & crate::read_policy::ALIGNER_COPY != 0 {
            continue;
        }
        if !crate::read_policy::ReadPolicy::default().is_calling_read(flags) {
            t.skipped += 1;
            continue;
        }
        t.records += 1;
        if flags & 0x1 == 0 || flags & 0x40 != 0 {
            t.fragments += 1;
        }
        f(rec.qname(), &rec.seq().as_bytes(), flags & 0x1 != 0);
    }
    Ok(t)
}

/// Run `kintsugi experimental viral`: typing and junctions from one pass over the BAM, with the
/// same per-read code and writers as `viral-count` and `viral-junctions`. It also measures
/// per-base depth along each type's record, which the separate commands do not, and uses it: the
/// typing table's `covered` column and `low_coverage` call, and the junction labels that need
/// depth (`viral_variant` for a gap the sample's genome lacks, `viral_foldback`).
pub fn run_viral(args: &crate::cli::ViralArgs) -> Result<()> {
    tracing::warn!("kintsugi experimental viral: {RESEARCH_NOTICE}");
    let idx = count::load_index(&args.index)?;
    let pos = junctions::load_positions(&idx, &args.viral_fasta, args.type_map.as_deref())?;
    let rules = count::TypingRules {
        block: args.min_kmer_block,
        ratio: args.min_type_ratio,
        min_type_molecules: args.min_type_molecules,
        min_lineage_molecules: args.min_lineage_molecules,
        min_covered: args.min_type_covered,
    };
    let js = junctions::JunctionSettings {
        block: args.min_kmer_block,
        min_foreign: args.min_foreign,
        partner_prefix: args.partner_prefix,
    };
    let mut typing = count::TypingAcc::new(idx.types.len(), rules.ratio);
    let mut joins = junctions::JunctionAcc::default();
    // per-base depth: for the report's tracks, and to tell a gap the sample's genome lacks from a
    // rearrangement among its copies
    let mut cov = Some(report::CoverageAcc::new(&pos));
    let mut rec_cov = report::RecordCoverage::new(
        &read_fasta(&args.viral_fasta)?,
        idx.k,
        |name| {
            idx.records
                .iter()
                .position(|r| r == name)
                .map(|r| idx.record_type[r])
        },
        |km, t| idx.kmers.get(&km).is_some_and(|ts| ts.as_slice() == [t]),
    );
    let mut sampler = args
        .html_report
        .as_ref()
        .map(|_| report::TypeSampler::new(idx.types.len(), rules.block, report::TYPE_SAMPLE));
    let totals = scan_bam(&args.bam, args.reference.as_deref(), |q, s, paired| {
        let runs = typing.observe_runs(&idx, rules.block, q, s, paired);
        if let Some(sm) = sampler.as_mut() {
            sm.observe(&pos, idx.k, q, s, &runs);
        }
        joins.observe(&idx, &pos, &js, q, s);
        if let Some(c) = cov.as_mut() {
            c.observe(&idx, &pos, s);
        }
        rec_cov.observe(s);
    })?;
    let mut table = count::tally(&idx, &typing, totals.fragments, &rules);
    // how much of each type's genome the reads cover: on its best-matching record (a lineage, in
    // its own coordinates), else on its position record
    count::apply_coverage(
        &mut table,
        |r| {
            r.best_record
                .as_deref()
                .and_then(|b| rec_cov.covered(b))
                .or_else(|| {
                    cov.as_ref().and_then(|c| {
                        let d = c.depth(r.type_id);
                        (!d.is_empty())
                            .then(|| d.iter().filter(|&&x| x > 0).count() as f64 / d.len() as f64)
                    })
                })
        },
        rules.min_covered,
    );
    count::write_typing_table(
        &table,
        &totals,
        &args.sample_id,
        &rules,
        &args.typing_output,
    )?;
    let evidence = if args.html_report.is_some() {
        report::EVIDENCE_ROWS
    } else {
        0
    };
    let mut jrows = junctions::junction_rows(
        &idx,
        &pos,
        &joins,
        totals.records,
        args.reference_positions.as_deref(),
        args.reference_kmers.as_deref(),
        args.reference.as_deref(),
        evidence,
    )?;
    let mut graphs: Vec<graph::Graph> = Vec::new();
    if let Some(c) = &cov {
        let depth = |ty: &str| {
            idx.types
                .iter()
                .position(|x| x == ty)
                .map(|t| c.depth(t as u16))
        };
        junctions::mark_fixed_gaps(&mut jrows, depth);
        junctions::mark_foldbacks(&mut jrows, depth);
        // segments, links and paths: for the graph TSV and the report's reconstruction section
        if args.graph_output.is_some() || args.html_report.is_some() {
            let detected: Vec<String> = table
                .rows
                .iter()
                .filter(|r| r.call == "detected")
                .map(|r| r.ty.clone())
                .collect();
            graphs = graph::build(
                &jrows,
                &detected,
                args.event_min_molecules,
                args.graph_min_fraction,
                depth,
            );
        }
        if let Some(p) = &args.graph_output {
            graph::write_graph_table(
                &graphs,
                &args.sample_id,
                args.event_min_molecules,
                args.graph_min_fraction,
                p,
            )?;
        }
    }
    junctions::write_junctions_table(
        &jrows,
        totals.records,
        joins.joined_reads(),
        joins.adapter_trimmed(),
        &args.sample_id,
        &js,
        &args.junctions_output,
    )?;
    let sites = sites::group_sites(&jrows, args.site_window);
    if let Some(p) = &args.sites_output {
        sites::write_sites_table(&sites, &args.sample_id, args.site_window, p)?;
    }
    if let (Some(path), Some(cov)) = (&args.html_report, &cov) {
        let tracks = report::tracks(&table, cov, &pos);
        let detected: Vec<String> = table
            .rows
            .iter()
            .filter(|r| r.call == "detected")
            .map(|r| r.ty.clone())
            .collect();
        let type_reads = sampler
            .take()
            .map(|s| s.for_types(&idx.types, &detected))
            .unwrap_or_default();
        let filters = {
            use rust_htslib::bam::Read as _;
            let r = crate::reads_input::open(&args.bam, args.reference.as_deref())?;
            input_filters(&String::from_utf8_lossy(r.header().as_bytes()))
        };
        let records: std::collections::BTreeMap<String, (String, u32)> = idx
            .types
            .iter()
            .enumerate()
            .filter(|&(t, _)| pos.lengths[t] > 0)
            .map(|(t, ty)| (ty.clone(), (pos.records[t].clone(), pos.lengths[t])))
            .collect();
        let viral_genes = match &args.viral_genes {
            Some(p) => sites::read_viral_genes(p)?,
            None => Default::default(),
        };
        let views = sites::views(
            &sites,
            &records,
            &viral_genes,
            args.cytobands.as_deref(),
            args.gene_annotation.as_deref(),
            args.site_view_min_molecules,
            args.site_views,
        )?;
        // seeds for describing a contig's viral side past where it follows its record
        let seeds = junctions::ViralSeeds::new(&pos);
        // each drawn join's contig, built here for joins past the evidence rows
        let mut views = views;
        for v in &mut views {
            let drawn: Vec<(u32, &'static str)> = v
                .drawn_joins()
                .map(|j| (j.viral_wall, j.partner_side))
                .collect();
            v.drawn = drawn
                .into_iter()
                .filter_map(|(w, side)| {
                    junctions::row_with_contig(&jrows, &idx, &pos, &joins, &v.ty, w, side, &seeds)
                })
                .collect();
        }
        // joins that could not be placed (no site), strongest first: every one with at least
        // the listing floor of molecules, so none drops out of the report's counts; the first
        // --site-views carry their contig (the reads across the join), the rest are listed
        // without one
        let mut unplaced: Vec<junctions::JunctionRow> = jrows
            .iter()
            .filter(|r| {
                !matches!(
                    r.partner_class,
                    "placed" | "viral_variant" | "viral_foldback" | "viral_splice"
                ) && r.molecules >= args.site_view_min_molecules
            })
            .enumerate()
            .map(|(i, r)| {
                if i < args.site_views {
                    junctions::row_with_contig(
                        &jrows,
                        &idx,
                        &pos,
                        &joins,
                        &r.ty,
                        r.viral_wall,
                        r.partner_side,
                        &seeds,
                    )
                    .unwrap_or_else(|| r.clone())
                } else {
                    let mut r = r.clone();
                    r.contig = None;
                    r
                }
            })
            .collect();
        // a drawn contig's stretch past its viral genome: where it is human, name it
        junctions::place_rests(
            unplaced
                .iter_mut()
                .chain(views.iter_mut().flat_map(|v| v.drawn.iter_mut())),
            args.reference_positions.as_deref(),
            idx.k,
            &seeds,
            &pos,
            &idx.types,
        )?;
        // joins with no human position under the listing floor: counted, not listed
        let unplaced_unlisted = jrows
            .iter()
            .filter(|r| {
                !matches!(
                    r.partner_class,
                    "placed" | "viral_variant" | "viral_foldback" | "viral_splice"
                ) && r.molecules < args.site_view_min_molecules
            })
            .count();
        // the viral genome read through a variant next to the wall: not joins, listed apart
        let variants: Vec<junctions::JunctionRow> = jrows
            .iter()
            .filter(|r| r.partner_class == "viral_variant")
            .map(|r| junctions::JunctionRow {
                contig: None,
                ..r.clone()
            })
            .collect();
        // each type's position record, length and genes, for drawing the viral genome
        let genomes: std::collections::BTreeMap<String, report::Genome> = records
            .iter()
            .map(|(ty, (rec, len))| {
                (
                    ty.clone(),
                    report::Genome {
                        record: rec.clone(),
                        length: *len,
                        genes: viral_genes.get(rec).cloned().unwrap_or_default(),
                    },
                )
            })
            .collect();
        report::write_report(
            path,
            &args.sample_id,
            &totals,
            &table,
            &rules,
            tracks,
            report::Joins {
                joined_reads: joins.joined_reads(),
                adapter_trimmed: joins.adapter_trimmed(),
                rows: &jrows,
                placement: args.reference_positions.is_some(),
                sites: &sites,
                site_window: args.site_window,
                views: &views,
                unplaced: &unplaced,
                genomes: &genomes,
                input_filters: &filters,
                event_min_molecules: args.event_min_molecules,
                listing_min_molecules: args.site_view_min_molecules,
                type_reads: &type_reads,
                unplaced_unlisted,
                variants: &variants,
                foldbacks: jrows
                    .iter()
                    .filter(|r| r.partner_class == "viral_foldback")
                    .count(),
                splices: jrows
                    .iter()
                    .filter(|r| r.partner_class == "viral_splice")
                    .count(),
                contig_views: args.site_views,
                gene_annotation: args.gene_annotation.is_some(),
                graphs: &graphs,
                partner_prefix: args.partner_prefix,
            },
            &args.index,
            &args.viral_fasta,
        )?;
    }
    Ok(())
}

/// Run `kintsugi experimental viral-index`.
pub fn run_viral_index(args: &ViralIndexArgs) -> Result<()> {
    tracing::warn!("kintsugi experimental viral-index: {RESEARCH_NOTICE}");
    let k = args.kmer_size;
    if !(1..=31).contains(&k) || k.is_multiple_of(2) {
        bail!("--kmer-size must be odd and 1 to 31 (got {k})");
    }
    let records = read_fasta(&args.viral_fasta)?;
    let type_map = args.type_map.as_deref().map(read_type_map).transpose()?;
    if let Some(m) = &type_map {
        let names: BTreeSet<&str> = records.iter().map(|r| r.name.as_str()).collect();
        let unknown: Vec<&String> = m.keys().filter(|r| !names.contains(r.as_str())).collect();
        if !unknown.is_empty() {
            bail!("--type-map names records not in --viral-fasta: {unknown:?}");
        }
    }
    let rk = ReferenceKmers::open(&args.reference_kmers, k as u8)?;
    let fasta_digest = crate::file_digest::sha256_file(&args.viral_fasta)?;
    let rk_digest = crate::file_digest::sha256_file(&args.reference_kmers)?;
    let idx = build(&records, k, !args.linear, type_map.as_ref(), |km| {
        rk.contains(km)
    });
    info!(
        records = records.len(),
        types = idx.types.len(),
        kmers = idx.entries.len(),
        "viral index built"
    );

    let header = format!(
        "# kintsugi experimental viral-index v{}: {RESEARCH_NOTICE}\n\
         # k={k} circular={} viral_fasta_sha256={} reference_kmers_sha256={} reference_kmers_est_fpr={:.6}\n",
        env!("CARGO_PKG_VERSION"),
        !args.linear,
        fasta_digest.sha256,
        rk_digest.sha256,
        rk.est_fpr()
    );
    let mut w = crate::out_file::OutFile::create(&args.output)?;
    w.write_all(header.as_bytes())?;
    writeln!(w, "kmer\ttypes\tn_types\trecords")?;
    for (km, (ts, rs)) in &idx.entries {
        let ts: Vec<&str> = ts.iter().map(String::as_str).collect();
        let rs: Vec<&str> = rs.iter().map(String::as_str).collect();
        writeln!(
            w,
            "{}\t{}\t{}\t{}",
            decode(*km, k),
            ts.join(","),
            ts.len(),
            rs.join(",")
        )?;
    }
    w.commit()?;

    if let Some(p) = &args.summary_output {
        let mut w = crate::out_file::OutFile::create(p)?;
        w.write_all(header.as_bytes())?;
        writeln!(
            w,
            "type\trecords\tdistinct_kmers\tin_human\tkept\ttype_unique"
        )?;
        for (t, s) in &idx.types {
            let rs: Vec<&str> = s.records.iter().map(String::as_str).collect();
            writeln!(
                w,
                "{t}\t{}\t{}\t{}\t{}\t{}",
                rs.join(","),
                s.distinct,
                s.human,
                s.kept,
                s.unique
            )?;
        }
        w.commit()?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(name: &str, seq: &str) -> Record {
        Record {
            name: name.into(),
            seq: seq.as_bytes().to_vec(),
        }
    }

    fn kmers(seq: &str, k: usize) -> BTreeSet<u64> {
        crate::kmer::kmer_iter(seq.as_bytes(), k)
            .map(|(km, _)| km)
            .collect()
    }

    #[test]
    fn type_is_the_name_before_the_first_underscore_unless_mapped() {
        assert_eq!(type_of("HPV16_Ref", None), "HPV16");
        assert_eq!(type_of("HPV16_A1", None), "HPV16");
        assert_eq!(type_of("plain", None), "plain");
        let m: HashMap<String, String> = [("HPV16_A1".to_string(), "lineageA".to_string())].into();
        assert_eq!(type_of("HPV16_A1", Some(&m)), "lineageA");
        assert_eq!(type_of("HPV18_Ref", Some(&m)), "HPV18");
    }

    #[test]
    fn a_circular_record_indexes_the_kmers_across_its_start_end_join() {
        let k = 5;
        let s = "ACGTTGCAAGGT";
        let lin = build(&[rec("V1_Ref", s)], k, false, None, |_| false);
        let circ = build(&[rec("V1_Ref", s)], k, true, None, |_| false);
        let join = kmers(&format!("{}{}", &s[s.len() - (k - 1)..], &s[..k - 1]), k);
        assert!(join.iter().all(|km| circ.entries.contains_key(km)));
        assert_eq!(
            circ.entries.len(),
            kmers(&format!("{s}{}", &s[..k - 1]), k).len()
        );
        assert_eq!(lin.entries.len(), kmers(s, k).len());
        assert!(circ.entries.len() > lin.entries.len());
    }

    #[test]
    fn kmers_the_human_filter_reports_are_dropped_and_counted() {
        let k = 5;
        let s = "ACGTTGCAAGGTCCA";
        let all = kmers(s, k);
        let drop: BTreeSet<u64> = all.iter().copied().take(3).collect();
        let idx = build(&[rec("V1_Ref", s)], k, false, None, |km| drop.contains(&km));
        assert!(drop.iter().all(|km| !idx.entries.contains_key(km)));
        let t = &idx.types["V1"];
        assert_eq!((t.distinct, t.human, t.kept), (all.len(), 3, all.len() - 3));
    }

    #[test]
    fn records_of_one_type_pool_and_shared_kmers_are_kept_with_every_type() {
        let k = 5;
        // V1_Ref and V1_A2 are one type; V2_Ref shares one stretch with V1.
        let shared = "GATTACAG";
        let v1 = format!("CCCCA{shared}TTTTG");
        let v1b = format!("CCCCA{shared}TTATG");
        let v2 = format!("AGAGA{shared}CTCTC");
        let idx = build(
            &[rec("V1_Ref", &v1), rec("V1_A2", &v1b), rec("V2_Ref", &v2)],
            k,
            false,
            None,
            |_| false,
        );
        assert_eq!(idx.types.len(), 2);
        assert_eq!(
            idx.types["V1"].records,
            ["V1_A2", "V1_Ref"].iter().map(|s| s.to_string()).collect()
        );
        for km in kmers(shared, k) {
            let (ts, _) = &idx.entries[&km];
            assert_eq!(ts.len(), 2, "a shared k-mer is kept with both types");
        }
        // Expected counts from the sequences alone, not from the index: the flanks can share a
        // k-mer across the stretch's edge too (here `AGATT`), so "shared" is the intersection.
        let v1_set: BTreeSet<u64> = kmers(&v1, k).union(&kmers(&v1b, k)).copied().collect();
        let v2_set = kmers(&v2, k);
        let both: BTreeSet<u64> = v1_set.intersection(&v2_set).copied().collect();
        assert!(kmers(shared, k).is_subset(&both));
        for km in &both {
            assert_eq!(idx.entries[km].0.len(), 2);
        }
        let t = &idx.types["V1"];
        assert_eq!(t.distinct, v1_set.len());
        assert_eq!(t.unique, v1_set.len() - both.len());
        assert_eq!(t.kept, t.unique + both.len());
        assert_eq!(idx.types["V2"].unique, v2_set.len() - both.len());
    }

    #[test]
    fn decode_spells_the_canonical_kmer() {
        let k = 7;
        for (km, _) in crate::kmer::kmer_iter(b"ACGTTGCAAGG", k) {
            let s = decode(km, k);
            let back: BTreeSet<u64> = kmers(&s, k);
            assert_eq!(back.into_iter().next(), Some(km));
        }
    }

    #[test]
    fn input_filters_name_only_the_filtering_options() {
        let h = "@HD\tVN:1.6\n@PG\tID:samtools\tPN:samtools\tCL:samtools view -f 2 -q 1 -bh -o temp.bam /mnt/x/SAMPLE.bam\n\
                 @PG\tID:samtools.1\tCL:samtools view -b -N ^fail.txt -o out.bam temp.bam\n\
                 @PG\tID:samtools.2\tCL:samtools sort -o s.bam -@ 7 out.bam\n\
                 @PG\tID:samtools.3\tCL:/usr/bin/samtools view -h in.bam\n";
        assert_eq!(
            input_filters(h),
            vec![
                "samtools view -f 2 -q 1",
                "samtools view -N <read-name list>"
            ]
        );
        assert!(input_filters("@HD\tVN:1.6\n").is_empty());
    }
}
