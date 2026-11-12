//! The run record (`<stem>.run_record.json`, v0.1.31 decisions 1-9): one file stating what the run
//! read and what it found, as facts. It carries no verdict and no report wording: whoever runs
//! Kintsugi decides what the facts mean.
//!
//! Everything in it is copied from a measurement the run already made, never recomputed: the
//! software and artifact identities from the provenance, the input's SHA-256 from
//! [`crate::file_digest`], the coverage numbers from the QC JSON's own values
//! ([`super::coverage`]), one summary row per PASS call from the calls rows the parquet is written
//! from, and the limits from [`super::limits`]. docs/OUTPUTS.md, "Run record", documents every
//! field; a test holds the two together.

use std::collections::BTreeMap;
use std::path::Path;

use anyhow::{Context, Result};
use serde::Serialize;

use super::emit::CallRow;

/// The record's format version: raised whenever a field is renamed, removed or changes meaning.
pub(crate) const RECORD_FORMAT: u32 = 1;

/// The build that ran, as the provenance records it.
#[derive(Serialize, Debug, PartialEq)]
pub(crate) struct Software {
    version: String,
    commit: String,
    dirty: String,
}

/// One PASS call, summarised from its calls row.
#[derive(Serialize, Debug, PartialEq)]
pub(crate) struct CallSummary {
    /// The call's row in the calls parquet (0-based) and the calls TSV (its data rows, in order).
    row: usize,
    gene_a: String,
    gene_b: String,
    chrom_a: String,
    chrom_b: String,
    /// The class that carries the call, and every class that found the pair.
    call_class: &'static str,
    call_classes: Vec<&'static str>,
    partner_order: String,
    supporting_fragments: i32,
    bridge_ids: Vec<String>,
    bridge_molecules: Option<usize>,
    named_id: Option<String>,
    named_molecules: Option<usize>,
    /// The representative junction's arms identified by panel-unique k-mers only (gene certain,
    /// locus not; docs/LIMITATIONS.md L6): the genes, or none.
    panel_unique_arm: Vec<String>,
    /// Facts about the call a reader should not miss, from the calls row: `reciprocal`
    /// (both orders observed), `named_thin_margin`, `orientation_conflict`, `panel_unique_arm`.
    flags: Vec<&'static str>,
    /// Every end of the call's PASS VCF records, as the VCF writes them (`vcf::CallEnd`): its
    /// junctions' records, its bridges' arms and its named record. `null` when the run had no
    /// `--reference` (no VCF records exist to copy); `[]` for a PASS call the VCF holds no call
    /// record for (qc.json `n_pass_calls_without_vcf_record`).
    breakpoints: Option<Vec<super::vcf::CallEnd>>,
}

/// The run record.
#[derive(Serialize, Debug)]
pub(crate) struct RunRecord<'a> {
    record_format: u32,
    kintsugi: Software,
    sample_id: String,
    /// The input files as read: path as given, size and SHA-256 of the bytes.
    inputs: &'a [crate::file_digest::FileDigest],
    /// The loaded artifacts' identities and the run's identity checks, copied from the
    /// provenance.
    artifacts: BTreeMap<String, String>,
    /// The provenance sidecar written beside the calls parquet (`<stem>.provenance.json`).
    provenance: String,
    coverage: &'a super::coverage::Coverage,
    /// PASS calls by carrying class.
    n_calls: BTreeMap<&'static str, usize>,
    /// One entry per PASS calls row, in row order.
    calls: Vec<CallSummary>,
    limits: super::limits::Limits,
    /// Every other file the run wrote, measured after it was complete: path as given, size and
    /// SHA-256 (the manifest). The record is written last and does not list itself.
    outputs: &'a [crate::file_digest::FileDigest],
}

/// Provenance keys that identify an artifact or record an identity check.
fn is_artifact_key(k: &str) -> bool {
    ["index_", "reference_kmers_", "reference_positions_"]
        .iter()
        .any(|p| k.starts_with(p))
        || matches!(
            k,
            "input_index"
                | "input_reference"
                | "reference_content"
                | "bam_assembly"
                | "bam_content"
                | "assembly_check"
                | "content_check"
                | "content_digest"
        )
}

/// One PASS row's summary. `panel_unique` is the pair-path record's representative-junction label
/// (`fusion_junctions::panel_unique_label`), when the row has a pair-path record.
fn summarise(
    row: usize,
    r: &CallRow,
    panel_unique: Option<&str>,
    breakpoints: Option<Vec<super::vcf::CallEnd>>,
) -> CallSummary {
    let panel_unique_arm: Vec<String> = match panel_unique {
        Some(l) if l != "NA" && l != "none" => l.split(',').map(String::from).collect(),
        _ => Vec::new(),
    };
    let mut flags = Vec::new();
    if r.partner_order == "reciprocal" {
        flags.push("reciprocal");
    }
    if r.named.as_ref().is_some_and(|n| n.thin_margin) {
        flags.push("named_thin_margin");
    }
    if r.orientation_conflict == Some(true) {
        flags.push("orientation_conflict");
    }
    if !panel_unique_arm.is_empty() {
        flags.push("panel_unique_arm");
    }
    CallSummary {
        row,
        gene_a: r.gene_a.clone(),
        gene_b: r.gene_b.clone(),
        chrom_a: r.chrom_a.clone(),
        chrom_b: r.chrom_b.clone(),
        call_class: r.call_class.as_str(),
        call_classes: r.call_classes.iter().map(|c| c.as_str()).collect(),
        partner_order: r.partner_order.clone(),
        supporting_fragments: r.supporting_fragments,
        bridge_ids: r.bridge_ids.clone(),
        bridge_molecules: r.bridge.as_ref().map(|b| b.n_molecules),
        named_id: r.named.as_ref().map(|n| n.id.clone()),
        named_molecules: r.named.as_ref().map(|n| n.n_molecules),
        panel_unique_arm,
        flags,
        breakpoints,
    }
}

/// The ends among `ends` that belong to call row `r`: the junction records of its gene pair
/// (`KS_GENES`, the canonical pair label), and the records of its bridges and its named call (by
/// `EVENT`).
fn ends_of(r: &CallRow, label: &str, ends: &[super::vcf::CallEnd]) -> Vec<super::vcf::CallEnd> {
    ends.iter()
        .filter(|e| {
            (e.kind == "junction" && e.genes == label)
                || r.bridge_ids.contains(&e.event)
                || r.named.as_ref().is_some_and(|n| n.id == e.event)
        })
        .cloned()
        .collect()
}

/// Everything the record copies, gathered by `detect_fusions` once every other output is written.
pub(crate) struct RecordInputs<'a> {
    pub(crate) provenance: &'a [(String, String)],
    pub(crate) inputs: &'a [crate::file_digest::FileDigest],
    pub(crate) coverage: &'a super::coverage::Coverage,
    pub(crate) call_rows: &'a [CallRow],
    /// Per pair-path record (`CallRow::record`), its representative junction's panel-unique label.
    pub(crate) panel_unique: &'a [String],
    pub(crate) provenance_path: &'a Path,
    /// The VCF's PASS call ends (`vcf::VcfBuild::pass_call_ends`); `None` without `--reference`.
    pub(crate) call_ends: Option<&'a [super::vcf::CallEnd]>,
    /// The index's gene names, for each row's canonical pair label.
    pub(crate) gene_names: &'a [String],
    /// Every other file the run wrote, digested ([`manifest`]).
    pub(crate) outputs: &'a [crate::file_digest::FileDigest],
}

/// The manifest: every file the run wrote (`run_paths::named_outputs`) that exists as a regular
/// file now, digested, except the run record itself and the `--fastq` import's temporary BAM
/// (removed when the run ends). An output that was given but legitimately not written (the named
/// breakends TSV when naming is off) is absent; one written to a special file (`/dev/null`) is
/// not a file and is not listed.
pub(crate) fn manifest(
    args: &crate::cli::FusionsArgs,
) -> Result<Vec<crate::file_digest::FileDigest>> {
    use crate::run_paths::NamedBy;
    crate::run_paths::named_outputs(args)
        .into_iter()
        .filter(|(n, p)| {
            !matches!(
                n,
                NamedBy::Sidecar("run_record.json") | NamedBy::Sidecar("fastq_import.tmp.bam")
            ) && std::fs::metadata(p).is_ok_and(|m| m.is_file())
        })
        .map(|(_, p)| crate::file_digest::sha256_file(&p))
        .collect()
}

pub(crate) fn build<'a>(x: &RecordInputs<'a>) -> RunRecord<'a> {
    let p: BTreeMap<&str, &str> = x
        .provenance
        .iter()
        .map(|(k, v)| (k.as_str(), v.as_str()))
        .collect();
    let get = |k: &str| p.get(k).map(|v| v.to_string()).unwrap_or_default();
    let calls: Vec<CallSummary> = x
        .call_rows
        .iter()
        .enumerate()
        .filter(|(_, r)| r.filter == "PASS")
        .map(|(i, r)| {
            let pu = r
                .record
                .and_then(|j| x.panel_unique.get(j))
                .map(String::as_str);
            let label = super::fusion_pair_label(r.pair_key, x.gene_names);
            summarise(i, r, pu, x.call_ends.map(|e| ends_of(r, &label, e)))
        })
        .collect();
    let mut n_calls: BTreeMap<&'static str, usize> =
        ["pair", "bridged", "named_breakend"].map(|c| (c, 0)).into();
    for c in &calls {
        *n_calls.entry(c.call_class).or_default() += 1;
    }
    RunRecord {
        record_format: RECORD_FORMAT,
        kintsugi: Software {
            version: get("kintsugi_version"),
            commit: get("kintsugi_commit"),
            dirty: get("kintsugi_dirty"),
        },
        sample_id: get("sample_id"),
        inputs: x.inputs,
        artifacts: x
            .provenance
            .iter()
            .filter(|(k, _)| is_artifact_key(k))
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect(),
        provenance: x
            .provenance_path
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default(),
        coverage: x.coverage,
        n_calls,
        calls,
        limits: super::limits::build(x.provenance),
        outputs: x.outputs,
    }
}

/// Write the record to `path` (complete or absent, as every output).
pub(crate) fn write(record: &RunRecord, path: &Path) -> Result<()> {
    let mut f = crate::out_file::OutFile::create(path)
        .with_context(|| format!("failed to create the run record: {}", path.display()))?;
    serde_json::to_writer_pretty(&mut f, record).context("failed to serialize the run record")?;
    std::io::Write::write_all(&mut f, b"\n")?;
    f.commit()
}

#[cfg(test)]
mod tests {
    use super::*;

    const OUTPUTS_DOC: &str = include_str!("../../docs/OUTPUTS.md");

    /// The first-column names of each table in docs/OUTPUTS.md's "Run record" section, in order of
    /// the tables: a cell naming several fields (`gene_a`, `gene_b`) gives each.
    fn doc_tables() -> Vec<Vec<String>> {
        let sec = OUTPUTS_DOC
            .split("\n## Run record (`<stem>.run_record.json`)\n")
            .nth(1)
            .expect("docs/OUTPUTS.md has a Run record section");
        let sec = sec.split("\n## ").next().unwrap();
        let mut tables = Vec::new();
        let mut cur: Vec<String> = Vec::new();
        for l in sec.lines() {
            if l.starts_with("| `") {
                let cell = l.split('|').nth(1).unwrap();
                cur.extend(
                    cell.split(',')
                        .map(|c| c.trim().trim_matches('`').to_string()),
                );
            } else if !cur.is_empty() && !l.starts_with('|') {
                tables.push(std::mem::take(&mut cur));
            }
        }
        if !cur.is_empty() {
            tables.push(cur);
        }
        tables
    }

    fn keys(v: &serde_json::Value) -> Vec<String> {
        v.as_object().unwrap().keys().cloned().collect()
    }

    /// Every field the record, a call summary and the limits serialize is documented, and the
    /// documentation names no field they do not have.
    #[test]
    fn the_run_record_fields_match_docs_outputs() {
        let cov = super::super::coverage::finish(
            &Default::default(),
            super::super::coverage::ScanTotals {
                records: 0,
                on_target_reads: 0,
                source_fragments: 0,
                source_raw_fragments: 0,
                duplicate_flags_on_consensus: false,
            },
            std::iter::empty(),
            &[],
        );
        let rec = build(&RecordInputs {
            provenance: &[],
            inputs: &[],
            coverage: &cov,
            call_rows: &[],
            panel_unique: &[],
            provenance_path: Path::new("x.provenance.json"),
            call_ends: None,
            gene_names: &[],
            outputs: &[],
        });
        let v = serde_json::to_value(&rec).unwrap();
        let call = serde_json::to_value(CallSummary {
            row: 0,
            gene_a: String::new(),
            gene_b: String::new(),
            chrom_a: String::new(),
            chrom_b: String::new(),
            call_class: "pair",
            call_classes: vec![],
            partner_order: String::new(),
            supporting_fragments: 0,
            bridge_ids: vec![],
            bridge_molecules: None,
            named_id: None,
            named_molecules: None,
            panel_unique_arm: vec![],
            flags: vec![],
            breakpoints: None,
        })
        .unwrap();
        let sorted = |mut x: Vec<String>| {
            x.sort();
            x
        };
        let t = doc_tables();
        assert_eq!(t.len(), 3, "the record, calls and limits tables");
        assert_eq!(sorted(t[0].clone()), sorted(keys(&v)), "top-level fields");
        assert_eq!(sorted(t[1].clone()), sorted(keys(&call)), "calls fields");
        assert_eq!(
            sorted(t[2].clone()),
            sorted(keys(&v["limits"])),
            "limits fields"
        );
    }
}
