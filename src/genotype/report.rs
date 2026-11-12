//! The genotype HTML report: one self-contained page per scanned sample — a monitoring
//! readout meant to be read (and printed) as a follow-up answer.
//!
//! Same construction as the fusion report: a JSON `REPORT` object embedded into a
//! template via `include_str!`, so the page needs no server and carries its own data.
//! The numbers come from the SAME [`super::Summary`] the results TSV prints — one
//! derivation, two renderings.

use anyhow::{Context, Result};
use serde::Serialize;

#[derive(Serialize)]
struct ReadJson {
    mate: u8,
    seq: String,
    /// (run, run_pos, read_pos) per matched k-mer.
    matches: Vec<(usize, usize, usize)>,
}

#[derive(Serialize)]
struct FragmentJson {
    qname: String,
    max_block: usize,
    qualifies: bool,
    n_kmers: usize,
    /// Corroborating mate: (side 0=A/1=B, arm k-mers). Absent without one.
    #[serde(skip_serializing_if = "Option::is_none")]
    mate_arm: Option<(u8, u32)>,
    reads: Vec<ReadJson>,
}

#[derive(Serialize)]
struct SideJson {
    label: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    chrom: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pos: Option<u64>,
}

#[derive(Serialize)]
struct RunJson {
    contig: usize,

    offset: usize,
    seq: String,
    /// Junction column within `seq`: the first base gene B spells (a signature run has a
    /// window spanning the junction, so it falls inside). `None` for a bridge-arm straddle,
    /// which the template draws without a breakpoint line.
    junction: Option<usize>,
    /// Bridge-arm straddles have no contig/offset provenance either (`contig`/`offset`
    /// above are zero-filled); the template captions them as straddles, not novel runs.
    from_breakend: bool,
    /// The junction interval within `seq` (0-based, inclusive) — the one the junction-window
    /// rule applied, on both paths; the junction picture outlines it.
    #[serde(skip_serializing_if = "Option::is_none")]
    interval: Option<(usize, usize)>,
    /// What spells the bases left and right of the junction, in `seq`'s orientation.
    #[serde(skip_serializing_if = "Option::is_none")]
    sides: Option<[SideJson; 2]>,
}

#[derive(Serialize)]
struct SourceBreakendJson {
    bridge_id: String,
    breakend_id: String,
    verdict: String,
}

#[derive(Serialize)]
struct ArmJson {
    chrom_a: String,
    bp_a: u64,
    chrom_b: String,
    bp_b: u64,
    arm_a_len: usize,
    arm_b_len: usize,
}

#[derive(Serialize)]
struct StraddlerJson {
    qname: String,
    kmers_a: u32,
    kmers_b: u32,
}

#[derive(Serialize)]
struct RecoveredJson {
    qname: String,
    reads: usize,
    cross: usize,
    mm: u32,
}

#[derive(Serialize)]
struct SignatureJson {
    pair: String,
    verdict: &'static str,
    /// Why an emptied signature is unassessable (`Signature::emptied`); absent otherwise.
    #[serde(skip_serializing_if = "Option::is_none")]
    unassessable_reason: Option<String>,
    n_qualifying: usize,
    n_fragments_hit: usize,
    n_reads_hit: usize,
    kmers_seen: usize,
    kmers_total: usize,
    max_block: usize,
    rate_per_million: f64,
    depth_min: u32,
    depth_median: u32,
    depth_max: u32,
    source_contigs: Vec<(usize, String)>,
    /// A bridge arm's source breakend (its source is not a junction contig).
    #[serde(skip_serializing_if = "Option::is_none")]
    source_breakend: Option<SourceBreakendJson>,
    /// Sources the page must flag as rejected ([`rejected_sources`]); empty for every
    /// signature built from calls the caller passed.
    rejected_sources: Vec<String>,
    /// (diagnostic sample_id, source file) the signature was read from.
    diagnostic: Vec<(String, String)>,
    /// Every signature k-mer as (run, start in run, reads carrying it in this sample) — the
    /// junction picture marks each window and whether this sample showed it.
    kmers: Vec<(usize, usize, u32)>,
    n_dropped_runs: usize,
    n_dropped_kmers: usize,
    n_subtracted: usize,
    breakpoints: Vec<(String, u64, String, u64)>,
    /// `--reference` tiers; absent without a reference.
    #[serde(skip_serializing_if = "Option::is_none")]
    n_corroborated: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    n_gap_straddlers: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    n_recovered: Option<usize>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    recovered: Vec<RecoveredJson>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    arms: Vec<ArmJson>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    gap_straddlers: Vec<StraddlerJson>,
    runs: Vec<RunJson>,
    fragments: Vec<FragmentJson>,
}

/// One bridged fusion's rollup: the verdict of record (the WEAKER arm's) plus both
/// arms' numbers, so the page and the results TSV cannot appear to disagree — two green
/// arm cards with no rollup read as "detected" even when the TSV's verdict is `trace`.
#[derive(Serialize, Clone)]
pub struct BridgeJson {
    pub pair: String,
    pub bridge_id: String,
    /// The bridged row's own verdict in the diagnostic run.
    pub call_verdict: String,
    /// The weaker arm's verdict — identical to the TSV row's.
    pub verdict: &'static str,
    pub n_qualifying: usize,
    /// The weaker arm's qualifying fragments per million scanned — the TSV row's rate.
    pub rate_per_million: f64,
    /// Which arm (0/1) is the weaker one, whose numbers are the verdict of record.
    pub weaker: usize,
    /// The two arms' indices into the report's `signatures`, so the page draws a bridge as
    /// ONE fusion rather than two unrelated signature cards.
    pub sig_idx: [usize; 2],
    pub arms: Vec<BridgeArmJson>,
}

#[derive(Serialize, Clone)]
pub struct BridgeArmJson {
    pub gene: String,
    pub breakend_id: String,
    pub verdict: &'static str,
    pub n_qualifying: usize,
    pub rate_per_million: f64,
    pub max_block: usize,
    pub kmers_seen: usize,
    pub kmers_total: usize,
}

/// The sources a signature's page must flag as REJECTED: a junction contig or breakend whose
/// own verdict in the diagnostic run is not PASS, and which reached the signature only by
/// explicit selection (`--pair` + `--contig`, the one way past the PASS-only default). A PASS
/// source never warns. A bridge arm's source is a breakend, never a junction contig — reading
/// its `BE<n>` label as a contig verdict is how every PASS bridged arm once read as rejected.
pub(crate) fn rejected_sources(sig: &super::signature::Signature) -> Vec<String> {
    if !sig.provenance.explicit {
        return Vec::new();
    }
    let contigs = sig
        .source_contigs
        .iter()
        .filter(|(_, v)| v != "PASS")
        .map(|(c, v)| format!("contig {c}: {v}"));
    let breakend = sig
        .provenance
        .breakend
        .iter()
        .filter(|b| b.verdict != "PASS")
        .map(|b| format!("breakend {}: {}", b.breakend_id, b.verdict));
    contigs.chain(breakend).collect()
}

#[derive(Serialize)]
struct ReportJson {
    sample: String,
    version: String,
    /// The build behind `version`: its git commit and dirty flag (`kintsugi --version`).
    commit: String,
    dirty: String,
    input: String,
    novel: Vec<String>,
    junctions: Vec<String>,
    breakends: Vec<String>,
    controls: Vec<String>,
    k: usize,
    min_fragments: u32,
    min_kmer_block: u32,
    records_scanned: u64,
    fragments_scanned: u64,
    records_skipped_flagged: u64,
    arm_window: usize,
    min_arm_kmers: u32,
    warnings: Vec<String>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    bridges: Vec<BridgeJson>,
    signatures: Vec<SignatureJson>,
}

#[allow(clippy::too_many_arguments)]
pub fn write_report(
    path: &std::path::Path,
    sample_id: &str,
    args: &crate::cli::GenotypeArgs,
    derivation: &super::signature::Derivation,
    sig_arms: &[Option<super::arms::Arms>],
    warnings: &[String],
    results: &[super::SignatureResult],
    summaries: &[super::Summary],
    totals: &super::ScanTotals,
    k: usize,
    // Bridged-fusion rollups (one per bridge; empty on a pair-only run) — built in
    // `run_genotype` where the arm summaries and the weaker-arm choice already exist,
    // so the page's rollup cannot disagree with the results TSV's row.
    bridges: &[BridgeJson],
) -> Result<()> {
    let signatures: Vec<SignatureJson> = derivation
        .signatures
        .iter()
        .zip(results)
        .zip(summaries)
        .zip(sig_arms)
        .map(|(((s, r), m), a)| SignatureJson {
            pair: s.pair.clone(),
            verdict: m.verdict.as_str(),
            unassessable_reason: s.emptied.clone(),
            n_qualifying: m.n_qualifying,
            n_fragments_hit: m.n_fragments_hit,
            n_reads_hit: m.n_reads_hit,
            kmers_seen: m.kmers_seen,
            kmers_total: m.kmers_total,
            max_block: m.max_block,
            rate_per_million: m.rate_per_million,
            depth_min: m.depth_min,
            depth_median: m.depth_median,
            depth_max: m.depth_max,
            source_contigs: s.source_contigs.clone(),
            source_breakend: s.provenance.breakend.as_ref().map(|b| SourceBreakendJson {
                bridge_id: b.bridge_id.clone(),
                breakend_id: b.breakend_id.clone(),
                verdict: b.verdict.clone(),
            }),
            rejected_sources: rejected_sources(s),
            diagnostic: s.provenance.diagnostic.clone(),
            kmers: {
                let mut v: Vec<(usize, usize, u32)> = s
                    .kmers
                    .values()
                    .map(|&(run, pos)| {
                        (
                            run,
                            pos,
                            r.kmer_depth.get(&(run, pos)).copied().unwrap_or(0),
                        )
                    })
                    .collect();
                v.sort_unstable();
                v
            },
            n_dropped_runs: s.n_dropped_runs,
            n_dropped_kmers: s.n_dropped_kmers,
            n_subtracted: s.n_subtracted,
            breakpoints: s.breakpoints.clone(),
            n_corroborated: m.n_corroborated,
            n_gap_straddlers: m.n_gap_straddlers,
            n_recovered: m.n_recovered,
            recovered: {
                let mut rv: Vec<&super::RecoveredFragment> = r.recovered.iter().collect();
                rv.sort_by_key(|g| (std::cmp::Reverse(g.cross), g.mm));
                rv.truncate(100);
                rv.iter()
                    .map(|g| RecoveredJson {
                        qname: g.qname.clone(),
                        reads: g.reads,
                        cross: g.cross,
                        mm: g.mm,
                    })
                    .collect()
            },
            arms: a
                .as_ref()
                .map(|a| {
                    a.pairs
                        .iter()
                        .map(|p| ArmJson {
                            chrom_a: p.chrom_a.clone(),
                            bp_a: p.bp_a,
                            chrom_b: p.chrom_b.clone(),
                            bp_b: p.bp_b,
                            arm_a_len: p.arm_a.len(),
                            arm_b_len: p.arm_b.len(),
                        })
                        .collect()
                })
                .unwrap_or_default(),
            gap_straddlers: {
                let mut gs: Vec<&super::GapStraddler> = r.gap_straddlers.iter().collect();
                gs.sort_by_key(|g| std::cmp::Reverse(g.kmers_a.min(g.kmers_b)));
                gs.truncate(100); // display cap; the COUNT above is the real number
                gs.iter()
                    .map(|g| StraddlerJson {
                        qname: g.qname.clone(),
                        kmers_a: g.kmers_a,
                        kmers_b: g.kmers_b,
                    })
                    .collect()
            },
            runs: s
                .runs
                .iter()
                .map(|run| RunJson {
                    contig: run.contig,
                    offset: run.offset,
                    seq: run.seq.clone(),
                    junction: run.junction_known.then_some(run.junction_in_run),
                    from_breakend: !run.junction_known,
                    interval: run.view.interval,
                    sides: run.view.sides.as_ref().map(|sides| {
                        sides.clone().map(|side| SideJson {
                            label: side.label,
                            chrom: side.locus.as_ref().map(|l| l.0.clone()),
                            pos: side.locus.as_ref().map(|l| l.1),
                        })
                    }),
                })
                .collect(),
            fragments: {
                let mut fr: Vec<&super::FragmentHit> = r.fragments.iter().collect();
                // Qualifying first, then by block size — the reading order of a reviewer.
                fr.sort_by_key(|f| std::cmp::Reverse(f.max_block));
                fr.iter()
                    .map(|f| FragmentJson {
                        qname: f.qname.clone(),
                        max_block: f.max_block,
                        qualifies: f.max_block >= args.min_kmer_block as usize,
                        n_kmers: f.kmer_positions.len(),
                        mate_arm: f.mate_arm,
                        reads: f
                            .reads
                            .iter()
                            .map(|rd| ReadJson {
                                mate: rd.mate,
                                seq: rd.seq.clone(),
                                matches: rd.matches.clone(),
                            })
                            .collect(),
                    })
                    .collect()
            },
        })
        .collect();

    let rep = ReportJson {
        sample: sample_id.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        commit: crate::fusion_report::BUILD_COMMIT.to_string(),
        dirty: crate::fusion_report::BUILD_DIRTY.to_string(),
        input: args
            .bam
            .as_ref()
            .map(|p| p.display().to_string())
            .unwrap_or_else(|| {
                args.fastq
                    .iter()
                    .map(|f| f.display().to_string())
                    .collect::<Vec<_>>()
                    .join(" ")
            }),
        novel: args.novel.iter().map(|p| p.display().to_string()).collect(),
        breakends: args
            .breakends
            .iter()
            .map(|p| p.display().to_string())
            .collect(),
        junctions: args
            .junctions
            .iter()
            .map(|p| p.display().to_string())
            .collect(),
        controls: args
            .control
            .iter()
            .map(|p| p.display().to_string())
            .collect(),
        k,
        min_fragments: args.min_fragments,
        min_kmer_block: args.min_kmer_block,
        records_scanned: totals.records,
        fragments_scanned: totals.fragments,
        records_skipped_flagged: totals.skipped_flagged,
        arm_window: args.arm_window,
        min_arm_kmers: args.min_arm_kmers,
        // Running without --control is a legitimate configuration, not a fault: the page
        // states it neutrally in the summary (`controls` is empty), so its warning line —
        // still in the results TSV and the log — is not repeated here as an alarm.
        warnings: warnings
            .iter()
            .filter(|w| w.as_str() != super::signature::NO_CONTROLS_WARNING)
            .cloned()
            .collect(),
        bridges: bridges.to_vec(),
        signatures,
    };

    const TEMPLATE: &str = include_str!("report_template.html");
    let json = serde_json::to_string(&rep).context("failed to serialise genotype report")?;
    // </script> inside a JSON string would end the block early; escape it. (The fusion report
    // escapes every `<` as `\u003c`, which also covers `<!--`.)
    let json = json.replace("</", "<\\/");
    let page = TEMPLATE.replace("/*__REPORT_JSON__*/null", &json);
    crate::out_file::write_atomic(path, page)
        .with_context(|| format!("failed to write report {}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::super::signature::{Provenance, Signature, SourceBreakend};
    use super::rejected_sources;

    fn sig(contigs: &[(usize, &str)], provenance: Provenance) -> Signature {
        Signature {
            pair: "GENEA::GENEB".into(),
            runs: Vec::new(),
            kmers: Default::default(),
            source_contigs: contigs.iter().map(|&(c, v)| (c, v.to_string())).collect(),
            n_dropped_runs: 0,
            n_dropped_kmers: 0,
            n_subtracted: 0,
            breakpoints: Vec::new(),
            provenance,
            emptied: None,
        }
    }

    fn breakend(verdict: &str) -> Option<SourceBreakend> {
        Some(SourceBreakend {
            bridge_id: "BR1".into(),
            breakend_id: "BE7".into(),
            verdict: verdict.into(),
        })
    }

    /// The page's script parses: `cargo test` otherwise never looks inside the template.
    /// Skipped, and said so, where node is not installed.
    #[test]
    fn the_report_script_parses() {
        const TEMPLATE: &str = include_str!("report_template.html");
        let start = TEMPLATE.find("<script>").expect("script block") + "<script>".len();
        let end = start + TEMPLATE[start..].find("</script>").expect("closed");
        let dir = tempfile::tempdir().unwrap();
        let js = dir.path().join("report.js");
        std::fs::write(&js, &TEMPLATE[start..end]).unwrap();
        match std::process::Command::new("node")
            .arg("--check")
            .arg(&js)
            .output()
        {
            Ok(out) => assert!(
                out.status.success(),
                "genotype report script does not parse:\n{}",
                String::from_utf8_lossy(&out.stderr)
            ),
            Err(_) if std::env::var_os("KINTSUGI_REQUIRE_NODE").is_some() => {
                panic!("node not found, and KINTSUGI_REQUIRE_NODE is set")
            }
            Err(_) => eprintln!("node not found: genotype report script check skipped"),
        }
    }

    /// A PASS bridged arm is not a rejected source: its source is a PASS breakend, and no
    /// contig verdict is involved at all.
    #[test]
    fn a_pass_bridged_arm_is_not_flagged() {
        let arm = sig(
            &[],
            Provenance {
                breakend: breakend("PASS"),
                ..Provenance::default()
            },
        );
        assert!(rejected_sources(&arm).is_empty());
    }

    /// A PASS pair contig is never flagged, whether it came by the PASS-only default or was
    /// named explicitly with --contig.
    #[test]
    fn a_pass_pair_contig_is_not_flagged() {
        for explicit in [false, true] {
            let s = sig(
                &[(0, "PASS"), (1, "PASS")],
                Provenance {
                    explicit,
                    ..Provenance::default()
                },
            );
            assert!(rejected_sources(&s).is_empty(), "explicit={explicit}");
        }
    }

    /// A contig the caller rejected, reached by explicit selection, is flagged with its
    /// own verdict — the case the warning exists for.
    #[test]
    fn an_explicitly_selected_rejected_contig_is_flagged() {
        let s = sig(
            &[(2, "lowfrag")],
            Provenance {
                explicit: true,
                ..Provenance::default()
            },
        );
        assert_eq!(rejected_sources(&s), vec!["contig 2: lowfrag".to_string()]);
    }

    /// The breakend half of the rule: a non-PASS breakend is flagged only when it was
    /// selected explicitly; a bridge taken whole from the diagnostic run's bridged row is
    /// not an explicit selection of its arm, whose verdict the page shows instead.
    #[test]
    fn a_rejected_breakend_is_flagged_only_when_explicitly_selected() {
        let taken = sig(
            &[],
            Provenance {
                breakend: breakend("lowfrag"),
                ..Provenance::default()
            },
        );
        assert!(rejected_sources(&taken).is_empty());
        let named = sig(
            &[],
            Provenance {
                explicit: true,
                breakend: breakend("lowfrag"),
                ..Provenance::default()
            },
        );
        assert_eq!(
            rejected_sources(&named),
            vec!["breakend BE7: lowfrag".to_string()]
        );
    }
}
