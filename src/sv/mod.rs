//! `kintsugi experimental sv`: structural variants inside panel genes, from sequence alone.
//!
//! In development. The design is one event model for every class, an adjacency (two breakends,
//! each a position and the side the retained sequence is on, plus any inserted sequence), so a
//! fusion junction has the same shape and can later be a route of this caller. Evidence routes
//! (in-read diagonal jumps first) are modules over the shared inputs: the fusion index, the
//! reference, and, as they are added, the reference k-mer filter and molecule counting.
//!
//! The first cut is the in-read route, calling tandem duplications, deletions, insertions and
//! deletion-insertions at or above `--min-len`, with repeat rule v3. The prototype it was ported
//! from (W5) called tandem duplications only; the hidden, test-only `--w5-compat` reproduces that
//! mode exactly (no minimum length, W5's frame and wording), so the port can be checked event for
//! event against the prototype's saved outputs.
//!
//! Isolation: nothing in the fusion or genotype code depends on this module
//! (`tests/sv_isolation.rs`), and the fusion outputs are pinned (`tests/call_rows.rs`).

mod af;
mod annotate;
mod background;
mod events;
mod index;
mod scan;

use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Write};

use anyhow::{Context, Result};
use tracing::info;

use crate::build_fusion_index::IndexedFasta;
use crate::cli::SvArgs;

const EVENT_HEADER: &str = "sample_id\tgene\tchrom\ta1\tb1\tdup_len\tins_seq\tshift\tfragments\tfootprints\treads\tfragments_both_reads\trep_reads\tmin_flank_median\tcurated\trepeat_context\ttx\texons\tregion\tcoding_bp\tframe\tcdot\teffect\tcall\ttier\tclass\tsv_len\tbp1_chrom\tbp1_pos\tbp1_retained\tbp2_chrom\tbp2_pos\tbp2_retained\tn_junction_kmers\tn_left_kmers\tn_right_kmers\tn_span_kmers\tjunction_fragments\tleft_fragments\tright_fragments\tspan_fragments\taf\taf_method\taf_note\tbackground_n\tbackground_mean_af\tbackground_floor\taf_flag";

fn kind_name(k: annotate::Kind) -> &'static str {
    match k {
        annotate::Kind::Dup => "DUP",
        annotate::Kind::Del => "DEL",
        annotate::Kind::Ins => "INS",
        annotate::Kind::Complex => "COMPLEX",
    }
}

/// What this command's log and output file say about its status (wording: Mark, docs audit 7e).
pub const RESEARCH_NOTICE: &str = "Research use only. Not validated.";

/// Run `kintsugi experimental sv`.
pub fn run_sv(args: &SvArgs) -> Result<()> {
    tracing::warn!("kintsugi experimental sv: {RESEARCH_NOTICE}");
    crate::input_check::require_complete(&args.bam, "--bam")?;
    // A CRAM decodes against --reference only, in both passes (`reads_input`, audit 6 C6-029).
    crate::reads_input::require_reference(&args.bam, "--bam", Some(&args.reference))?;
    let idx = index::load(&args.index, &args.reference)?;
    info!(
        kmers = idx.n_kmers,
        genes = idx.genes.len(),
        dropped_multi_copy = idx.dropped_multi_copy,
        dropped_other_chrom = idx.dropped_other_chrom,
        dropped_code_mismatch = idx.dropped_code_mismatch,
        "sv index loaded"
    );
    let (jumps, stats) = scan::scan(&args.bam, &args.reference, &idx, args.stride.max(1))?;
    info!(
        records = stats.records,
        jumps = stats.jumps,
        "sv scan complete"
    );
    if let Some(p) = &args.jumps_output {
        let mut w = crate::out_file::OutFile::create(p)?;
        writeln!(w, "{}", scan::JUMP_HEADER)?;
        for j in &jumps {
            scan::write_jump(&mut w, j, &idx.genes)?;
        }
        w.commit()?;
    }
    if let Some(p) = &args.stats_output {
        let mut w = crate::out_file::OutFile::create(p)?;
        for (k, v) in stats.rows() {
            writeln!(w, "{k}\t{v}")?;
        }
        w.commit()?;
    }

    let gene_names: Vec<String> = idx.genes.iter().map(|g| g.name.clone()).collect();
    let gene_chrom: HashMap<String, String> = idx
        .genes
        .iter()
        .map(|g| (g.name.clone(), g.chrom.clone()))
        .collect();
    let tx = annotate::Transcripts::load(&args.gene_annotation, &gene_chrom)?;
    let curated: Option<HashSet<String>> = match &args.curated_genes {
        None => None,
        Some(p) => Some(load_curated_genes(p)?),
    };
    let mut evs = events::cluster(&jumps, |g| idx.genes[g].chrom.clone(), args.w5_compat);
    let mut fa = IndexedFasta::open(&args.reference)?;
    events::call(
        &mut evs,
        &mut fa,
        &tx,
        &gene_names,
        args.min_footprints,
        args.min_len,
        args.w5_compat,
    )?;
    // Most-supported first; the rest of the key makes the order total.
    evs.sort_by(|x, y| {
        y.molecules
            .cmp(&x.molecules)
            .then_with(|| gene_names[x.gene].cmp(&gene_names[y.gene]))
            .then_with(|| (x.a1, x.b1, &x.ins_seq).cmp(&(y.a1, y.b1, &y.ins_seq)))
    });

    // Allele fraction of every called event, from one more pass over the BAM.
    let called: Vec<usize> = (0..evs.len())
        .filter(|&i| evs[i].call == "ITD" || evs[i].call == "PASS")
        .collect();
    let afs = match &args.reference_kmers {
        None => HashMap::new(),
        Some(p) => {
            let rk = crate::reference_kmers::ReferenceKmers::open(p, index::K as u8)?;
            let a = af::estimate(
                &evs,
                &called,
                &args.bam,
                &args.reference,
                &mut fa,
                &idx,
                &rk,
                args.w5_compat,
            )?;
            info!(events = called.len(), "sv allele fractions estimated");
            a
        }
    };

    // Deletions, deletion-insertions and duplications must stand clear of the sample's own
    // background.
    let (floors, own_floor) = if args.w5_compat {
        (HashMap::new(), HashMap::new())
    } else {
        let (f, own) = background::apply(&mut evs, &afs);
        for (k, v) in &f {
            info!(
                class = kind_name(*k),
                n_background = v.n_bg,
                mean_background_af = v.m_bg,
                floor = v.floor,
                "sv background floor"
            );
        }
        (f, own)
    };

    let mut w = crate::out_file::OutFile::create(&args.output)?;
    // Research only (audit 7 C7-112): a TSV separated from its command line must not read as a
    // fusion-caller output, and its PASS and coding are this module's terms, not the fusion caller's.
    writeln!(
        w,
        "# kintsugi experimental sv v{}: {RESEARCH_NOTICE} PASS, coding and the other labels are \
         this module's own; columns: docs/OUTPUTS.md, \"Experimental SV events TSV\"",
        env!("CARGO_PKG_VERSION")
    )?;
    writeln!(w, "{EVENT_HEADER}")?;
    for (i, e) in evs.iter().enumerate() {
        let a = e.ann.clone().unwrap_or_default();
        let gname = &gene_names[e.gene];
        let cur = match &curated {
            None => "NA".to_string(),
            Some(s) => if s.contains(gname) { "True" } else { "False" }.to_string(),
        };
        let coding_bp = if e.ann.is_some() {
            a.coding_bp.to_string()
        } else {
            String::new()
        };
        // The adjacency, for every class: sequence runs up to b, then (after any inserted bases)
        // continues from a.
        write!(
            w,
            "{}\t{gname}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{cur}\t{}\t{}\t{}\t{}\t{coding_bp}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tleft\t{}\t{}\tright",
            args.sample_id,
            e.chrom,
            e.a1,
            e.b1,
            e.dup_len(),
            e.ins_seq,
            e.shift,
            e.molecules,
            e.footprints,
            e.reads,
            e.fragments_both_reads,
            e.rep_reads,
            e.min_flank_median,
            if e.repeat_context { "True" } else { "False" },
            a.tx,
            a.exons,
            a.region,
            a.frame,
            a.cdot,
            a.effect,
            e.call,
            e.tier,
            kind_name(e.kind),
            e.sv_len(),
            e.chrom,
            e.b1,
            e.chrom,
            e.a1,
        )?;
        let na = || "NA".to_string();
        let a = afs.get(&i);
        write!(
            w,
            "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            a.map_or_else(na, |a| a.n_junction.to_string()),
            a.map_or_else(na, |a| a.n_left.to_string()),
            a.map_or_else(na, |a| a.n_right.to_string()),
            a.map_or_else(na, |a| a.n_span.to_string()),
            a.map_or_else(na, |a| a.junction.to_string()),
            a.map_or_else(na, |a| a.left.to_string()),
            a.map_or_else(na, |a| a.right.to_string()),
            a.map_or_else(na, |a| a.span.to_string()),
            a.and_then(|a| a.af).map_or_else(na, |x| format!("{x:.4}")),
            a.map_or("", |a| a.method),
            a.map_or("", |a| a.note.as_str()),
        )?;
        match floors.get(&e.kind) {
            Some(f) => write!(
                w,
                "\t{}\t{:.4}\t{}",
                f.n_bg,
                f.m_bg,
                own_floor.get(&i).map_or_else(na, |fl| format!("{fl:.4}"))
            )?,
            None => write!(w, "\tNA\tNA\tNA")?,
        }
        writeln!(w, "\t{}", background::af_flag(e.call, a.and_then(|a| a.af)))?;
    }
    w.commit()?;
    info!(
        events = evs.len(),
        called = evs.iter().filter(|e| e.call == "ITD" || e.call == "PASS").count(),
        output = %args.output.display(),
        "sv events written"
    );
    Ok(())
}

/// `--curated-genes`: one gene per line, `#` starting a comment (the rest of the line). A UTF-8
/// byte-order mark (Excel, Notepad) at the start is not part of the first gene's name (fix review
/// F4-3, as build-fusion-index's gene list since audit 7 C7-083): it made that gene silently not
/// curated.
fn load_curated_genes(p: &std::path::Path) -> Result<HashSet<String>> {
    let f = std::fs::File::open(p)
        .with_context(|| format!("cannot open curated gene list {}", p.display()))?;
    let mut s = HashSet::new();
    for (i, l) in std::io::BufReader::new(f).lines().enumerate() {
        let l = l?;
        let l = match (i, l.strip_prefix('\u{feff}')) {
            (0, Some(rest)) => {
                tracing::warn!(
                    path = %p.display(),
                    "curated gene list starts with a UTF-8 byte-order mark; it is ignored"
                );
                rest.to_string()
            }
            _ => l,
        };
        let g = l.split('#').next().unwrap_or("").trim();
        if !g.is_empty() {
            s.insert(g.to_string());
        }
    }
    Ok(s)
}

#[cfg(test)]
mod curated_tests {
    use super::*;

    /// A UTF-8 byte-order mark (Excel, Notepad) is not part of the first gene's name (fix review
    /// F4-3; the build-fusion-index gene list was fixed for it in audit 7 C7-083): it made the
    /// first curated gene silently not curated.
    #[test]
    fn a_byte_order_mark_is_not_part_of_the_first_curated_gene() {
        let dir = tempfile::TempDir::new().unwrap();
        let p = dir.path().join("curated.txt");
        std::fs::write(&p, "\u{feff}GENEA\nGENEB # note\n").unwrap();
        let got = load_curated_genes(&p).unwrap();
        let want: HashSet<String> = ["GENEA", "GENEB"].iter().map(|g| g.to_string()).collect();
        assert_eq!(got, want);
    }
}
