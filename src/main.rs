#![deny(unsafe_code)]
// Builder/tally functions carry many genomic fields by design; grouping them into
// param structs purely to satisfy the lint would obscure rather than clarify.
#![allow(clippy::too_many_arguments)]
// A few intermediate collections use rich tuple types that are clearer inline than
// behind a one-off type alias.
#![allow(clippy::type_complexity)]
// `Command` is a clap subcommand enum; boxing variants to equalize their size is
// unidiomatic for derive-based CLIs.
#![allow(clippy::large_enum_variant)]
mod artifact_identity;
mod bam_header;
mod build_fusion_index;
mod cli;
mod diagnose_fusion;
mod extract_gene;
mod fastq;
mod file_digest;
mod filter_primary_contigs;
mod fusion_assembly;
mod fusion_breakpoints;
mod fusion_index;
mod fusion_insert;
mod fusion_junctions;
mod fusion_markers;
mod fusion_noise;
mod fusion_report;
mod fusion_vaf;
mod fusions;
mod genotype;
mod input_check;
mod kmer;
mod lookup_kmer;
mod mem;
mod out_file;
mod read_policy;
mod reads_input;
mod reference_kmers;
mod reference_positions;
mod run_paths;
mod sample_identity;
mod scan_read;
mod shared_kmers;
mod sv;
mod viral;
#[cfg(test)]
mod wdl_drift;

use anyhow::Result;
use clap::Parser;
use tracing::info;

use cli::{Cli, Command, ExperimentalCommand};

fn main() -> Result<()> {
    // Before anything else, while the process has one thread: htslib never looks a CRAM
    // reference up by itself (audit 6 C6-029; `reads_input`).
    reads_input::disable_htslib_reference_lookup();
    tracing_subscriber::fmt()
        .with_env_filter(
            tracing_subscriber::EnvFilter::from_default_env()
                .add_directive(tracing::Level::INFO.into()),
        )
        .with_ansi(std::io::IsTerminal::is_terminal(&std::io::stderr()))
        // Logs go to stderr, so a command that prints its table to stdout (`--output` omitted)
        // prints only the table there (#36).
        .with_writer(std::io::stderr)
        .init();

    let cli = Cli::parse();

    match cli.command {
        Command::Experimental(ExperimentalCommand::Sv(args)) => {
            info!(bam = %args.bam.display(), output = %args.output.display(), "experimental sv");
            run_paths::sv(&args).refuse_overlaps()?;
            sv::run_sv(&args)?;
        }
        Command::Experimental(ExperimentalCommand::ViralIndex(args)) => {
            info!(output = %args.output.display(), "experimental viral-index");
            run_paths::viral_index(&args).refuse_overlaps()?;
            viral::run_viral_index(&args)?;
        }
        Command::Experimental(ExperimentalCommand::ViralCount(args)) => {
            info!(bam = %args.bam.display(), output = %args.output.display(), "experimental viral-count");
            run_paths::viral_count(&args).refuse_overlaps()?;
            viral::count::run_viral_count(&args)?;
        }
        Command::Experimental(ExperimentalCommand::ViralJunctions(args)) => {
            info!(bam = %args.bam.display(), output = %args.output.display(), "experimental viral-junctions");
            run_paths::viral_junctions(&args).refuse_overlaps()?;
            viral::junctions::run_viral_junctions(&args)?;
        }
        Command::Experimental(ExperimentalCommand::Viral(args)) => {
            info!(bam = %args.bam.display(), "experimental viral");
            run_paths::viral(&args).refuse_overlaps()?;
            viral::run_viral(&args)?;
        }

        Command::Fusions(args) => {
            info!(
                index = %args.index.display(),
                output = %args.output.display(),
                "detecting gene fusions"
            );
            fusions::detect_fusions(&args)?;
        }

        Command::Genotype(args) => {
            info!(
                output = %args.output.display(),
                "genotyping known fusion junction(s)"
            );
            run_paths::genotype(&args).refuse_overlaps()?;
            genotype::run_genotype(&args)?;
        }

        Command::BuildFusionIndex(args) => {
            info!(
                gene_annotation = %args.gene_annotation.display(),
                fasta = %args.fasta.display(),
                output = %args.output.display(),
                kmer_size = args.kmer_size,
                "building fusion k-mer index"
            );
            run_paths::build_fusion_index(&args).refuse_overlaps()?;
            build_fusion_index::build_fusion_index(&args)?;
        }

        Command::FilterPrimaryContigs(args) => {
            run_paths::filter_primary_contigs(&args).refuse_overlaps()?;
            filter_primary_contigs::run(&args)?;
        }

        Command::BuildReferenceKmers(args) => {
            info!(
                fasta = %args.fasta.display(),
                output = %args.output.display(),
                kmer_size = args.kmer_size,
                "building reference k-mer filter"
            );
            run_paths::build_reference_kmers(&args).refuse_overlaps()?;
            reference_kmers::build(&args)?;
        }

        Command::BuildReferencePositions(args) => {
            info!(
                fasta = %args.fasta.display(),
                output = %args.output.display(),
                kmer_size = args.kmer_size,
                sample_mod = args.sample_mod,
                "building reference k-mer positions"
            );
            run_paths::build_reference_positions(&args).refuse_overlaps()?;
            reference_positions::build(&args)?;
        }

        Command::ExtractGene(args) => {
            info!(
                bam = %args.bam.display(),
                index = %args.index.display(),
                output = %args.output.display(),
                genes = ?args.genes,
                "extracting reads for target gene(s)"
            );
            run_paths::extract_gene(&args).refuse_overlaps()?;
            extract_gene::extract_gene(&args)?;
        }

        Command::LookupKmer(args) => {
            info!(
                index = %args.index.display(),
                kmer = %args.kmer,
                "looking up k-mer in fusion index"
            );
            lookup_kmer::lookup_kmer(&args)?;
        }

        Command::ScanRead(args) => {
            info!(
                index = %args.index.display(),
                read_len = args.read.len(),
                k = args.kmer_size,
                "scanning read sequence against fusion index"
            );
            scan_read::scan_read(&args)?;
        }

        Command::SharedKmers(args) => {
            info!(
                gene_a = %args.gene_a,
                gene_b = %args.gene_b,
                k = args.kmer_size,
                "listing shared k-mers between two genes"
            );
            run_paths::shared_kmers(&args).refuse_overlaps()?;
            shared_kmers::shared_kmers(&args)?;
        }

        Command::DiagnoseFusion(args) => {
            info!(
                reads = %args.reads.display(),
                gene_a = %args.gene_a,
                gene_b = %args.gene_b,
                "diagnosing suspected false-positive fusion"
            );
            run_paths::diagnose_fusion(&args).refuse_overlaps()?;
            diagnose_fusion::diagnose_fusion(&args)?;
        }
    }

    // Peak RSS at job end (Linux only) — the number a Terra/WDL memory_gb is sized from.
    mem::log_peak();

    Ok(())
}
