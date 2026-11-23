//! Unit tests for the crate's own functions.
//!
//! The crate is a binary with no library target, so an integration test cannot call its functions.
//! This test binary compiles the crate's modules into itself (each with a `#[path]` attribute,
//! under the same names `main.rs` gives them, so every `crate::` path inside them resolves) and the
//! test modules below call their `pub` and `pub(crate)` items directly. The existing
//! `#[cfg(test)]` modules in `src/` are compiled in as well and run again here.
#![deny(unsafe_code)]
#![allow(dead_code, unused_imports, unused_macros)]
#![allow(clippy::too_many_arguments)]
#![allow(clippy::type_complexity)]
#![allow(clippy::large_enum_variant)]

#[path = "../../src/artifact_identity.rs"]
mod artifact_identity;
#[path = "../../src/bam_header.rs"]
mod bam_header;
#[path = "../../src/build_fusion_index.rs"]
mod build_fusion_index;
#[path = "../../src/cli.rs"]
mod cli;
#[path = "../../src/diagnose_fusion.rs"]
mod diagnose_fusion;
#[path = "../../src/extract_gene.rs"]
mod extract_gene;
#[path = "../../src/fastq.rs"]
mod fastq;
#[path = "../../src/file_digest.rs"]
mod file_digest;
#[path = "../../src/filter_primary_contigs.rs"]
mod filter_primary_contigs;
#[path = "../../src/fusion_assembly.rs"]
mod fusion_assembly;
#[path = "../../src/fusion_breakpoints.rs"]
mod fusion_breakpoints;
#[path = "../../src/fusion_index.rs"]
mod fusion_index;
#[path = "../../src/fusion_insert.rs"]
mod fusion_insert;
#[path = "../../src/fusion_junctions.rs"]
mod fusion_junctions;
#[path = "../../src/fusion_markers.rs"]
mod fusion_markers;
#[path = "../../src/fusion_noise.rs"]
mod fusion_noise;
#[path = "../../src/fusion_report.rs"]
mod fusion_report;
#[path = "../../src/fusion_vaf.rs"]
mod fusion_vaf;
#[path = "../../src/fusions/mod.rs"]
mod fusions;
#[path = "../../src/genotype/mod.rs"]
mod genotype;
#[path = "../../src/input_check.rs"]
mod input_check;
#[path = "../../src/kmer.rs"]
mod kmer;
#[path = "../../src/lookup_kmer.rs"]
mod lookup_kmer;
#[path = "../../src/mem.rs"]
mod mem;
#[path = "../../src/out_file.rs"]
mod out_file;
#[path = "../../src/read_policy.rs"]
mod read_policy;
#[path = "../../src/reads_input.rs"]
mod reads_input;
#[path = "../../src/reference_kmers.rs"]
mod reference_kmers;
#[path = "../../src/reference_positions.rs"]
mod reference_positions;
#[path = "../../src/run_paths.rs"]
mod run_paths;
#[path = "../../src/sample_identity.rs"]
mod sample_identity;
#[path = "../../src/scan_read.rs"]
mod scan_read;
#[path = "../../src/shared_kmers.rs"]
mod shared_kmers;
mod support;
#[path = "../../src/sv/mod.rs"]
mod sv;

mod commands;
mod contigs;
mod genotyping;
mod identity;
mod indexing;
mod junctions;
mod options;
mod outputs;
mod scanning;
