version 1.0

## kintsugi_build_reference_positions.wdl
##
## Build the reference POSITIONS sidecar: for each genome-unique canonical k-mer, the one place it
## occurs. Consumed by kintsugi_fusions.wdl as `reference_positions`, where it unlocks alignment-free
## breakend placement — the cluster's assembled foreign consensus is placed by its own k-mers rather
## than by the aligner's split-read tags. See docs/ALIGNMENT_FREE_BREAKENDS.md.
##
## Run ONCE PER (reference FASTA, kmer_size, sample_mod) and share it across every sample, panel and
## fusion index, for the same reason kintsugi_build_reference_kmers.wdl is separate: the answer depends
## only on the genome, k and the sampling stride, so folding it into the index would bind a property of
## the GENOME to an artifact of the PANEL.
##
## THIS IS A DIFFERENT SIDECAR FROM reference_kmers, and both are wanted. reference_kmers is a Bloom
## filter answering "does this k-mer occur ANYWHERE" — one bit of information, a few bits of storage.
## This file answers "WHERE does it occur", which cannot be a Bloom filter: it stores an actual
## position per k-mer, so it is measured in gigabytes rather than bits per k-mer, and it is exact.
## A false position would place a breakend arm at a locus it has nothing to do with, so there is no
## safe error direction here the way there is for novelty.
##
## WHY SAMPLING. Every genome-unique 23-mer with its position is ~25 GB for hg38, which is a lot to
## localize per run for a file that is read a few thousand times. sample_mod keeps one k-mer in N by a
## deterministic hash test that the QUERY side applies identically, so a lookup never asks for a k-mer
## that could not be there. The cost of a larger stride is hit density on short foreign arms, and that
## is a specificity question, not a correctness one: placement needs at least three collinear hits
## holding a majority share before it is trusted, so a stride that thins the evidence makes short arms
## go unplaced rather than misplaced. Measured on hg38 at k=23: sample_mod 8 is ~4.6 GB and 280M
## k-mers, sample_mod 4 is ~9.7 GB and roughly twice the hits. Arms of 45-80 bp need the denser file.
## Which short arms place still depends on the stride, so one stride is the default configuration's: 4
## below. `fusions --require-artifact-fingerprints` refuses a sidecar built at any other.
##
## Only primary contigs (chr1-22, X, Y) are scanned. A foreign arm on an alt or a decoy is not a
## fusion arm, and uniqueness is judged among the contigs a placement may actually land on.
##
## Inputs:
##   fasta                - Reference FASTA (must have a .fai index alongside it). Use the SAME
##                          assembly the fusion index was built from. The FASTA's basename and byte
##                          size are recorded in the output's `meta` table so the pairing can be
##                          checked after the fact.
##   fasta_index          - Corresponding .fai index (localized alongside fasta by Cromwell)
##   positions_name       - Base name for the output DuckDB file (default: reference_positions)
##   kmer_size            - K-mer length. MUST match the fusion index and the kintsugi_fusions run that
##                          consumes this (default: 23). Loading refuses on mismatch rather than
##                          answering confidently and wrongly. Must be odd.
##   sample_mod           - Sampling stride; store a k-mer iff mix(hash) % sample_mod == 0. Recorded
##                          in the file and re-applied at query time, so a file can never be read at
##                          the wrong stride (default: 4 — the default stride; `fusions
##                          --require-artifact-fingerprints` refuses a sidecar built at any other).
##   threads              - CPU threads for the parallel genome scan (default: 16). 0 = all logical CPUs.
##   docker_image         - kintsugi Docker image, e.g. ghcr.io/broadinstitute/kintsugi:latest
##   memory_gb            - Memory in GB (default: 96). The build accumulates the candidate k-mer set
##                          before writing, so this is driven by sample_mod and the genome size, NOT by
##                          thread count: measured peak RSS at sample_mod 4 on hg38 is ~72 GB. A denser
##                          stride needs more; sample_mod 8 fits comfortably in 48.
##   disk_gb              - Disk space in GB (default: 200). Holds the FASTA plus the output.
##   preemptible          - Preemptible retries (default: 0; long single-shot job — avoid eviction)
##
## Outputs:
##   reference_positions  - DuckDB positions sidecar; pass as `reference_positions` to kintsugi_fusions.wdl
##   kintsugi_version     - kintsugi binary version string (e.g. "0.1.17") for provenance

workflow KintsugiBuildReferencePositions {

    input {
        File   fasta
        File   fasta_index
        String positions_name = "reference_positions"

        Int    kmer_size  = 23
        Int    sample_mod = 4
        Int    threads    = 16

        String docker_image
        Int    memory_gb   = 96
        Int    disk_gb     = 200
        Int    preemptible = 0
    }

    call BuildReferencePositions {
        input:
            fasta          = fasta,
            fasta_index    = fasta_index,
            positions_name = positions_name,
            kmer_size      = kmer_size,
            sample_mod     = sample_mod,
            threads        = threads,
            docker_image   = docker_image,
            memory_gb      = memory_gb,
            disk_gb        = disk_gb,
            preemptible    = preemptible,
    }

    output {
        File   reference_positions = BuildReferencePositions.reference_positions
        String kintsugi_version    = BuildReferencePositions.kintsugi_version
    }
}

task BuildReferencePositions {

    input {
        File   fasta
        File   fasta_index
        String positions_name

        Int    kmer_size
        Int    sample_mod
        Int    threads

        String docker_image
        Int    memory_gb
        Int    disk_gb
        Int    preemptible
    }

    String output_db = positions_name + ".duckdb"

    command <<<
        set -euo pipefail

        # Record the kintsugi version (e.g. "kintsugi 0.1.17" -> "0.1.17") for the Terra data table, so
        # each sidecar is traceable to the binary that built it.
        kintsugi --version | awk '{print $2}' > kintsugi_version.txt

        # Stage the reference FASTA and its .fai side by side.
        # The builder opens exactly <fasta>.fai, and Terra Data Repo localises the FASTA and its
        # index into different directories. Both are linked into staged_ref/ under the FASTA's
        # basename, and that link is what --fasta names (as in kintsugi_fusions.wdl).
        mkdir -p staged_ref
        ln -s "~{fasta}" "staged_ref/$(basename "~{fasta}")"
        ln -s "~{fasta_index}" "staged_ref/$(basename "~{fasta}").fai"

        kintsugi build-reference-positions \
            --fasta       "staged_ref/$(basename "~{fasta}")" \
            --output      "~{output_db}" \
            --kmer-size   ~{kmer_size} \
            --sample-mod  ~{sample_mod} \
            ~{if threads > 0 then "--threads " + threads else ""}
    >>>

    output {
        File   reference_positions = output_db
        String kintsugi_version    = read_string("kintsugi_version.txt")
    }

    runtime {
        docker:      docker_image
        memory:      memory_gb + " GB"
        # One contig per rayon job, so the scan uses every core it is given.
        cpu:         if threads > 0 then threads else 16
        disks:       "local-disk " + disk_gb + " HDD"
        preemptible: preemptible
    }
}
