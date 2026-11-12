version 1.0

## kintsugi_build_reference_kmers.wdl
##
## Build the genome k-mer membership filter that answers "does this k-mer occur ANYWHERE in the
## reference". Consumed by kintsugi_fusions.wdl as `reference_kmers`, where it unlocks n_novel /
## novel_run on every contig, `C` in the HTML report's k-mer track, the marker labels behind
## marker_metrics, and the novel-k-mer TSV.
##
## Run ONCE PER (reference FASTA, kmer_size) and share it across every sample, panel and fusion
## index. That is the whole reason it is a separate workflow rather than part of
## kintsugi_build_fusion_index.wdl: the answer depends only on the genome and k, so folding it into the
## index would bind a property of the GENOME to an artifact of the PANEL — every index rebuild
## would repeat the same 3 Gb scan, and every existing index would have been stale the moment the
## feature shipped.
##
##
## WHY A BLOOM FILTER, AND HOW BIG. An exact set of ~2.9e9 64-bit hashes is ~23 GB; the filter
## answers the only question asked — "definitely absent" vs "probably present" — at a few bits
## each. A false positive says a k-mer IS in the reference when it is not, so novelty is
## UNDER-called: the filter can hide novel sequence but never invent it. Every consumer reads
## novelty as a RUN of 8 consecutive absent k-mers, and one false positive breaks a run. A clean
## junction's straddle is 22 novel k-mers (k = 23); it holds no intact run of 8 with probability
## about 24% at 4 bits per k-mer and 0.08% at 9. bits_per_kmer = 9 (~3.6 GB for hg38) is the
## smallest size that keeps that chance under 0.1%; a run warns when its filter's does not.
##
## Inputs:
##   fasta            - Reference FASTA (must have a .fai index alongside it). Use the SAME
##                      assembly the fusion index was built from: a filter from a different
##                      reference silently changes what "novel" means, and unlike a kmer_size
##                      mismatch nothing downstream would ever reveal it. The FASTA's basename and
##                      byte size are recorded in the output's `meta` table so the pairing can be
##                      checked after the fact.
##   fasta_index      - Corresponding .fai index (localized alongside fasta by Cromwell)
##   filter_name      - Base name for the output DuckDB file (default: reference_kmers)
##   kmer_size        - K-mer length. MUST match the kmer_size of the fusion index and of the
##                      kintsugi_fusions run that consumes this (default: 23). kintsugi refuses a filter
##                      built at a different k rather than answering confidently and wrongly.
##   bits_per_kmer    - Bloom filter bits per k-mer position (default: 9, ~3.6 GB for hg38): the
##                      smallest size that keeps a clean junction's novel run intact with
##                      probability over 99.9% (see the note above). Smaller filters hide
##                      junction evidence.
##   threads          - CPU threads for the parallel genome scan (default: 8). 0 = all logical CPUs.
##   docker_image     - kintsugi Docker image, e.g. ghcr.io/broadinstitute/kintsugi:latest
##   memory_gb        - Memory in GB (default: 32). The scan holds ONE shared bit table across all
##                      threads, so this is bits_per_kmer * genome size plus headroom, not a
##                      per-thread cost: ~3.6 GB of table for hg38 at the default.
##   disk_gb          - Disk space in GB (default: 100)
##   preemptible      - Preemptible retries (default: 0; long single-shot job — avoid mid-run eviction)
##
## Outputs:
##   reference_kmers  - DuckDB k-mer membership filter; pass as `reference_kmers` to kintsugi_fusions.wdl
##   kintsugi_version     - kintsugi binary version string (e.g. "0.1.8") for provenance in the data table

workflow KintsugiBuildReferenceKmers {

    input {
        File   fasta
        File   fasta_index
        String filter_name = "reference_kmers"

        Int    kmer_size     = 23
        Int    bits_per_kmer = 9
        Int    threads       = 8

        String docker_image
        Int    memory_gb   = 32
        Int    disk_gb     = 100
        Int    preemptible = 0
    }

    call BuildReferenceKmers {
        input:
            fasta         = fasta,
            fasta_index   = fasta_index,
            filter_name   = filter_name,
            kmer_size     = kmer_size,
            bits_per_kmer = bits_per_kmer,
            threads       = threads,
            docker_image  = docker_image,
            memory_gb     = memory_gb,
            disk_gb       = disk_gb,
            preemptible   = preemptible,
    }

    output {
        File   reference_kmers = BuildReferenceKmers.reference_kmers
        String kintsugi_version    = BuildReferenceKmers.kintsugi_version
    }
}

task BuildReferenceKmers {

    input {
        File   fasta
        File   fasta_index
        String filter_name

        Int    kmer_size
        Int    bits_per_kmer
        Int    threads

        String docker_image
        Int    memory_gb
        Int    disk_gb
        Int    preemptible
    }

    String output_db = filter_name + ".duckdb"

    command <<<
        set -euo pipefail

        # Record the kintsugi version (e.g. "kintsugi 0.1.8" -> "0.1.8") for the Terra data table, so
        # each filter is traceable to the binary that built it.
        kintsugi --version | awk '{print $2}' > kintsugi_version.txt

        # Stage the reference FASTA and its .fai side by side.
        # The builder opens exactly <fasta>.fai, and Terra Data Repo localises the FASTA and its
        # index into different directories. Both are linked into staged_ref/ under the FASTA's
        # basename, and that link is what --fasta names (as in kintsugi_fusions.wdl).
        mkdir -p staged_ref
        ln -s "~{fasta}" "staged_ref/$(basename "~{fasta}")"
        ln -s "~{fasta_index}" "staged_ref/$(basename "~{fasta}").fai"

        kintsugi build-reference-kmers \
            --fasta         "staged_ref/$(basename "~{fasta}")" \
            --output        "~{output_db}" \
            --kmer-size     ~{kmer_size} \
            --bits-per-kmer ~{bits_per_kmer} \
            ~{if threads > 0 then "--threads " + threads else ""}
    >>>

    output {
        File   reference_kmers = output_db
        String kintsugi_version    = read_string("kintsugi_version.txt")
    }

    runtime {
        docker:      docker_image
        memory:      memory_gb + " GB"
        # One contig per rayon job, so the scan uses every core it is given.
        cpu:         if threads > 0 then threads else 8
        disks:       "local-disk " + disk_gb + " HDD"
        preemptible: preemptible
    }
}
