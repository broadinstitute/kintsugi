version 1.0

## kintsugi_build_fusion_index.wdl
##
## Build a gene-unique k-mer index from a reference genome and gene annotation.
## The resulting DuckDB index is used by kintsugi_fusions.wdl to detect gene fusions.
## Run once per reference genome or gene panel; the index is shared across samples.
##
## THE DEFAULTS ARE THE INDEX RECIPE (docs/CONFIGURATION.md, "The fusion index recipe"): genome
## uniqueness on with max_genome_copies 1, edit_distance_filter 1, primary contigs only,
## gene_padding 150. They differ from the `build-fusion-index` CLI defaults on purpose, and
## src/wdl_drift.rs fails the build when a default here equals neither the recipe table nor the
## CLI. The panel gene list (`genes`) and the panel-unique gene list (`panel_unique_genes`) are
## required inputs with no default: a panel choice belongs to the deployment, not the tool, and
## this repository does not name one. Every index this workflow builds carries a build fingerprint
## (assembly and every parameter above), which `kintsugi fusions` reads back into provenance.
##
## Inputs:
##   gene_annotation         - Gene annotation file. Accepted formats:
##                               GTF (.gtf, .gtf.gz)      — GENCODE, NCBI RefSeq, or UCSC GTF
##                               GenePred (.txt, .txt.gz) — UCSC genePredExt+bin (e.g. ncbiRefSeq.txt.gz),
##                                                          genePredExt without bin, or refFlat.
##                             Format is auto-detected from file extension and column layout.
##   fasta                   - Reference FASTA (must have a .fai index alongside it)
##   fasta_index             - Corresponding .fai index (localized alongside fasta by Cromwell)
##   index_name              - Base name for the output DuckDB index (default: fusion_index)
##   kmer_size               - K-mer length; must match kintsugi_fusions.wdl (default: 23)
##   min_gene_kmers          - Drop genes with fewer unique k-mers than this (default: 1)
##   genes                   - REQUIRED text file listing gene names to index, one per line;
##                             blank lines and lines starting with '#' are ignored; only those
##                             genes are indexed (the assay's panel list; no default)
##   check_genome_uniqueness - Scan full genome and remove k-mers that appear more than once
##                             genome-wide (default: true, the recipe). Requires tens
##                             of GB of RAM.
##   max_genome_copies       - Retain k-mers occurring up to this many times genome-wide
##                             (default: 1). Only meaningful with check_genome_uniqueness=true.
##   write_copy_histogram    - Write a TSV histogram of genome-wide k-mer copy numbers
##                             (default: false). Requires check_genome_uniqueness=true.
##   write_bed               - Write a BED of merged unique k-mer intervals (default: false)
##   write_bed_by_copies     - Write per-copy-tier BED files, one per copy count
##                             (default: false). Requires check_genome_uniqueness=true.
##   write_gene_stats        - Write a per-gene uniqueness TSV (default: false)
##   edit_distance_filter    - Discard candidates with any reference k-mer within Hamming
##                             distance N (default: 1, the recipe: keep only k-mers
##                             where no single-base sequencing error can produce a different
##                             reference k-mer; 0 disables). Triggers a full genome scan.
##   panel_unique_genes      - REQUIRED, no default: the site's panel-unique gene list, as
##                             comma-separated gene symbols exempt from the
##                             genome-uniqueness filters (max_genome_copies cap and
##                             edit_distance_filter); "" exempts none. A panel choice belongs to
##                             the deployment, not the tool. Their k-mers are kept on
##                             panel-uniqueness (cross-gene dedup) alone, so a repeat-embedded
##                             driver (a gene inside a macrosatellite, say) stays callable while
##                             the rest of the panel runs at full genome-uniqueness. No effect
##                             unless check_genome_uniqueness=true or edit_distance_filter>0.
##   threads                 - CPU threads for the parallel genome scan (default: 8). Set to 0
##                             to use all logical CPUs on the machine. Has no effect when
##                             neither --check-genome-uniqueness nor --edit-distance-filter is set.
##   gene_padding            - Extend each gene body by up to N bp each side before k-mer extraction
##                             (default: 150, the recipe; 0 = none), stopping at any other annotated
##                             gene's body. Captures fusion breakpoints in a gene's own flanks just
##                             outside the annotated transcript; the genes table keeps true bounds.
##   allow_empty_genes       - Comma-separated panel genes allowed to end the build with no
##                             k-mers (default: "", none: every panel gene must keep at least one
##                             k-mer or the build fails). The index fingerprint records the waiver
##                             and the genes that did end empty.
##   filter_to_primary_contigs - Restrict the FASTA and the annotation to primary contigs before
##                             indexing (default: true, the recipe), with
##                             `kintsugi filter-primary-contigs` from the same docker_image.
##   docker_image            - kintsugi Docker image, e.g. ghcr.io/broadinstitute/kintsugi:latest
##   memory_gb               - Memory in GB (default: 64)
##   disk_gb                 - Disk space in GB (default: 100)
##   preemptible             - Preemptible retries (default: 0; long job — avoid mid-run eviction)
##
## Outputs:
##   fusion_index            - DuckDB k-mer index for use with kintsugi_fusions.wdl
##   copy_histogram          - Copy-number histogram TSV (empty array when write_copy_histogram=false)
##   bed                     - Merged unique k-mer BED (empty array when write_bed=false)
##   beds_by_copies          - Per-copy-tier BED files, one per copy count (empty array when write_bed_by_copies=false)
##   gene_stats              - Per-gene uniqueness TSV (empty array when write_gene_stats=false)
##   kintsugi_version            - kintsugi binary version string (e.g. "0.1.8") for provenance in the data table

workflow KintsugiBuildFusionIndex {

    input {
        File   gene_annotation
        File   fasta
        File   fasta_index
        String index_name = "fusion_index"

        Int    kmer_size       = 23
        Int    min_gene_kmers  = 1
        File   genes

        Boolean check_genome_uniqueness = true
        Int     max_genome_copies       = 1

        Boolean write_copy_histogram = false
        Boolean write_bed            = false
        Boolean write_bed_by_copies  = false
        Boolean write_gene_stats     = false
        Int     edit_distance_filter  = 1
        String  panel_unique_genes
        Int     threads               = 8
        Int     gene_padding          = 150

        String  allow_empty_genes     = ""

        # Drop ALT/FIX/random/chrUn/HLA contigs from the FASTA *and* the annotation before
        # indexing, with `kintsugi filter-primary-contigs` (the same binary as the build).
        Boolean filter_to_primary_contigs = true

        String docker_image
        Int    memory_gb   = 64
        Int    disk_gb     = 100
        Int    preemptible = 0
    }

    # Restrict BOTH inputs to primary contigs before indexing.
    #
    # Kintsugi does no contig filtering of its own: read_fai_sequences returns every contig in the
    # .fai, and MULTI_GENE dedup keys on gene_index. A gene annotated on a primary contig AND on
    # an ALT/FIX scaffold is therefore two gene_index values whose k-mers annihilate each other,
    # and --check-genome-uniqueness counts the scaffold copy as a genuine second genome
    # occurrence. Supplying a noalt FASTA is NOT sufficient — the annotation still carries the
    # scaffold gene rows. Both must be filtered.
    if (filter_to_primary_contigs) {
        call FilterPrimaryContigs {
            input:
                fasta           = fasta,
                gene_annotation = gene_annotation,
                docker_image    = docker_image,
                memory_gb       = 4,
                disk_gb         = disk_gb,
                preemptible     = preemptible,
        }
    }

    File  build_fasta       = select_first([FilterPrimaryContigs.primary_fasta, fasta])
    File  build_fasta_index = select_first([FilterPrimaryContigs.primary_fasta_index, fasta_index])
    File  build_annotation  = select_first([FilterPrimaryContigs.primary_annotation, gene_annotation])

    call BuildFusionIndex {
        input:
            gene_annotation         = build_annotation,
            fasta                   = build_fasta,
            fasta_index             = build_fasta_index,
            index_name              = index_name,
            kmer_size               = kmer_size,
            min_gene_kmers          = min_gene_kmers,
            genes                   = genes,
            check_genome_uniqueness = check_genome_uniqueness,
            max_genome_copies       = max_genome_copies,
            write_copy_histogram    = write_copy_histogram,
            write_bed               = write_bed,
            write_bed_by_copies     = write_bed_by_copies,
            write_gene_stats        = write_gene_stats,
            edit_distance_filter    = edit_distance_filter,
            panel_unique_genes      = panel_unique_genes,
            allow_empty_genes       = allow_empty_genes,
            threads                 = threads,
            gene_padding            = gene_padding,
            docker_image            = docker_image,
            memory_gb               = memory_gb,
            disk_gb                 = disk_gb,
            preemptible             = preemptible,
    }

    output {
        File        fusion_index   = BuildFusionIndex.fusion_index
        Array[File] copy_histogram = BuildFusionIndex.copy_histogram
        Array[File] bed            = BuildFusionIndex.bed
        Array[File] beds_by_copies = BuildFusionIndex.beds_by_copies
        Array[File] gene_stats     = BuildFusionIndex.gene_stats
        String      kintsugi_version   = BuildFusionIndex.kintsugi_version
    }
}

task BuildFusionIndex {

    input {
        File   gene_annotation
        File   fasta
        File   fasta_index
        String index_name

        Int    kmer_size
        Int    min_gene_kmers
        File   genes

        Boolean check_genome_uniqueness
        Int     max_genome_copies

        Boolean write_copy_histogram
        Boolean write_bed
        Boolean write_bed_by_copies
        Boolean write_gene_stats
        Int     edit_distance_filter
        String  panel_unique_genes
        String  allow_empty_genes
        Int     threads
        Int     gene_padding

        String docker_image
        Int    memory_gb
        Int    disk_gb
        Int    preemptible
    }

    String output_db             = index_name + ".duckdb"
    String copy_histogram_tsv    = index_name + ".copy_histogram.tsv"
    String bed_file              = index_name + ".unique.bed"
    String bed_by_copies_prefix  = index_name
    String gene_stats_tsv        = index_name + ".gene_stats.tsv"

    command <<<
        set -euo pipefail

        # Record the kintsugi version (e.g. "kintsugi 0.1.8" -> "0.1.8") for the Terra
        # data table, so each index is traceable to the binary that built it.
        kintsugi --version | awk '{print $2}' > kintsugi_version.txt

        # Stage the reference FASTA and its .fai side by side.
        # The builder opens exactly <fasta>.fai, and Terra Data Repo localises the FASTA and its
        # index into different directories. Both are linked into staged_ref/ under the FASTA's
        # basename, and that link is what --fasta names (as in kintsugi_fusions.wdl).
        mkdir -p staged_ref
        ln -s "~{fasta}" "staged_ref/$(basename "~{fasta}")"
        ln -s "~{fasta_index}" "staged_ref/$(basename "~{fasta}").fai"

        kintsugi build-fusion-index \
            --gene-annotation "~{gene_annotation}" \
            --fasta           "staged_ref/$(basename "~{fasta}")" \
            --output          "~{output_db}" \
            --kmer-size       ~{kmer_size} \
            --min-gene-kmers  ~{min_gene_kmers} \
            --genes           "~{genes}" \
            ~{if check_genome_uniqueness then "--check-genome-uniqueness" else ""} \
            ~{if check_genome_uniqueness then "--max-genome-copies " + max_genome_copies else ""} \
            ~{if write_copy_histogram then "--copy-histogram-output \"" + copy_histogram_tsv + "\"" else ""} \
            ~{if write_bed            then "--bed-output \"" + bed_file + "\"" else ""} \
            ~{if write_bed_by_copies  then "--bed-output-by-copies \"" + bed_by_copies_prefix + "\"" else ""} \
            ~{if write_gene_stats     then "--gene-stats-output \"" + gene_stats_tsv + "\"" else ""} \
            ~{if edit_distance_filter > 0 then "--edit-distance-filter " + edit_distance_filter else ""} \
            ~{if panel_unique_genes != "" then "--panel-unique-genes \"" + panel_unique_genes + "\"" else ""} \
            ~{if allow_empty_genes != "" then "--allow-empty-genes \"" + allow_empty_genes + "\"" else ""} \
            ~{if gene_padding > 0 then "--gene-padding " + gene_padding else ""} \
            ~{if threads > 0 then "--threads " + threads else ""}
    >>>

    output {
        File        fusion_index   = output_db
        Array[File] copy_histogram = if write_copy_histogram then [copy_histogram_tsv] else []
        Array[File] bed            = if write_bed            then [bed_file]            else []
        Array[File] beds_by_copies = glob("*.copies*.bed")
        Array[File] gene_stats     = if write_gene_stats     then [gene_stats_tsv]      else []
        String      kintsugi_version   = read_string("kintsugi_version.txt")
    }

    runtime {
        docker:      docker_image
        memory:      memory_gb + " GB"
        cpu:         if threads > 0 then threads else 8
        disks:       "local-disk " + disk_gb + " HDD"
        preemptible: preemptible
    }
}

## Restrict a reference FASTA and a gene annotation to primary-assembly contigs
## (1-22, X, Y, M/MT), dropping *_alt, *_fix, *_random, chrUn_*, HLA-*, chrEBV.
##
## The filtered FASTA is rewritten uncompressed at a fixed line width so the emitted .fai is
## byte-exact; the annotation keeps its original compression. `filter-primary-contigs` picks the
## annotation's chromosome column with the index builder's own layout code (GTF -> col 0;
## genePredExt+bin -> col 2; genePredExt -> col 1; refFlat -> col 2), so the filter and the
## indexer always agree on which genes exist. An empty or duplicated primary contig, or a FASTA
## with none, fails the task.
task FilterPrimaryContigs {
    input {
        File   fasta
        File   gene_annotation
        String docker_image
        Int    memory_gb
        Int    disk_gb
        Int    preemptible
    }

    # Always plain text: the .fai byte offsets are only meaningful for an uncompressed FASTA.
    String fa_out  = "primary.fa"
    String ann_out = "primary." + basename(gene_annotation)

    command <<<
        set -euo pipefail
        kintsugi filter-primary-contigs \
            --fasta       "~{fasta}"           --out-fasta      "~{fa_out}" \
            --annotation  "~{gene_annotation}" --out-annotation "~{ann_out}"
    >>>

    output {
        File primary_fasta       = fa_out
        File primary_fasta_index = fa_out + ".fai"
        File primary_annotation  = ann_out
    }

    runtime {
        docker:      docker_image
        memory:      memory_gb + " GB"
        cpu:         1
        disks:       "local-disk " + disk_gb + " HDD"
        preemptible: preemptible
    }
}
