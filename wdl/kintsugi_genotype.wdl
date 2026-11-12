version 1.0

## kintsugi_genotype.wdl — search a sample's reads for a previously-observed fusion
## junction by its genome-novel k-mers.
##
## `fusions` answers "is there a fusion here?"; this answers "is THIS junction here?" —
## the follow-up question for a patient whose fusion was already called. Run the de-novo
## caller on every longitudinal sample as well: abundant evidence should be CALLED, and
## genotyping exists for the regime BELOW the caller's support floor. A useful side
## reading when both run on one draw: the caller calling the PAIR while genotype reads
## zero signature k-mers means the same genes fused at a DIFFERENT junction — breakpoint
## drift, not absence.
##
## The signature derives at run time from files the DIAGNOSTIC fusions run already wrote —
## there is no signature artifact to build or version:
##
##   novel_tsv      - the diagnostic run's `--fusion-novel-kmers-output`
##   junctions_tsv  - the diagnostic run's `--fusion-junction-calls` (junction intervals:
##                    only k-mer windows that SPAN a junction contribute — the
##                    junction-window rule that keeps germline k-mers out, reference gaps
##                    and variants near the breakpoint alike; needs --reference in that run)
##   contigs_fasta  - OPTIONAL but recommended: the run's `--fusion-contigs-output`. The
##                    junction TSV names only the representative contig of a merged
##                    junction; the FASTA headers position every junction contig, which
##                    recovers the merged siblings' k-mers (more signature, same junction).
##   control_novel_tsvs - OPTIONAL unrelated libraries' novel TSVs; their k-mers are
##                    subtracted. Skipping this is allowed, warned about, and recorded.
##
## Verdicts: `detected` at >= min_fragments QUALIFYING fragments, `trace` below that,
## `not_detected` otherwise — where a fragment qualifies only by carrying a CONTIGUOUS
## block of >= min_kmer_block signature k-mers (carryover presents as a block on one or
## two fragments; a stray single k-mer is a coincidence and drives nothing).
##
## The BAM is expected to be a CONSENSUS BAM (one read name per molecule); no index is
## needed — the scan is one streaming pass, no alignment is consulted. input_bam may be a
## CRAM: it is then decoded with reference_fasta only, and refused at startup without it.

workflow KintsugiGenotype {
    input {
        String  sample_id
        # Exactly one input form: a consensus BAM, or FASTQ (r1 alone, or r1 + r2).
        File?   input_bam
        File?   fastq_r1
        File?   fastq_r2

        File    novel_tsv
        File    junctions_tsv
        File?   contigs_fasta
        Array[File] control_novel_tsvs = []

        # OPTIONAL corroboration tiers: with the reference the junction's arm sequences
        # are reconstructed at scan time, and the scan also reports mates of junction
        # reads landing in the partner arm plus gap-straddling fragments (one read wholly
        # in each arm). Corroboration only — never part of the verdict.
        File?   reference_fasta
        File?   reference_fasta_index
        Int     arm_window     = 500
        Int     min_arm_kmers  = 8
        Int     min_recovery_cross = 10
        Int     max_recovery_mm    = 2

        # Restrict to one gene pair ("EWSR1::FLI1", order-insensitive); default is every
        # pair with a PASSing junction contig. `contig` (with `pair`) selects one contig
        # REGARDLESS of verdict — the escape hatch for monitoring a junction the caller
        # rejected on support; the outputs disclose the source verdict loudly.
        String? pair
        Int?    contig

        Int     min_fragments  = 3
        Int     min_kmer_block = 5
        Int     kmer_size      = 23

        String  docker_image
        Int     cpu            = 2
        Int     memory_gb      = 8
        Int     disk_pad_gb    = 20
        Int     preemptible    = 2
    }

    call Genotype {
        input:
            sample_id          = sample_id,
            input_bam          = input_bam,
            fastq_r1           = fastq_r1,
            fastq_r2           = fastq_r2,
            novel_tsv          = novel_tsv,
            junctions_tsv      = junctions_tsv,
            contigs_fasta      = contigs_fasta,
            control_novel_tsvs = control_novel_tsvs,
            reference_fasta    = reference_fasta,
            reference_fasta_index = reference_fasta_index,
            arm_window         = arm_window,
            min_arm_kmers      = min_arm_kmers,
            min_recovery_cross = min_recovery_cross,
            max_recovery_mm    = max_recovery_mm,
            pair               = pair,
            contig             = contig,
            min_fragments      = min_fragments,
            min_kmer_block     = min_kmer_block,
            kmer_size          = kmer_size,
            docker_image       = docker_image,
            cpu                = cpu,
            memory_gb          = memory_gb,
            disk_pad_gb        = disk_pad_gb,
            preemptible        = preemptible,
    }

    output {
        File genotype_tsv         = Genotype.genotype_tsv
        File genotype_html_report = Genotype.genotype_html_report
    }
}

task Genotype {
    input {
        String  sample_id
        File?   input_bam
        File?   fastq_r1
        File?   fastq_r2
        File    novel_tsv
        File    junctions_tsv
        File?   contigs_fasta
        Array[File] control_novel_tsvs
        File?   reference_fasta
        File?   reference_fasta_index
        Int     arm_window
        Int     min_arm_kmers
        Int     min_recovery_cross
        Int     max_recovery_mm
        String? pair
        Int?    contig
        Int     min_fragments
        Int     min_kmer_block
        Int     kmer_size
        String  docker_image
        Int     cpu
        Int     memory_gb
        Int     disk_pad_gb
        Int     preemptible
    }

    Int disk_gb = ceil(size(input_bam, "GB") + size(fastq_r1, "GB") + size(fastq_r2, "GB")) + disk_pad_gb
    String output_tsv  = sample_id + ".genotype.tsv"
    String output_html = sample_id + ".genotype.html"

    command <<<
        set -euo pipefail

        # kintsugi expects <fasta>.fai beside the FASTA; localisation may separate them.
        if [ -n "~{reference_fasta}" ] && [ -n "~{reference_fasta_index}" ]; then
            if [ ! -f "~{reference_fasta}.fai" ]; then
                ln -s "~{reference_fasta_index}" "~{reference_fasta}.fai"
            fi
        fi

        # One --control per control TSV, each path its own quoted argument (WDL 1.0 has no
        # quoting for arrays; fix review F4-2).
        CONTROLS=()
        while IFS= read -r f; do
            if [ -n "$f" ]; then CONTROLS+=(--control "$f"); fi
        done < "~{write_lines(control_novel_tsvs)}"

        kintsugi genotype \
            ~{"--bam \"" + input_bam + "\""} \
            ~{"--fastq \"" + fastq_r1 + "\""} ~{"\"" + fastq_r2 + "\""} \
            --novel          "~{novel_tsv}" \
            --junctions      "~{junctions_tsv}" \
            ~{"--contigs \"" + contigs_fasta + "\""} \
            "${CONTROLS[@]}" \
            ~{"--reference \"" + reference_fasta + "\""} \
            ~{if defined(reference_fasta) then "--arm-window " + arm_window else ""} \
            ~{if defined(reference_fasta) then "--min-arm-kmers " + min_arm_kmers else ""} \
            ~{if defined(reference_fasta) then "--min-recovery-cross " + min_recovery_cross else ""} \
            ~{if defined(reference_fasta) then "--max-recovery-mm " + max_recovery_mm else ""} \
            ~{"--pair \"" + pair + "\""} \
            ~{"--contig \"" + contig + "\""} \
            --min-fragments  ~{min_fragments} \
            --min-kmer-block ~{min_kmer_block} \
            --kmer-size      ~{kmer_size} \
            --sample-id      "~{sample_id}" \
            --output         "~{output_tsv}" \
            --html-report    "~{output_html}"
    >>>

    output {
        File genotype_tsv         = output_tsv
        File genotype_html_report = output_html
    }

    runtime {
        docker:      docker_image
        memory:      memory_gb + " GB"
        cpu:         cpu
        disks:       "local-disk " + disk_gb + " HDD"
        preemptible: preemptible
    }
}
