version 1.0

## kintsugi_fusions.wdl
##
## Detect gene fusions from a single BAM/CRAM file using a pre-built k-mer index.
## Scatter over a sample set on Terra to process a cohort in parallel.
##
## The k-mer index is built once with kintsugi_build_fusion_index.wdl and shared
## across all samples.
##
##
## Inputs:
##   input_bam             - BAM or CRAM file. A CRAM is decoded with reference_fasta only (it must
##                           hold every contig the CRAM header names); the run refuses a CRAM
##                           without it at startup and never looks a reference up any other way.
##   input_bam_index       - Corresponding .bai / .crai index
##   fusion_index          - DuckDB k-mer index from kintsugi_build_fusion_index.wdl
##   reference_fasta       - (optional) Reference FASTA; required for CRAM input and for the VCF.
##                           CHANGES CALLS: the named_breakend call class reads it (that class is
##                           on whenever reference_kmers is supplied, so reference_fasta is then
##                           REQUIRED unless breakend_names = false), and the shortarm rescue
##                           (a contig whose indexed arm run is under min_arm_kmer_run is
##                           re-measured against its genes' reference windows, anatomy_pad wide).
##                           It also enables contig anatomy (emit-only): each PASSing junction
##                           contig is decomposed against those windows, and the junction calls
##                           TSV + report say whether the event is the simple two-gene junction
##                           or carries an insertion / inversion / far-off-transcript breakend.
##   reference_fasta_index - (optional) Corresponding .fai index; linked beside the FASTA before
##                           the run (kintsugi reads <fasta>.fai), so the two may be localised
##                           into different directories (Terra Data Repo does)
##   sample_id             - (optional) sample identifier; defaults to SM tag in BAM header
##   kmer_size             - K-mer length; must match the index (default: 23)
##   min_kmer_hits         - Minimum unique k-mer hits to a gene for a read to be assigned (default: 1)
##   min_supporting_fragments  - Minimum fragment pairs to report a fusion (default: 1)
##   max_kmer_copies       - (optional) ignore k-mers seen more than this many times genome-wide;
##                           requires an index built with check_genome_uniqueness=true
##   min_coherent_fragments - require at least this many fragments (qnames) with a coherent A-block→B-block
##                           k-mer partition; 0 = disabled (default); set to 1+ to filter homology artifacts
##   min_anchor_kmers      - minimum k-mer hits from each gene for a spanning read to count as anchored
##                           (default: 3; only relevant when min_coherent_fragments > 0)
##   NOTE: the optional filter inputs below are only passed when set; leaving them unset
##   inherits kintsugi's built-in defaults, which ARE the default configuration. The two
##   ceilings are Strings so the binary's explicit disable value ("off") can be passed.
##   min_junction_spanning_molecules - junction-calls floor (see --help): a junction row passes when its
##                           own verdict passes and its contig has at least this many independent
##                           molecules (the count min_contig_molecules reads) (default: 3)
##   junction_straddle_max_insert - longest molecule (bp) a mate pair straddling a junction
##                           (R1 on one side, R2 on the other, no read across it) may imply and
##                           still count as a spanning molecule; such a pair must also place its
##                           mates on opposite strands, facing each other (default: 1000)
##   min_contig_molecules  - contig-level floor on independent molecules spanning the junction;
##                           0 = off (every contig passes)
##   max_contig_mm_rate    - (optional) ceiling on a contig's read-vs-contig mismatch rate;
##                           unset = binary default 0.005 (ON); literal "off" disables; 0 is
##                           the STRICTEST setting, not off
##   min_arm_kmer_run      - (optional) floor on the longest contiguous single-gene k-mer run in
##                           each contig arm; unset = binary default 6 (ON); 0 = off
##   anatomy_pad           - padding (bp) around each gene's transcript bounds for the reference
##                           windows (default 250000, the binary's). CHANGES CALLS with
##                           reference_fasta: the shortarm rescue re-measures a short arm there.
##   min_distinct_starts   - (optional) floor on distinct fragment start positions among a
##                           contig's spanning molecules; unset = binary default 2 (ON); 0 = off
##   max_contig_dup_ratio  - (optional) ceiling on the collapsed-duplicate fraction among
##                           spanning molecules; unset = binary default "off" (1.0 until
##                           v0.1.28, which could never fire); a value below 1 enables it
##   junction_boundaries   - locate junctions by enumerating gene-label boundaries instead of
##                           requiring globally disjoint gene blocks; adds calls, never removes
##   seed_novel_first      - seed contig assembly from genome-novel k-mers first; requires
##                           reference_kmers. CHANGES CONTIGS, so it changes verdicts.
##   fusion_repool_flips / fusion_repool_mismatches
##                         - repool seeding thresholds (see input block); unset inherits the
##                           binary defaults, 0 disables a seed, both 0 = pre-repool caller
##   marker_metrics        - exclude marker-foreign fragments from contig metrics; requires
##                           reference_kmers
##   marker_support        - exclude marker-foreign molecules from support counts; requires
##                           reference_kmers (default true, so reference_kmers is effectively
##                           required under defaults)
##   second_pass / second_pass_min_block / second_pass_min_crossing_windows /
##   second_pass_max_recruit_molecules / second_pass_min_recruit_molecules
##                         - see the input block; unset second_pass follows the binary's rule
##                           (ON whenever reference_kmers is supplied).
##                           second_pass_min_crossing_windows (default 5) is the credit guard
##                           and the flood cap's count, one threshold for both: a recruit is
##                           credited only when one read holds that many consecutive windows
##                           crossing the junction, and the cap counts exactly the fragments
##                           holding them. CHANGES CALLS. Change after v0.1.26.
##   gene_annotation       - (optional) refFlat/genePred for anatomy segment gene names
##   cytobands             - (optional) UCSC cytoBand.txt[.gz]: bands and centromeres on the HTML
##                           report's genome-path chromosomes (emit-only; plain bars without it)
##   mane_summary          - (optional) NCBI MANE summary: the HTML report's gene models use each
##                           gene's MANE Select transcript (emit-only)
##   skip_version_check    - accept an index built by a different kintsugi version; not part
##                           of the default configuration (see docs/CONFIGURATION.md)
##   keep_duplicate_flagged - treat duplicate-flagged (0x400) records as calling reads. OFF by
##                           default: the binary honours upstream duplicate marking, which comes
##                           from the aligner's placements of each read and its mate. UMI-
##                           consensus input must not be duplicate-marked (docs/CONFIGURATION.md);
##                           true groups copies by the binary's own molecule identity (UMI tag
##                           and contig-space footprint) instead. CHANGES CALLS; true is not the
##                           default configuration.
##   allow_duplicate_primary_records - merge several PRIMARY records under one read name and mate
##                           instead of refusing the run. OFF by default: the SAM specification
##                           allows one primary record per read, and two under one name are two
##                           reads given one name upstream (lanes or files merged without unique
##                           read names); merged, they undercount support. The run stops on such
##                           a collision among the records it collects, naming the read; true
##                           merges them with a warning and qc.json counts them
##                           (n_duplicate_primary_records). CHANGES CALLS; true is not the
##                           default configuration.
##   require_artifact_fingerprints - refuse an index, reference k-mer filter or positions
##                           sidecar whose identity cannot be checked (built before build
##                           fingerprints, or before fingerprint schema 2's per-contig digests).
##                           Default TRUE, as on the command line: part of the default
##                           configuration, so the pipeline needs artifacts built by v0.1.24 or
##                           later. Passed as a value, so false reaches the binary. Setting it
##                           false is outside the default configuration (artifacts then load with a warning and
##                           read `unverified` in provenance). A definite assembly mismatch is
##                           refused either way.
##   emit_unique_anchor    - (optional) emit the per-call n_unique_anchored count without
##                           filtering, so any unique-anchor threshold can be applied offline.
##                           Requires a --check-genome-uniqueness index. Default: false.
##   comment_text          - (optional) free-text note echoed straight to the data table (as the
##                           `comment` output); not processed by kintsugi, never written to the Parquet/TSV
##   docker_image          - kintsugi Docker image, e.g. ghcr.io/broadinstitute/kintsugi:latest
##   memory_gb             - Memory in GB (default: 32; increase to 64 for high-coverage WGS)
##   disk_gb               - Disk space in GB (default: 100)
##   preemptible           - Preemptible retries (default: 2)
##   cpu                   - Threads for the BAM scan (default: 1 = single-threaded, byte-identical).
##                           >1 scans reference contigs in parallel and requires the BAM/CRAM index
##                           (input_bam_index is always provided here). Sets both --threads and runtime cpu.
##
## Diagnostic-output toggles (all default `true` except `emit_kmer_hits`, `vcf_pass_only` and
## `emit_molecules`):
## the Parquet (`fusions_parquet`) is always produced;
## everything else below is emit-only and individually optional so a run that doesn't need a given
## artifact can skip both the file and its share of the extra BAM pass it costs.
##   emit_reads_bam        - produce reads_bam/reads_bam_index (default: true)
##   emit_tsv              - produce fusions_tsv (default: true)
##   emit_kmer_hits        - produce kmer_hits_tsv (default: false; change after v0.1.33, was true). A
##                           debugging table, one row per k-mer hit; the largest output, and writing
##                           it runs the breakpoint pass on one thread
##   emit_breakpoints      - produce breakpoints_tsv (default: true)
##   emit_vaf              - produce fusions_vaf (default: true; change after v0.1.32, was false). VAF is
##                           a research-only estimate from aligned reads; it reads windows around each
##                           passing junction (seconds), and also adds the VAF fields to the calls TSV
##                           and the VCF. It measures the library only on the full BAM: an evidence
##                           BAM holds almost no wild-type reads, so VAF from one is inflated
##   emit_qc               - produce fusions_qc (default: true)
##   emit_fragments        - produce fusions_fragments (default: true)
##   emit_contigs          - produce fusions_contigs (default: true)
##   emit_html_report      - produce fusions_html_report (default: true)
##   emit_junction_calls   - produce fusions_junction_calls (default: true)
##   emit_vcf              - produce fusions_vcf (default: true; written only when reference_fasta is
##                           given, which the VCF needs for REF bases, ##contig lines and orientation)
##   vcf_pass_only         - fusions_vcf holds only the calls' records (--vcf-pass-only; default:
##                           false, the full VCF: every judged candidate with its reason in FILTER).
##                           Either way only FILTER=PASS records are calls
##   emit_novel_kmers      - produce fusions_novel_kmers (default: true; change after v0.1.33, was
##                           false). It needs reference_kmers, since novelty is what it lists, and it
##                           is the signature source `kintsugi genotype` reads for a two-gene junction
##                           (with fusions_junction_calls), so a diagnostic run can seed genotyping
##   emit_molecules        - produce fusions_molecules (default: FALSE — one row per read per contig)
##
## reference_kmers is the input that unlocks novelty: n_novel / novel_run on every contig, `C` in
## the report's k-mer track, marker_metrics, and fusions_novel_kmers. Build it once per reference
## with kintsugi_build_reference_kmers.wdl — it is a sidecar keyed on (reference FASTA, k), so one file
## serves every panel and every fusion-index version. Note marker_metrics WITHOUT it is now an
## error rather than a silent no-op.
##
## reference_positions is a SECOND, different sidecar, keyed on (reference FASTA, k, sample_mod) and
## built with kintsugi_build_reference_positions.wdl. reference_kmers says whether a k-mer occurs in
## the genome; reference_positions says WHERE. Breakend chaining places every foreign arm with it,
## and finds every breakend's gene-side wall against reference_fasta; neither reads the aligner's
## records. Breakend chaining is a call class (bridged fusions are rows of fusions_parquet), so it
## is on whenever reference_kmers is supplied, WHATEVER outputs are requested; reference_positions
## AND reference_fasta are therefore REQUIRED with reference_kmers unless breakends = false is set
## explicitly. Without them the task stops at startup with a message naming them; it never skips
## the call class silently.
## Breakend naming (the named_breakend call class) follows the same rule: on whenever
## reference_kmers is supplied, and then reference_fasta and reference_positions are REQUIRED
## unless breakend_names = false; without them the task stops at startup rather than drop the class.
##
## Outputs (each below `fusions_run_record` is `File?` — present iff its `emit_*` toggle is true):
##   (file names: every output is <stem>.fusions.<kind>, <stem> the input BAM's name without .bam/.cram;
##   Kintsugi's own naming rules are in docs/OUTPUTS.md, "How output files are named")
##   fusions_parquet       - Per-fusion detection results Parquet
##   fusions_provenance    - provenance sidecar (<stem>.fusions.provenance.json; always delivered): the binary,
##                           input identities, artifact fingerprints and every resolved setting, the same
##                           record as the parquet's kintsugi.* metadata. New after v0.1.30
##   fusions_run_record    - run record (<stem>.fusions.run_record.json; always delivered): what the run read
##                           and found, as facts: input SHA-256, identities, coverage, PASS calls with
##                           breakpoints, limits and a manifest of every other output (docs/OUTPUTS.md,
##                           "Run record"). New after v0.1.30
##   reads_bam             - BAM of all reads from fusion-supporting fragments (empty BAM when no fusions)
##   reads_bam_index       - Corresponding .bai index
##   fusions_tsv           - Human-readable fusion results TSV (header-only when no fusions)
##   kmer_hits_tsv         - Per-k-mer hits TSV for fusion-supporting reads (header-only when no fusions)
##   breakpoints_tsv       - Per-fusion breakpoint coordinates derived from junction-spanning reads
##   fusions_junction_calls - Junction-level fusion calls TSV: one row per merged junction contig
##                           (isoforms separate), with per-junction breakpoints, n_spanning,
##                           and the anatomy columns
##   fusions_vcf           - VCF 4.2 of the junctions (PASS and rejected, verdict in FILTER), bridged
##                           fusions and named breakends as MATEID-linked BND records
##                           (docs/VCF_OUTPUT.md); a projection of the Parquet for VCF consumers. Only
##                           FILTER=PASS records are calls and reportable: select PASS, as for other
##                           callers' VCFs (vcf_pass_only writes the PASS records alone). Bgzipped
##                           (<stem>.fusions.vcf.gz); change after v0.1.30: plain text
##   fusions_vcf_index     - tabix index of fusions_vcf (<stem>.fusions.vcf.gz.tbi), written by Kintsugi
##   fusions_named_breakends - named breakends TSV (<stem>.fusions.named.tsv): every breakend tail the
##                           naming path took to a verdict (docs/OUTPUTS.md, "Named breakends TSV"); absent
##                           when naming is off. New after v0.1.30
##   fusions_vaf           - junction VAF TSV (needs indexed BAM + reference)
##   fusions_qc            - run QC TSV
##   fusions_fragments     - per-fragment support TSV
##   fusions_contigs       - assembled contigs FASTA (verdict + evidence disclosure per header)
##   fusions_html_report   - Self-contained single-sample HTML report (metric explorer + read-vs-contig
##                           pileup with per-read BAM alignment + all-calls table); open in a browser
##   fusions_novel_kmers   - Contiguous stretches of each contig that occur in NO reference locus, as
##                           sequence: one row per run, slide a k-wide window over `seq` to recover
##                           the k-mers. A set of these is a rearrangement-specific screen
##   fusions_molecules     - One row per READ of every spanning molecule, with its placement and the
##                           duplicate-group IDs the caller assigned — how n_span / n_footprints /
##                           n_starts / dup_ratio were arrived at
##   kintsugi_version          - kintsugi binary version string (e.g. "0.1.8") for provenance in the data table
##   comment               - the free-text note passed in via comment_text (if any), as a data-table column

workflow KintsugiFusions {

    input {
        File  input_bam
        File  input_bam_index
        File  fusion_index
        File? reference_fasta
        File? reference_fasta_index
        # Optional gene annotation (GTF or genePred, gz ok — same formats as
        # build-fusion-index) for NAMING anatomy segments that land outside the pair's
        # transcripts. Only consulted when reference_fasta is given.
        File? gene_annotation
        # Optional UCSC cytoband table for the HTML report's genome-path plot (emit-only).
        File? cytobands
        # Optional NCBI MANE summary for the HTML report's gene models (emit-only).
        File? mane_summary

        String? sample_id
        Int     kmer_size            = 23
        Int     min_kmer_hits        = 1
        Int     min_supporting_fragments = 1
        Int?    max_kmer_copies
        Boolean? skip_version_check
        Boolean require_artifact_fingerprints = true
        # Duplicate-flagged records as calling reads. OFF (false) is the default configuration:
        # upstream duplicate marking is honoured. CHANGES CALLS.
        Boolean keep_duplicate_flagged = false
        # Merge several primary records of one read instead of refusing the run. OFF (false) is
        # the default configuration. CHANGES CALLS.
        Boolean allow_duplicate_primary_records = false
        # CONTIG-level as of v0.5.7, and tags (contig_filter=lowcoherence) rather than
        # dropping rows. 0 = off.
        Int      min_coherent_fragments = 0
        Int      min_anchor_kmers       = 3
        Boolean  emit_unique_anchor      = false
        Int      min_junction_spanning_molecules   = 3
        # A straddling mate pair spans a junction only as one molecule's two ends: opposite
        # strands, facing each other, an implied insert at most this many bases.
        Int      junction_straddle_max_insert = 1000
        # Contig-level support floor: a contig is contig_filter=PASS only when at least this
        # many independent molecules span its junction. 0 = off (every contig passes).
        Int      min_contig_molecules    = 3
        # Unset = the binary's defaults (mm_rate 0.005, arm run 6, starts 2),
        # NOT off. Off is the literal "off" for the ceiling, 0 for the two floors; 0 on
        # the ceiling is the STRICTEST setting.
        String?  max_contig_mm_rate
        Int?     min_arm_kmer_run
        Int      anatomy_pad = 250000
        Int?     min_distinct_starts
        String?  max_contig_dup_ratio
        # Locate junctions by enumerating gene-label boundaries instead of requiring the
        # contig's two gene blocks to be globally disjoint. Adds calls, never removes them.
        Boolean  junction_boundaries    = true
        # Seed contig assembly from k-mers the reference genome does not contain, before the
        # highest-coverage ones, so a walk starts INSIDE a junction rather than letting the
        # better-covered wild-type allele claim the shared downstream sequence first. Requires
        # reference_kmers; kintsugi errors without it. CHANGES CONTIGS, so it changes verdicts.
        Boolean  seed_novel_first       = true
        # Repool: split a junction contig whose own pool contradicts it and assemble the
        # excluded fragments into a contig of their own. repool_flips seeds the split from
        # fragments with >= N gene-label flips; repool_mismatches from fragments with >= N
        # mismatches against the contig (the general criterion -- most foreign reads carry no
        # flip). Final membership is decided by best-fit competition between the rebuilt
        # contigs, not by the seed. ON BY DEFAULT in kintsugi (5 and 8): unset here inherits that.
        # 0 disables a seed; both 0 = the pre-repool caller, for control runs. CHANGES CONTIGS,
        # so non-default values are a different caller, not a different threshold.
        Int?     fusion_repool_flips
        Int?     fusion_repool_mismatches
        # Exclude marker-foreign fragments from each contig's metrics. Requires reference_kmers,
        # and kintsugi now REFUSES the combination without it rather than doing nothing: markers are
        # contig k-mers the reference does not contain, so with no filter there are none.
        Boolean  marker_metrics         = true
        # Exclude marker-foreign spanning molecules from each contig's SUPPORT counts (and so
        # from the support floors): a fragment whose bases contradict the contig at one of its
        # private k-mers is evidence against it, not a molecule vouching for it. NOTE:
        # true (the default) without reference_kmers is a hard error — same as
        # marker_metrics and seed_novel_first — so under defaults reference_kmers is
        # effectively a required input.
        Boolean  marker_support         = true

        # SECOND PASS: after assembly, re-scan the BAM for junction-crossing
        # fragments that pass 1 could not admit — reads reaching under k bases into the
        # partner gene carry no partner k-mer, but they carry the junction's genome-novel
        # C k-mers. Recruited molecules (counted as molecules by the pass-1 rule,
        # junction-straddling C runs only,
        # at least second_pass_min_block consecutive C k-mers on one read, matched footprint
        # spanning the junction, and at least second_pass_min_crossing_windows consecutive
        # junction-crossing windows on one read: the credit guard) count toward
        # min-contig-molecules ONLY — their distinct genomic starts are shown in the
        # HTML report (from the aligner's positions, display only) but never counted toward
        # min-distinct-starts. Recruits extend contigs whose ends they exact-overlap, are
        # disclosed as n_recruited / n_recruit_raw on the FASTA, are drawn tinted in the
        # report, and are merged XC-tagged into the evidence BAM when emit_reads_bam is
        # true. CHANGES CALLS. Requires reference_kmers.
        # second_pass_min_crossing_windows (default 5): the credit guard. Spanning is
        # decided by one base at the wall, which one sequencing error can supply; a recruit
        # must also hold this many consecutive windows that cross the junction (each covers
        # a wall's uncertainty region, where the walls' own likelihoods say the wall may be,
        # with a confidently placed base either side) on one read. The flood cap counts with the same
        # threshold, so every credited recruit is counted. Change after v0.1.26 (credit read
        # spanning alone; the cap counted every candidate).
        # second_pass_max_recruit_molecules is the flood cap: a contig with more deduplicated
        # fragments carrying its junction (that block of junction-crossing windows, spanning
        # or not) than this is matching repeats, not one event, and its recruits are
        # discarded entirely (disclosed as n_recruit_raw beside n_recruited=0).
        # second_pass_min_recruit_molecules: recruits are credited only when at least this many
        # deduplicated molecules recruit to the contig (0/1 disables) — a single
        # one-sided recruit must not be a call's deciding fragment. All four knobs CHANGE
        # CALLS (recruits count toward the support floor).
        # second_pass: unset (default) inherits the binary's auto rule — ON whenever
        # reference_kmers is supplied (the default configuration), off otherwise. Explicit
        # true makes a missing reference_kmers an error; explicit false turns it off.
        Boolean? second_pass
        Int      second_pass_min_block     = 8
        Int      second_pass_min_crossing_windows = 5
        Int      second_pass_max_recruit_molecules  = 50
        Int      second_pass_min_recruit_molecules  = 2

        # BREAKENDS (EXPERIMENTAL): detect single-gene breakend junctions from their
        # genome-novel straddle k-mers, find each one's gene-side wall and place its foreign
        # arm by sequence (no CIGAR, SA, MAPQ or mate field decides anything), and chain two
        # breakends of different genes across an inserted segment into a bridged fusion.
        # Recovers insertion-bridged events the pair caller is blind to. Requires
        # reference_kmers, reference_positions and reference_fasta. Results land in breakends_tsv (and the HTML report's
        # breakend section); when emit_reads_bam is true the breakend reads are merged
        # into the evidence BAM (BK-tagged), making it self-sufficient for a re-run.
        # breakends: unset (default) follows the binary's rule — ON whenever reference_kmers
        # is supplied, whatever outputs are requested (bridged fusions are call rows of
        # fusions_parquet / fusions_tsv, VCF events and report entries). CHANGES CALLS.
        # breakend_names: unset (default) follows the binary's rule — ON whenever
        # reference_kmers is supplied, and then a missing reference_fasta or reference_positions
        # stops the task; named breakends are call rows too (call class named_breakend).
        # Explicit false turns it off. CHANGES CALLS.
        # breakend_min_molecules: independent-molecule floor per breakend (unset =
        # min_contig_molecules). See docs/BREAKEND_CHAINING.md. It and the chaining knobs below
        # (breakend_min_straddle_block, breakend_max_per_gene, bridge_max_span,
        # bridge_min_arm_molecules) CHANGE CALLS: they decide which bridged fusions are called.
        # breakend_name_margin: the genome-wide edit margin a named partner's tail must hold,
        # 2 or 3 (a name holding only at 2 is reported and flagged thin). CHANGES CALLS.
        # breakend_name_min_molecules: independent molecules that must carry a named junction.
        # CHANGES CALLS. Both defaults equal the binary's (checked by src/wdl_drift.rs).
        Boolean? breakends
        Boolean? breakend_names
        Int      breakend_name_margin        = 2
        Int      breakend_name_min_molecules = 4
        Boolean  emit_breakends            = true
        # emit_named_breakends: the named breakends TSV (--fusion-named-breakends-output), written when
        # breakend naming runs; the side file a named call is cross-checked against. Emit-only.
        Boolean  emit_named_breakends      = true
        Int?     breakend_min_molecules
        Int      breakend_min_straddle_block = 8
        Int      breakend_max_per_gene       = 6
        Int      bridge_max_span             = 25000
        Int      bridge_min_arm_molecules    = 4
        # No effect (partner corroboration from SA entries was removed); accepted so existing
        # inputs still validate, passed through only when set, and the task then warns.
        Int?     bridge_min_partner_molecules

        # Genome k-mer membership filter, built once per reference by
        # `kintsugi build-reference-kmers` (see kintsugi_build_reference_kmers.wdl). A
        # sidecar, not part of the fusion index: it depends only on (reference FASTA, k), so one
        # file serves every panel and every index version.
        #
        # CHANGES CALLS: supplying it turns on, by default, the second pass, breakend chaining
        # and breakend naming (each a source of calls), and the default-on seed_novel_first,
        # marker_metrics and marker_support read it (each is an error without it), so under the
        # defaults it is a required input. It also unlocks everything that needs "is this
        # sequence in the genome at all": n_novel / novel_run on every contig, `C` in the HTML
        # report's k-mer track, the marker labels behind marker_metrics, and novel_kmers_tsv
        # below. Absent = those are unmeasured, which the report distinguishes from
        # measured-and-zero.
        File?    reference_kmers

        # Reference POSITIONS sidecar, built once per (reference FASTA, k, sample_mod) by
        # `kintsugi build-reference-positions` (see kintsugi_build_reference_positions.wdl). Where
        # reference_kmers answers "does this k-mer occur anywhere", this answers "where" — the one
        # locus each genome-unique k-mer occupies.
        #
        # REQUIRED whenever breakend chaining or naming is on (both are, by default, with
        # reference_kmers): every breakend's foreign arm is placed by its assembled foreign
        # consensus's genome-unique k-mers, looked up here. CHANGES CALLS.
        #
        # breakend_placement: "kmer" is the only route (and the default when unset). The former
        # "sa" route (the aligner's split-read tags) was removed; asking for it stops the task.
        File?    reference_positions
        String?  breakend_placement

        # Diagnostic-output toggles — all default true except emit_kmer_hits. See header note.
        Boolean  emit_reads_bam      = true
        Boolean  emit_tsv            = true
        Boolean  emit_kmer_hits      = false
        Boolean  emit_breakpoints    = true
        Boolean  emit_vaf            = true
        Boolean  emit_qc             = true
        Boolean  emit_fragments      = true
        Boolean  emit_contigs        = true
        Boolean  emit_html_report    = true
        Boolean  emit_junction_calls = true
        Boolean  emit_vcf            = true
        Boolean  vcf_pass_only       = false

        # novel_kmers defaults TRUE: it is the signature `kintsugi genotype` reads for a two-gene
        # junction, so every diagnostic run can seed genotyping (change after v0.1.33, was false).
        # It needs reference_kmers — novelty is what it lists — so it is emitted only when both
        # are given.
        #
        # molecules defaults FALSE, unlike the toggles above, because it is per-read detail rather
        # than one row per call, among the largest outputs kintsugi produces. Turn it on for the
        # samples worth explaining; it needs nothing extra.
        Boolean  emit_novel_kmers    = true
        Boolean  emit_molecules      = false
        # Drop novel runs shorter than this. 1 = emit everything; a junction run is around k-1,
        # and single-k-mer runs are what one assembly substitution produces.
        Int      min_novel_run       = 1
        # Only explain contigs with at least this many spanning molecules. 1 = every junction
        # contig; 2 drops the long tail that cannot show the duplicate-grouping question the
        # output exists to answer.
        Int      molecules_min_span  = 1

        String?  comment_text

        String docker_image
        Int    memory_gb   = 32
        Int    disk_gb     = 100
        Int    preemptible = 2
        Int    cpu         = 1
    }

    call Fusions {
        input:
            input_bam                  = input_bam,
            input_bam_index            = input_bam_index,
            fusion_index               = fusion_index,
            reference_fasta            = reference_fasta,
            reference_fasta_index      = reference_fasta_index,
            sample_id                  = sample_id,
            kmer_size                  = kmer_size,
            min_kmer_hits              = min_kmer_hits,
            min_supporting_fragments       = min_supporting_fragments,
            max_kmer_copies            = max_kmer_copies,
            skip_version_check         = skip_version_check,
            require_artifact_fingerprints = require_artifact_fingerprints,
            keep_duplicate_flagged     = keep_duplicate_flagged,
            allow_duplicate_primary_records = allow_duplicate_primary_records,
            min_coherent_fragments     = min_coherent_fragments,
            min_anchor_kmers           = min_anchor_kmers,
            emit_unique_anchor         = emit_unique_anchor,
            min_junction_spanning_molecules      = min_junction_spanning_molecules,
            junction_straddle_max_insert = junction_straddle_max_insert,
            min_contig_molecules       = min_contig_molecules,
            max_contig_mm_rate         = max_contig_mm_rate,
            min_arm_kmer_run           = min_arm_kmer_run,
            anatomy_pad                = anatomy_pad,
            min_distinct_starts        = min_distinct_starts,
            max_contig_dup_ratio       = max_contig_dup_ratio,
            junction_boundaries        = junction_boundaries,
            seed_novel_first           = seed_novel_first,
            fusion_repool_flips        = fusion_repool_flips,
            fusion_repool_mismatches   = fusion_repool_mismatches,
            marker_metrics             = marker_metrics,
            marker_support             = marker_support,
            gene_annotation            = gene_annotation,
            cytobands                  = cytobands,
            mane_summary               = mane_summary,
            second_pass                = second_pass,
            second_pass_min_block      = second_pass_min_block,
            second_pass_min_crossing_windows = second_pass_min_crossing_windows,
            second_pass_max_recruit_molecules   = second_pass_max_recruit_molecules,
            second_pass_min_recruit_molecules   = second_pass_min_recruit_molecules,
            breakends                  = breakends,
            breakend_names             = breakend_names,
            breakend_name_margin       = breakend_name_margin,
            breakend_name_min_molecules = breakend_name_min_molecules,
            emit_breakends             = emit_breakends,
            emit_named_breakends       = emit_named_breakends,
            breakend_min_molecules     = breakend_min_molecules,
            breakend_min_straddle_block = breakend_min_straddle_block,
            breakend_max_per_gene       = breakend_max_per_gene,
            bridge_max_span             = bridge_max_span,
            bridge_min_arm_molecules    = bridge_min_arm_molecules,
            bridge_min_partner_molecules = bridge_min_partner_molecules,
            reference_kmers            = reference_kmers,
            reference_positions        = reference_positions,
            breakend_placement         = breakend_placement,
            emit_novel_kmers           = emit_novel_kmers,
            emit_molecules             = emit_molecules,
            min_novel_run              = min_novel_run,
            molecules_min_span         = molecules_min_span,
            emit_reads_bam             = emit_reads_bam,
            emit_tsv                   = emit_tsv,
            emit_kmer_hits             = emit_kmer_hits,
            emit_breakpoints           = emit_breakpoints,
            emit_vaf                   = emit_vaf,
            emit_qc                    = emit_qc,
            emit_fragments             = emit_fragments,
            emit_contigs               = emit_contigs,
            emit_html_report           = emit_html_report,
            emit_junction_calls        = emit_junction_calls,
            emit_vcf                   = emit_vcf,
            vcf_pass_only              = vcf_pass_only,
            docker_image           = docker_image,
            memory_gb              = memory_gb,
            disk_gb                = disk_gb,
            preemptible            = preemptible,
            cpu                    = cpu,
    }

    output {
        File    fusions_parquet = Fusions.fusions_parquet
        File    fusions_provenance = Fusions.fusions_provenance
        File    fusions_run_record = Fusions.fusions_run_record
        File?   reads_bam       = Fusions.reads_bam
        File?   reads_bam_index = Fusions.reads_bam_index
        File?   fusions_tsv     = Fusions.fusions_tsv
        File?   kmer_hits_tsv   = Fusions.kmer_hits_tsv
        File?   breakpoints_tsv = Fusions.breakpoints_tsv
        File?   fusions_vaf     = Fusions.fusions_vaf
        File?   fusions_qc      = Fusions.fusions_qc
        File?   fusions_fragments = Fusions.fusions_fragments
        File?   fusions_contigs  = Fusions.fusions_contigs
        File?   fusions_html_report = Fusions.fusions_html_report
        File?   fusions_junction_calls = Fusions.fusions_junction_calls
        File?   fusions_vcf         = Fusions.fusions_vcf
        File?   fusions_vcf_index   = Fusions.fusions_vcf_index
        File?   fusions_breakends   = Fusions.fusions_breakends
        File?   fusions_named_breakends = Fusions.fusions_named_breakends
        File?   fusions_novel_kmers = Fusions.fusions_novel_kmers
        File?   fusions_molecules   = Fusions.fusions_molecules
        String  kintsugi_version    = Fusions.kintsugi_version
        String? comment        = comment_text
    }
}

task Fusions {

    input {
        File  input_bam
        File  input_bam_index
        File  fusion_index
        File? reference_fasta
        File? reference_fasta_index
        # Optional gene annotation (GTF or genePred, gz ok — same formats as
        # build-fusion-index) for NAMING anatomy segments that land outside the pair's
        # transcripts. Only consulted when reference_fasta is given.
        File? gene_annotation
        # Optional UCSC cytoband table for the HTML report's genome-path plot (emit-only).
        File? cytobands
        # Optional NCBI MANE summary for the HTML report's gene models (emit-only).
        File? mane_summary

        String? sample_id
        Int     kmer_size
        Int     min_kmer_hits
        Int     min_supporting_fragments
        Int?    max_kmer_copies
        Boolean? skip_version_check
        Boolean  require_artifact_fingerprints
        Boolean  keep_duplicate_flagged
        Boolean  allow_duplicate_primary_records
        Int      min_coherent_fragments
        Int      min_anchor_kmers
        Boolean  emit_unique_anchor
        Int      min_junction_spanning_molecules
        Int      junction_straddle_max_insert
        Int      min_contig_molecules
        String?  max_contig_mm_rate
        Int?     min_arm_kmer_run
        Int      anatomy_pad
        Int?     min_distinct_starts
        String?  max_contig_dup_ratio
        Boolean  junction_boundaries
        Boolean  seed_novel_first
        Int?     fusion_repool_flips
        Int?     fusion_repool_mismatches
        Boolean  marker_metrics
        Boolean  marker_support
        Boolean? breakends
        Boolean? breakend_names
        Int      breakend_name_margin
        Int      breakend_name_min_molecules
        Boolean  emit_breakends
        Boolean  emit_named_breakends
        Int?     breakend_min_molecules
        Int      breakend_min_straddle_block
        Int      breakend_max_per_gene
        Int      bridge_max_span
        Int      bridge_min_arm_molecules
        Int?     bridge_min_partner_molecules
        Boolean? second_pass
        Int      second_pass_min_block
        Int      second_pass_min_crossing_windows
        Int      second_pass_max_recruit_molecules
        Int      second_pass_min_recruit_molecules
        File?    reference_kmers
        File?    reference_positions
        String?  breakend_placement
        Boolean  emit_novel_kmers
        Boolean  emit_molecules
        Int      min_novel_run
        Int      molecules_min_span

        Boolean  emit_reads_bam
        Boolean  emit_tsv
        Boolean  emit_kmer_hits
        Boolean  emit_breakpoints
        Boolean  emit_vaf
        Boolean  emit_qc
        Boolean  emit_fragments
        Boolean  emit_contigs
        Boolean  emit_html_report
        Boolean  emit_junction_calls
        Boolean  emit_vcf
        Boolean  vcf_pass_only

        String docker_image
        Int    memory_gb
        Int    disk_gb
        Int    preemptible
        Int    cpu
    }

    String stem                  = sub(basename(input_bam), "\\.(bam|cram)$", "")
    String output_parquet        = stem + ".fusions.parquet"
    # Written by Kintsugi beside the parquet on every run, named by replacing ".parquet"
    String output_provenance     = stem + ".fusions.provenance.json"
    String output_run_record     = stem + ".fusions.run_record.json"
    String output_reads_bam      = stem + ".fusions.bam"
    String output_reads_bam_bai  = stem + ".fusions.bam.bai"
    String output_tsv            = stem + ".fusions.tsv"
    String output_kmer_hits      = stem + ".fusions.kmer_hits.tsv"
    String output_breakpoints    = stem + ".fusions.breakpoints.tsv"
    # Junction VAF (per breakpoint end) + per-sample chimeric-noise QC. Emit-only. VAF uses
    # --reference (if supplied) for anchored clip realignment; else SA + mate-spanning.
    String output_vaf            = stem + ".fusions.vaf.tsv"
    String output_qc             = stem + ".fusions.qc.json"
    String output_fragments      = stem + ".fusions.fragments.tsv"
    String output_contigs        = stem + ".fusions.contigs.fa"
    String output_html           = stem + ".fusions.report.html"
    String output_junctions      = stem + ".fusions.junction_calls.tsv"
    String output_vcf            = stem + ".fusions.vcf.gz"
    String output_breakends      = stem + ".fusions.breakends.tsv"
    String output_named_breakends = stem + ".fusions.named.tsv"
    String output_novel_kmers    = stem + ".fusions.novel_kmers.tsv"
    String output_molecules      = stem + ".fusions.molecules.tsv"

    command <<<
        set -euo pipefail

        # Record the kintsugi version (e.g. "kintsugi 0.1.8" -> "0.1.8") for the Terra
        # data table, so each run's output is traceable to the binary that produced it.
        kintsugi --version | awk '{print $2}' > kintsugi_version.txt

        # --- stage the BAM and its index side by side -------------------------------
        # htslib looks for a coordinate index ONLY next to the alignment file. Terra Data
        # Repo gives every file its own UUID directory, so a TDR-sourced BAM and .bai
        # localize into DIFFERENT directories and htslib reports "could not retrieve index
        # file" -- which makes `--threads > 1` (the region-parallel path, which requires an
        # index) fail outright. Symlinking both into one directory here costs nothing, is a
        # no-op for workspace-bucket inputs that were already adjacent, and keeps
        # `--threads` usable on TDR data.
        #
        # The link keeps the BAM's ORIGINAL basename on purpose: `stem` -- and therefore
        # every output filename -- is derived from it in WDL, so renaming here would rename
        # all outputs.
        mkdir -p staged
        ln -s "~{input_bam}" "staged/~{basename(input_bam)}"
        # Canonical index name for htslib: <alignment>.bai / .crai. Also link the index's
        # own basename when it differs (e.g. sample.bai next to sample.bam), so either
        # naming convention resolves.
        case "~{basename(input_bam)}" in
            *.cram) ln -s "~{input_bam_index}" "staged/~{basename(input_bam)}.crai" ;;
            *)      ln -s "~{input_bam_index}" "staged/~{basename(input_bam)}.bai"  ;;
        esac
        if [ "~{basename(input_bam_index)}" != "~{basename(input_bam)}.bai" ] && \
           [ "~{basename(input_bam_index)}" != "~{basename(input_bam)}.crai" ]; then
            ln -s "~{input_bam_index}" "staged/~{basename(input_bam_index)}" || true
        fi
        ls -l staged/

        # --- stage the reference FASTA and its .fai side by side --------------------
        # kintsugi opens exactly <fasta>.fai at startup (and refuses the run without it), and
        # TDR localises the FASTA and its index into different directories, as it does the BAM
        # and .bai above. Both are linked into staged_ref/ under the FASTA's basename, and that
        # link is what --reference names. Without reference_fasta_index, a .fai already beside
        # the localised FASTA is linked instead.
        if [ -n "~{reference_fasta}" ]; then
            mkdir -p staged_ref
            ln -s "~{reference_fasta}" "staged_ref/$(basename "~{reference_fasta}")"
            if [ -n "~{reference_fasta_index}" ]; then
                ln -s "~{reference_fasta_index}" "staged_ref/$(basename "~{reference_fasta}").fai"
            elif [ -f "~{reference_fasta}.fai" ]; then
                ln -s "~{reference_fasta}.fai" "staged_ref/$(basename "~{reference_fasta}").fai"
            fi
            ls -l staged_ref/
        fi

        kintsugi fusions \
            --bam                  "staged/~{basename(input_bam)}" \
            --index                "~{fusion_index}" \
            --output               "~{output_parquet}" \
            --kmer-size            ~{kmer_size} \
            --min-kmer-hits        ~{min_kmer_hits} \
            --min-supporting-fragments ~{min_supporting_fragments} \
            --threads              ~{cpu} \
            ~{if emit_reads_bam then "--reads-output \"" + output_reads_bam + "\"" else ""} \
            ~{if emit_tsv then "--tsv-output \"" + output_tsv + "\"" else ""} \
            ~{if emit_kmer_hits then "--kmer-hits-output \"" + output_kmer_hits + "\"" else ""} \
            ~{if emit_breakpoints then "--breakpoints-output \"" + output_breakpoints + "\"" else ""} \
            ~{if emit_vaf then "--fusion-vaf-output \"" + output_vaf + "\"" else ""} \
            ~{if emit_qc then "--fusion-qc-output \"" + output_qc + "\"" else ""} \
            ~{if emit_fragments then "--fusion-fragments-output \"" + output_fragments + "\"" else ""} \
            ~{if emit_contigs then "--fusion-contigs-output \"" + output_contigs + "\"" else ""} \
            ~{if emit_html_report then "--fusion-html-report \"" + output_html + "\"" else ""} \
            ~{if emit_junction_calls then "--fusion-junction-calls \"" + output_junctions + "\"" else ""} \
            ~{if (emit_vcf && defined(reference_fasta)) then "--vcf-output \"" + output_vcf + "\"" else ""} \
            ~{true="--vcf-pass-only" false="" vcf_pass_only} \
            ~{if emit_breakends then "--fusion-breakends-output \"" + output_breakends + "\"" else ""} \
            ~{if emit_named_breakends then "--fusion-named-breakends-output \"" + output_named_breakends + "\"" else ""} \
            ~{if defined(breakends) then (if select_first([breakends]) then "--breakends true" else "--breakends false") else ""} \
            ~{if defined(breakend_names) then (if select_first([breakend_names]) then "--breakend-names true" else "--breakend-names false") else ""} \
            --breakend-name-margin ~{breakend_name_margin} \
            --breakend-name-min-molecules ~{breakend_name_min_molecules} \
            ~{"--breakend-min-molecules " + breakend_min_molecules} \
            --breakend-min-straddle-block ~{breakend_min_straddle_block} \
            --breakend-max-per-gene ~{breakend_max_per_gene} \
            --bridge-max-span ~{bridge_max_span} \
            --bridge-min-arm-molecules ~{bridge_min_arm_molecules} \
            ~{"--bridge-min-partner-molecules " + bridge_min_partner_molecules} \
            --min-junction-spanning-molecules ~{min_junction_spanning_molecules} \
            --junction-straddle-max-insert ~{junction_straddle_max_insert} \
            --min-contig-molecules ~{min_contig_molecules} \
            ~{"--max-contig-mm-rate \"" + max_contig_mm_rate + "\""} \
            ~{"--min-arm-kmer-run " + min_arm_kmer_run} \
            --anatomy-pad ~{anatomy_pad} \
            ~{"--min-distinct-starts " + min_distinct_starts} \
            ~{"--max-contig-dup-ratio \"" + max_contig_dup_ratio + "\""} \
            --junction-boundaries ~{junction_boundaries} \
            --seed-novel-first ~{seed_novel_first} \
            --keep-duplicate-flagged ~{keep_duplicate_flagged} \
            --allow-duplicate-primary-records ~{allow_duplicate_primary_records} \
            ~{"--fusion-repool-flips " + fusion_repool_flips} \
            ~{"--fusion-repool-mismatches " + fusion_repool_mismatches} \
            --marker-metrics ~{marker_metrics} \
            --marker-support ~{marker_support} \
            ~{"--reference-kmers \"" + reference_kmers + "\""} \
            ~{"--reference-positions \"" + reference_positions + "\""} \
            ~{"--breakend-placement \"" + breakend_placement + "\""} \
            ~{if (emit_novel_kmers && defined(reference_kmers)) then "--fusion-novel-kmers-output \"" + output_novel_kmers + "\"" else ""} \
            ~{if (emit_novel_kmers && defined(reference_kmers)) then "--min-novel-run " + min_novel_run else ""} \
            ~{if emit_molecules then "--fusion-molecules-output \"" + output_molecules + "\"" else ""} \
            ~{if emit_molecules then "--molecules-min-span " + molecules_min_span else ""} \
            ~{if defined(reference_fasta) then "--reference \"staged_ref/" + basename(select_first([reference_fasta])) + "\"" else ""} \
            ~{"--gene-annotation \"" + gene_annotation + "\""} \
            ~{"--cytobands \"" + cytobands + "\""} \
            ~{"--mane-summary \"" + mane_summary + "\""} \
            ~{if defined(second_pass) then (if select_first([second_pass]) then "--second-pass true" else "--second-pass false") else ""} \
            --second-pass-min-block ~{second_pass_min_block} \
            --second-pass-min-crossing-windows ~{second_pass_min_crossing_windows} \
            --second-pass-max-recruit-molecules ~{second_pass_max_recruit_molecules} \
            --second-pass-min-recruit-molecules ~{second_pass_min_recruit_molecules} \
            ~{"--sample-id \"" + sample_id + "\""} \
            ~{"--max-kmer-copies "       + max_kmer_copies} \
            ~{true="--skip-version-check" false="" skip_version_check} \
            --require-artifact-fingerprints ~{require_artifact_fingerprints} \
            --min-coherent-fragments ~{min_coherent_fragments} \
            --min-anchor-kmers       ~{min_anchor_kmers} \
            ~{true="--emit-unique-anchor" false="" emit_unique_anchor}
    >>>

    output {
        # File? outputs whose path was never written (its emit_* toggle was false) resolve to
        # absent per WDL 1.0 optional-output semantics — no None literal (WDL 1.1+) needed.
        File    fusions_parquet  = output_parquet
        File    fusions_provenance = output_provenance
        File    fusions_run_record = output_run_record
        File?   reads_bam        = output_reads_bam
        File?   reads_bam_index  = output_reads_bam_bai
        File?   fusions_tsv      = output_tsv
        File?   kmer_hits_tsv    = output_kmer_hits
        File?   breakpoints_tsv  = output_breakpoints
        File?   fusions_vaf      = output_vaf
        File?   fusions_qc       = output_qc
        File?   fusions_fragments = output_fragments
        File?   fusions_contigs  = output_contigs
        File?   fusions_html_report = output_html
        File?   fusions_junction_calls = output_junctions
        File?   fusions_vcf         = output_vcf
        File?   fusions_vcf_index   = output_vcf + ".tbi"
        File?   fusions_breakends   = output_breakends
        File?   fusions_named_breakends = output_named_breakends
        File?   fusions_novel_kmers = output_novel_kmers
        File?   fusions_molecules   = output_molecules
        String  kintsugi_version     = read_string("kintsugi_version.txt")
    }

    runtime {
        docker:      docker_image
        memory:      memory_gb + " GB"
        cpu:         cpu
        disks:       "local-disk " + disk_gb + " HDD"
        preemptible: preemptible
    }
}
