<p align="center">
  <img src="docs/kintsugi-logo.png" width="640"
       alt="Kintsugi — fusion detection from cell-free DNA">
</p>

# Kintsugi

**Status:** research use; not validated.

Kintsugi detects the places where a genome has been cut and rejoined: gene fusions,
called from targeted DNA sequencing by k-mer evidence and de-novo assembly of the
junction. A two-gene call and a named-breakend call show the join in the sequence that
crosses it rather than inferring it; a bridged call is two such observed breakends plus an
inference, from the reference, of the segment between them (the two one-gene call classes are
step 6 below; every term is defined in [docs/GLOSSARY.md](docs/GLOSSARY.md)).

Named for the Japanese art of repairing broken pottery with gold — the break is not
hidden; it is the visible part.

## How it works

Calling works from sequence, not from where an aligner placed each read (the one exception,
upstream duplicate marking, is described after the steps):

1. **Index.** `build-fusion-index` walks a gene annotation and a reference FASTA and
   records every k-mer (default k = 23) that occurs in exactly one gene of the target
   set; a k-mer found in two of those genes is discarded. The recommended index, built by the
   recipe in [docs/CONFIGURATION.md](docs/CONFIGURATION.md) ("The fusion index recipe",
   `wdl/kintsugi_build_fusion_index.wdl`), also scans the whole genome and discards a k-mer
   that occurs more than once in it or lies one base substitution from another reference
   k-mer (genes on the recipe's panel-unique list are exempt): what remains is sequence that
   *names* its gene. The command's own defaults run no genome scan, so the minimal index they
   build (the quick start's below) keeps k-mers that also occur outside the target genes.
2. **Scan.** `fusions` streams the BAM/CRAM through pass 1, alignment-free: each read is
   decomposed into k-mers and looked up in the index. A fragment whose reads carry k-mers from
   two different genes is fusion-supporting evidence for that gene pair. Pass 1 is the first of
   several streaming passes: later ones over the input collect each candidate pair's
   supporting reads for assembly, find the second pass's recruits (below) and gather the one-gene
   routes' reads (step 6); the breakpoints TSV's estimates come from a pass over the gene-hit
   records pass 1 spilled to temporary shards, not over the input; and some outputs add a pass
   of their own (docs/ARCHITECTURE.md).
3. **Assemble.** The pooled reads of each candidate pair are assembled de novo into
   contigs. A real fusion produces a contig whose k-mer label track reads
   `AAAA…ABBB…B` — one gene's sequence, a junction, the other gene's sequence — and the
   junction base is visible in the assembled sequence itself.
4. **Repool.** A contig's own read pool is checked against it. Fragments that contradict
   the contig (gene-label flips, or mismatch-dense placement) seed a split: the pool is
   re-divided by best-fit competition, a fragment's mates moving together on their
   combined fit, and each side is re-assembled. A pile of
   mutually-inconsistent chimeric molecules stops looking like one well-supported
   junction, and a real fusion polluted by foreign reads stops failing its own
   mismatch-rate ceiling. A split that rebuilds no junction contig on either side is
   refused and the original kept, so repooling never removes a pair's junction. A split
   whose sides rebuild only a different junction (none carries the original's
   junction-spanning k-mers) is allowed, since breaking a chimera pile into its own
   junctions is the point, but it is counted and warned on; both counts are in qc.json
   (`splits_lost_junction`, `splits_other_junction_only`).
5. **Judge.** Each junction contig passes or fails on its own evidence, through one
   ordered chain of checks (two further checks, the duplicate ratio and coherence, sit in the
   chain but are off by default): a junction is present; each gene's k-mers run contiguously
   along its arm; the contig is a junction rather than one locus, read against the
   reference (a paralog's sequence with the other gene's k-mers spelled inside it is one
   locus); enough independent molecules span the junction (UMI-aware — copies of one
   physical molecule count once); the reads' mismatch rate against the contig is low; the
   molecules start at distinct positions; and both breakpoints (walls) place on the
   reference. Only the first failed check is reported. The verdict and every number
   behind it are emitted; see [docs/FUSION_FILTER.md](docs/FUSION_FILTER.md) for the
   chain, each threshold, its unit and the reason behind it.
6. **One-gene routes.** Pass 1 admits only fragments whose k-mers name two indexed genes, so
   it sees nothing of a fusion with a stretch of other sequence inserted between the partners,
   or of one whose partner side is a repeat that carries no index k-mer. Two further call
   classes look for these from one gene's side, from sequence alone, and both are on whenever
   `--reference-kmers` is given. Breakend chaining collects reads that run from a panel gene's
   sequence through genome-novel k-mers into foreign sequence, finds each breakend's wall on
   the gene and places its foreign arm by genome-unique k-mers, and chains two placed
   breakends of different genes whose foreign arms face each other within
   `--bridge-max-span` into a `bridged` call. Breakend naming places a breakend's foreign
   tail and names the partner gene when the stretch of the tail that matches the partner's
   reference is unique in the genome and enough independent molecules carry the junction (a
   `named_breakend` call: it starts as what the VCF calls a single breakend, one placed side,
   and once named has both sides placed). A *breakend* here is narrower than the VCF's term: a
   single-gene junction found from its genome-novel k-mers, not either end of any junction. Every class's calls are rows of the same calls table, whose
   `call_classes` column lists the classes that found a pair; see
   [docs/BREAKEND_CHAINING.md](docs/BREAKEND_CHAINING.md).

Calling is alignment-free: k-mers and assembly only. By default the input filter honours
upstream duplicate marking (SAM flag 0x400), which is derived from aligned positions; it is the
one alignment-derived signal calling uses. Where reads aligned is read only by outputs that
report it (the VAF, the breakpoints TSV's estimates, the HTML report's display, the fragments and
k-mer-hits TSVs), never by a verdict. Each run reports how many records it skipped
(qc.json `n_duplicate_flagged_skipped`); on UMI-consensus input that was not duplicate-marked
the count is 0, so the calls do not depend on alignment (a run whose input carries UMIs and has
duplicate-flagged records warns). `--keep-duplicate-flagged` (off by default) removes the
dependence: copies are then grouped by Kintsugi's own molecule identity (UMI tag +
contig-space footprint): the support count takes the smaller of position-distinct footprints and
distinct exact tags plus untagged ones, so two copies at one place whose UMIs differ by one base
count once through the footprint term, and the duplicate ratio and the recruit count merge tags
within one base at one place. See
[docs/CONFIGURATION.md](docs/CONFIGURATION.md), "Inputs the method assumes".

A reference k-mer membership filter (`build-reference-kmers`, a Bloom filter over the
whole genome) adds the one question the index cannot answer: *is this assembled sequence
anywhere in the reference at all?* Runs of genome-novel k-mers mark the junction itself,
seed assembly so the fusion allele wins contested sequence (`--seed-novel-first`), and
let contig metrics exclude marker-foreign fragments (`--marker-metrics`).

## Quick start

```bash
# once per (reference, gene set): the gene-unique k-mer index. With these flags it is the
# minimal index (k-mers shared by two listed genes removed, no genome scan); the recommended index
# is the recipe's (docs/CONFIGURATION.md, "The fusion index recipe"; wdl/kintsugi_build_fusion_index.wdl)
kintsugi build-fusion-index \
    --gene-annotation genes.gtf.gz \
    --fasta reference.fa \
    --genes target_genes.txt \
    --output fusion_index.duckdb

# once per reference: the genome membership filter (sidecar, serves every index)
kintsugi build-reference-kmers \
    --fasta reference.fa \
    --output reference_kmers.duckdb

# once per reference: where every genome-unique k-mer sits (sidecar, serves every index;
# it is what places a breakend's foreign sequence without an aligner)
kintsugi build-reference-positions \
    --fasta reference.fa \
    --output reference_positions.duckdb

# per sample: the default invocation is inputs and outputs only (docs/CONFIGURATION.md)
kintsugi fusions \
    --bam sample.bam \
    --index fusion_index.duckdb \
    --reference-kmers reference_kmers.duckdb \
    --reference-positions reference_positions.duckdb \
    --reference reference.fa \
    --output sample.fusions.parquet \
    --tsv-output sample.fusions.tsv \
    --fusion-junction-calls sample.junctions.tsv \
    --fusion-contigs-output sample.contigs.fa \
    --vcf-output sample.fusions.vcf.gz \
    --fusion-html-report sample.report.html
```

**The default configuration is the built-in defaults plus the inputs above.** Every
verdict-affecting parameter has its value built in, so an argument list that changes one is,
by definition, not the default configuration. `--reference-kmers`, `--reference-positions` and
`--reference` are part of it: a run missing any of them stops at startup rather than call with
a reduced method. The recommended index is built by the recipe (docs/CONFIGURATION.md, "The
fusion index recipe"), not by the first command above with its defaults.
`--require-artifact-fingerprints`, on by default, refuses an index, filter or sidecar whose
build cannot be verified against the reference (docs/CONFIGURATION.md, "Artifact identity").
Every filter can be loosened by name: floors take `0` for off, the ceilings
`--max-contig-mm-rate` and `--max-contig-dup-ratio` take `off`, and the boolean stages take
`false`. Tests pin the defaults and hold the fusions WDL to them (docs/CONFIGURATION.md, "The
configuration is the defaults").

`kintsugi fusions --help` documents every flag and its default, and gives the reasoning behind a
flag's value where the source records one, including which knobs to leave alone and why. The
help text is generated from the doc comments in [src/cli.rs](src/cli.rs), so the two cannot
drift. Thresholds that have no flag are not in it: [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md),
"Fixed thresholds and the reasons their source gives", lists the ones whose source states a
reason. Several values, of flags and of fixed thresholds, have no reason recorded in the
documentation or the source (`--kmer-size` 23 among them).

## Outputs

| flag | file | what it is |
|---|---|---|
| `--output` | `.parquet` | per-fusion detection results (always produced); the name must end in `.parquet` |
| `--tsv-output` | `.tsv` | human-readable call table with per-contig metrics |
| `--fusion-junction-calls` | `.tsv` | one row per merged junction contig, with breakpoints |
| `--fusion-contigs-output` | `.fa` | assembled contigs; the header of each carries its verdict and metrics |
| `--fusion-html-report` | `.html` | self-contained single-sample report (see below) |
| `--vcf-output` | `.vcf` or `.vcf.gz` | VCF 4.2 of the candidates with a genomic position, each with its verdict in `FILTER`; only `FILTER=PASS` records are calls (select them with `bcftools view -f PASS`, or write only them with `--vcf-pass-only`); needs `--reference` ([docs/VCF_OUTPUT.md](docs/VCF_OUTPUT.md)). A path ending in `.gz` is written bgzipped with a tabix index beside it; any other path is plain text |
| (beside a `.gz` `--vcf-output`) | `.vcf.gz.tbi` | the VCF's tabix index |
| (always, beside `--output`: `S1.fusions.parquet` gives `S1.fusions.provenance.json`) | `.provenance.json` | the run's provenance: the binary, the input identities and every resolved parameter, the same record as the parquet's `kintsugi.*` metadata and the VCF header's |
| `--fusion-breakends-output` | `.tsv` | breakend chaining: one row per breakend cluster (wall, straddle, foreign placement, verdict) and one per bridged fusion |
| `--fusion-named-breakends-output` | `.tsv` | breakend naming: the tails it took to a verdict, named or not, with the reason |
| `--reads-output` | `.bam` | every read of every fusion-supporting fragment (the evidence BAM) |
| `--fusion-vaf-output` | `.tsv` | junction allele-fraction estimates per breakpoint end |
| `--fusion-qc-output` | `.json` | per-sample chimeric-noise QC and background model |
| `--fusion-novel-kmers-output` | `.tsv` | contig stretches that occur nowhere in the reference |
| `--fusion-molecules-output` | `.tsv` | per-read placement and duplicate-group assignment |
| `--fusion-pool-fastq` | `.fastq` | the exact read pool behind one gene pair (`--fusion-pool-pair A::B`), for reassembly elsewhere |
| `--breakpoints-output` | `.tsv` | 0-based breakpoint estimates read through each record's alignment, one row per passing junction of each pair, its representative junction first (one row for a pair with none passing, and one pooled row for a pair with no junction contig); the junction-calls TSV carries the authoritative 1-based, anatomy-annotated ones |
| `--kmer-hits-output` | `.tsv` | per-k-mer hits for fusion-supporting reads |
| `--fusion-fragments-output` | `.tsv` | per-fragment support detail |
| `--fusion-seams-output` | `.tsv` | assembly-graph seams between emitted contigs |
| `--fusion-background-output` | `.tsv` | the chimera-background statistics per pair candidate (emit-only; *change after v0.1.28:* they left the calls TSV and the contigs FASTA) |

Every column and key is in [docs/OUTPUTS.md](docs/OUTPUTS.md). Each file is named by one of three rules (its own
flag; an index beside its file; a sidecar named from `--output` by replacing `.parquet`), listed file by file in
[docs/OUTPUTS.md, "How output files are named"](docs/OUTPUTS.md#how-output-files-are-named).

The HTML report is the primary diagnostic surface: an interactive per-contig pileup of
every fragment against the assembled junction, with the k-mer label track, gene-label
flips, mismatch marks, UMI grouping, and each read's original BAM alignment — enough to
decide whether a call is real without leaving the browser.

## Documentation

Read in this order:

1. [docs/GLOSSARY.md](docs/GLOSSARY.md) — every term of art defined once, with the counting
   units, the verdict words and the coordinate words kept apart.
2. [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) — how a BAM becomes calls, stage by stage,
   from pass-1 gene assignment and pair formation to the outputs.
3. [docs/FUSION_FILTER.md](docs/FUSION_FILTER.md) — the verdict: every check in order, its
   threshold, its unit and the reason behind it.
4. [docs/CONFIGURATION.md](docs/CONFIGURATION.md) — the default configuration, artifact identity,
   determinism, provenance, and the inputs the method assumes.
5. [docs/OUTPUTS.md](docs/OUTPUTS.md) — every output column and key, and
   [docs/VCF_OUTPUT.md](docs/VCF_OUTPUT.md) — the VCF.
6. [docs/BREAKEND_CHAINING.md](docs/BREAKEND_CHAINING.md) — the one-gene routes (bridged
   and named breakends); [docs/ALIGNMENT_FREE_BREAKENDS.md](docs/ALIGNMENT_FREE_BREAKENDS.md)
   is the design record behind them.

`kintsugi fusions --help` (and each subcommand's `--help`) is the reference for every flag and
its default, and for its reasoning where the source records one; fixed thresholds without a
flag whose source gives a reason are in docs/ARCHITECTURE.md, "Fixed thresholds and the reasons
their source gives".

## Subcommands

- `fusions` — the caller (`--bam` with a BAM or a CRAM, or `--fastq R1 [R2]` — imported to a
  temporary unaligned BAM internally; what needs alignments is lost on FASTQ input:
  `--fusion-vaf-output` is refused, and the breakpoints TSV's estimates read NA, its counts 0,
  while the junction-calls TSV's breakpoints, read from sequence, are unaffected).
  `--reference <fasta>` CHANGES CALLS
  and is part of the default invocation: each junction contig is read against the reference
  for two verdict rules (`nobreakpoint`: the contig is one locus, not a junction; `wall_na`:
  its two walls do not both place); a depleted arm can be rescued from `shortarm` by its
  gene's reference window; spanning is counted across the walls' junction interval; contigs
  of one junction are merged by their walls; the `named_breakend` class needs it; and every
  passing junction gets a CONTIG ANATOMY — decomposed against its two genes' reference
  windows so the outputs say whether the event is the simple two-gene junction its pair
  label implies or something more (insertion, inversion, far-off-transcript breakend;
  `--gene-annotation` names off-panel territory). The anatomy changes no verdict but is not
  output-only: it sets `partner_order` (so which gene is `gene_a`) and which junction
  represents the pair, and a junction that passes the junction gate is a VCF PASS record only
  when its contig decomposed (docs/VCF_OUTPUT.md). The SECOND PASS (on by default whenever `--reference-kmers` is supplied; since
  v0.1.8) re-scans the BAM after assembly for junction-crossing fragments that reach
  under k bases into the partner gene — invisible to pass 1, recruited by the
  junction's own genome-novel k-mers, counted toward the support floor, used to
  EXTEND contigs whose ends they exact-overlap, and disclosed everywhere they appear.
  Guards: a recruit is credited only when one of its reads holds
  `--second-pass-min-crossing-windows` (default 5) consecutive windows crossing the
  junction, so one sequencing error at the wall base cannot make a wild-type read a
  recruit; `--second-pass-max-recruit-molecules` caps per-contig recruitment, counting with the
  same test (repeat floods recruit by the hundreds),
  `--second-pass-min-recruit-molecules` refuses to let a single one-sided recruit be a call's
  deciding fragment, and `--second-pass-min-block` demands a junction match longer
  than recurrent-chimera cousins carry. `--second-pass false` turns it off. The
  second pass needs FULL libraries: fusion-evidence extractions have those fragments
  stripped by construction.
- `genotype` — search a sample for a PREVIOUSLY-observed junction by its genome-novel
  k-mers, using the diagnostic run's novel-runs + junction-calls TSVs directly (no
  signature artifact, no alignment, no index). The follow-up/monitoring question: run the
  caller on every draw, and read `genotype` for the regime below its support floor.
- `build-fusion-index` / `build-reference-kmers` / `build-reference-positions` — the three
  artifact inputs of `fusions`: the gene-unique k-mer index, the genome membership filter, and the k-mer
  positions sidecar that places breakends (all three are required in the default
  configuration)
- `filter-primary-contigs` — restrict the FASTA and the annotation to primary contigs
  before `build-fusion-index` (the index recipe does; see docs/CONFIGURATION.md)
- `diagnose-fusion` — post-mortem a suspect call from its evidence BAM
- `shared-kmers` — the cross-gene k-mers index building discarded for a gene pair
- `extract-gene`, `lookup-kmer`, `scan-read` — smaller index/read inspection tools
- `experimental sv`: structural variants inside panel genes (DUP, DEL, INS, COMPLEX) from
  sequence alone, a research-only first cut, not validated, whose
  outputs are separate from `fusions` and cannot change a fusion call (docs/OUTPUTS.md,
  "Experimental SV events TSV")

Repeat-embedded genes deserve one note: a gene inside a macrosatellite (e.g. DUX4 in
D4Z4) has almost no genome-unique sequence and would vanish from a strictly
genome-unique index. `build-fusion-index --panel-unique-genes` keeps such a gene
callable on set-unique k-mers while the rest of the index holds the stricter standard.

## Running on Terra / Cromwell

[wdl/](wdl/) carries workflows for the main commands
(`kintsugi_fusions.wdl`, `kintsugi_genotype.wdl`, `kintsugi_build_fusion_index.wdl`,
`kintsugi_build_reference_kmers.wdl`, `kintsugi_build_reference_positions.wdl`), with BAM and
index staging that works with data stored in Terra Data Repository. They serve development and
research runs; the default configuration is the command-line invocation above.

## Installing

- **Docker:** `ghcr.io/broadinstitute/kintsugi:<version>` (linux/amd64), also tagged
  `<major>.<minor>` and `latest`. Kintsugi as a Docker image is built on Ubuntu, which is subject
  to its own open source licenses. See https://canonical.com/legal/open-source-licences for more
  information.
- **Homebrew (macOS arm64):** `brew install broadinstitute/kintsugi/kintsugi`. Where the repository
  is not public to you, set `HOMEBREW_GITHUB_API_TOKEN` to a GitHub token with read access to it.
- **From source:** see Building.

## Building

Rust 1.88+. `rust-htslib` and the bundled DuckDB need a C/C++ toolchain and cmake.

```bash
cargo build --release        # target/release/kintsugi
cargo test                   # unit + integration + doc-guard suites
```

The integration tests build synthetic BAMs in-process; no external data is required. Tests of
the HTML report run its JavaScript under Node.js and are skipped, with a message, when `node` is
not on the PATH; CI sets `KINTSUGI_REQUIRE_NODE=1` so they cannot be skipped there.

`ci/scrub_audit.sh` must stay clean: this repository carries no dataset-identifying
information, and the audit is the fence.

## License

Copyright (c) 2026 The Broad Institute, Inc. Free for non-profit organizations and individuals,
including modification and redistribution, under the terms in [LICENSE](LICENSE). Commercial use
and use by for-profit companies require a separate license from the Broad Institute: contact
partnering@broadinstitute.org.
