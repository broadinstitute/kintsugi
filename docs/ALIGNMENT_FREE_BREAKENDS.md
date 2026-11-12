# Alignment-free breakends — design

**Status: historical design record.** It is kept for its rationale; it is not a description
of current behaviour. What it proposed shipped, and has since gone further than it says:

- `build-reference-positions` and `--reference-positions` (phase A) and cluster-level k-mer
  placement (phase B) are in the code, and `kmer` became the default in v0.1.17. It is now the
  only route: `--breakend-placement` accepts `kmer` alone ("The default" below).
- The `sa` route is **gone**: `--breakend-placement sa` is refused at startup, and the SA
  placement, partner corroboration (B5b) and mate corroboration were removed with every other
  use of the aligner's records in the breakend path. The breakends TSV's `n_sa_placed` and
  `n_mate_corroborated` are always NA, and `placement` is `kmer`, `partner-seq` (B5c,
  experimental and off by default) or `NA` for an unplaced breakend (`Breakend::placement`).
- The gene-side wall from sequence (phase C's wall) **exists**: a per-read change point on the
  gene's reference diagonal (`src/fusions/kmer_wall.rs`); the soft-clip wall is gone.
- Chaining runs whenever `--reference-kmers` is given, whatever outputs are requested, and then
  requires `--reference-positions` and `--reference`; a run missing either stops at startup
  and names `--breakends false` as the opt-out.
- FASTQ input runs the breakend path. A `--fastq` run imports its reads to a temporary
  unaligned BAM and runs every pass on it, B1's sweep and naming included
  (`fusions::import_fastq_to_ubam`, the route every FASTQ run has taken since v0.1.6); with no
  alignment field read, an unaligned record is walled and placed as an aligned one is
  (`tests/integration.rs`, `breakend_calls_are_identical_whatever_the_alignment_says`). Such a run
  is serial: `--threads` is set to 1, with a warning. Phase C's "B1 over reads" was met this way,
  not by a sweep over reads.

Where the text below says the SA route runs, the k-mer route is proposed, a column such as
`kmer_margin` is added, or the wall is not started, it describes the state when it was written.
This page is the design history; `BREAKEND_CHAINING.md` is the description of current
behaviour (B3a the wall, B4 the placement, with a *change after vX* note where a rule changed),
docs/OUTPUTS.md specifies the breakends TSV's columns, `--help` gives the flags and
defaults, and docs/GLOSSARY.md defines the terms. The "Implementation notes" section at the end
says where phase B departed from this design.

## The problem

Kintsugi's calls are alignment-free: gene-unique k-mers name the fragments, de novo assembly
builds the junction, the verdicts are k-mer and molecule statistics, and the whole pair path
runs on FASTQ. The breakend path is not. It *detects* alignment-free — a gene block followed
by a run of genome-novel k-mers, clustered by shared straddle k-mers — but everything after
detection reads the aligner's decisions out of the BAM record (`breakends.rs`, B1 sweep):

| step | what it reads | why it matters |
|---|---|---|
| gene-side wall | the soft-clip boundary of the CIGAR (`clip_wall`) | the breakpoint coordinate the TSV reports |
| foreign placement | the `SA` tag's first entry, gated at MAPQ ≥ 30 (`parse_sa`, `PLACE_MIN_MAPQ`) | *where the other side of the junction is* — the input to chaining |
| trust | the aligner's MAPQ, plus a share-of-cluster rule | what separates a placement from a stray split |
| partner corroboration | the same `SA` entries down to MAPQ ≥ 1 (`alt_places`) | B5b |
| mate corroboration | `mtid`/`mpos`/`MQ` | disclosure only |

So every bridged fusion — the whole insertion-bridged call class — rests on whether BWA or
DRAGEN chose to emit a supplementary alignment for the clipped piece, and on the MAPQ it gave
it. That is a dependency on another tool's heuristics inside the one place kintsugi makes a
positional claim, it is why the breakend path is BAM-only, and it is why a
repeat-adjacent junction can be a call when an aligner places the *cluster* and `unplaced`
when kintsugi asks each read's own `SA` — the same reads, two answers, decided elsewhere.
(*When written.* The breakend path now reads no alignment field, and a `--fastq` run reaches it
through the internal unaligned-BAM import: Status.)

## What "alignment-free placement" means here

The question a placement answers is *where in the genome does this cluster's foreign sequence
come from*. The reference k-mer filter answers only *is this k-mer in the genome at all*
(membership, a Bloom filter of a few GB). Answering *where* needs one more thing: **positions for
genome-unique k-mers**. A k-mer that occurs exactly once in the reference places any sequence
that carries it, with no scoring, no gapped extension and no MAPQ — uniqueness *is* the
confidence. That is the seed stage of an aligner and nothing else, and it is deterministic and
reproducible from FASTQ.

This is a **new sidecar, not a change to the filter**: `build-reference-positions` writes
`<ref>.positions.duckdb` from `(reference FASTA, k)` exactly as `build-reference-kmers` does,
once per genome, shared across every panel and index version. The filter stays as it is and
stays optional; a run without the positions file behaves exactly as today. (*As designed, not as
built.* The filter's file is unchanged by the sidecar, but since v0.1.17 a run that chains needs
the sidecar, and chaining and naming are on whenever `--reference-kmers` is given: such a run
without `--reference-positions` stops at startup, the chaining check naming `--breakends false`
and the naming check `--breakend-names false` as the opt-outs (`fusions::detect_fusions`; Status,
"The default"). Nor is the filter optional at the defaults: `--seed-novel-first`, `--marker-metrics`
and `--marker-support` are on by default and each stops a run that lacks it.)

## The sidecar

One table plus `meta` (as designed; the file as built follows the listing):

    positions(kmer_hash BIGINT, chrom_id USMALLINT, pos UINTEGER, fwd BOOLEAN)
    contigs(chrom_id USMALLINT, name VARCHAR, length UBIGINT)          -- .fai order
    meta: format=reference_positions, format_version, kmer_size, sample_mod, n_unique, n_sampled,
          source_fasta, source_fasta_bytes, kintsugi_version

As built (`reference_positions::build`), the file holds four tables. `positions` and `contigs`
are as listed (`contigs` lists the nuclear primary contigs only, in `.fai` order, and a row's
`chrom_id` is its place in that list); `meta` holds key-value rows; and the build fingerprint
(v0.1.18 on, `artifact_identity::stamp`) adds `assembly_contigs(ord, name, length, md5)`, the
FASTA's full contig list with each contig's sequence digest (the digests since v0.1.24). `meta`
holds the rows listed above (`source_fasta_bytes` only when the FASTA's size can be read), plus
`contigs` (always `primary`) and the fingerprint's rows: `fingerprint_schema`, `assembly_digest`,
`build_params`, `build_fingerprint`, `builder_commit` and `builder_dirty`.

- `kmer_hash` is the canonical k-mer as `kmer_iter` yields it (the same encoding the filter
  and the fusion index use). `pos` is the 0-based start of the k-mer on the forward strand;
  `fwd` says whether the canonical form *is* the forward form there — the strand information
  a placement needs to say which way the foreign segment extends.
- **Only unique k-mers** (genome occurrence count exactly 1, on the nuclear primary contigs:
  1-22, X, Y, with or without `chr`; chrM, alts, decoys and unplaced contigs are not scanned, so
  a k-mer that also occurs on chrM still counts as unique).
- **Deterministically sampled**: a k-mer is stored iff `mix(kmer_hash) % sample_mod == 0`,
  with the same `mix` the filter uses. A run is validated at one stride, 4 (the build default):
  which short foreign arms place depends on it, so `--require-artifact-fingerprints` refuses a
  sidecar built at any other and provenance names it (`reference_positions_sample_mod`). The query side applies the same test, so it never
  looks up a k-mer that could not be there. Sampling is what makes the file tractable — hg38
  has ~2.2 G unique 23-mers, and all of them with positions is ~25 GB:

  | `sample_mod` | rows (est.) | file (est.) | sampled k-mers in a 100 bp foreign consensus |
  |---|---|---|---|
  | 1 | 2.2 G | ~25 GB | 78 |
  | 4 | 550 M | ~6.5 GB (as built: ~9.7 GB) | ~20 |
  | 8 | 275 M | ~3.3 GB | ~10 |
  | 16 | 140 M | ~1.7 GB | ~5 |

  Proposed default **8**: comparable to the filter's footprint, and ten sampled k-mers in a
  100 bp foreign consensus is plenty for the ≥ 3 collinear hits the placement rule wants.
  The knob exists because the right value is an empirical question (below). *Change in
  v0.1.28 (audit 7 C7-005 a):* the default is **4**, the stride the pipeline builds: short arms
  (45-80 bp) need the denser file. It is the default stride above. The table's sizes are the
  design's estimates; for the shipped stride the module doc of `reference_positions.rs` states
  ~9.7 GB for hg38's primary contigs, not ~6.5 GB, and ~4.5 sampled k-mers on average in a
  40 bp foreign consensus.

  **Known limitation (audit 7 C7-005; Mark, v0.1.29: C).** Even at the default stride, a short
  foreign arm's placement depends on WHICH of its k-mers the stride kept, not on how many
  molecules carry it (every copy of an arm has the same k-mers): an arm of `L` foreign bases has
  `L - 22` k-mers, each kept with probability `1/sample_mod`, and needs three on one diagonal. At
  stride 4 an arm of about 40 bases places most of the time and one of 45 nearly always; a
  shorter arm, or a sparser stride, can fall short. The stride WITHHOLDS a placement and never
  moves one (the sampled k-mers are a subset of stride 1's, all of them at the arm's own locus),
  so it can cost a bridged call, never misplace one (tests/stride_withholds.rs: identical reads
  at strides 1, 4 and 8). An arm it withholds is visible: an `unplaced` breakends row whose
  `kmer_chrom`/`kmer_boundary` and `n_kmer_hits`/`n_kmer_total` show the hits it had. A
  single-seed placement (v0.1.28, dropped: it added false bridges) and a window-guaranteed
  sampling (minimizers or syncmers: a new validated sidecar) were weighed and not taken for
  v0.1.29.
- Build: one parallel genome scan (the `reference_kmers::build` pattern, one contig per rayon
  job), appending `(hash, chrom_id, pos, fwd)` for every *sampled* k-mer to a staging table,
  then `GROUP BY kmer_hash HAVING count(*) = 1` into `positions`, sorted by `kmer_hash`.
  DuckDB does the aggregation out of core, so the build's RAM is the reader's, not the
  genome's. Version-gated on load like the other sidecars (`k` must match).
- Query: per sample, ONE batched lookup — every sampled k-mer of every floor-passing
  cluster's foreign consensus (thousands of clusters × ~10 k-mers) into a temp table, joined
  against `positions`. A hash join with a small build side scans the ~3 GB table once: seconds.
  Opened read-only, so parallel harness slots share one file as they do the filter. (As built,
  `ReferencePositions::lookup`: the read-only connection forbids even a temp table, so the
  sampled hashes, deduplicated, travel inline as an `unnest`ed array literal, 20,000 to a
  statement, one join per batch. The breakend path makes one such call for all its clusters'
  consensuses (B4); naming and its certificate make their own. The ~3 GB is the stride-8 file.)

## Placement from the cluster, not the read

This is the other half, and the one that changes what kintsugi can see. Today `reduce_cluster`
votes over per-read `SA` entries. The proposal votes over the **cluster's assembled foreign
sequence**:

1. **Keep member sequences.** `Candidate` gains the read's bases (today it keeps only the
   straddle). ~1.3 M candidates × ~150 bp on a deep sample is ~200–250 MB against a 7–9 GB
   RSS envelope; measured, not assumed, in Phase B.
2. **Assemble each floor-passing cluster's arm.** `assemble_breakend_arm` already does this
   for the report's bridge pileups: gene block → foreign, with the junction offset. The
   foreign portion is everything past the last gene k-mer. Because the consensus is built from
   every member and members are clipped at different offsets, it reaches as far as the
   longest member's foreign extent — the same reason an assembling caller counts all the
   reads a per-read caller loses.
3. **Look up the foreign portion's sampled k-mers** in `positions`. Each hit is
   `(offset in consensus, chrom, pos, fwd)`.
4. **Vote by diagonal, as `anatomy::decompose` does.** Hits from one locus are collinear:
   `pos − offset` is constant on the forward strand, `pos + offset` on the reverse. The
   placement is the modal `(chrom, strand, diagonal ± slop)`; its support is the number of
   hits on it, its margin the ratio to the runner-up diagonal.
5. **Reduce to the existing `SaPlace`** — junction-adjacent base and `extends_right` — with
   `parse_sa`'s geometry: the foreign segment extends right of its junction-adjacent base iff
   `(strand is forward) == gene_left`. Everything downstream (`local`, `panel_overlap`,
   bracketing, chaining, the TSV, the VCF) is unchanged.
6. **Trust** = `n_hits ≥ PLACE_MIN_KMER_HITS` (proposed 3) on the modal diagonal AND the
   modal diagonal carries ≥ 80 % of hits. Uniqueness replaces MAPQ; collinearity replaces the
   share-of-cluster rule (a chimeric assembly or a repeat scatters hits across diagonals).

`placement` in the breakends TSV gains a value, `kmer`, beside `sa` / `partner` /
`partner-seq`, and two disclosure columns: `n_kmer_hits` and `kmer_margin` (as built:
`n_kmer_hits` and `n_kmer_total`; there is no `kmer_margin`, and `sa`/`partner` were later
removed). During Phase B
**both routes run** and both are written (`place_sa_*` beside `place_kmer_*`), because the
decision of which is the default is a benchmark result, not a design preference.

### B5b/B5c under the new placement

Partner corroboration (B5b) exists because per-read `SA` placement fails on arms whose
supplementaries are low-MAPQ. Cluster-level k-mer placement is expected to place most of
those arms directly, so B5b's role shrinks to disclosure. B5c (`place_by_sequence`, match the
straddle's foreign end in the partner's window) is *already* alignment-free and stays as the
fallback for arms whose foreign portion carries no sampled unique k-mer — short foreign
extents, or repeats. (As built, B5b was removed (Status), and B5c is no default fallback: it is
experimental and off by default. It runs only when `--bridge-min-verified-arm-molecules` is
above its default of 0 (`breakends::reduce_and_chain`), because as a general search it also
places background arms whose straddles are poly-A, tetranucleotide-repeat or Alu fragments;
BREAKEND_CHAINING.md, B5c.)

## The gene-side wall without the CIGAR

The wall is the gene-side breakpoint coordinate. Today it is the median soft-clip boundary;
alignment-free it is the genomic position of the **last gene k-mer before the straddle**. The
fusion index already stores every gene k-mer's position (`kmer_positions`). Per cluster:
the gene k-mer adjacent to the straddle in the consensus →
`(chrom, pos)` → wall = `pos + k` when the gene block is on the left, `pos` otherwise
(1-based, per the existing convention). One batched lookup per sample, like the positions.
The clip wall is kept as a disclosure column while both exist; they should agree to within
the k-mer's span, and where they do not, the read is telling us something about the
alignment. This is Phase C — it changes only a coordinate, never a verdict. (As built, the
wall is not the indexed k-mer's position but a change point read base by base against the
gene's reference along its k-mer diagonal, `kmer_wall.rs`, and it replaced the clip wall
outright; it also sets the `unwalled` verdict, BREAKEND_CHAINING.md B3a. The walk's anchor
needs 3 collinear gene k-mers within 8 bases of one diagonal; a base matches the gene with
probability 0.99 and foreign sequence with 1/4; at a mismatch while the score is within one
mismatch of its best, a diagonal shifted by up to 8 bases is taken when the current one explains
fewer than 80% of the next 20 bases and the shifted one at least 80%; the walk stops 3
mismatches' score below its best; a wall needs 10 called bases (A, C, G or T) past it. B3a gives
each value, with the reason the code records where it records one.)

## What becomes possible

- **FASTQ input for breakends**, the same as the pair path. The B1 sweep becomes a scan over
  reads, not over BAM records; the reference-genome arguments are the two sidecars. (As built,
  FASTQ reads reach B1 through the same internal unaligned-BAM import the pair path uses
  (Status), and the breakend path takes three reference inputs: the filter, the positions
  sidecar and `--reference`, the FASTA the wall and the foreign boundary are read against.)
- **Aligner-independent bridged calls.** A bridged fusion no longer depends on which aligner
  produced the BAM or on its `SA`-emission heuristics — the same reads give the same call.
  (As built, two things in the input still come from upstream tools. Duplicate-flagged records
  are skipped by default (`--keep-duplicate-flagged` keeps them), and duplicate marking is derived
  from alignments (`read_policy.rs`: "the one exception that is a choice";
  BREAKEND_CHAINING.md, "Sequence only"). And bases an aligner hard-clipped from a calling record
  are not in it; pass 1 counts such records and warns (qc.json `n_hard_clipped_records`).)
- **The repeat-adjacent case is *partly* reachable.** Where the foreign clip is a repeat
  element carrying **no** genome-unique k-mer, the first unique k-mer sits some distance past
  the junction, and the consensus places only if it reaches that far. Whether it does is a
  question about the library's fragment lengths against that distance, and about how many
  molecules the cluster has to draw a long one from — so such a junction places at high
  tumour fraction and not at low, *honestly*, because the information is not in the reads,
  where an aligner scoring sub-k-mer repeat divergence places it further down. That boundary
  is the design: kintsugi places on exact unique sequence or says `unplaced`. The distances
  for a specific locus are a property of that locus and of the library, so they are measured
  per case rather than stated here.

## Acceptance

Each criterion names what must hold, not what it is run against. The data sets, the truth
events and the measured outcomes are in the private validation companion (see **Validation**
below); this repository carries neither.

1. **Bridged class on a known true event, across its input range.** At the current defaults,
   k-mer placement must
   reproduce every bridged true positive the `SA` route produces and add no false bridge.
   Anything it places that `SA` did not is examined one by one before it counts as a gain.
2. **Lone breakends.** On specimens where a lone breakend has been confirmed to the base by an
   independent caller, both routes must place it to the same locus and orientation.
3. **Placement concordance.** Where both routes place a cluster, they must agree on
   `(chrom, extends_right)` and on the boundary to within the consensus's resolution. Every
   disagreement is inspected: it is either an assembly artefact (k-mer route wrong) or an
   aligner artefact (`SA` route wrong), and the tally decides the default.

   This comparison requires an **`SA`-mode run made with `--reference-positions`**. In `kmer`
   mode the `foreign_*` columns carry the k-mer locus and the `SA` locus is not recorded, so a
   `kmer`-mode run cannot answer it; an `SA`-mode run without the sidecar leaves the `kmer_*`
   columns `NA` and cannot either.
4. **Sampling density.** `sample_mod` 4 / 8 / 16 over the same runs: the placement rate on
   true arms must be flat at whichever density is chosen. If a sparser file loses arms a
   denser one keeps, the default moves.
5. **Determinism and resources.** Byte-identical breakends TSV across two runs — including
   across different worker counts and index-copy locations, which must not change a byte. (As
   built: the breakend and named-breakend TSVs are compared byte for byte only by the cross-process
   identity test at `--threads 4` (tests/call_rows.rs,
   `every_output_is_byte_identical_across_processes_under_the_defaults`); docs/CONFIGURATION.md,
   "Determinism", lists the calls parquet, calls TSV, junction TSV, contigs FASTA, HTML report and
   provenance sidecar, not the breakend outputs, and no `--threads 1` test requests them. Identity
   across worker counts is not part of that promise. BREAKEND_CHAINING.md, "Determinism and cost",
   says which tests cover them.) RSS
   delta from the member sequences and the lookup measured against the 7–9 GB envelope;
   positions build time and file size recorded in the private validation companion (see
   **Validation**).

## Phases

- **A — the sidecar.** `build-reference-positions`, loader, version gate, tests on the fixture
  genome; build hg38 once and record size/time. No change to `fusions`.
- **B — cluster placement.** Member sequences, foreign consensus, batched lookup, diagonal
  vote, `kmer` placement written *beside* `sa`. Acceptance 1–4. Then the default decision —
  taken in v0.1.17: the default is `kmer` (see "The default" below).
- **C — the wall and FASTQ.** Index-position wall; B1 over reads; `--breakends` without a
  BAM. Retire the `SA` route to disclosure once C has run the acceptance set clean. (As built:
  the wall is a change point read against the reference (BREAKEND_CHAINING.md, B3a), FASTQ input
  reaches B1 through the internal unaligned-BAM import (Status), and the `SA` route was removed,
  not kept for disclosure.)

Each phase is emit-visible and benchmark-gated before the next starts.

## Implementation notes (phase B)

- **The consensus is a pileup, not an assembly.** The design said "assemble the arm" with the
  report's arm assembler. At real-junction depth the greedy de Bruijn walk ends at the
  junction — its winning edge is consumed by the first walk through and every later walk
  stops there — leaving a gene-only contig plus read-length foreign fragments — a deep
  junction cluster can produce no foreign consensus at all. Members of one cluster share
  straddle k-mers by construction, which is already an alignment, so the consensus is built
  by orienting every member gene-left, placing it at the offset its shared straddle k-mers
  dictate, and reading the bases outward from the junction while at least two molecules
  cover a position: one vote per molecule, the base a strict majority of them carry, else `N`
  (audit 7 C7-019; reads voted, ties went to the alphabetically first base). It reaches the
  second-longest molecule's clip. (Which members join, and the minimum length of a consensus,
  are in BREAKEND_CHAINING.md, B3. *Change after v0.1.28 (audit 8 ACC-4):* a member that shares
  too few straddle k-mers with the representative is placed by its own k-mer wall when both have
  one.)
- **Junction index resolution.** The first foreign base was taken as `k` past the last
  INDEXED gene k-mer, which an index gap moved toward the gene; it is now each member's own
  k-mer wall (BE-1). The boundary itself was the diagonal's image of the consensus's first base,
  so bases there that the reference does not spell on that diagonal — untemplated bases, or
  the bases before an indel — moved it by their length. Since audit 6 (C6-007) it is refined
  against the placed reference window, as this note proposed: from the first placed k-mer back
  to the wall, by the gene wall's change point with its indel shifts; the bases the reference
  does not spell are the arm's `untemplated_len` (docs/BREAKEND_CHAINING.md, B4).
- **Partners inside the panel are inherently short.** A cluster whose foreign side is another
  panel gene is built from reads that carry fewer than the anchor floor of that gene's k-mers
  (reads with more are the pair path's fragments and are excluded from B1), so its foreign
  consensus rarely exceeds k and it stays `unplaced` on the k-mer route. The SA route reports
  those as `panel-overlap`; neither chains them, and the pair path owns the call.
- **Trust and density.** At `sample_mod 8`, a 100–140 bp foreign consensus at a
  low-uniqueness partner locus can carry only 1–2 sampled unique hits and fail the 3-hit
  floor; `sample_mod 4` roughly doubles hits on the same clusters at rather more than twice
  the file size. Which density ships is a benchmark result, not a design choice made here.
  (*Decided in v0.1.28, audit 7 C7-005 a:* stride 4 ships. It is the build default and the one
  stride `--require-artifact-fingerprints` accepts (`reference_positions::DEFAULT_SAMPLE_MOD`,
  "The default sampling stride"; The sidecar).)

## Validation

The measured acceptance runs — what each route found, what moved and why, the comparator
tallies, and the measurements that chose every threshold this page states as a bare number —
are recorded in `kintsugi-private/ALIGNMENT_FREE_BREAKENDS_VALIDATION.md`. Performance
figures and dataset structure do not belong in this repository (`ci/scrub_audit.sh` is the
fence), so this page deliberately does not tell you what a threshold change would cost. Read
the companion before changing one. Where the code records a reason for a value, or records that
a value is benchmark-guided, BREAKEND_CHAINING.md quotes it beside the value (B3a, B3b, B3, B4,
B5, The verdict, Chimera gates, Named breakends); where the code records none, that page says so.

The wall-support rule shipped with the default still `sa`, and moving the default was a
separate change, gated on the private acceptance runs.

## The default (v0.1.17), now history

*History.* There is no longer a choice of route for a default to settle: `kmer` is the only
route. `--breakend-placement` accepts `kmer` alone, and `sa` stops the run at startup with an
error saying it was removed (`fusions::detect_fusions`). This section records why the default
moved to `kmer` in v0.1.17, while both routes existed.

The default is now `kmer`. Two things make that the right call, in this order.

**The design goal.** Placement should not depend on which aligner produced the BAM, or on how
that aligner chose to split one read into primary and supplementary records. The `SA` route
reads a decision the aligner made; the `kmer` route makes its own from the sequence. A caller
meant to run on other people's BAMs should not inherit their aligner's judgement about where a
clipped read belongs.

**The safeguard.** The k-mer route places arms the `SA` route cannot, and every extra placed
arm is extra pairing surface for a chance bridge. A chance bridge is built from arms at the
thinnest evidence the caller accepts, so holding the chaining floor above the detection floor
(the change that went in just before this one) is what makes the default safe, not the route
alone. The acceptance measurements are in the private validation companion.

**The cost is a required input.** The positions sidecar becomes necessary for any run that
chains, and chaining was then on whenever the reference k-mer filter was supplied with a
consumer for it (the breakends TSV, the HTML report, or the evidence BAM); it is now on whenever
the filter is supplied, whatever outputs are requested. A run without the sidecar refuses at
startup and names the remedies — then: supply `--reference-positions`, or pass
`--breakend-placement sa`; now that `sa` is removed: supply it, or pass `--breakends false`. It
does not fall back to another route by itself: a missing file quietly
changing which route produced the calls is exactly the kind of silent behaviour change a
caller must not have. The sidecar is gated on its file format, not on the kintsugi
version, so one build serves every release until the format changes.

As built, that holds with exceptions. On load (`ReferencePositions::open`) the sidecar's
`format_version` must equal the reader's (1; "Bumped only if the layout changes incompatibly;
checked on load"), its `kmer_size` must equal the run's k, its `kmer_size` and `sample_mod` rows
must agree with its fingerprinted build parameters (audit 7 C7-080), and its `contigs` table must
not be empty. At every run (`artifact_identity::check_run`) a sidecar whose contig list
contradicts that of the index, the filter, `--reference` or the BAM header, names the same
contigs another way, or shares no contig name with one of them is refused, and so is a
fingerprint schema newer than the reader's. Under `--require-artifact-fingerprints`, part of
the default configuration (docs/CONFIGURATION.md), three more kinds of sidecar are refused: one with
no build fingerprint (built before v0.1.18), one whose fingerprint carries no per-contig sequence digests
(schema 1, built by v0.1.18 to v0.1.23), and one built at a sampling stride other than 4 (the
default before v0.1.28 was 8). Without that flag each of these three warns and runs.
