# Alignment-free breakends

Kintsugi places breakends from sequence alone. No breakend verdict, coordinate or count reads an
aligner's decision: not the CIGAR, not the `SA` tag, not mapping quality, not the mate fields.
This page explains why, and how the two pieces that make it possible work: the positions sidecar,
which says where a genome-unique k-mer sits, and cluster placement, which uses it to place a
breakend's foreign arm. `BREAKEND_CHAINING.md` describes the whole breakend path step by step
(B3a the wall, B3 the consensus, B4 the placement), docs/OUTPUTS.md specifies the breakends TSV's
columns, `--help` gives the flags and defaults, and docs/GLOSSARY.md defines the terms.

## Why sequence only

The pair path is alignment-free: gene-unique k-mers name the fragments, de novo assembly builds
the junction, and the verdicts are k-mer and molecule statistics. The breakend path follows the
same rule. A breakend read carries one gene's sequence and then something else; to chain two
breakends into a bridged call, or to name one, Kintsugi must say where that something else comes
from.

An aligner answers that question with a supplementary alignment and a mapping quality, and its
answer depends on its own heuristics: whether it chose to emit a supplementary record for the
clipped piece, which piece it made primary, and how it scored a repeat. A caller that read those
decisions would give different calls on the same reads aligned by different tools. Kintsugi makes
its own decision from the sequence, so the same reads give the same call whatever aligner, if any,
produced the input.

## What "alignment-free placement" means here

The question a placement answers is *where in the genome does this cluster's foreign sequence
come from*. The reference k-mer filter answers only *is this k-mer in the genome at all*
(membership). Answering *where* needs one more thing: **positions for genome-unique k-mers**. A
k-mer that occurs exactly once in the reference places any sequence that carries it, with no
scoring, no gapped extension and no mapping quality: uniqueness *is* the confidence. That is the
seed stage of an aligner and nothing else, and it is deterministic and reproducible from FASTQ.

## The sidecar

`build-reference-positions` writes `<ref>.positions.duckdb` from `(reference FASTA, k)`, as
`build-reference-kmers` writes the filter: once per genome, shared across every panel and index
version (`reference_positions::build`). The file holds four tables:

    positions(kmer_hash BIGINT, chrom_id USMALLINT, pos UINTEGER, fwd BOOLEAN)   -- sorted by kmer_hash
    contigs(chrom_id USMALLINT, name VARCHAR, length UBIGINT)                    -- nuclear primary contigs, .fai order
    assembly_contigs(ord, name, length, md5)                                     -- the FASTA's full contig list
    meta(key, value)

- `kmer_hash` is the canonical k-mer as `kmer_iter` yields it (the same encoding the filter and
  the fusion index use). `pos` is the 0-based start of the k-mer on the forward strand; `fwd` says
  whether the canonical form *is* the forward form there: the strand a placement needs to say
  which way the foreign segment extends. A row's `chrom_id` is its contig's place in `contigs`.
- `assembly_contigs` lists every contig in the FASTA with its sequence digest; it is the build
  fingerprint's record of which assembly the file was built from (`artifact_identity::stamp`).
- `meta` holds `format=reference_positions`, `format_version`, `kmer_size`, `sample_mod`,
  `n_unique`, `n_sampled`, `source_fasta`, `source_fasta_bytes` (when the FASTA's size can be
  read), `kintsugi_version` and `contigs` (always `primary`), plus the fingerprint's rows:
  `fingerprint_schema`, `assembly_digest`, `build_params`, `build_fingerprint`, `builder_commit`
  and `builder_dirty`.

**Only unique k-mers.** A k-mer is stored when it occurs exactly once on the nuclear primary
contigs (1-22, X and Y, with or without `chr`). chrM, alternate haplotypes, decoys and unplaced
contigs are not scanned, so a k-mer that also occurs on chrM still counts as unique.

**Deterministically sampled.** A k-mer is stored when `mix(kmer_hash) % sample_mod == 0`, with
the same `mix` the filter uses, and the query side applies the same test, so a lookup never asks
for a k-mer that could not be there. Sampling is what makes the file tractable: hg38 has about
2.2 billion unique 23-mers, and all of them with positions would be about 25 GB. The stride is 4
(`reference_positions::DEFAULT_SAMPLE_MOD`), which makes a file of about 9.7 GB for hg38's
primary contigs; a 40-base foreign consensus then carries about 4.5 sampled k-mers on average.
Which short foreign arms place depends on the stride, so `--require-artifact-fingerprints` refuses
a sidecar built at any other, and provenance records the stride a run used
(`reference_positions_sample_mod`).

**Known limitation: short arms.** A short foreign arm's placement depends on *which* of its
k-mers the stride kept, not on how many molecules carry it (every copy of an arm has the same
k-mers). An arm of `L` foreign bases has `L - k + 1` k-mers, each kept with probability
`1/sample_mod`, and placement needs three on one diagonal. At stride 4 an arm of about 40 bases
places most of the time and one of 45 nearly always; a shorter arm can fall short. The stride
*withholds* a placement and never *moves* one: the sampled k-mers are a subset of those a full
file would hold, all at the arm's own locus, so the stride can cost a bridged call but never
misplace one (tests/stride_withholds.rs runs identical reads at strides 1, 4 and 8). A withheld
arm is visible: an `unplaced` breakends row whose `kmer_chrom`/`kmer_boundary` and
`n_kmer_hits`/`n_kmer_total` show the hits it had.

**Build.** One parallel genome scan, one contig per worker, appends `(hash, chrom_id, pos, fwd)`
for every sampled k-mer to a staging table; `GROUP BY kmer_hash HAVING count(*) = 1` then fills
`positions`, sorted by hash. DuckDB does the aggregation out of core, so the build's memory is the
reader's, not the genome's.

**Lookup.** The file is opened read-only, so parallel runs share one copy. A read-only connection
cannot create a temporary table, so the sampled hashes, deduplicated, travel inline as an
`unnest`ed array literal, 20,000 to a statement, one join per batch
(`ReferencePositions::lookup`). The breakend path makes one such call for all its clusters'
consensuses (B4); breakend naming and its uniqueness certificate make their own.

**Checks on load and at every run.** On load (`ReferencePositions::open`) the file's
`format_version` must equal the reader's (1, bumped only if the layout changes incompatibly), its
`kmer_size` must equal the run's k, its `kmer_size` and `sample_mod` rows must agree with its
fingerprinted build parameters, and its `contigs` table must not be empty. At every run
(`artifact_identity::check_run`) a sidecar is refused when its contig list contradicts that of the
index, the filter, `--reference` or the BAM header, names the same contigs another way, or shares
no contig name with one of them, and when its fingerprint schema is newer than the reader's. Under
`--require-artifact-fingerprints`, part of the default configuration (docs/CONFIGURATION.md), three
more kinds of sidecar are refused: one with no build fingerprint, one whose fingerprint carries no
per-contig sequence digests, and one built at a stride other than 4. Without that flag each of
these three warns and runs. The sidecar is gated on its file format, not on the Kintsugi version,
so one build serves every release until the format changes.

**When it is required.** Breakend chaining and breakend naming are on whenever `--reference-kmers`
is given, whatever outputs are requested, and both need the sidecar and `--reference`. A run
missing either stops at startup and names the opt-outs, `--breakends false` and
`--breakend-names false` (`fusions::detect_fusions`). It never falls back to another route by
itself: a missing file quietly changing how calls were produced is the kind of silent behaviour
change a caller must not have.

## Placement from the cluster, not the read

A breakend is placed from its **cluster's** foreign sequence, not from each read separately.
Members of a cluster are clipped at different offsets; a consensus built from all of them reaches
further into the foreign sequence than most single reads do, the same reason an assembling caller
counts reads a per-read caller loses.

1. **Pile up the foreign consensus** (`foreign_consensus`; BREAKEND_CHAINING.md, B3). Members of
   one cluster share straddle k-mers by construction, which already aligns them. Each member is
   oriented gene-left, placed at the offset its shared straddle k-mers dictate (or, when it
   shares too few with the representative, at the offset its own k-mer wall gives), and the bases
   are read outward from the junction while at least two molecules cover a position: one vote per
   molecule, the base a strict majority of them carry, else `N`.
2. **Look up the consensus's sampled k-mers** in `positions`. Each hit is
   `(offset in consensus, chrom, pos, fwd)`.
3. **Vote by diagonal.** Hits from one locus are collinear: `pos − offset` is constant on the
   forward strand, `pos + offset` on the reverse. The placement is the modal
   `(chrom, strand, diagonal)`, within 8 bases (`DIAG_SLOP`: hits on one locus are collinear up to
   small indels).
4. **Trust** the placement when at least 3 distinct k-mers lie on the modal diagonal
   (`PLACE_MIN_KMER_HITS`) and they are at least 80% of the distinct k-mers that hit anywhere
   (`PLACE_MIN_KMER_SHARE_PER`). Uniqueness does the work mapping quality does for an aligner;
   collinearity rejects a chimeric consensus or a repeat, which scatter hits across diagonals.
   Anything shorter than `k + 2` bases cannot hold three k-mers and is never placed.
5. **Refine the boundary.** The boundary is first the diagonal's image of the consensus's first
   foreign base. It is then refined against the placed reference window, from the first placed
   k-mer back to the wall, by a change point with indel shifts; bases the reference does not spell
   there are the arm's `untemplated_len` (BREAKEND_CHAINING.md, B4).
6. **Reduce to a place**: the junction-adjacent base and the direction the foreign segment
   extends. Everything downstream (`local`, `panel_overlap`, bracketing, chaining, the TSV, the
   VCF) works from that.

The breakends TSV's `placement` is `kmer` for a placement made this way, `partner-seq` for one
made by the experimental partner-window search (below), and `NA` for an unplaced breakend;
`n_kmer_hits` and `n_kmer_total` disclose the vote (docs/OUTPUTS.md).

**Why a pileup, not an assembly.** At real-junction depth a greedy de Bruijn walk ends at the
junction: its winning edge is consumed by the first walk through and every later walk stops
there, leaving a gene-only contig plus read-length foreign fragments, so a deep junction cluster
can produce no foreign consensus at all. The pileup has no such failure, because the straddle
k-mers already fix each member's offset.

**Partners inside the panel are short.** A cluster whose foreign side is another panel gene is
built from reads that carry fewer than the anchor floor of that gene's k-mers (reads with more are
the pair path's fragments and are excluded from breakend detection), so its foreign consensus
rarely exceeds k and it stays `unplaced`. Chaining does not use it; the pair path owns that call.

**The partner-window search (`partner-seq`) is experimental and off by default.** It places an
arm that could not place itself by matching the foreign end of its straddle sequence (18 or more
bases) where it occurs exactly once, on either strand, in the reference window its bridge partner
brackets. It runs only when `--bridge-min-verified-arm-molecules` is above its default of 0
(`breakends::reduce_and_chain`), because as a general search it also places background arms whose
straddles are poly-A, tetranucleotide-repeat or Alu fragments (BREAKEND_CHAINING.md, B5c).

## The gene-side wall from sequence

The wall is the gene-side breakpoint coordinate: the last base of the gene, where the gene's
reference stops spelling the read. It is a per-read change point read base by base against the
gene's reference along its k-mer diagonal (`src/fusions/kmer_wall.rs`), not the aligner's
soft-clip boundary, and it also sets the `unwalled` verdict.

- The walk's anchor needs 3 collinear gene k-mers within 8 bases of one diagonal.
- A base matches the gene with probability 0.99 and foreign sequence with 1/4.
- At a mismatch while the score is within one mismatch of its best, a diagonal shifted by up to 8
  bases is taken when the current one explains fewer than 80% of the next 20 bases and the
  shifted one at least 80%.
- The walk stops 3 mismatches' score below its best.
- A wall needs 10 called bases (A, C, G or T) past it.

BREAKEND_CHAINING.md, B3a, gives each value with the reason the code records where it records
one.

## What this makes possible, and its limits

- **FASTQ input.** A `--fastq` run imports its reads to a temporary unaligned BAM and runs every
  pass on it, breakend detection and naming included (`fusions::import_fastq_to_ubam`). With no
  alignment field read, an unaligned record is walled and placed exactly as an aligned one is
  (tests/integration.rs, `breakend_calls_are_identical_whatever_the_alignment_says`). Such a run
  is serial: `--threads` is set to 1, with a warning. The breakend path takes three reference
  inputs: the filter, the positions sidecar, and `--reference`, the FASTA the wall and the foreign
  boundary are read against.
- **Aligner-independent bridged calls.** A bridged call does not depend on which aligner produced
  the BAM. Two things in the input still come from upstream tools. Duplicate-flagged records are
  skipped by default (`--keep-duplicate-flagged` keeps them), and duplicate marking is derived
  from alignments (`read_policy.rs`; BREAKEND_CHAINING.md, "Sequence only"). And bases an aligner
  hard-clipped from a record are not in it; pass 1 counts such records and warns (qc.json
  `n_hard_clipped_records`).
- **Repeat-adjacent junctions are only partly reachable.** Where the foreign clip is a repeat
  element carrying no genome-unique k-mer, the first unique k-mer sits some distance past the
  junction, and the consensus places only if it reaches that far. Whether it does depends on the
  library's fragment lengths against that distance, and on how many molecules the cluster has to
  draw a long one from. Such a junction can place at high tumor fraction and not at low, because
  the information is not in the reads; an aligner scoring sub-k-mer repeat divergence might place
  it further. That boundary is the design: Kintsugi places on exact unique sequence or says
  `unplaced`.
- **Determinism.** The breakend and named-breakend TSVs are compared byte for byte by the
  cross-process identity test at `--threads 4` (tests/call_rows.rs,
  `every_output_is_byte_identical_across_processes_under_the_defaults`). BREAKEND_CHAINING.md,
  "Determinism and cost", says which tests cover the breakend outputs.
