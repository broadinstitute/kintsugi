#!/usr/bin/env bash
# Scrub audit: this repository must not mention cell lines, measured performance,
# or any specific capture panel or internal dataset. Run from the repo root; exits
# non-zero on a hit.
#
# The dataset and provenance patterns are stored base64-encoded, NOT as a
# convenience: written in the clear they would themselves publish the exact
# identifiers this audit exists to keep out of the repository. Decode them
# locally (`base64 -d`) if you need to see what a hit matched against.
#
# The patterns are deliberately broad. A new legitimate use of one of these words
# is possible — if a hit is a false positive, tighten the pattern rather than
# deleting the check.
#
# WHAT TO WRITE INSTEAD. A threshold still needs its justification, and the rule is that
# the REASONING is public and the MEASUREMENT is not. Write what the signal looks like and
# why the line sits where it does ("a real junction places a large fraction of its
# fragments; stray chimeric splits place a fixed few"), say "measured internally", and put
# the figures, the cohort, the tiers and the run directory in kintsugi-private —
# ALIGNMENT_FREE_BREAKENDS_VALIDATION.md and BREAKEND_CHAINING_VALIDATION.md are the
# companions for the breakend work. Worked examples in docs use illustrative coordinates,
# not a real specimen's, and so do test fixtures.
set -uo pipefail

fail=0

# Everything a reader of the public repository can see. Paths that do not exist are skipped.
SCAN=()
for p in src tests wdl docs ci .github docker homebrew README.md ROADMAP.md CHANGELOG.md \
         Cargo.toml build.rs; do
    [ -e "$p" ] && SCAN+=("$p")
done

# Cell lines and reference-material sample names (public names; kept readable).
CELL_LINES='HG00[0-9]|GM[0-9]{5}|NA[0-9]{5}|K562|VCaP|Kasumi|MV-?4;?11|RH30|RD18|A673|CADO-?ES'

# Internal dataset identifiers (encoded — see header).
COHORTS="$(printf 'Y3JvbXB0b258YmVuY2gxMTB8ZXhwMDN8MTEwLWxpYnJhcnx0aXRyYXRpb24gY29ob3J0fGJlbmNobWFyayBjb2hvcnQ=' | base64 -d)"

# Provenance pointers this repo must not carry (encoded — see header). The one
# allowed exception is the legacy 'geac_version' metadata key, kept so indexes
# built by earlier tooling still load; the word-boundary in the pattern excludes it.
PROVENANCE="$(printf 'R0VBQy1wcml2YXRlfFxiZ2VhY1xi' | base64 -d)"

# REVIEWED ALLOWLIST. A hit that is legitimate is listed here, one entry per line, as
#     <check label>|<file>|<fixed text on the hit line>|<why it is allowed>
# The text is matched as a fixed substring of the offending line, so an entry covers only the
# lines of that one file that carry that text, and only for that one check. Every entry needs a reason, and an entry that no longer
# suppresses any hit fails the audit, so the list stays the current set of exceptions and
# cannot quietly grow into a blanket exemption. Prefer rewording over adding an entry: this
# list is for text that must stay as it is (a legacy key name, a synthetic fixture whose
# shape a pattern cannot tell from a real one).
#
# Not listed because a pattern handles it: the legacy 'geac_version' metadata key, kept so
# indexes built by earlier tooling still load — the provenance pattern's word boundary
# excludes it (a '_' is a word character).
ALLOW=(
)

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
used=""   # allowlist entries that suppressed a hit, one per line

# Filter $TMP/raw (grep -rn output) into $TMP/kept, dropping allowlisted lines. Runs in the
# current shell (redirections, no pipeline) so `used` survives for the staleness check.
filter_allowed() {
    local label="$1" line entry a_label a_file a_text a_why file
    : >"$TMP/kept"
    while IFS= read -r line; do
        [ -z "$line" ] && continue
        file="${line%%:*}"
        for entry in ${ALLOW[@]+"${ALLOW[@]}"}; do
            IFS='|' read -r a_label a_file a_text a_why <<<"$entry"
            if [ "$a_label" = "$label" ] && [ "$a_file" = "$file" ] \
                && [ -n "$a_why" ] && [[ "$line" == *"$a_text"* ]]; then
                used="$used$entry"$'\n'
                continue 2
            fi
        done
        printf '%s\n' "$line" >>"$TMP/kept"
    done <"$TMP/raw"
}

report() {
    local label="$1"
    if [ -s "$TMP/kept" ]; then
        echo "SCRUB AUDIT FAILED — $label:" >&2
        cat "$TMP/kept" >&2
        fail=1
    fi
}

# Case-insensitive pattern check over the whole scan set.
check() {
    local label="$1" pattern="$2"
    grep -rnIiE "$pattern" "${SCAN[@]}" 2>/dev/null | grep -v '^ci/scrub_audit.sh:' >"$TMP/raw"
    filter_allowed "$label"
    report "$label"
}

# Case-SENSITIVE variant, for identifier shapes whose case is the signal.
check_cs() {
    local label="$1" pattern="$2"
    grep -rnIE "$pattern" "${SCAN[@]}" 2>/dev/null | grep -v '^ci/scrub_audit.sh:' >"$TMP/raw"
    filter_allowed "$label"
    report "$label"
}

check "cell line / reference sample names" "$CELL_LINES"
check "internal dataset identifiers"       "$COHORTS"
check "provenance pointers"                "$PROVENANCE"

# Measured-performance prose: a TP/FP count next to a number is the shape of a
# leaked benchmark result ("22 TP / 5 FP", "removed 5 of 5 false positives").
check "measured TP/FP counts" '[0-9]+ *(TP|FP)\b|(TP|FP) */ *[0-9]|[0-9]+ of [0-9]+ (false|true) positives'

# BENCHMARK DESIGN VOCABULARY. A threshold's justification belongs here; the benchmark that
# measured it does not. These words describe how our validation sets are BUILT — a titrated
# dilution series across depth tiers, cell lines labelled by letter — so they identify the
# dataset even with every number removed. Say "measured internally" and put the design, the
# tiers and the figures in kintsugi-private.
check "benchmark design vocabulary" \
    'titration|dilution series|dilution tier|depth tier|\bd[0-9]{4,5}x\b|\bline[- ][A-F]\b|cell-line [A-F]\b'

# MEASURED OUTCOMES. Any tally of what a run found is performance, whether or not the words
# TP and FP appear: "63 / 144 cells", "precision=1.000", "9 truth bridges", "recall 0.593".
check "measured outcome tallies" \
    '[0-9]+ ?/ ?[0-9]+ (cells|samples|libraries|truth|bridges|calls|events)|(precision|recall|sensitivity|specificity)[ =:]+[01]?\.[0-9]+|[0-9]+ (truth|true|false) (bridge|fusion|positive|call)s?\b|[0-9]+ of [0-9]+ (cells|samples|libraries|arms)'

# COHORT AND RUN POINTERS. A path into the benchmark tree names the dataset and tells a reader
# where to find it; a dated run directory is a result.
check "cohort / run-directory pointers" \
    'benchmarks/|bench-exp|bench1[0-9]{2}|runs/20[0-9]{2}-[0-9]{2}-[0-9]{2}|evidence_bam/'

# SPECIMEN AND LIBRARY ID SHAPES (specimen accessions, LCSETs, Broad sample aliases).
check "specimen / library identifiers" \
    '\b[0-9]{2}M-[0-9]{4,6}\b|LCSET-?[0-9]+|\bSM-[A-Z0-9]{5}\b'

# Internal sample-ID shape (case-sensitive: 'PB' + uppercase run). No trailing word boundary:
# IDs are routinely followed by '_' (e.g. an ID then '_1_T'), and '_' is a word character, so
# a trailing '\b' would let exactly those through.
check_cs "sample-ID-shaped strings" '\bPB[A-Z]{4,6}'

# LIBRARY NAMES. Sequencing-library labels have a fixed shape — a letter for the line, a
# depth or dilution figure, a read number ('X_1.5_R2') — and control libraries a numbered
# prefix. A library label next to a gene pair is a result on a named specimen.
check_cs "library-name shapes" \
    '\b[A-F]_[0-9]+(\.[0-9]+)?_R[12]\b|\bControl_[0-9]+\b'

# More internal dataset and experiment identifiers (encoded — see header).
COHORTS2="$(printf 'YnJpZ2h0WyBfLV0/c2VxfFxiZXhwLT8wWzAtOV1cYnxCU19IRHxcYmdyaWQgKHJ1bnxjb2hvcnR8djAp' | base64 -d)"
check "internal dataset identifiers (2)" "$COHORTS2"

# OUTCOME PROSE. A threshold's REASON is public ("a read that truly crosses a junction must be
# clipped, so a contig with none is rejected"); what it DID on our data is not ("measured across
# the internal cohorts this removed the surviving false positives"). These are the phrasings
# that report an outcome, or point at a specific case from the data, rather than argue a
# mechanism. Rewrite the sentence as the mechanism ("the failure shape: ..."), or say
# "calibrated internally" and put the case in kintsugi-private.
check "outcome / case-report prose" \
    'from the cohort|internal cohorts?|reference cohort|cohort measurement|measured cohort-wide|measured across|exactly as measured|surviving false.positive (population|class)|the reported (case|false.positive|phenotype|cohort)|the measured (case|pair)|(on|in) real (capture )?data|validated over'

# Benchmark design vocabulary that the check above does not already cover.
check "benchmark design vocabulary (2)" 'titrat(ed|e|ing)|\bdilutions?\b|cross-line'

# CLINICAL FRAMING. Kintsugi is a tool; a clinical assay that uses it makes and validates its own
# clinical claims, so this repository makes none: write "the default configuration", not
# "clinical". The one exception is NCBI's MANE category "MANE Plus Clinical", a fixed label
# Kintsugi reads from annotation files, so "Plus Clinical" (and the code's PlusClinical and
# plus_clinical) is removed before the line is checked.
grep -rnIi 'clinical' "${SCAN[@]}" 2>/dev/null | grep -v '^ci/scrub_audit.sh:' \
    | perl -ne '($x = $_) =~ s/plus[ _]?clinical//gi; print if $x =~ /clinical/i' >"$TMP/raw"
filter_allowed "clinical framing"
report "clinical framing"

# PANEL CHOICE AS A TOOL DEFAULT. Which genes a site exempts from the genome filters is a
# property of its panel, so the index WDL takes `panel_unique_genes` as a required input. A
# non-empty default there names a panel gene as the tool's choice.
grep -rnE 'panel_unique_genes[[:space:]]*=[[:space:]]*"[^"]' wdl 2>/dev/null >"$TMP/raw"
filter_allowed "panel-gene WDL default"
report "panel-gene WDL default"

# Every allowlist entry needs a reason and must still suppress a hit; a stale one fails, so the
# list is always the current set of exceptions.
for entry in ${ALLOW[@]+"${ALLOW[@]}"}; do
    IFS='|' read -r a_label a_file a_text a_why <<<"$entry"
    if [ -z "$a_why" ]; then
        echo "SCRUB AUDIT FAILED — allowlist entry without a reason: $entry" >&2
        fail=1
    elif ! grep -qxF -- "$entry" <<<"$used"; then
        echo "SCRUB AUDIT FAILED — stale allowlist entry (suppresses nothing): $entry" >&2
        fail=1
    fi
done

if [ "$fail" -ne 0 ]; then
    exit 1
fi
echo "scrub audit clean"
