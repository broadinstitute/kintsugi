#!/usr/bin/env bash
# History audit: names that must never appear anywhere in this repository's git history, not
# only in the current tree (ci/scrub_audit.sh covers the tree). A commit that adds one and a
# later commit that removes it still publish it, so this checks every commit and tag reachable
# from any ref: messages, the content of every change, every file path, and the ref names.
# Run from a clone with full history (in CI: actions/checkout with fetch-depth: 0); exits
# non-zero on a hit.
#
# The names are stored base64-encoded for the reason scrub_audit.sh gives: written in the
# clear, this file would itself put them into the history it guards. Decode locally
# (`base64 -d`) to see them. A hit here cannot be fixed by a new commit; it needs the history
# rewritten before anything is pushed.
set -uo pipefail

if [ "$(git rev-parse --is-shallow-repository 2>/dev/null)" = "true" ]; then
    echo "HISTORY AUDIT FAILED — shallow clone: fetch the full history (fetch-depth: 0)" >&2
    exit 1
fi

# Each entry is one name, matched case-insensitively with an optional ' ', '_' or '-' between
# its two halves, as `first|second`.
NAMES=(
    "$(printf 'YnJpZ2h0fHNlcQ==' | base64 -d)"
)

# A case-insensitive bracket expression per letter, since `git log -G` takes no case flag.
ci() {
    local s="$1" out="" c lc uc i
    for ((i = 0; i < ${#s}; i++)); do
        c="${s:i:1}"
        lc="$(tr '[:upper:]' '[:lower:]' <<<"$c")"
        uc="$(tr '[:lower:]' '[:upper:]' <<<"$c")"
        if [ "$lc" != "$uc" ]; then out+="[$lc$uc]"; else out+="$c"; fi
    done
    printf '%s' "$out"
}

fail=0
hit() {
    echo "HISTORY AUDIT FAILED — $1:" >&2
    printf '%s\n' "$2" | head -20 >&2
    fail=1
}

for name in "${NAMES[@]}"; do
    first="${name%%|*}" second="${name#*|}"
    pat="$(ci "$first")[ _-]?$(ci "$second")"

    out="$(git log --all -E --grep="$pat" --format='%h %s')"
    [ -n "$out" ] && hit "a commit message names a barred name" "$out"

    out="$(git for-each-ref refs/tags --format='%(refname:short) %(contents)' | grep -E "$pat")"
    [ -n "$out" ] && hit "a tag message names a barred name" "$out"

    out="$(git for-each-ref --format='%(refname)' | grep -E "$pat")"
    [ -n "$out" ] && hit "a ref is named with a barred name" "$out"

    out="$(git log --all --format= --name-only | sort -u | grep -E "$pat")"
    [ -n "$out" ] && hit "a file path in history contains a barred name" "$out"

    out="$(git log --all -E -G "$pat" --format='%h %s')"
    [ -n "$out" ] && hit "a change in history adds or removes a barred name" "$out"
done

if [ "$fail" -ne 0 ]; then
    exit 1
fi
echo "history audit clean"
