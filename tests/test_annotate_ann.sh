#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
tmpdir="$(mktemp -d)"
trap 'rm -rf "$tmpdir"' EXIT

awk -v flag_low_dp=30 -f "$repo_root/bin/ann_to_tsv.awk" \
    "$repo_root/tests/data/annotate/multi_ann.tsv" > "$tmpdir/actual.tsv"

diff -u "$repo_root/tests/data/annotate/multi_ann.expected.tsv" "$tmpdir/actual.tsv"
echo "PASS: multiple ANN consequences are retained in one TSV row"
