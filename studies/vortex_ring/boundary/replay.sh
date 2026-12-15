#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./env.sh
unset FRESH PYTHONOPTIMIZE
sha256sum --quiet -c SHA256SUMS
for manifest in design.sha256 added.sha256 escape.sha256 refinement.sha256; do
    sha256sum --quiet -c "$manifest"
done
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python -m unittest test_boundary
python solver/topcheck.py --test
python audit.py "$tmp"
python signals.py "$tmp"
python p2.py "$tmp"
python earlier.py "$tmp"
python finalize.py "$tmp"
python browse.py "$tmp/Boundary_explorer.html"
for f in results/*.csv results/Boundary_explorer.html; do
    cmp "$f" "$tmp/$(basename "$f")"
done
if command -v node >/dev/null; then
    node test_dashboard.js "$tmp/Boundary_explorer.html"
else
    echo "Node unavailable. Skipping JavaScript smoke test."
fi
python -B pilot_check/verify.py "$tmp/pilot" --plot
for f in pilot_check/*.csv; do cmp "$f" "$tmp/pilot/$(basename "$f")"; done
python crosscheck/check.py "$tmp/crosscheck"
for f in crosscheck/results/*.csv; do cmp "$f" "$tmp/crosscheck/$(basename "$f")"; done
echo "Verified saved-data analyses, prior checks and explorer."
