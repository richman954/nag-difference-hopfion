#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE FRESH
. ./env.sh
for f in SHA256SUMS initial.sha256 screen.sha256 prospective.sha256 wall_fix.sha256 resolution.sha256; do
    sha256sum --quiet -c "$f"
done
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python -m unittest discover -s . -p 'test_*.py'
python solver/topcheck.py --test
python forecast.py "$tmp"
for f in features forecasts tracked training gates crossval; do cmp "$tmp/$f.csv" "raw/$f.csv"; done
python score.py "$tmp"
python summarize.py "$tmp"
python episodes.py "$tmp"
python sensitivity.py "$tmp"
python extrapolation.py "$tmp"
python occupation_bounds.py "$tmp"
python inspect_edges.py "$tmp"
python conservation.py "$tmp"
python spatial.py "$tmp"
python explore.py "$tmp/Direction_explorer.html"
for f in results/*.csv results/Direction_explorer.html; do cmp "$tmp/$(basename "$f")" "$f"; done
if command -v node >/dev/null; then
    node check_explore.js "$tmp/Direction_explorer.html"
else
    echo 'Node unavailable. Skipping mock controls.'
fi
echo "Measurement replay passed."
