#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./env.sh
unset PYTHONOPTIMIZE
sha256sum --quiet -c SHA256SUMS
out=$(mktemp -d)
export RUN="$out"
python verify_features.py
python verify.py
python summarize.py "$out"
python contacts.py "$out"
python explore.py "$out"
python bounds.py "$out"
python shrinkage.py "$out"
python visual.py "$out" "$out/atlas.html"
cmp atlas.html "$out/atlas.html"
for csv in results/*.csv; do cmp "$csv" "$out/$(basename "$csv")"; done
echo "PASS compact replay from observations and trace tables at $out"
