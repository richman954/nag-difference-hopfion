#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./env.sh
unset PYTHONOPTIMIZE
sha256sum --quiet -c SHA256SUMS
tmp=$(mktemp -d)
export RUN="$tmp"
python audit.py
python analysis.py --dest "$tmp"
python compare.py "$tmp"
python interpret.py "$tmp"
python diagnostic.py "$tmp"
for item in results/*.csv; do cmp "$item" "$tmp/$(basename "$item")"; done
echo "PASS all score tables reproduced in $tmp"
