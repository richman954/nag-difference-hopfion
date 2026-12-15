#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./env.sh
sha256sum --quiet -c SHA256SUMS
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python -m unittest checks_persistence confirm.Controls
python finish.py "$tmp"
python check_shape.py "$tmp"
python revisit.py "$tmp"
python viewer.py "$tmp" "$tmp/Persistence_explorer.html"
for f in results/*.csv results/Persistence_explorer.html; do
    cmp "$f" "$tmp/$(basename "$f")"
done
if command -v node >/dev/null; then node test_viewer.js; fi
echo "All packaged result tables and the offline explorer reproduced byte for byte."
