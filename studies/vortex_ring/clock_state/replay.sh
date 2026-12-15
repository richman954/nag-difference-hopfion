#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./env.sh
sha256sum --quiet -c SHA256SUMS
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python -m unittest checks_study confirm.Controls
python score.py "$tmp"
python atlas.py "$tmp" "$tmp/Clock_response.html"
for f in results/*.csv results/Clock_response.html; do cmp "$f" "$tmp/$(basename "$f")"; done
echo 'All saved tables and the interactive viewer matched byte for byte.'
