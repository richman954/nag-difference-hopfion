#!/bin/sh
set -eu
unset PYTHONOPTIMIZE
cd "$(dirname "$0")"
sha256sum --quiet -c SHA256SUMS
sha256sum --quiet -c plan.sha256
sha256sum --quiet -c development.sha256
base=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir "$tmp/orientation"
(cd "$base/../direction" && sha256sum --quiet -c SHA256SUMS)
cd "$tmp/orientation"
cp "$base"/*.py "$base"/env.sh .
for bundle in "$base"/data/*.zip; do
    unzip -qo "$bundle"
done
sha256sum --quiet -c "$base/inputs.sha256"
export PRIOR="$base/../direction" AXIS_TMP="$tmp/solver"
. ./env.sh
mkdir results
python review_check.py "$PRIOR" results
python analyze.py
python verify_graphs.py
python decompose.py
python report.py
python -W error -m unittest -q test_tensors test_screen
diff -qr "$base/results" results
echo "All $(find results -type f | wc -l) analysis outputs match byte for byte."
