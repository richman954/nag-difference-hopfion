#!/bin/sh
set -eu
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
root=$(pwd -P)
run=$(mktemp -d)
trap 'rm -rf "$run"' EXIT
sha256sum -c SHA256SUMS > "$run/hash.log"
cp ./*.py dashboard.html "$run/"
python pack.py unpack measurements "$run/data"
cd "$run"
python motion_test.py
python assess.py
python audit.py
python motion_audit.py
python robustness.py
python residual.py
python horizon.py
python verify.py
python view.py split.html
for file in "$root"/tables/*.csv;do cmp "$file" "data/$(basename "$file")";done
echo 'All result CSVs match the shipped tables byte for byte.'
