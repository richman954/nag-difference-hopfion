#!/bin/sh
set -eu
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
root=$(pwd -P)
run=$(mktemp -d)
trap 'rm -rf "$run"' EXIT
sha256sum -c SHA256SUMS > "$run/hash.log"
cp ./*.py shell.html "$run/"
python pack.py unpack measurements "$run/data"
cd "$run"
python analysis.py
python independent.py
python verify.py
python maps.py
python profile.py
python explore.py Dose_explorer.html
for file in "$root"/tables/*.csv; do cmp "$file" "data/$(basename "$file")";done
sha256sum -c "$root"/EXPLORER.sha256
echo 'All CSVs and the interactive comparison match byte for byte.'
