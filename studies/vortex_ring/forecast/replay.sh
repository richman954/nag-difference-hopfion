#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
src=$(pwd -P)
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
sha256sum -c SHA256SUMS > "$d/checks"
sha256sum -c freeze.sha256
mkdir "$d/tables"
cp ./*.py layout.html "$d/"
ln -s "$src/raw" "$d/raw"
cd "$d"
python forecast.py
cmp tables/forecasts.csv "$src/tables/forecasts.csv"
cmp tables/risk.csv "$src/tables/risk.csv"
python topcheck.py --test
python confirm.py --test
python verify.py
python score.py
python confirm.py
python extend.py
python checks_extra.py
python terminal.py
python visibility.py
python export_results.py
python verify.py --checks
python explore.py Forecast_explorer.html
for csv in "$src"/tables/*.csv;do cmp "$csv" "tables/$(basename "$csv")"; done
sha256sum -c "$src"/EXPLORER.sha256
echo "Clean replay reproduced every primary table and the explorer byte for byte"
cd "$src"
sha256sum -c offset/freeze.sha256
mkdir -p "$d/offset/tables"
ln -s "$src/offset/raw" "$d/offset/raw"
cd "$d"
python offsets.py predict check
python compare_offsets.py
for csv in "$src"/offset/tables/*.csv;do cmp "$csv" "offset/tables/$(basename "$csv")"; done
echo "Fixed-angle challenge tables reproduced byte for byte"
