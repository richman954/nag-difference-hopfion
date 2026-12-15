#!/bin/sh
set -eu
cd "$(dirname "$0")"
src=$(pwd -P)
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=0
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
unset KEEP_FIELDS PYTHONOPTIMIZE
run=$(mktemp -d)
echo "Full regeneration in $run"
cp *.py solver.cpp layout.html protocol.md offset.md offset_run.sh batch.sh follow.sh extension.md extension.sha256 "$run/"
cd "$run";mkdir tables raw
export LATENT_WORK="$run/scratch"
python setup.py build
for b in R1 R2 R3 R4 R5 R6 R7 R8;do python setup.py "$b";done
python forecast.py
sha256sum protocol.md forecast.py setup.py topcheck.py solver.cpp tables/forecasts.csv tables/risk.csv raw/*_early.npz > freeze.sha256
sh batch.sh
sh follow.sh
python score.py
python confirm.py
python checks_extra.py
python terminal.py
python visibility.py
python export_results.py
python verify.py --checks
python explore.py Forecast_explorer.html
mkdir -p offset; cp solver.cpp offset/; sh offset_run.sh; python compare_offsets.py
echo "Compare $run/tables against $src/tables"
