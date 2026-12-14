#!/bin/sh
# Work only on a disposable copy. Compare replayed tables and figures by content.
set -eu
unset CDPATH PYTHONOPTIMIZE
cd "$(dirname "$0")"
src=$(pwd -P)
run=$(mktemp -d)
trap 'rm -rf "$run"' EXIT
export DIST_WORK="$run/fields" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
cp ./*.py "$run/"
cp -r raw conditional distance history "$run/"
cd "$run"
mkdir output
python history/check_history.py
python energy_test.py
python test_motion.py
python test_tracking.py
python topcheck.py --test
python forecast.py
python distance/checks.py
python distance/coincident.py
python currents.py
(
 cd conditional
 sha256sum -c fit.sha256
 python capture.py holdout ../raw
 python evaluate.py --predict
 sha256sum -c predictions.sha256
 python capture.py endpoints ../raw
 python checks.py
 python evaluate.py --score
 sha256sum -c predictions.sha256
)
python effect.py
python charts.py
for file in output/*.csv output/*.png distance/*.csv conditional/*.csv; do
 cmp "$file" "$src/$file" || { echo "Replay differs in $file";exit 1; }
done
echo 'All exported analysis tables and both new figures reproduced byte-for-byte.'
