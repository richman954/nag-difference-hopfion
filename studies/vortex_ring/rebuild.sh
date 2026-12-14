#!/bin/sh
# Regenerate the new GP trajectories in a fresh, isolated directory.
set -eu
if [ "$#" -ne 1 ] || [ ! -d "$1" ]; then
    echo "Usage: sh rebuild.sh /absolute/existing/scratch-directory" >&2
    exit 2
fi
unset CDPATH CROP CHECKPOINTS DIST_KEEP PYTHONOPTIMIZE
parent=$(cd "$1" && pwd -P)
cd "$(dirname "$0")"
command -v g++ >/dev/null
python -B -c 'import numpy as np, scipy; assert hasattr(np, "trapezoid")'
run=$(mktemp -d "$parent/vortex-distribution.XXXXXXXX")
echo "Working copy and results: $run"
mkdir "$run"/raw "$run"/logs "$run"/output "$run"/conditional "$run"/distance "$run"/fields
cp ./*.py solver.cpp panel.sh follow.sh probes.sh release.sh calibration.csv "$run/"
cp distance/*.py distance/history* "$run/distance/"
cp conditional/*.py conditional/archive*.csv conditional/matched.csv \
    conditional/coefficients.json "$run/conditional/"
cd "$run"
export DIST_WORK="$run/fields" OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=0

# Generate all pre-cutoff data. Only the calibration case has no late outcome.
python -B trials.py build
python -B sustained.py build
python -B release.py build
set -- G63 G59 G68 G61 G49 G40 G33 G28
sh panel.sh "$@" B66
python -B forecast.py
python -B distance/coincident.py
(
    cd conditional
    python -B capture.py holdout ../raw
    python -B evaluate.py --predict
    cp predictions.csv predictions_before_outcomes.csv
)

# Run each unforced reference before its driven branches.
sh probes.sh B66U B66T G63U G63T G63A G59U G59T G59A
python -B currents.py
sh follow.sh "$@"
(
    cd conditional
    python -B capture.py endpoints ../raw
    python -B evaluate.py --score
    cmp predictions_before_outcomes.csv predictions.csv
)
sh release.sh G63U G59U G63T G63A G59T G59A
python -B effect.py
echo "Completed. See $run/output, $run/distance and $run/conditional."
