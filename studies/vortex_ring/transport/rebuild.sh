#!/bin/sh
# Full synthetic PDE rerun from source in a new temporary folder.
set -eu
cd "$(dirname "$0")"
. ./env.sh
unset PYTHONOPTIMIZE
d=$(mktemp -d)
echo "Full solver rebuild in $d"
cp -r model *.py design.md additional.md "$d/"
mkdir "$d/raw" "$d/results"
cp raw/previous.csv "$d/raw/"
cd "$d"
export RUN="$d/volumes"
python run.py early
python observe.py
python measures.py
sha256sum run.py observe.py measures.py design.md model/* raw/*_motion.npz raw/*_power.csv raw/inputs.csv raw/present.csv raw/matching.csv > design.sha256
sha256sum extension.py analysis.py additional.md > extension.sha256
python run.py late
python outcomes.py
python quadrature.py
python challenge.py
python latecheck.py
python refine_delay.py
python timing.py
python timing.py fine
python timecourse.py
python refine_error.py
python run.py early fine
python observe.py fine
python run.py late fine
python outcomes.py fine
python extension.py early
python analysis.py
python compare.py freeze
sha256sum raw/external_inputs.csv raw/external_present.csv raw/external_forecasts.csv > frozen.sha256
python extension.py late
python audit.py
python compare.py results
python interpret.py results
python diagnostic.py results
echo "Results at $d/results"
