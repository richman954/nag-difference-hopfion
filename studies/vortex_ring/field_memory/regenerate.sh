#!/bin/sh
# Rebuild in a temporary directory, preserving the saved records.
set -eu
cd "$(dirname "$0")"
. ./env.sh
unset PYTHONOPTIMIZE
where=$(mktemp -d)
echo "$where"
cp -r model *.py *.sh protocol.md "$where/"
cd "$where"
mkdir records scores
export RUN="$where/states"
python simulate.py early
python observe.py
python gate.py
sha256sum protocol.md simulate.py observe.py gate.py records/inputs.csv records/gate.csv model/* records/*_early.npz > protocol.sha256
python simulate.py late
python simulate.py early fine
python observe.py fine
python simulate.py late fine
python outcomes.py
OMP_NUM_THREADS=2 python check_numerics.py
python extra.py --derive
python audit.py
python compare.py
python extra.py scores
python diagnostics.py scores
python tubes.py scores
echo "Full rebuild in $where"
