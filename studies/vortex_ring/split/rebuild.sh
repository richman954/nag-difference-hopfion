#!/bin/sh
set -eu
unset PYTHONOPTIMIZE SPLIT_KEEP CROP
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=0 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-7}"
cd "$(dirname "$0")";run=$(mktemp -d)
echo "Fresh reconstruction under $run"
cp *.py pipeline.sh dashboard.html solver.cpp "$run/"
cd "$run";mkdir data
export SPLIT_TEMP="$run/fields"
python -B setup.py build
for b in B1063 B1059 B1163 B1159 B1263 B1259; do
 python -B setup.py "$b"
 sh pipeline.sh "$b"
done
python assess.py
python audit.py
python motion_audit.py
python robustness.py
python residual.py
python horizon.py
python verify.py
python view.py split.html
echo "See $run/data and $run/split.html"
