#!/bin/sh
set -eu
unset PYTHONOPTIMIZE SPLIT_KEEP CROP
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=0 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-7}"
cd "$(dirname "$0")";run=$(mktemp -d)
echo "Fresh reconstruction under $run"
cp *.py shell.html solver.cpp "$run/"
cd "$run";mkdir data
export SPLIT_TEMP="$run/fields"
python -B setup.py build
for b in B1063 B1059 B1163 B1159 B1263 B1259; do
 python -B setup.py "$b"
 for k in U D S H W;do
  python drive.py "$b$k"
  python extract.py "$b$k"
 done
done
python analysis.py
python independent.py
python verify.py
python maps.py
python profile.py
python explore.py Dose_explorer.html
echo "See $run/data and $run/Dose_explorer.html"
