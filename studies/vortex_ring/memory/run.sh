#!/bin/sh
set -eu
cd "$(dirname "$0")"
: "${PILOT:?Set PILOT to a fresh absolute temporary directory}"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=0
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
unset PYTHONOPTIMIZE
mkdir -p "$PILOT"
python model/prepare.py
python model/lock.py
sha256sum design.md model/*.py model/solver.cpp "$PILOT"/*.csv "$PILOT"/raw/*_early.npz > "$PILOT/lock.sha256"
sha256sum -c "$PILOT/lock.sha256"
python -u model/advance.py
python model/snapshot.py --build
python certificate.py "$PILOT"
python evaluate.py "$PILOT"
python paired.py "$PILOT"
