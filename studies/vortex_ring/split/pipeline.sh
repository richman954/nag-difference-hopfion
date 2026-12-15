#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=0 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-7}"
mkdir -p data logs
for b in "$@"; do
 for a in U W S A; do
    c="$b$a"
    if [ -s "data/$c.npz" ]; then continue; fi
    if [ ! -s "data/$c.json" ]; then
        if ! python -B drive.py "$c" >"logs/$c.log" 2>&1; then tail -15 "logs/$c.log";exit 1;fi
    fi
    python -B extract.py "$c" >>"logs/$c.log" 2>&1 || { tail -18 "logs/$c.log";exit 1; }
    echo "$(date -u +%T) $c measured"
 done
done
