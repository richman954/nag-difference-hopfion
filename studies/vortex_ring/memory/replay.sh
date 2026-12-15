#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
root=$(pwd -P)
PILOT=$(mktemp -d)
export PILOT
trap 'rm -rf "$PILOT"' EXIT
sha256sum -c SHA256SUMS > "$PILOT/sums"
sha256sum -c lock.sha256 > "$PILOT/locks"
sha256sum -c snapshot.sha256 >> "$PILOT/locks"
cp -r records/. "$PILOT/"
cd "$root"
python phase_check.py
python controls.py
python model/topcheck.py --test
python model/confirm.py --test
for f in locked curves calipers snapshot certificates results scores performance; do rm "$PILOT/$f.csv"; done
python model/lock.py
python model/snapshot.py
python certificate.py "$PILOT"
for f in locked curves calipers snapshot certificates;do cmp "records/$f.csv" "$PILOT/$f.csv";done
python evaluate.py "$PILOT"
python paired.py "$PILOT"
python history_check.py "$PILOT/legacy.csv"
for f in legacy pair_diagnostics posthoc; do cmp "records/$f.csv" "$PILOT/$f.csv"; done
for f in results scores performance;do cmp "records/$f.csv" "$PILOT/$f.csv";done
echo "Early, snapshot, certificate, location and outcome checks passed."
