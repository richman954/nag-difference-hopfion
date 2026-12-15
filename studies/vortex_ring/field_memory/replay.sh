#!/bin/sh
# Replay all tabular results from compact saved observations.
set -eu
cd "$(dirname "$0")"
. ./env.sh
unset PYTHONOPTIMIZE
sha256sum -c protocol.sha256 > /dev/null
trial=$(mktemp -d)
export RUN="$trial"
python audit.py
python compare.py --dest "$trial"
python extra.py "$trial"
python diagnostics.py "$trial"
python tubes.py "$trial"
for file in scores/*.csv; do cmp "$file" "$trial/$(basename "$file")"; done
echo "PASS table reproduction. Rebuilt tables at $trial"
