#!/bin/sh
set -eu
if [ "$#" -ne 1 ]; then echo 'Pass a new, non-existing directory.' >&2; exit 2; fi
mkdir -- "$1"
dst=$(cd "$1" && pwd)
cd "$(dirname "$0")"
mkdir "$dst/persist" "$dst/persist/raw" "$dst/persist/results"
cp ./*.py ./*.md env.sh requirements.txt "$dst/persist/"
cp -R solver archive "$dst/persist/"
cd "$dst/persist"
export RUN="$dst/drun"
. ./env.sh
python screen.py
python forecast.py
python continue_gp.py
python shape.py
python -m unittest checks_persistence confirm.Controls
python finish.py
python check_shape.py
python revisit.py
python viewer.py results results/Persistence_explorer.html
echo "New simulations and analysis are in $dst/persist"
