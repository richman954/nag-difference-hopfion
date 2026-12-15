#!/bin/sh
# Rebuild PDE trials in a new location. Run from the study folder.
set -eu
cd "$(dirname "$0")"
dest=$(mktemp -d)
echo "Solver run in $dest"
mkdir -p "$dest/control/raw" "$dest/control/results"
cp -R ../transport "$dest/transport"
cp *.py *.md *.sha256 env.sh "$dest/control"
cd "$dest/control"
. ./env.sh
export RUN="$dest/solver"
unset PYTHONOPTIMIZE
sha256sum --quiet -c screening.sha256
sha256sum --quiet -c models.sha256
python simulate.py
python intervene.py lock dev
python intervene.py branch dev
python intervene.py lock test
python intervene.py lock fine
python intervene.py branch test
python intervene.py branch fine
python restart.py
python angular.py
python verify.py
python summarize.py
python contacts.py
python explore.py
python bounds.py
python shrinkage.py
python visual.py
echo "Tables at $dest/control/results"
