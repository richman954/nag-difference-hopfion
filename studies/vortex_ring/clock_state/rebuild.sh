#!/bin/sh
set -eu
cd "$(dirname "$0")"
dest=${1:?Supply a new run directory}
mkdir "$dest"
mkdir "$dest/phase"
cp -R ./*.py ./*.md base.sha256 requirements.txt env.sh prior solver "$dest/phase/"
cd "$dest/phase"
mkdir raw results
unset RUN
. ./env.sh
sha256sum --quiet -c base.sha256
python base.py
python sense.py
python branch.py lock
python branch.py main
python match.py
python iterate.py
python refine.py
python select_pairs.py
python fieldcontrast.py
python branch.py extra
python crossover.py
python sensitivity.py
python recheck.py
python relabel.py
python -m unittest checks_study confirm.Controls
python score.py
python atlas.py results results/Clock_response.html
