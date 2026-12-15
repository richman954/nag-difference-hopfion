#!/bin/sh
# Build in a clean sibling directory and keep original observations immutable.
set -eu
if [ "$#" -lt 1 ] || [ "$#" -gt 2 ]; then echo 'Usage: sh rebuild.sh NEW_FOLDER [--stage-only]' >&2; exit 2; fi
if [ "$#" -eq 2 ] && [ "$2" != "--stage-only" ]; then exit 2; fi
src=$(CDPATH='' cd "$(dirname "$0")" && pwd -P)
python - "$src" "$1" <<'PY'
from pathlib import Path
import shutil,sys
a,b=[Path(s).resolve() for s in sys.argv[1:]]
if b==a or a in b.parents:raise ValueError('Use a new directory outside this tree')
b.mkdir(parents=True,exist_ok=False)
for folder in ('solver','reference'):shutil.copytree(a/folder,b/folder,ignore=shutil.ignore_patterns('__pycache__'))
for pat in ('*.py','*.md','*.js','env.sh','requirements.txt','initial.sha256','screen.sha256','resolution.sha256'):
    for p in a.glob(pat):shutil.copyfile(p,b/p.name)
for f in ['work','results','raw']:(b/f).mkdir()
PY
cd "$1"
export RUN="$PWD/work" FRESH=1
unset PYTHONOPTIMIZE
. ./env.sh
for f in initial.sha256 screen.sha256 resolution.sha256; do sha256sum --quiet -c "$f"; done
python - "${2:-}" <<'PY'
import arc, events, forecast, forward, prep, resolution, score, screen, spatial, summarize
import sys
print('Loaded all modules and',len(forecast.trainset()),'historical rows')
if sys.argv[1]=='--stage-only':sys.exit()
prep.compile_gp()
prep.write(prep.R/'backgrounds.csv',prep.design())
for r in prep.design():
    for m in 'cf':prep.shared(r,m)
# Share the same coordinate frame for the box and _trace from the start.
screen.tc.ORIGIN=prep.Z0.copy()
screen.main()
forecast.freeze()
forward.main()
PY
if [ "${2:-}" = "--stage-only" ]; then exit 0; fi
python resolution.py
python score.py
python summarize.py
python episodes.py
python sensitivity.py
python extrapolation.py
python occupation_bounds.py
python conservation.py --stage
python conservation.py
python spatial.py
python explore.py results/Direction_explorer.html
