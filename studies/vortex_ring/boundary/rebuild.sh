#!/bin/sh
# Re-solve into a new directory. The archived measurements are never overwritten.
# Usage: sh rebuild.sh NEW_DIRECTORY [--prepare-only]
set -eu
if [ "$#" -lt 1 ] || [ "$#" -gt 2 ] || [ "${2:---prepare-only}" != --prepare-only ]; then
    echo "Usage: sh rebuild.sh NEW_DIRECTORY [--prepare-only]" >&2
    exit 2
fi
src=$(CDPATH='' cd "$(dirname "$0")" && pwd -P)
python - "$src" "$1" <<'PY'
from pathlib import Path
import shutil
import sys
src, dst = (Path(arg).resolve() for arg in sys.argv[1:])
if src in dst.parents or dst == src:
    sys.exit("Choose a new output directory outside the archived study.")
dst.mkdir(parents=True, exist_ok=False)
for name in ("reference", "solver"):
    shutil.copytree(src/name, dst/name, ignore=shutil.ignore_patterns("__pycache__"))
for pattern in ("*.py", "*.sha256", "*.md", "env.sh"):
    for file in src.glob(pattern):
        shutil.copyfile(file, dst/file.name)
for name in ("raw", "results", "work", "restart"):
    (dst/name).mkdir()

# Only the fresh copies retain extra checkpoints and perform the late vertex
# read inline. Referenced source digests and the numerical solver stay intact.
def insert_before(source, output, anchor, instruction):
    code = (dst/source).read_text()
    if code.count(anchor) != 1:
        sys.exit("Unexpected source layout in " + source)
    staged = code.replace(anchor, instruction + anchor)
    compile(staged, output, "exec")
    (dst/output).write_text(staged)

insert_before("simulate.py", "fresh_driver.py", "    a,u=field('at104.bin')", """
    if name.endswith('_X40'):
        folder = Path(os.environ['CHECKPOINTS']) / v['source']
        folder.mkdir(exist_ok=True)
        shutil.copyfile(d/'at104.bin', folder/'at104.bin')
""")
insert_before("extract.py", "fresh_reader.py", "    for k in range(1040,3001,2):", """
    from late import picked, last
    if picked(v):
        last(v, d, trace)
""")
PY
CDPATH='' cd -- "$1"
. ./env.sh
export FRESH=1 WORKBOX="$PWD/work" CHECKPOINTS="$PWD/restart"
unset PYTHONOPTIMIZE
for manifest in design.sha256 added.sha256 escape.sha256 refinement.sha256; do
    sha256sum --quiet -c "$manifest"
done
python - "${2:-}" <<'PY'
import sys
import fresh_driver as sim
import fresh_reader as reader
import matched, escape, p2, earlier, audit, signals, finalize, browse
jobs = sim.design()
if sys.argv[1] == "--prepare-only":
    print("Staged", len(jobs), "domain runs and checked imports. No simulations run.")
    sys.exit(0)
sim.compile_gp()
sim.write(sim.R/"design.csv", jobs)
for v in jobs:
    sim.make(v)
    reader.process(v)
PY
if [ "${2:-}" = --prepare-only ]; then exit 0; fi
python matched.py
python escape.py
python p2.py run
python earlier.py run
python earlier.py
python audit.py
python signals.py
python finalize.py
python browse.py results/Boundary_explorer.html
printf 'New numerical results in %s/results\n' "$PWD"
