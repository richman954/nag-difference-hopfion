#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./env.sh
test -f "$RUN/screened"
test ! -f prospective.sha256
python -u forecast.py
python -u forward.py
python score.py
