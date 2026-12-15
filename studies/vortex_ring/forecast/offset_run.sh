#!/bin/sh
set -eu
cd "$(dirname "$0")"
python offsets.py prepare predict
sha256sum offset.md offsets.py forecast.py setup.py solver.cpp topcheck.py offset/raw/*_early.npz offset/tables/forecasts.csv offset/tables/risk.csv > offset/freeze.sha256
sha256sum -c offset/freeze.sha256
python offsets.py late follow check
