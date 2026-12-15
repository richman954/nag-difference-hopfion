#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c freeze.sha256
mkdir -p logs
for b in R1 R6 R3 R8 R2 R5 R4 R7;do
 for a in U P;do
    c=$b$a
    if [ -e "raw/${c}_done" ];then continue;fi
    date -u
    echo "Run $c"
    python -B drive.py "$c" >"logs/$c" 2>&1 || { tail -12 "logs/$c";exit 1; }
    python -B extract.py "$c" >>"logs/$c" 2>&1 || { tail -12 "logs/$c";exit 1; }
    tail -2 "logs/$c"
 done
done
