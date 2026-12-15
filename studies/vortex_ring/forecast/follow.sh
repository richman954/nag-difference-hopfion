#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c extension.sha256
python extend.py build
codes=$(python extend.py list)
echo "Conditional continuations $codes"
for c in $codes; do
 if [ -f "raw/${c}_extra.npz" ];then continue;fi
 date -u
 python extend.py "$c" >logs/"${c}_extended" 2>&1 || { tail -10 logs/"${c}_extended";exit 1; }
 tail -2 logs/"${c}_extended"
done
python extend.py
