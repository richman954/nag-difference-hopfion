set -eu
for c in "$@";do
 if test -s "raw/${c}_info.json";then continue;fi
 python -B trials.py "$c" >"logs/${c}_pre.log" 2>&1 || { tail -12 "logs/${c}_pre.log";exit 1; }
 echo "$c prefix done"
done
