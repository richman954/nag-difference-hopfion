set -eu
for c in "$@";do
 if test -s "raw/${c}_trace.csv";then continue;fi
 n=0
 while [ ! -s "raw/${c}_info.json" ];do n=$((n+1));if [ "$n" -gt 120 ];then exit 1;fi;sleep 2;done
 python -B follow.py "$c" > "logs/${c}_post.log" 2>&1 || { tail -14 "logs/${c}_post.log";exit 1; }
 tail -1 "logs/${c}_post.log"
done
