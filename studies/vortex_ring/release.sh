set -eu
for c in "$@";do
 if [ -e raw/"$c"_release.npz ];then continue;fi
 i=0;while [ ! -s "raw/${c}_flow.npz" ];do i=$((i+1)); if [ "$i" -gt 200 ];then exit 1;fi;sleep 2;done
 python -B release.py "$c" >"logs/${c}_release.log" 2>&1 || { tail -14 "logs/${c}_release.log";exit 1; }
 tail -2 logs/"${c}_release.log"
done
