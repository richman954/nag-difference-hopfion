set -eu
for c in "$@";do
 if [ ! -s raw/"$c"_info.json ];then
    python -B sustained.py "$c" >logs/"$c"_train.log 2>&1 || { tail -12 logs/"$c"_train.log;exit 1; }
 fi
 python -B detect.py "$c" >>logs/"$c"_train.log 2>&1 || { tail -12 logs/"$c"_train.log;exit 1; }
 tail -2 logs/"$c"_train.log
done
