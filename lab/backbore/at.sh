# real attack time of the 6th and 8th, one lip: at.sh LIP names... (inside at/)
t=$1;shift; [ $t = H ] && export TM_LIP=3.0,0.65,0.000189,1.85,0,0,2.302 PT_TAG=_H
[ $t = A ] && export TM_LIP=3.808,0.459,0.000189,2.038,0,0,2.302 PT_TAG=_A
cd "$(dirname "$0")/at"; printf '%s\n' "$@" | QS=6,8 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 xargs -P 4 -I{} python3 "$PWD"/../../ptest.py $PWD/w {}
