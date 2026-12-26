#!/bin/sh
# runlips.sh OUTDIR MP...: as-built playing tests with film $FILM (default B) and the three lip models, two at a time
export OPENBLAS_NUM_THREADS=1 FILM=${FILM:-B}; O=$1; shift
for m in "$@"; do echo "MP=$m TM_LIP=3.0,0.65,0.000189,1.85,0,0,2.302 PT_TAG=_H"; echo "MP=$m"; echo "MP=$m TM_LIP=3.808,0.459,0.000189,2.038,0,0,2.302 PT_TAG=_A"; done | xargs -P2 -I{} sh -c "env {} python3 asbuilt.py ptest.py $O"
