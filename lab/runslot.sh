#!/bin/sh
# runslot.sh OUTDIR "ENV... CMD"...: each command with the three lip models, JOBS (default 3) at a time.
# e.g. runslot.sh /tmp/o "slot.py /tmp/o bach15" "MP=N6 FILM=B H=0.15 RS5=8e7 NTAG=_s3:asbuilt.py slot.py /tmp/o"   (ENV before ':')
export OPENBLAS_NUM_THREADS=1; shift
for m in "$@"; do case "$m" in *:*) v=${m%%:*}; c=${m#*:};; *) v=; c=$m;; esac
echo "$v TM_LIP=3.0,0.65,0.000189,1.85,0,0,2.302 PT_TAG=_H python3 $c"; echo "$v python3 $c"; echo "$v TM_LIP=3.808,0.459,0.000189,2.038,0,0,2.302 PT_TAG=_A python3 $c"; done | xargs -P${JOBS:-3} -I{} sh -c "env {}"
