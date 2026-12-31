L=/home/user/resonancepiece/lab
for s in 0 1 2 3;do python3 op.py init h1 6 $s & done;wait
for t in B A H;do python3 ev.py $t $L/bach15.json ../soft/r0/nz1.json r0/len80.json r0/len95.json ../soft/g3/g341.json ../ev/SC_366.json ../ev/B117_366.json ../soft/p07/p0720.json h1/*.json;done
for k in 1 2 3 4;do for s in 0 1 2 3;do python3 op.py opt k$k 2 $s > k${k}_$s.log 2>&1 & done;wait;cat k${k}_?.log;for t in B A H;do python3 ev.py $t k$k/*.json;done;done
python3 op.py opt k9 0 0
