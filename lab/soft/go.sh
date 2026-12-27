python3 op.py init i1 12 0
F="../ev/SC_366.json ../ev/B117_366.json ../ev/G7C_366.json ../ev/B24_366.json ../ev/SX_366.json ../ev/YA_366.json ../ev/B7_366.json ../ev/SC_420.json ../abc/sfC/sfC01.json ../abc/sfA/sfA01.json r0/nz1.json"
for t in B A H;do python3 sf.py $t $F i1/*.json;done
for k in 1 2 3;do for s in 0 1 2 3;do python3 op.py opt g$k 2 $s > g${k}_$s.log 2>&1 & done;wait;cat g${k}_?.log;for t in B A H;do python3 sf.py $t g$k/*.json;done;done
python3 op.py opt g9 0 0
