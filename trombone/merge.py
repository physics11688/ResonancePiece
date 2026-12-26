"""Replace partial-2 notes of full runs by the QS=2 rerun (the solver used to refuse lip tunings below 50 Hz, which cut off low E to A). merge.py NAME..."""
import json,sys,os
for n in sys.argv[1:]:
    for l in('T','TA','TH'):
        a='tt_%s_%s.json'%(n,l);b=a.replace('.json','_q2.json')
        if os.path.exists(b):
            A={(d['p'],d['n']):d for d in json.load(open(a))};A.update({(d['p'],d['n']):d for d in json.load(open(b))});json.dump(list(A.values()),open(a,'w'));os.remove(b);print('merged',a)
