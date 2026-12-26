"""Resistance of partials 6 and 8 against bach15 from QS=6,8 runs (or full runs). quick.py NAME..."""
import sys,os,json,numpy as np
F=('0','2','1','12','23','13','123');TG=('','_A','_H')
def rd(n,t):
    for s in('','_q68'):
        p='pt_%s%s%s.json'%(n,s,t)
        if os.path.exists(p):return {(q['f'],q['n']):q for q in json.load(open(p))}
B={t:rd('bach15',t) for t in TG}
for n in sys.argv[1:]:
    A={t:rd(n,t) for t in TG};A={t:a for t,a in A.items() if a};r=np.array([[[a[(f,q)]['R']/B[t][(f,q)]['R'] for q in(6,8)] for f in F] for t,a in A.items()]);th=np.array([[[a[(f,q)]['thr']/B[t][(f,q)]['thr'] for q in(6,8)] for f in F] for t,a in A.items()])
    m=np.exp(np.log(r).mean(0));print('%-18s lips %d | 6th mean %.2f 8th mean %.2f | >1.03: %d of %d, max %.2f | threshold max %.2f | 6th'%(n,len(A),m[:,0].mean(),m[:,1].mean(),(r>1.03).sum(),r.size,r.max(),th.max()),m[:,0].round(2),'8th',m[:,1].round(2))
