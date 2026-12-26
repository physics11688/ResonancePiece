"""All 42 notes x 3 lips against bach15, merging part runs (_q2345 + _q68). whole.py NAME...
Prints resistance per partial (mean over fingerings and lips), notes heavier than +5 % on the mean of the three lips, single worst, threshold/attack/width/level."""
import sys,os,json,numpy as np
F=('0','2','1','12','23','13','123');TG=('','_A','_H');Q=(2,3,4,5,6,8)
def rd(n,t):
    o={}
    for s in('','_q2345','_q68'):
        p='pt_%s%s%s.json'%(n,s,t)
        if os.path.exists(p):o.update({(q['f'],q['n']):q for q in json.load(open(p))})
    return o
B={t:rd('bach15',t) for t in TG};K=list(B[''][('0',2)]);LV=[k for k in K if k in('lev','level','L')]
for n in sys.argv[1:]:
    g=lambda k:np.array([[[A[(f,q)][k]/B[t][(f,q)][k] if (f,q) in A else np.nan for q in Q] for f in F] for t in TG for A in[rd(n,t)]],float)
    r=g('R');m=np.exp(np.nanmean(np.log(r),0));th,at,w=g('thr'),g('att'),g([k for k in K if k.startswith('wid')][0])
    print('%-16s missing %d | R per partial'%(n,np.isnan(r).sum()),np.exp(np.nanmean(np.log(r),(0,1))).round(2),'| F4',r[:,0,1].round(2),'| >+5%% on lip mean %d/42, single >+10%% %d/126, worst %.2f | thr max %.2f att max %.2f width min %.2f'%((m>1.05).sum(),(r>1.10).sum(),np.nanmax(r),np.nanmax(th),np.nanmax(at),np.nanmin(w)))
    print('    mean over lips, worst:',' '.join('%s/%d:%.2f'%(F[i],Q[j],m[i,j]) for i,j in sorted(zip(*np.where(m>1.03)),key=lambda x:-m[x])[:6]),'| singles:',' '.join('%s%s/%d:%.2f'%(('B','A','H')[a],F[i],Q[j],r[a,i,j]) for a,i,j in zip(*np.where(r>1.10))))
