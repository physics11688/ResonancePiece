"""target = equal temperament; tuning slide of each design set so that its best tunings of partials 3 and 4 (90 dB, open, 2, 12) are in tune on average"""
import json,numpy as np
from importlib import util
src=open('pa.py').read().split('tot={}')[0];exec(src)
for t in 'BAH':
    S=json.load(open('pm_%s.json'%t));D={}
    for n in S:
        off=[best(curve(S[n][i][j],90.))[1] for i in range(3) for j in(1,2)];sl=np.mean(off);D[n]={};bp={}
        for i in range(3):
            for j in range(6):
                for v in LV:
                    a=curve(S[n][i][j],v);D[n][i,j,v]=at(a,sl) if a is not None else np.nan
                    if v==90. and a is not None:bp[i,j]=best(a)[1]-sl
        D[n]['c8']=np.mean([bp.get((i,5),np.nan) for i in range(3)]);D[n]['c6']=np.mean([bp.get((i,4),np.nan) for i in range(3)])
    R=D['bach15'];K=[k for k in R if not isinstance(k,str)];print('lip',t,'reference reaches',sum(np.isfinite(R[k]) for k in K),'of',len(K))
    for n in('nz1','v12','Q1','g341','p0720','SC','N9s0','N9s2'):
        d={k:D[n][k]-R[k] for k in K if np.isfinite(D[n][k]) and np.isfinite(R[k])};q=[np.exp(np.mean([d[k] for k in d if k[1]==j])) if any(k[1]==j for k in d) else np.nan for j in range(6)];w=sorted(d,key=lambda k:-d[k])[:2]
        print('  %-6s mean %.3f by partial %s >1.05 %d/%d worst %s reached %d natural 8th %+.0f (ref %+.0f)'%(n,np.exp(np.mean(list(d.values()))),np.round(q,2),sum(x>.05 for x in d.values()),len(d),[(round(float(np.exp(d[k])),2),F[k[0]],QQ[k[1]],int(k[2])) for k in w],sum(np.isfinite(D[n][k]) for k in K),D[n]['c8'],R['c8']))
