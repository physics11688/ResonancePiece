"""Evenness between notes, not only note by note against bach15: chromatic scale with the usual fingerings (29 notes, mean of three lips), resistance
per partial, high/middle ratio, semitone steps, level. balance.py (run in lab/; needs the pt_*.json of the pieces in N)"""
import json,os,numpy as np
F=('0','2','1','12','23','13','123');Q=(2,3,4,5,6,8);TG=('','_A','_H');SEMI=dict(zip(F,range(7)));E={2:0,3:7,4:12,5:16,6:19,8:24}
def rd(n,t):
    o={}
    for s in('','_q2345','_q68'):
        p='pt_%s%s%s.json'%(n,s,t)
        if os.path.exists(p):o.update({(q['f'],q['n']):q for q in json.load(open(p))})
    return o
# usual fingering chromatic scale, low F#(conc E) .. high C: (partial, fingering)
use=[(2,f) for f in F[::-1]]+[(3,f) for f in F[::-1]]+[(4,f) for f in('12','1','2','0')][0:]+[(5,f) for f in('12','1','2','0')]+[(6,f) for f in('1','2','0')]+[(8,f) for f in('12','1','2','0')]
seen={};[seen.setdefault(E[q]-SEMI[f],(f,q)) for q,f in use];S=[seen[k] for k in sorted(seen)]
print('scale',[(k,seen[k]) for k in sorted(seen)])
N={'ref':'bach15','ref4.2':'bach15_t21','N6':'N5pB_h150_s1t21','N7':'N7pB_h150_s3','N8-0':'N8p0_h150_shut','N8-1':'N8pB_h150_s1','N8-2':'N8pB_h150_s2','N8-3':'N8pB_h150_s3'}
A={k:[rd(n,t) for t in TG] for k,n in N.items()}
g=lambda k,x:np.array([[a[s][x] for s in S] for a in A[k]])
B={x:g('ref',x) for x in('R','db','centre','width')}
for k in N:
    R=g(k,'R');r=R/B['R'];d=g(k,'db');m=np.log(R).mean(0);mr=np.log(r).mean(0);dd=(d-B['db']).mean(0)
    print('%-7s abs R per partial (lip mean) %s | hi/lo ratio 6,8 vs 3,4 %.2f'%(k,[round(float(np.exp(np.mean([m[i] for i,s in enumerate(S) if s[1]==q]))),1) for q in Q],np.exp(np.mean([m[i] for i,s in enumerate(S) if s[1]>5])-np.mean([m[i] for i,s in enumerate(S) if s[1] in(3,4)]))),
     '| rel to ref min %.2f max %.2f'%(np.exp(mr.min()),np.exp(mr.max())),'| semitone jump of R: rms %.1f%% max %.0f%%'%(100*np.sqrt(np.mean(np.diff(m)**2)),100*(np.exp(abs(np.diff(m)).max())-1)),
     '| level re ref %.1f..%.1f sd %.2f; step rms %.2f dB'%(dd.min(),dd.max(),dd.std(),np.sqrt(np.mean(np.diff(d.mean(0))**2))))
    print('        rel R along scale',' '.join('%.2f'%v for v in np.exp(mr)))
    print('        rel dB           ',' '.join('%+.1f'%v for v in dd))
