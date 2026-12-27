"""All criteria side by side against bach15, mean of three lips. scorecard.py NAME... (needs air_, sl_ and pt_ files with the tags '', _A, _H)
air, p: air and mouth pressure at equal loudness (geometric mean of 42 notes); tilt: air power of partials 6, 8 over partials 3, 4, re bach15 (1 = same balance of
registers); att: attack mean / worst of the notes with usual fingerings; slot: worst partial mean of the slot width; 8th: open 8th minus 4th in cents re bach15"""
import json,sys,numpy as np,lab as L
TG=('','_A','_H');F=('0','2','1','12','23','13','123');Q=(2,3,4,5,6,8);U=[('0',q) for q in Q]+[(f,q) for f in('2','1','12') for q in Q]+[(f,q) for f in('23','13','123') for q in(2,3)]
r=lambda p,n,t:{(z['f'],z['n']):z for z in json.load(open('%s/%s_%s%s.json'%(L.CW,p,n,t)))}
B={t:(r('air','bach15',t),r('sl','bach15',t)) for t in TG};lin=lambda n:L.lin(json.load(open('%s/%s.json'%(L.CW,n)))['mp'],keys=[0])[0][0];c0=lin('bach15')
g=lambda v:float(np.exp(np.nanmean(v)))
for n in sys.argv[1:]:
    A={t:(r('air',n,t),r('sl',n,t)) for t in TG};a=np.array([[[np.mean([np.log(A[t][0][(f,q)]['lev'][l][i]/B[t][0][(f,q)]['lev'][l][i]) for l in B[t][0][(f,q)]['lev'] if l in A[t][0][(f,q)]['lev']] or [np.nan]) for i in(0,1)] for f in F for q in Q] for t in TG]).reshape(3,7,6,2)
    w=a.sum(3);at=np.array([[A[t][1][k]['att']/B[t][1][k]['att'] for k in U] for t in TG]);sw=np.array([[[A[t][1][(f,q)]['width']/B[t][1][(f,q)]['width'] for q in Q] for f in F] for t in TG]).mean((0,1));c=lin(n)
    print('%-16s air %.2f p %.2f | F4 air %.2f p %.2f | worst note air power %.2f | tilt %.2f | att %.2f / %.2f | slot %.2f | 8th %+3.0f'%(n,g(a[...,0]),g(a[...,1]),g(a[:,0,1,0]),g(a[:,0,1,1]),np.exp(np.nanmax(w.mean(0))),np.exp(np.nanmean(w[:,:,4:])-np.nanmean(w[:,:,1:3])),at.mean(),at.max(),sw.min(),(c[5]-c[2])-(c0[5]-c0[2])))
