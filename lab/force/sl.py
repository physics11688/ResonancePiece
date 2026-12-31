"""Rim moved in by t mm (cup shallower) + sleeve of inner radius rs over l mm from the throat into the backbore: resonances against the plain Bach 10, slide unchanged."""
import sys,os,json,numpy as np;W='/tmp/claude-0/s/797265838617/scratchpad/';sys.path.insert(0,W+'len')
from multiprocessing import Pool
B=[tuple(v) for v in json.load(open(W+'pred/d/B10.json'))['mp']['bore']]
def bore(t,rs,l):
    x=np.array(B)[:,0];r=np.array(B)[:,1];g=np.unique(np.r_[x,10.69,10.69+l,10.69+l+.05]);q=np.interp(g,x,r)
    if l>0:q=np.where((g>=10.6)&(g<=10.69+l+1e-6),np.minimum(q,rs),q)
    b=[(float(a),float(c)) for a,c in zip(g,q)]
    if t>0:b=[(0.,float(np.interp(t,x,r)))]+[(a-t,c) for a,c in b if a-t>.05]
    if t<0:b=[(0.,8.5)]+[(a-t,c) for a,c in b]
    return b
def job(a):
    import slide as SL;L=SL.L;h,_=SL.fit(B);i=[list(L.M.NS).index(q) for q in(2,3,4,5,6,8)];c,q=L.lin(dict(bore=bore(*a),br=[]),h,keys=[0]);return a,c[0,i],q[0,i]
if __name__=='__main__':
    A=[(0,1.83,0)]+[(t,rs,l) for t in(1.,1.5,2.) for rs in(1.83,1.7,1.6,1.5) for l in(4.2,8,14,20,30)]
    with Pool(4) as Q:R=Q.map(job,A,chunksize=3)
    _,c0,q0=R[0]
    for a,c,q in R[1:]:
        d=c-c0;print('in %.1f r %.2f len %4.1f'%a,'cents',np.round(d,0).astype(int),'spread %.0f'%(d.max()-d.min()),'| peak dB',np.round(q-q0,1))
