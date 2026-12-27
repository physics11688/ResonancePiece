"""least rms inharmonicity (open 2-6, 8) for a given loss of onset; ih2.py R6LIMIT FIXCUP SEED"""
import sys,os;R6,fx,seed=sys.argv[1:4];os.environ['FIXCUP']=fx;sys.argv=['x','init','zz%s'%os.getpid(),'0',seed]
from op import *
R6=-float(R6);n=np.array((2,3,4,5,6,8.));E=np.array([L.M.ETC[k] for k in(2,3,4,5,6,8)])-1200*np.log2(n);os.rmdir(W+o)
def f(x,full=False):
    s=shp(x);h,d=SL.fit(s);C,Z_=L.lin(dict(bore=s,br=[]),h,keys=KS);S=L.RES[:,Q]-I0[2];g=C[0,Q]+E;g=g-g.mean();rm=float(np.sqrt((g**2).mean()));P=lambda v:max(float(v),0.)
    v=rm+30*(P(R6-S[:,1:5].min())+P(R6-S[:,5].min()))+P(abs(vol(*np.array(s).T)-V0)-.012)*4000
    return (rm,g.round(0),(S.min(0)).round(1),s[-1][0],2*min(r for z,r in s),d) if full else v
x=xof(W+'../ev/SC_366.json')*rng.uniform(.2,.9);x[-1]=rng.uniform(-8,2);c=f(x);sg=.05;t0=time.time()
while time.time()-t0<100:
    e=clip(x+rnd(sg))
    try:q=f(e)
    except Exception:continue
    if q<c:x,c=e,q;sg=min(sg*1.3,.12)
    else:sg=max(sg*.95,.003)
r=f(x,True);print('onset limit %.1f cupfixed %s: rms %.1f each %s onset change %s len %.1f throat %.2f slide %.0f'%(R6,fx,*r),flush=True);os.makedirs(W+'ih',exist_ok=True);json.dump(dict(mp=dict(bore=shp(x),br=[]),x=x.tolist()),open(W+'ih/ih%s_%s_%s.json'%(abs(R6),fx,seed),'w'))
