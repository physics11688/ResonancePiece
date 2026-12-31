"""A again: up to 3 lossless resonators on Q1, described by place, neck radius .35-2.5 mm (3 mm long), tuning 180-6000 Hz -> volume <=3 mL. Seeded near 'no effect' (high tuning) and at random."""
import sys,time;from gen import *;from scipy.optimize import differential_evolution as DE
b=json.load(open(D+'/Q1.json'))['mp']['bore'];C0,Z0,S0=lin(dict(bore=b,br=[]));g=sys.argv[1];q,kind,sg=dict(e8=(5,0,1),e6=(4,0,1),e4=(2,0,1),p8=(5,1,1))[g];t0=time.time();N=3;nb=[0,0]
def br_(x):
    o=[]
    for i in range(N):
        p,n,fr=x[3*i],np.exp(x[3*i+1]),np.exp(x[3*i+2]);V=np.pi*(n*1e-3)**2/((2*np.pi*fr/L.ff.C)**2*(3+1.2*n)*1e-3)*1e6;o.append(['helm',float(p),float(n),3.,1,float(V)])
    return o
def f(x,full=False):
    nb[0]+=1;br=br_(x);ex=sum(max(h[5]-3,0) for h in br)
    if ex>0:return 100+ex
    try:C,Z,S=lin(dict(bore=b,br=br))
    except Exception:nb[1]+=1;return 90.
    if not np.isfinite(Z).all() or abs(C-C0).max()>400:nb[1]+=1;return 90.
    c=C-C0;oth=[i for i in range(6) if not(kind and i==q)];c=c-c[:,oth].mean(1)[:,None];z=Z-Z0;v=np.maximum(abs(c)-5,0)/5;w=np.maximum(abs(z)-.5,0)/.5
    if kind:v[:,q]=0;a=sg*c[:,q].mean()/10
    else:w[:,q]=0;a=z[:,q].mean()
    if full:return z.mean(0).round(1),c.mean(0).round(0),br
    return min(-a+2*(v.sum()+w.sum()),80.)
rng=np.random.default_rng(0);B=[(11,62),(np.log(.35),np.log(2.5)),(np.log(180),np.log(6000))]*N;lo,hi=np.array(B).T;I=lo+(hi-lo)*rng.random((54,3*N));I[:36,2::3]=np.log(rng.uniform(2500,6000,(36,N)));I[:36,1::3]=np.log(rng.uniform(.35,.8,(36,N)))
r=DE(f,B,init=I,maxiter=1000,seed=1,polish=False,callback=lambda *a,**k:time.time()-t0>85)
z=f(r.x,True);print(g,'evals',nb[0],'failed',nb[1],'objective %.2f'%-r.fun,'dB',z[0],'cents',z[1],[(round(h[1]),round(h[2],2),round(L.fhelm(h)),round(h[5],2)) for h in z[2]])
