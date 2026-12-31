import sys,json,os,tempfile;P=[os.path.abspath(p) for p in sys.argv[1:]]
import numpy as np,slide as SL,play;L=SL.L;f=np.arange(30.,6400.,2.)
def rd(p,f):
    q=open(p).read().split('\n');c,d=map(float,q[0].split());s=2j*np.pi*f;z=c+0*s;h=d+0*s
    for a in q[1:]:
        if a.strip():
            v=list(map(float,a.split()));pp,r,g=complex(*v[:2]),complex(*v[2:4]),complex(*v[4:6]);z=z+r/(s-pp)+np.conj(r)/(s-np.conj(pp));h=h+g/(s-pp)+np.conj(g)/(s-np.conj(pp))
    return z,h,c
for p in P:
    m=json.load(open(p))['mp'];mp=dict(bore=[tuple(q) for q in m['bore']],br=[tuple(q) for q in m['br']]);h_,_=SL.fit(mp['bore'],mp['br'])
    with tempfile.TemporaryDirectory() as d:
        r,l,R=L.full(mp,0,h_);Z,H=L.ff.zcurve(f,r,l,R);play.modes(f,Z,H,r,l,R,d+'/m');z,h,c=rd(d+'/m',f);z0,_,_=rd(d+'/m',np.array([0.,1.,10.,20]));zt=L.ff.zcurve(np.array([.5,1.,10.,20]),r,l,R)[0]
        t=np.exp(2j*np.pi*0);b=[(30,200),(200,1000),(1000,1500),(1500,2200),(2200,3200),(3200,5000)]
        print('%-10s modal Z at 0,1,10,20 Hz (M) %s true .5,1,10,20: %s const %.1f | err by band Z %s H(dB) %s'%(p.split('/')[-1][:-5],np.round(z0.real/1e6,2),np.round(zt.real/1e6,2),c/1e6,[round(float(np.sqrt(np.mean(abs(z/Z-1)[(f>=u)&(f<v)]**2))),3) for u,v in b],[round(float(20*np.log10(abs(h/H))[(f>=u)&(f<v)].mean()),2) for u,v in b]))
