"""move the tuning slide (straight 94 mm leg, both legs folded into it) so that open partials 3,4,5 agree on average with bach15; returns the name of the adjusted horn"""
import os,sys,json,numpy as np
D=os.environ.get('LAB',os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,D);import lab as L
bore=lambda p:[tuple(q) for q in json.load(open(p))['mp']['bore']]
B0=bore(D+'/bach15.json');m,x,E0,W0=L.horn('refT2');i0,i1=[(a,b) for a,b in((73,90),)][0]
q3=[list(L.M.NS).index(q) for q in(3,4,5)]
def setd(d,n='slid'):
    e=[]
    for r,l,R in E0:
        l=l.copy();l[i0:i1]*=1+d*1e-3/l[i0:i1].sum();e.append((r,l,R))
    L.HORN[n]=(m,x,e,W0);return n
P0=L.lin(dict(bore=B0,br=[]),keys=[0])[0][0,q3].mean()
def fit(s,br=[]):
    f=lambda d:L.lin(dict(bore=s,br=br),setd(d),keys=[0])[0][0,q3].mean()-P0
    d=0.;y=f(0.)
    for _ in range(3):
        e=d+y/.63;z=f(e)        # about .63 cent per mm
        if abs(z)<.02:d=e;break
        k=(z-y)/(e-d) if e!=d else -.63;d,y=e,z;d=e
    f(d);return 'slid',d
