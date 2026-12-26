import sys,json,os,ttest as t,numpy as np
T,ff,play=t.T,t.ff,t.play
for n in sys.argv[1:]:
    mp=json.load(open(T.D+'/'+n+'.json'))['mp']
    for p in(1,4,7):
        r,l,R=T.full(mp,t.EXT[p-1]);f=np.arange(20.,3600.,2.);Z,H=ff.zcurve(f,r,l,R)
        for fm in(2400.,3000.):e=play.modes(f,Z,H,r,l,R,__import__('tempfile').gettempdir()+'/fc_%s'%n,fm);print(n,p,fm,{k:round(v,3) for k,v in e.items()},flush=True)
