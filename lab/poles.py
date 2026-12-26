"""Non-oscillating (purely decaying) and very broad modes of an as-built mouthpiece + horn (run through asbuilt.py)."""
import json,numpy as np,lab as L,sys
ff=L.ff;mp=json.load(open(L.CW+'/'+sys.argv[1]+'.json'))['mp'];r,l,R=L.full(mp,0);U=lambda w:ff.pu(complex(w),r,l,R)[1]
a=np.geomspace(100,60000,1500);u=np.array([U(1j*v) for v in a]);print('imag/real of U on the axis',np.nanmax(abs(u.imag)/abs(u)),'sign changes of Re U at decay rates (1/s)',a[1:][np.sign(u.real[1:])!=np.sign(u.real[:-1])][:12].round())
S=[]
for q in(.1,.3,.5,.7,1.,1.5,2.5,5.):
    for v in np.arange(50.,5200.,75.):
        w=2*np.pi*v*(1+q*1j)
        for _ in range(60):
            h=1e-6*w;d=(U(w+h)-U(w-h))/(2*h);s=U(w)/d
            if not np.isfinite(s):break
            s*=min(1,.15*abs(w)/abs(s));w=w-s
            if abs(s)<1e-9*abs(w):
                if w.real>1 and w.imag>0 and not any(abs(w-u)<1e-3*abs(u) for u in S):S.append(w)
                break
S=sorted(S,key=lambda w:w.real);print('modes below 5.2 kHz',sum(w.real<2*np.pi*5200 for w in S));print('broad ones',[(round(w.real/6.283),round(w.imag/w.real,2)) for w in S if w.imag>.06*w.real])
