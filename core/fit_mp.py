"""Fit an equivalent mouthpiece (+ slide position, wall-loss factor) on the digitised 6335 bore to the measured input
impedance of two real Bb trumpets (z_measured.json; 27 C). usage: fit_mp.py CASE   CASE = blue|red + free|ideal loss.
The measured trumpets are not said to be a 6335 and the mouthpiece is not described: result = equivalent, not a drawing."""
import json,os,sys
H0=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,H0)
import numpy as np,tm,bend
from scipy.optimize import minimize
M=json.load(open(H0+'/z_measured.json'));fm=np.array(M['f']);db=np.array(M['db'])
S=np.array(json.load(open(H0+'/y6335.json'))['sections']);X,R=S[:,0],S[:,1]*1e-3
tm.C=347.4;tm.RHO=1.177*(343/347.4)**2;NU0=1.57e-5*1.04
F=np.arange(64.,1500.,6.);ZC=tm.RHO*tm.C/(np.pi*.0085**2)
def tgt(c):return np.interp(F,fm,db[:2].mean(0) if c=='blue' else db[2:].mean(0))
W=np.where(F<1000,1.,.5)
def mpr(v):                              # cup depth, cup fullness, throat r, throat length, backbore mid r
    dc,fu,rt,lt,rm=v[:5];z=np.linspace(0,dc,8);cup=rt+(.0085-rt)*np.clip(1-(z/dc)**fu,0,None)
    return np.r_[z,dc+lt,dc+lt+(.085-dc-lt)*.5,.085],np.r_[cup,rt,rm,.00464]
def rad(v):
    a,b=mpr(v);sl=v[5]
    return lambda x,p,L=None:np.where(x<.085,np.interp(x,a,b),np.interp(np.where(x>.4,x+sl,x),X,R))
def model(v,f=F):
    L=X[-1]-v[5];r0=tm.radius;tm.radius=rad(v);tm.NU=NU0*v[6]**2
    try:return 20*np.log10(abs(bend.response(None,L,f,bends=bend.layout(L)[0],cb=None)[0])/ZC)
    finally:tm.radius=r0;tm.NU=NU0
LO=np.array([.006,.5,.0014,.001,.0019,-.04,.6]);HI=np.array([.018,8.,.0023,.015,.0042,.05,1.4])
def cost(u,T,ideal):
    pen=np.sum(np.clip(-u,0,None)+np.clip(u-1,0,None))*30;v=LO+np.clip(u,0,1)*(HI-LO)
    if ideal:v[6]=1.
    d=model(v)-T;return np.sqrt(np.sum(W*d*d)/W.sum())+pen
if __name__=='__main__':
    c,l=sys.argv[1:3];T=tgt(c);best=None;rng=np.random.default_rng(1)
    U=[np.r_[.4,.4,.5,.3,.5,.4,.5]]+[rng.uniform(.1,.9,7) for _ in range(24)]
    U=sorted(U,key=lambda u:cost(u,T,l=='ideal'))[:3]
    for u in U:
        r=minimize(cost,u,args=(T,l=='ideal'),method='Nelder-Mead',options=dict(maxfev=450,adaptive=True))
        if best is None or r.fun<best.fun:best=r
    v=LO+np.clip(best.x,0,1)*(HI-LO)
    if l=='ideal':v[6]=1.
    a,b=mpr(v);k=a<=v[0];vol=np.trapezoid(np.pi*b[k]**2,a[k])*1e6
    f=np.arange(60.,1500.,1.);pk,m=tm.peaks(f,10**(model(v,f)/20))
    print(c,l,'rms %.2f dB | cup depth %.1f mm full %.2f vol %.2f ml throat %.2f mm r x %.1f mm backbore mid %.2f mm slide %+.1f mm loss x%.2f'%(best.fun,v[0]*1e3,v[1],vol,v[2]*1e3,v[3]*1e3,v[4]*1e3,-v[5]*1e3,v[6]))
    print('   peaks '+' '.join('%.0f/%.1f'%(p,20*np.log10(q)) for p,q in zip(pk[:10],m)))
    json.dump(dict(v=v.tolist(),rms=best.fun),open(H0+'/mp_%s_%s.json'%(c,l),'w'))
