"""Buildable: smooth bowl cup (superellipse) + throat 3.66 + backbore that only widens to the exit. bw.py NAME VOL(mL to 14 mm) SLACK(dB onset against Bach 10) SEED K(0 free)"""
import sys,os,time,json,numpy as np
A=sys.argv[1:];sys.argv=['x','r','0','-10','1.4','.05','0'];os.environ['REF']=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/bach15.json'
import ih9 as I
from scipy.interpolate import PchipInterpolator as PC
b=np.array(json.load(open(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/predict/designs/B10.json'))['mp']['bore']);G=np.linspace(0,14,2801)
def bowl(k,vol,z):
    def g(h,z):u=np.clip((z-1.6)/h,0,1);return np.where(z<1.6,np.interp(z,*b.T),1.83+(8.39-1.83)*(1-u**k)**(1/k))
    lo,hi=3.,12.
    for _ in range(40):
        h=(lo+hi)/2;v=np.trapezoid(np.pi*g(h,G)**2,G)/1000;lo,hi=(h,hi) if v<vol else (lo,h)
    # entrance rounded by a 0.8 mm running mean
    q=np.mean([g(h,z+d) for d in np.linspace(-.4,.4,9)],0);return np.where(z<1.6,g(h,z),q),h
def deep(vol,z):           # ordinary depth: the reference cup, narrowed between 2 and 9 mm to the volume asked
    f=lambda a,z:np.interp(z,*b.T)*np.exp(-a*np.interp(z,[0,1.6,4,7.5,9.5],[0,0,1,1,0]))
    lo,hi=-.3,.5
    for _ in range(40):
        a=(lo+hi)/2;v=np.trapezoid(np.pi*np.minimum.accumulate(f(a,G))**2,G)/1000;lo,hi=(a,hi) if v>vol else (lo,a)
    return np.minimum.accumulate(f(a,z)),0
def shape(x,vol):          # x: k, throat end, 5 widening steps (exit limited), length
    k,ze,*w,Lz=x;w=np.abs(w);r=1.83+np.cumsum(w);zk=np.r_[ze,ze+(Lz-ze)*np.array([.15,.35,.55,.78,1.])];z=np.unique(np.r_[np.arange(0,14,.25),np.arange(14,Lz,1.),Lz]);c,h=deep(vol,z) if os.environ.get('DEEP') else bowl(k,vol,z);bb=np.where(z<ze,1.83,PC(zk,np.r_[1.83,r])(np.maximum(z,ze)));return [(float(a),float(q)) for a,q in zip(z,np.where(z<12,c,bb))]
def wall(s):               # shank: 9.78 mm outside at the tip, taper 1:20 (0.05 in diameter per mm)
    z,r=np.array(s).T;L=z[-1];o=9.78+.05*(L-z);i=z>L-25;return float(((o-2*r)/2)[i].min())
if __name__=='__main__':
    nm,vol,sl,sd,K=A[0],float(A[1]),float(A[2]),int(A[3]),float(A[4]);lo=np.array([1.5,13,0,0,0,0,0,86.]);hi=np.array([2.6,27,.8,1.2,1.2,1.2,1.2,92.]);R=np.random.default_rng(sd)
    if K:lo[0]=hi[0]=K
    def mer(x):
        s=shape(x,vol);f=I.F((s,[]));o=f['S']-I.Rf['S'];p=f['z']-I.Rf['z'];return I.rms(f['e'])+20*max(-sl-o.min(),0)+20*max(-1.5-p.min(),0)+50*max(1.-wall(s),0)+.5*max(abs(f['d'][0])-10,0),(I.rms(f['e']),o.min(),p.min(),wall(s),f['d'][0])
    t0=time.time();P=[lo+(hi-lo)*R.random(8)*np.r_[1,1,.4,.5,.6,.6,.6,1] for _ in range(14)];C=[mer(x) for x in P];n=14
    while time.time()-t0<float(os.environ.get('SEC','55')):
        for i in range(14):
            a,q,c=R.choice(14,3,replace=False);bx=P[int(np.argmin([v[0] for v in C]))];y=np.where(R.random(8)<.8,P[i]+.6*(bx-P[i])+.6*(P[a]-P[q]),P[i]);y=np.clip(y,lo,hi);m=mer(y);n+=1
            if m[0]<C[i][0]:P[i],C[i]=y,m
    i=int(np.argmin([v[0] for v in C]));x=P[i];s=shape(x,vol);json.dump(dict(mp=dict(bore=s,br=[]),x=list(map(float,x)),vol=vol),open(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/predict/designs/%s.json'%nm,'w'));print(nm,'merit %.2f | rms30 %.2f onset min %.2f peak min %.2f wall %.2f slide %.1f'%(C[i][0],*C[i][1]),'n',n,np.round(x,2),flush=True)
