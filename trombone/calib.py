"""Equivalent mouthpiece + loss + pitch offset so that the bore reproduces the measured impedance of the same trombone (mouthpiece not described in the source)."""
import json,sys,numpy as np,horn as T;from scipy.optimize import minimize
ff=T.ff;f=T.FT;P,M=T.peaks(f,T.MT);k=f>50;print('measured peaks Hz/dB re 1e6',[(round(float(a),1),round(20*np.log10(b/1e6),1)) for a,b in zip(P,M)])
NU0=ff.NU/float(__import__('os').environ['FF_NU']);LO=np.array([7.,14,2.9,2,3.6,70,.5]);HI=np.array([14.,32,3.9,20,5.6,92,2.2])
def el(v):
    mp=T.mpv(v[:6]);return tuple(np.r_[a,b] for a,b in zip(T.tube(mp),T.horn(0)))
def cost(u,full=False):
    pen=30*np.sum(np.clip(-u,0,None)+np.clip(u-1,0,None));v=LO+np.clip(u,0,1)*(HI-LO);r,l,R=el(v)
    Z=np.array([ff_z(w,r,l,R,v[6]) for w in (2*np.pi*f[k])]) if 0 else ZC(f[k],r,l,R,v[6]);d=20*np.log10(abs(Z)/T.MT[k]);return (d,Z,v) if full else float(np.sqrt(np.mean(d**2)))+pen
def ZC(f,r,l,R,loss):                   # vectorised copy of ff.pu with a free wall-loss factor
    w=2*np.pi*f;a=r[-1];from scipy.special import j1,struve;ka=2*w/ff.C*a;Pp=ff.RHO*ff.C/(np.pi*a*a)*(1-2*j1(ka)/ka+2j*struve(1,ka)/ka);U=np.ones_like(Pp);q=np.sqrt(2*NU0*loss/w)
    for a,b in zip(r[::-1],l[::-1]):
        d=(1-1j)*q/a;rho=ff.RHO/(1-d);co=(1+(ff.GA-1)*d/ff.SPR)/(ff.RHO*ff.C**2);kk=w*np.sqrt(rho*co);zc=np.sqrt(rho/co)/(np.pi*a*a);c,s=np.cos(kk*b),np.sin(kk*b);Pp,U=c*Pp+1j*zc*s*U,1j*s/zc*Pp+c*U
    return Pp/U
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0);S=sorted([rng.uniform(.1,.9,7) for _ in range(40)],key=cost)[:2];b=min((minimize(cost,s,method='Nelder-Mead',options=dict(maxfev=700,adaptive=True)) for s in S),key=lambda q:q.fun)
d,Z,v=cost(b.x,True);p,m=T.peaks(f[k],abs(Z));print('rms dB %.2f'%b.fun,'V %.1f depth %.1f throat r %.2f len %.1f mid %.2f L %.1f loss(nu) x%.2f'%tuple(v));print('peak cents',[round(1200*np.log2(a/P[np.argmin(abs(P-a))])) for a in p[:9]],'dB',[round(20*np.log10(x/M[np.argmin(abs(P-a))]),1) for a,x in zip(p,m)][:9])
json.dump(dict(v=v.tolist(),rms=b.fun),open(T.D+'/data/cal_%s.json'%(sys.argv[1] if len(sys.argv)>1 else 0),'w'))
