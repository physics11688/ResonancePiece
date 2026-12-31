"""Where the wall losses sit along mouthpiece + trumpet, and how far the mouthpipe can move them. Linear, at the resonances, open."""
import sys;W='/tmp/claude-0/s/797265838617/scratchpad/';sys.path.insert(0,W+'tel');from sl import *
import slide as SL;L=SL.L;ff=L.ff;h,_=SL.fit(B);r,l,R=[np.array(v,float) for v in L.full(dict(bore=B,br=[]),0,h)];x=np.cumsum(l)*1e3;QQ=(2,3,4,5,6,8)
def el_loss(f,r,l,R):
    w=2*np.pi*f+0j;P=ff.zrad(w,r[-1]);U=1+0j;rad=.5*P.real;pw=[rad]
    for i in range(len(r)-1,-1,-1):
        c,a,b=ff.el(w,r[i],l[i],R[i]);P,U=c*P+a*U,b*P+c*U;pw.append(.5*(P*np.conj(U)).real)
    pw=np.array(pw);return np.diff(pw)[::-1]/pw[-1],rad/pw[-1],20*np.log10(abs(P/U))
f0=np.arange(80.,2400.,.5)
def peaks(r,l,R):
    Z=abs(ff.zcurve(f0,r,l,R)[0]);o=[]
    for q in QQ:
        e=L.M.BB*2**(L.M.ETC[q]/1200);j=np.where(abs(f0/e-1)<.055)[0];i=j[np.argmax(Z[j])];a,b,c=Z[i-1:i+2];o.append(f0[i]+.25*(a-c)/(a-2*b+c)*1)
    return np.array(o)
pk=peaks(r,l,R);reg=[(0,87.4,'mouthpiece'),(87.4,300,'mouthpipe'),(300,1000,'cylindrical part'),(1000,2000,'bell part')]
print('share of the power going into the mouthpiece, %, at the resonance and at its 2nd/3rd harmonic');print('partial   '+' '.join('%-18s'%n for _,_,n in reg)+'radiated')
for q,f in zip(QQ,pk):
    for m in(1,2,3):
        e,rad,z=el_loss(f*m,r,l,R);print(q,'x%d %6.0f Hz '%(m,f*m),' '.join('%-18.1f'%(100*e[(x>a)&(x<=b+1e-6)].sum()) for a,b,_ in reg),'%.1f'%(100*rad))
def scaled(s,a=87.4,b=300.,taper=0):
    q=r.copy();j=(x>a)&(x<=b);t=(x[j]-a)/(b-a);q[j]*=1+(s-1)*np.sin(np.pi*np.clip(t,0,1))**.5 if taper else s;return q
print('mouthpipe radius changed (bulge, ends kept): cents (mean removed), peak dB, efficiency %')
e0=np.array([el_loss(f,r,l,R)[1] for f in pk]);z0=np.array([el_loss(f,r,l,R)[2] for f in pk])
for s in(.9,.95,1.05,1.1,1.2,1.3):
    rr=scaled(s,taper=1);p=peaks(rr,l,R);c=1200*np.log2(p/pk);print('x%.2f'%s,'cents',np.round(c-c.mean(),1),'mean %+.0f'%c.mean(),'| peak dB',np.round([el_loss(f,rr,l,R)[2]-z for f,z in zip(p,z0)],1),'| radiated share change %',np.round([100*(el_loss(f,rr,l,R)[1]/e-1) for f,e in zip(p,e0)],1))
# ideal limit: no wall loss at all in the mouthpipe
print('mouthpipe without any wall loss: power needed for the same sound, %',np.round([-100*el_loss(f,r,l,R)[0][(x>87.4)&(x<=300)].sum() for f in pk],1))
