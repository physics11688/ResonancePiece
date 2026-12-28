"""As bw.py with ordinary-depth cup, free throat diameter, 7 widening steps; the 8th must gain at least G8 dB of onset. Gauss-Newton steps with SLSQP. bx.py NAME VOL SLACK G8 START"""
import sys,os
A=sys.argv[1:];sys.argv=['x','n','1','0','1','0'];os.environ['DEEP']='1'
import bw as W,numpy as np,json,time;from scipy.optimize import minimize;I=W.I;PC=W.PC
U=np.array([.07,.17,.30,.45,.62,.80,1.])
def shape(x,vol):          # x: throat end, 7 steps of radius, length, throat radius
    ze,*w,L,rt=x;zk=np.r_[ze,ze+(L-ze)*U];z=np.unique(np.r_[np.arange(0,14,.25),np.arange(14,L,1.),L]);c,_=W.deep(vol,z);bb=np.where(z<ze,rt,PC(zk,rt+np.r_[0,np.cumsum(w)])(np.maximum(z,ze)));return [(float(a),float(q)) for a,q in zip(z,np.where(z<12,np.maximum(c,rt),bb))]
def wl(s):z,r=np.array(s).T;L=z[-1];i=z>L-25;return ((9.78+.05*(L-z)-2*r)/2)[i].min()
nm,vol,sl,g8,st=A[0],float(A[1]),float(A[2]),float(A[3]),A[4];q=json.load(open(I.W+'../predict/designs/%s.json'%st));b=np.array(q['mp']['bore']);ze=q['x'][1];L=b[-1,0]
lo=np.r_[13,np.zeros(7),86.,1.80];hi=np.r_[27,np.ones(7)*1.2,92.5,1.93];sc=np.r_[1.5,np.ones(7)*.12,1.5,.03]
x=np.clip(np.r_[ze,np.diff(np.r_[1.83,np.interp(ze+(L-ze)*U,*b.T)]),L,1.83],lo,hi);need=np.full((5,9),-sl);need[:,5]=g8;need=need.ravel()
def ev(x):
    s=shape(x,vol);f=I.F((s,[]));return dict(e=f['e'],S=f['S']-I.Rf['S']-need,z=f['z']-I.Rf['z']+1.5,t=f['t']-I.B_['t'],w=np.array([(wl(s)-1.02)*5]),d=np.array([12-abs(f['d'][0])])*.2)
TN=float(os.environ.get('TN','9'));mer=lambda f:I.rms(f['e'])+20*max(I.rms(f['t'])-TN,0)+20*sum(max(-f[k].min(),0) for k in 'Szwd')
f=ev(x);c=mer(f);tr=1.;t0=time.time()
while time.time()-t0<50 and tr>.03:
    J={k:[] for k in f}
    for i in range(10):
        h=.15 if x[i]+.15*sc[i]<=hi[i] else -.15;y=x.copy();y[i]+=h*sc[i];g=ev(y);[J[k].append((g[k]-f[k])/h) for k in f]
    J={k:np.array(v).T for k,v in J.items()}
    while tr>.03:
        r=minimize(lambda y:I.rms(f['e']+J['e']@y[:-1])+30*y[-1],np.r_[np.zeros(10),2.],constraints=[dict(type='ineq',fun=lambda y,k=k:f[k]+J[k]@y[:-1]-.01+y[-1]) for k in 'Szwd']+[dict(type='ineq',fun=lambda y:TN-.01-I.rms(f['t']+J['t']@y[:-1])+y[-1])],bounds=[(max(-tr,(l-a)/s),min(tr,(h-a)/s)) for a,l,h,s in zip(x,lo,hi,sc)]+[(0,None)],method='SLSQP',options=dict(maxiter=100))
        y=np.clip(x+sc*r.x[:-1],lo,hi);g=ev(y);m=mer(g)
        if m<c-.002:x,f,c=y,g,m;tr=min(tr*1.6,3);break
        tr*=.4
s=shape(x,vol);json.dump(dict(mp=dict(bore=s,br=[]),x=x.tolist(),vol=vol),open(I.W+'../predict/designs/%s.json'%nm,'w'));S=(f['S']+need).reshape(5,9)
print(nm,'tone %.2f'%I.rms(f['t']),'merit %.2f rms30 %.2f onset by partial %s wall %.2f throat %.2f len %.1f %ds'%(c,I.rms(f['e']),S.min(0).round(2),wl(s),2*x[-1],x[-2],time.time()-t0),x.round(2),flush=True)
