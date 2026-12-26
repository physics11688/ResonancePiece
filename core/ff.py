"""Free-form bore + valve-architecture model (2026-12-26). All numbers are computed (1D plane waves + losses + bends).

Resonances are found directly as complex poles: input flow U(w)=0 for a Newton iteration in complex w, so each needs only
a few passes over the bore. The derivative of every pole and peak height with respect to EVERY element radius and length comes from one
forward and one backward pass, which makes a Gauss-Newton optimisation over a free bore possible.
Same physics as tm.response/bend.response (Zwikker-Kosten high-frequency losses, baffled-piston radiation, calibrated
bend inertance), evaluated at 27 C with the mouthpiece fitted to measured impedance (measured-ref-20261225)."""
import os
for k in('OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ.setdefault(k,'1')
import sys,json,numpy as np
from numba import njit
H0=os.path.dirname(os.path.abspath(__file__));REF=H0
sys.path.insert(0,H0)
import fit_mp as FM
MPV=np.array(json.load(open(REF+'/mp_blue_free.json'))['v'])
C=347.4;RHO=1.177*(343/347.4)**2;NU=1.57e-5*1.04*MPV[6]**2*float(os.environ.get('FF_NU','1'));GA=1.403;SPR=np.sqrt(.708);ZC=RHO*C/(np.pi*.0085**2)
CK=np.array([0.,.4,.6,.744]);CF=np.array([1.,1.,.95,.75])
@njit(cache=True)
def mass(r,R):
    if R<=0:return 1.
    k=min(r/R,.999);c=np.interp(k,np.array([0.,.4,.6,.744]),np.array([1.,1.,.95,.75]));return 1-c*(1-k*k/(2*(1-np.sqrt(1-k*k))))
@njit(cache=True)
def zrad(w,a):                       # baffled piston, series in 2ka valid for complex w (|2ka|<~10)
    z=2*w/C*a;j=z/2;t=z/2;h=0j;q=z*z
    for m in range(1,40):t=-t*(q/4)/(m*(m+1));j+=t
    t=2/np.pi*q/3;h=t
    for m in range(1,40):t=-t*q/((2*m+1)*(2*m+3));h+=t
    return RHO*C/(np.pi*a*a)*(1-2*j/z+1j*2*h/z)
@njit(cache=True)
def el0(w,r,l,R):
    d=(1-1j)*np.sqrt(2*NU/w)/r;rho=mass(r,R)*RHO/(1-d);co=(1+(GA-1)*d/SPR)/(RHO*C*C)
    k=w*np.sqrt(rho*co);zc=np.sqrt(rho/co)/(np.pi*r*r);c=np.cos(k*l);s=np.sin(k*l);return c,1j*zc*s,1j*s/zc
@njit(cache=True)
def el(w,r,l,R):
    if l<0:                          # side branch at a point (switch.py): shunt admittance. l=-chimney length of a hole of radius r
        t=-l                         # R=0 open to the air; R>0 closed volume R (m3); r>1: flow resistance r (Pa s/m3) in series with that volume
        if r>1:return 1+0j,0j,1/(r+(RHO*C*C/(1j*w*R) if R>0 else 0j))
        P,U=(1+0j,1j*w*R/(RHO*C*C)) if R>0 else (zrad(w,r),1+0j)
        c,a,b=el0(w,r,t+.6*r,0.);return 1+0j,0j,(b*P+c*U)/(c*P+a*U)
    return el0(w,r,l,R)
@njit(cache=True)
def pu(w,r,l,R):
    P=zrad(w,r[-1]);U=1+0j
    for i in range(len(r)-1,-1,-1):
        c,a,b=el(w,r[i],l[i],R[i]);P,U=c*P+a*U,b*P+c*U
    return P,U
@njit(cache=True)
def pole(w,r,l,R):
    for _ in range(12):
        U=pu(w,r,l,R)[1];h=1e-6*w;d=(pu(w+h,r,l,R)[1]-U)/h;st=-U/d
        if abs(st)>.03*abs(w):st*=.03*abs(w)/abs(st)
        w+=st
        if abs(st)<1e-8*abs(w):break
    return w
@njit(cache=True)
def sens(w,r,l,R):
    """P,U at the mouth and their derivatives wrt ln r_i and l_i (rim radius in the load included)."""
    n=len(r);vp=np.empty(n+1,np.complex128);vu=np.empty(n+1,np.complex128);vp[n]=zrad(w,r[-1]);vu[n]=1.
    M=np.empty((n,3),np.complex128)
    for i in range(n-1,-1,-1):
        c,a,b=el(w,r[i],l[i],R[i]);M[i,0]=c;M[i,1]=a;M[i,2]=b;vp[i]=c*vp[i+1]+a*vu[i+1];vu[i]=b*vp[i+1]+c*vu[i+1]
    dP=np.empty((2,n),np.complex128);dU=np.empty((2,n),np.complex128)
    a1=1+0j;a2=0j;b1=0j;b2=1+0j         # rows of the product of the elements before i
    for i in range(n):
        for q in range(2):
            h=1e-5 if q==0 else 1e-7
            c,a,b=el(w,r[i]*(1+h),l[i],R[i]) if q==0 else el(w,r[i],l[i]+h,R[i])
            dc,da,db=(c-M[i,0])/h,(a-M[i,1])/h,(b-M[i,2])/h
            x=dc*vp[i+1]+da*vu[i+1];y=db*vp[i+1]+dc*vu[i+1];dP[q,i]=a1*x+a2*y;dU[q,i]=b1*x+b2*y
        c,a,b=M[i];a1,a2=a1*c+a2*b,a1*a+a2*c;b1,b2=b1*c+b2*b,b1*a+b2*c
    dz=(zrad(w,r[-1]*(1+1e-6))-vp[n])/1e-6;dP[0,n-1]+=a1*dz;dU[0,n-1]+=b1*dz
    return vp[0],vu[0],dP,dU
@njit(cache=True)
def solveE(w0,r,l,R):
    """For each start value: complex pole w; Z dB at Re w; d(cents), d(dB) wrt ln r_i and l_i. Then the bore
    efficiency at Re w in dB (radiated / absorbed power, monopole radiation) and its derivative."""
    m=len(w0);n=len(r);W=np.empty(m,np.complex128);Z=np.empty(m);dc=np.empty((m,2,n));dz=np.empty((m,2,n));E=np.empty(m);de=np.empty((m,2,n))
    for q in range(m):
        w=pole(w0[q],r,l,R);W[q]=w;_,_,_,dU=sens(w,r,l,R);h=1e-6*w
        Uw=(pu(w+h,r,l,R)[1]-pu(w-h,r,l,R)[1])/(2*h);dw=-dU/Uw;dc[q]=dw.real/w.real*1200/np.log(2.)
        x=w.real+0j;P,U,dP,dU=sens(x,r,l,R);Z[q]=20*np.log10(abs(P/U)/ZC)
        hh=1e-5*x;P1,U1=pu(x+hh,r,l,R);g=(np.log(P1/U1)-np.log(P/U)).real/(1e-5*x.real)   # small: Re w is close to the maximum
        dz[q]=20/np.log(10.)*((dP/P-dU/U).real+g*dw.real)
        S=(P*np.conj(U)).real;S1=(P1*np.conj(U1)).real;E[q]=10*np.log10(x.real**2*RHO/(4*np.pi*C)/S)
        de[q]=10/np.log(10.)*(2*dw.real/x.real-((dP*np.conj(U)+P*np.conj(dU)).real+(S1-S)/(1e-5*x.real)*dw.real)/S)
    return W,Z,dc,dz,E,de
@njit(cache=True)
def solve(w0,r,l,R):return solveE(w0,r,l,R)[:4]
@njit(cache=True)
def zcurve(f,r,l,R):
    o=np.empty(len(f),np.complex128);g=np.empty(len(f),np.complex128)
    for i in range(len(f)):
        P,U=pu(2*np.pi*f[i]+0j,r,l,R);o[i]=P/U;g[i]=2j*np.pi*f[i]*RHO/(4*np.pi)/U
    return o,g
