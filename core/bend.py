"""1D bore with bends: in a bend of centreline radius R the acoustic mass per unit length is
m0 * k^2/(2(1-sqrt(1-k^2))), k = a/R (potential flow in a torus, low-frequency limit; Nederveen,
Keefe & Benade), compliance unchanged. Checked against 3D at 1 mm (cylbend.py): R/a 2.5 matches mode by
mode within ~0.3 cents; valve-like R/a 1.34 gives 0.75 x this (the scale factor CB tests that range).
LAYOUT is a hypothesis of a conventional Bb trumpet wrap (positions along the unrolled bore), not a
drawing: leadpipe -> main tuning-slide crook -> valve 3 -> 2 -> 1 -> bell bow. Computed only."""
import os;os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np,tm
R8=.008                      # piston port bend radius (two 90-deg bends per passage)
PASS=[(90,R8),(0,.005),(90,R8)]   # open passage through a piston: 90 deg, 5 mm straight, 90 deg
LAYOUT=dict(crook=(.44,.025),     # main tuning-slide crook: start s, R (180 deg)
            valves=(.62,.682,.744),# start of the passage of valve 3, 2, 1 on the open horn
            knuckle=.010,          # 180-deg knuckle between neighbouring valves (R)
            slide_R={0:.015,1:.010,2:.015},  # valve-slide crooks (180 deg) for valve 1,2,3
            bow=(.26,.035))        # bell bow: start at this distance from the rim, R (180 deg)
# 3D calibration (cylbend.py, 1 mm and 0.75 mm, modes 4+): k 0.40 -> 1.0, 0.60 -> 0.95, 0.74 -> 0.75 x theory
CAL_K=(0.,.4,.6,.744);CAL_F=(1.,1.,.95,.75)
def ratio(k):
    k=np.minimum(k,.999);return np.where(k>1e-6,k*k/(2*(1-np.sqrt(1-k*k))+1e-300),1.)
def arcs(seq,s):
    """seq of (deg,R) (deg 0 = straight of length R) starting at s -> list of (s0,len,R), end s."""
    out=[]
    for d,R in seq:
        if d==0:s+=R;continue
        l=np.radians(d)*R;out.append((s,l,R));s+=l
    return out,s
def layout(L,pressed=(),loops=(0,0,0),lay=LAYOUT,spans=None):
    """Bends of a fingering. L = open-horn acoustic length; pressed = valve indices (0=valve 1, 1=2, 2=3),
    loops = loop lengths (m). Returns (bends, total length)."""
    b=[];c0,cr=lay['crook'];b+=arcs([(180,cr)],c0)[0]
    shift=0.;order=(2,1,0)       # air meets valve 3 first
    for j,v in enumerate(order):
        s=lay['valves'][j]+shift
        if v in pressed:
            l=loops[v];sr=lay['slide_R'][v];half=(l+.0302-np.pi*sr-4*np.pi/2*R8)/2
            seq=[(90,R8),(90,R8),(0,max(half,0)),(180,sr),(0,max(half,0)),(90,R8),(90,R8)]
            a,_=arcs(seq,s);b+=a;shift+=l;ext=l
            if spans is not None:spans.append((s,l+.0302,v))
        else:
            b+=arcs(PASS,s)[0];ext=0.
        if j<2:b+=arcs([(180,lay['knuckle'])],s+.031+ext)[0]
    tot=L+shift;d,R=lay['bow'];b+=arcs([(180,R)],tot-d)[0]
    return b,tot
def response(p,L,f,bends=(),cb=1.,rseg=(),bumps=()):
    """tm.response with the mass per length reduced in bends (scale cb on the reduction; cb=None: the
    3D-calibrated scale per bend, interpolated in k = a/R from CAL_K/CAL_F)."""
    x,l=tm.grid(L);r=tm.radius(x,p,L);w=2*np.pi*f;re=r[-1];ka=w/tm.C*re
    for s0,ln,rr in rseg:r=np.where((x>=s0)&(x<s0+ln),rr,r)   # e.g. valve-slide tubing of another bore
    # bumps (2026-12-22): (centre m, relative radius change, gaussian width m, from_end); from_end measures the
    # centre from the bell rim, so a bell bump stays at the same place on the bell for every fingering
    for c,a,wd,fe in bumps:r=r*(1+a*np.exp(-((x-(L-c if fe else c))/wd)**2))
    m=np.ones_like(x);e=np.r_[0,np.cumsum(l)]
    for s0,ln,R in bends:
        ov=np.clip(np.minimum(e[1:],s0+ln)-np.maximum(e[:-1],s0),0,None)/l
        k=r/R;c=np.interp(k,CAL_K,CAL_F) if cb is None else cb
        m-=c*ov*(1-ratio(k))
    zl=tm.RHO*tm.C/(np.pi*re**2)*(1-tm.j1(2*ka)/ka+1j*tm.struve(1,2*ka)/ka)
    P=zl.astype(complex);U=np.ones_like(P);delta=np.sqrt(2*tm.NU/w)
    for a,ls,mm in zip(r[::-1],l[::-1],m[::-1]):
        d=(1-1j)*delta/a;rho=mm*tm.RHO/(1-d);comp=(1+(tm.GAMMA-1)*d/np.sqrt(tm.PR))/(tm.RHO*tm.C*tm.C)
        k=w*np.sqrt(rho*comp);zc=np.sqrt(rho/comp)/(np.pi*a*a);cs,sn=np.cos(k*ls),np.sin(k*ls)
        P,U=cs*P+1j*zc*sn*U,1j*sn/zc*P+cs*U
    return P/U,1j*w*tm.RHO/(4*np.pi)/U
