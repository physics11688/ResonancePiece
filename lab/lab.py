"""Mouthpiece lab: real-shaped mouthpiece bores with side branches on an ordinary trumpet (digitised 6335 bore, refT2). Computed, 1D.
A mouthpiece = dict(bore=[(z,r) mm], br=[branch]); branch = ('helm',pos,neck_r,neck_len,n_holes,V_mL) or ('damp',pos,Rs,V_mL)."""
import os,sys,numpy as np
D=os.path.dirname(os.path.abspath(__file__));F=D+'/../core';sys.path[:0]=[F,F+'/../cad'];CW=os.getcwd();os.chdir(F)
import ff,model as M,geom
HORN={};RES=None
def horn(n='refT2'):
    if n not in HORN:
        m,x=M.load(n);m.start(x);k=len(m.mr);HORN[n]=(m,x,[tuple(np.asarray(a[k:],float) for a in m.elements(x,q)) for q in range(7)],[w.copy() for w in m.W])
    return HORN[n]
BASE=dict(bore=geom.BORE,br=[])
def tube(mp,dz=1.):
    b=np.array(mp['bore'],float);L=b[-1,0];n=int(round(L/dz));e=np.linspace(0,L,n+1);r=np.interp((e[1:]+e[:-1])/2,*b.T)*1e-3;l=np.diff(e)*1e-3;R=np.zeros(n)
    for q in sorted(mp['br'],key=lambda q:-q[1]):
        i=int(round(q[1]/dz))
        if q[0]=='damp':v=(q[2],-1e-9,q[3]*1e-6)
        else:                      # n equal necks into one volume = one neck into V/n, n times
            for _ in range(int(q[4])):r=np.insert(r,i,q[2]*1e-3);l=np.insert(l,i,-q[3]*1e-3);R=np.insert(R,i,q[5]*1e-6/q[4])
            continue
        r=np.insert(r,i,v[0]);l=np.insert(l,i,v[1]);R=np.insert(R,i,v[2])
    return r,l,R
def full(mp,k,n='refT2'):
    t=tube(mp);h=horn(n)[2][k];return tuple(np.r_[a,b] for a,b in zip(t,h))
def fhelm(q):return ff.C/(2*np.pi)*np.sqrt(q[4]*np.pi*(q[2]*1e-3)**2/((q[3]+1.2*q[2])*1e-3*q[5]*1e-6))
def lin(mp,n='refT2',keys=range(7),steps=6):
    """cents re the plain mouthpiece's target scale and peak dB (keys x partials); branches grown from nothing to follow each partial"""
    m,x,_,W0=horn(n);C=[];Q=[];S_=[]
    for k in keys:
        w=W0[k].copy();S=1 if not mp['br'] else steps
        for s in range(1,S+1):
            t=s/S;g=dict(mp,br=[(q[0],q[1],q[2],q[3],q[4],q[5]*1) if q[0]=='helm' else q for q in mp['br']])
            r,l,R=full(g,k,n)
            if t<1:                 # weaker coupling: shorter volume -> raise its stiffness
                j=l<0;R=np.where(j,R*t,R)
            w,Z,_,_=ff.solve(w,r,l,R)
        C.append([1200*np.log2(v.real/2/np.pi/M.BB)-(M.ETC[q]-100*M.FING[k][2])+M.OFF for v,q in zip(w,M.NS)]);Q.append(Z);S_.append(Z+20*np.log10(2*np.abs(np.imag(w))))   # residue (peak x width) in dB: sets the attack
    global RES;RES=np.array(S_);return np.array(C),np.array(Q)
