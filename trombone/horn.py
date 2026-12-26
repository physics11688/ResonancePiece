"""Tenor trombone: digitised Courtois T149 bore (data/t149_raw.json), slide positions 1-7, mouthpieces as in ../lab/lab.py (bore in mm + damped chamber).
Computed, 1D plane waves with losses; bends, slide tube wall steps when extended, spit valve and mutes are ignored."""
import os,sys,json,numpy as np
D=os.path.dirname(os.path.abspath(__file__));sys.path[:0]=[D+'/../core']
os.environ.setdefault('FF_NU','1.9');os.environ.setdefault('NUMBA_CACHE_DIR',D+'/__pycache__/numba')   # wall loss calibrated in calib.py; own cache because numba freezes globals
import ff
_r=json.load(open(D+'/data/t149_raw.json'));X=np.array(_r['raw_x']);DIA=np.array(_r['dia']);X=X+np.arange(len(X))*1e-6
SL=1300.                                # slide tubing inserted inside the cylinder (14.25 mm); its place does not matter in a uniform tube
FT=22+(np.array(_r['mx'])-171.809)*800/(442.63-171.809)*(800-22)/800;MT=10**(7-(np.array(_r['my'])-465.179)/23.959)      # measured |Z|, Pa s/m3, 2 Hz steps
CAL=json.load(open(D+'/data/cal.json')) if os.path.exists(D+'/data/cal.json') else dict(ext=0.,loss=1.)
def horn(ext=0.,dz=6.):
    """elements after the mouthpiece; ext = extra tube length in mm (slide)"""
    L=X[-1];b=np.unique(np.r_[np.arange(0,2300,dz*2),np.linspace(2300,L,120)]);m=(b[1:]+b[:-1])/2;r=np.interp(m,X,DIA)/2e3;l=np.diff(b)*1e-3
    if ext:i=int(np.searchsorted(b,SL));n=max(1,int(round(ext/(2*dz))));r=np.insert(r,i,[.007125]*n);l=np.insert(l,i,[ext*1e-3/n]*n)
    return r,l,np.zeros(len(r))
def tube(mp,dz=1.):
    b=np.array(mp['bore'],float);L=b[-1,0];n=int(round(L/dz));e=np.linspace(0,L,n+1);r=np.interp((e[1:]+e[:-1])/2,*b.T)*1e-3;l=np.diff(e)*1e-3;R=np.zeros(n)
    for q in sorted(mp.get('br',[]),key=lambda q:-q[1]):i=int(round(q[1]/dz));r=np.insert(r,i,q[2]);l=np.insert(l,i,-1e-9);R=np.insert(R,i,q[3]*1e-6)
    return r,l,R
def full(mp,ext):return tuple(np.r_[a,b] for a,b in zip(tube(mp),horn(ext+CAL['ext'])))
def peaks(f,m):
    i=np.where((m[1:-1]>m[:-2])&(m[1:-1]>m[2:]))[0]+1;a,b,c=np.log(m[i-1]),np.log(m[i]),np.log(m[i+1]);s=.5*(a-c)/(a-2*b+c);return f[i]+s*(f[1]-f[0]),np.exp(b-.25*(a-c)*s)
def mpv(v):                             # cup volume mL, depth mm, throat r mm, throat length, backbore mid r, total length; 12.65 mm cup radius
    V,dc,rt,lt,rm,L=v;z=np.linspace(0,dc,14);lo,hi=.3,12.
    for _ in range(40):
        p=(lo+hi)/2;c=rt+(12.65-rt)*(1-(z/dc)**p);vol=np.trapezoid(np.pi*c**2,z)*1e-3;lo,hi=(p,hi) if vol<V else (lo,p)
    return dict(bore=[(float(a),float(b)) for a,b in zip(z,c)]+[(dc+lt,rt),((dc+lt+L)/2,rm),(L,6.4)],br=[],fit_vol=float(vol))
