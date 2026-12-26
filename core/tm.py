"""New trumpet design loop: bore (+ tuning length + valve loops) -> 1D Z and bell flow ->
vector fit -> trumpetforge-solver modal map (two-mode lip) -> playing metrics.
All numbers are computed (1D plane-wave model + calibrated lip), not measured."""
import os,sys,subprocess,tempfile
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.special import j1,struve
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
RUST=os.path.dirname(os.path.abspath(__file__))+'/../solver'
import modal_fit as MF
E=RUST+'/target/release/trumpetforge-solver'
# Default lip: the 2026-12-19 two-mode calibration with the z-mode ratio 2.038 -> 1.85 (owner chose this onset by ear,
# 2026-12-22, research/lip-onset-20261222). The old default was 3.808,0.459,0.000189,2.038,0,0,2.302. TM_LIP overrides.
LIP=os.environ.get('TM_LIP','3.808,0.459,0.000189,1.85,0,0,2.302')
RHO=1.177;C=343.;NU=1.57e-5;GAMMA=1.403;PR=.708
BB=116.5409  # B-flat2 pedal (A4=440)
MPK=[0,.003,.007,.011,.015,.022,.04,.06,.08,.095];MPR=[.0085,.0081,.0065,.0041,.00185,.00185,.0025,.0033,.0045]
def radius(x,p,L=1.4):
    """p = r0,lead,bore,bell,gamma,end (horn: geometry); L = acoustic length incl. tuning slide/valves.
    Extra length is added to the cylinder (plane-wave model: bends ignored)."""
    r0,ll,rb,lb,g,re=p[:6]
    mp=np.interp(x,MPK,MPR+[r0])
    lead=r0+(rb-r0)*np.clip((x-.095)/ll,0,1)
    xs=L-lb;k=(rb/re)**(1/g);x0=lb*k/(1-k)
    bell=re*(x0/(np.maximum(L-x,0)+x0))**g
    return np.where(x<.095,mp,np.where(x<xs,lead,np.maximum(bell,lead)))
def grid(L,dx=.002):
    e=np.unique(np.r_[np.linspace(0,.095,96),np.linspace(.095,L,int(np.ceil((L-.095)/dx))+1)])
    return (e[1:]+e[:-1])/2,np.diff(e)
def response(p,L,f):
    """Input impedance Z=p/U and far-field mic transfer H=p_mic/U (monopole at 1 m, no delay)."""
    x,l=grid(L);r=radius(x,p,L);w=2*np.pi*f;re=r[-1];ka=w/C*re
    zl=RHO*C/(np.pi*re**2)*(1-j1(2*ka)/ka+1j*struve(1,2*ka)/ka)
    P=zl.astype(complex);U=np.ones_like(P)
    delta=np.sqrt(2*NU/w)
    for a,ls in zip(r[::-1],l[::-1]):
        d=(1-1j)*delta/a;rho=RHO/(1-d);comp=(1+(GAMMA-1)*d/np.sqrt(PR))/(RHO*C*C)
        k=w*np.sqrt(rho*comp);zc=np.sqrt(rho/comp)/(np.pi*a*a);cs,sn=np.cos(k*ls),np.sin(k*ls)
        P,U=cs*P+1j*zc*sn*U,1j*sn/zc*P+cs*U
    return P/U,1j*w*RHO/(4*np.pi)/U
def fitmodes(f,Z,H,path,pairs=50,iters=15):
    s=2j*np.pi*f;wz,wh=1/abs(Z),1/abs(H);w0=2*np.pi*np.linspace(f[0],f[-1],pairs);poles=-w0/100+1j*w0
    for _ in range(iters):poles=MF.relocate(s,[Z,H],[wz,wh],poles)
    rz,dz=MF.residues(s,Z,wz,poles);rh,dh=MF.residues(s,H,wh,poles)
    ez=float(np.linalg.norm((MF.evaluate(s,poles,rz,dz)-Z)*wz)/np.sqrt(len(s)))
    L=['%r %r'%(float(dz),float(dh))]+['%r %r %r %r %r %r'%tuple(float(v) for v in (a.real,a.imag,b.real,b.imag,c.real,c.imag)) for a,b,c in zip(poles,rz,rh)]
    open(path,'w').write('\n'.join(L)+'\n');return ez,float(dz)
ZC=RHO*C/(np.pi*.0085**2)  # cup-entry characteristic impedance: high-frequency limit of Z
def robust_fit(f,Z,H,path,L=1.4):
    """Fit to >=5.6 kHz with the pole count scaled to tube length (~36 peaks/m below 6 kHz); keep the
    lowest weighted error, require < 1.2 %. Checked: fits with error < 1 % play the same slots within
    ~1 Hz whatever their direct term d (even d < 0); fits with error >= 1.8 % lose or move slots,
    and 3 kHz fits (earlier default) gave lip-locking artefacts."""
    n0=int(round(36*L));best=None
    for fm,n in ((6000,n0),(5600,n0-2),(6400,n0+6),(6000,n0+4),(5600,n0+4),(6000,n0-4)):
        k=f<fm;e,d=fitmodes(f[k],Z[k],H[k],path+'.tmp',pairs=n)
        if d<-2*ZC:continue   # 2026-12-21: a direct term of -10 ZC made the modal player's step impedance negative
        if best is None or e<best:best=e;os.replace(path+'.tmp',path)
        if best<.006:break
    if best is None:raise RuntimeError('no fit with a sane direct term')
    if best>.012:raise RuntimeError('no accurate fit')
    return best
def peaks(f,Z):
    m=abs(Z);i=np.where((m[1:-1]>m[:-2])&(m[1:-1]>m[2:]))[0]+1
    a,b,c=np.log(m[i-1]),np.log(m[i]),np.log(m[i+1]);sh=.5*(a-c)/(a-2*b+c)
    return f[i]+sh*(f[1]-f[0]),np.exp(b-.25*(a-c)*sh)
F=np.arange(30.,6400.,2.)
def play_map(modes,prefix,P=(300,6000,10),HZ=(100,1000,181),dur=.35,dt=None):
    a=[E,'modal',modes,prefix,'map',*map(str,P[:2]),str(P[2]),*map(str,HZ[:2]),str(HZ[2]),str(dur)]+([repr(dt)] if dt else [])
    subprocess.run(a,env=dict(os.environ,TRUMPETFORGE_LIP_PROFILE=LIP),check=True,capture_output=True)
    return np.genfromtxt(prefix+'.csv',delimiter=',',names=True,dtype=None,encoding=None)
def slots(d,pk,nmax=9):
    """Assign each sounding point to the nearest impedance peak (2..nmax). Slot pitch = centre of the
    lipping range (mid of min/max played pitch in the slot), averaged over mouth pressures 1.5-5 kPa."""
    snd=(d['status']=='ok')&(d['mouthpiece_rms_pa']>.02*d['mouth_pa'])&(d['clarity']>.9)
    f=np.maximum(d['f0_hz'],1.);pk=pk[pk>150][:nmax-1]
    c=1200*np.log2(f[:,None]/pk[None,:]);i=np.argmin(abs(c),1);cc=c[np.arange(len(f)),i]
    on=snd&(abs(cc)<200);out={};P=d['mouth_pa']
    for k in range(len(pk)):
        g=on&(i==k)
        if not g.any():continue
        cen=[];rng=[]
        for p in np.unique(P[g]):
            if 1500<=p<=5000:
                q=g&(P==p);lc=1200*np.log2(f[q])
                if q.sum()>=2:cen.append(.5*(lc.min()+lc.max()));rng.append(lc.max()-lc.min())
        h=g&(P>=1500)&(P<=5000)
        if len(cen)<2:continue
        out[k+2]=dict(peak=pk[k],f=float(2**(np.mean(cen)/1200)),n=int(g.sum()),thr=float(P[g].min()),
            att=float(np.median(d['attack_s'][h])),flow=float(np.median(d['mean_flow_m3_s'][h])),
            mic=float(20*np.log10(np.median(d['mic_rms_pa'][h])/2e-5)),width=float(np.mean(rng)))
    return out
ET={2:1200,3:1900,4:2400,5:2800,6:3100,7:3400,8:3600}   # equal-tempered targets above B-flat pedal (7th = A-flat5; was 3300 by mistake before stab2)
WT={2:1.,3:1.,4:1.,5:1.,6:1.,7:0.,8:.7}   # 7th weight was .3 (with the wrong 3300 target) before stab2
SCR=os.environ.get('TM_SCRATCH',__import__('tempfile').gettempdir())
def evaluate(p,L,tag='e',ZH=None,dt=1/96000,keep=False):
    """Play one bore. Returns metrics dict (cents vs equal temperament, thresholds, attacks, levels)."""
    Z,H=ZH if ZH is not None else response(p,L,F)
    pk,_=peaks(F,Z);base=os.path.join(SCR,'%s_%d'%(tag,os.getpid()))
    try:err=robust_fit(F,Z,H,base+'.modes',L=L)
    except RuntimeError:return dict(J=1e4,fail=True)
    try:d=play_map(base+'.modes',base,dt=dt)
    except subprocess.CalledProcessError:return dict(J=1e4,fail=True)
    s=slots(d,pk)
    for k in ET:
        if k in s:s[k]['c']=1200*np.log2(s[k]['f']/BB)-ET[k]
    have=[k for k in ET if k in s];miss=len(ET)-len(have)
    w=np.array([WT[k] for k in have]);c=np.array([s[k]['c'] for k in have])
    cm=float(np.sum(w*c)/w.sum()) if have else 0.
    rms=float(np.sqrt(np.sum(w*c**2)/w.sum())) if have else 999.
    rel=float(np.sqrt(np.sum(w*(c-cm)**2)/w.sum())) if have else 999.
    thr=float(np.mean([np.log2(s[k]['thr']/1000) for k in have])) if have else 9.
    att=float(np.mean([s[k]['att'] for k in have])*1e3) if have else 999.
    mic=[s[k]['mic'] for k in have];even=float(np.std(mic)) if have else 99.
    J=rms+15*thr+.3*att+2*even+80*miss
    if not keep:
        for e in ('.modes','.csv'):
            try:os.remove(base+e)
            except OSError:pass
    return dict(J=J,rms=rms,rel=rel,mean_c=cm,thr=thr,att=att,even=even,miss=miss,fit=err,slots=s)
def show(r):
    return 'J %.1f rms %.1f rel %.1f mean %+.0f thrlog2k %.2f att %.0fms even %.1fdB miss %d | '%(r['J'],r['rms'],r['rel'],r['mean_c'],r['thr'],r['att'],r['even'],r['miss'])+' '.join('%d:%+.0f/%.0f/w%.0f'%(k,v.get('c',np.nan),v['thr'],v['width']) for k,v in sorted(r['slots'].items()))
