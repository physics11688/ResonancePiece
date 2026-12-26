"""Play designs with lip B through the modal player. play.py OUTDIR NAME...   (4 processes)
Per note (fingering, partial): natural slot centre (mid of lowest and highest pitch the slot plays, at 2-5 kPa), slot width, lowest
mouth pressure that sounds, attack time, then a held note at the centre -> spectral centroid, level and WAV. Computed."""
import sys,json,os,subprocess,wave,numpy as np,model as M,ff
from scipy.signal import resample_poly
tm=ff.FM.tm;tm.C,tm.RHO=ff.C,ff.RHO
load=M.load;W0,DW=60.,30.;WM=200.      # start grid of the pole search, Hz (trombone: finer)
def f0(x):
    y=x[len(x)//2:len(x)//2+7200];y=y-y.mean();ac=np.correlate(y,y,'full')[len(y)-1:];l=32+np.argmax(ac[32:600]);a,b,c=ac[l-1:l+2];return 48000/(l+.5*(a-c)/(a-2*b+c))
def modes0(f,Z,H,r,l,R,path,fm):
    e=_modes(f,Z,H,r,l,R,path,fm,True)
    if e['z']>.05:
        q=_modes(f,Z,H,r,l,R,path,fm,False)
        e=_modes(f,Z,H,r,l,R,path,fm,True) if q['minre']<0 or q['z']>e['z'] else q
    return e
def modes(f,Z,H,r,l,R,path,fm=5200.):
    """Passive modal model. Residues with a negative real part are cut to zero as before; if that spoils the impedance (tuned side branches have
    genuinely complex residues) they are kept, provided the sum stays passive."""
    e=_modes(f,Z,H,r,l,R,path,fm,True)
    if e['z']>.05:
        q=_modes(f,Z,H,r,l,R,path,fm,False)
        if q['minre']<0 or q['z']>e['z']:e=_modes(f,Z,H,r,l,R,path,fm,True)
        else:e=q
    if e['z']>.05 or e['z_lo']>.05:   # a damped chamber also has non-oscillating decays: allow them, still passive (positive weights)
        b=(e['z'],True,False)
        for cut in(True,False):
            q=_modes(f,Z,H,r,l,R,path,fm,cut,True)
            if q['minre']>=0 and q['z']<b[0]:b=(q['z'],cut,True)
        e=_modes(f,Z,H,r,l,R,path,fm,b[1],b[2]) if b[2] else modes0(f,Z,H,r,l,R,path,fm)
    return e
def _modes(f,Z,H,r,l,R,path,fm,cut,relax=False):
    """Passive modal model: true poles below fm with their exact residues; the remainder is a non-negative combination
    of broad high poles and a resistance (NNLS), so the played instrument can never supply energy."""
    from scipy.optimize import nnls
    g=[]
    for w0,q in [(v,.03) for v in np.arange(W0,fm+300,DW)]+[(v,q) for q in (.1,.2,.35,.5) for v in np.arange(400.,fm,150.)]:   # also broad modes
        w=ff.pole(2*np.pi*w0*(1+q*1j),r,l,R)
        if not(0<w.imag<.8*w.real and WM<w.real<2*np.pi*fm) or any(abs(w-v)<1e-3*abs(v) for v in g):continue
        if abs(ff.pole(w,r,l,R)-w)<1e-7*abs(w):g.append(w)
    g=np.array(sorted(g,key=lambda w:w.real));P=[];Rz=[];Rh=[]
    for w in g:
        h=1e-6*w;d=(ff.pu(w+h,r,l,R)[1]-ff.pu(w-h,r,l,R)[1])/(2*h);p=ff.pu(w,r,l,R)[0];P.append(1j*w);Rz.append(1j*p/d);Rh.append(1j*(1j*w*ff.RHO/(4*np.pi))/d)
    P,Rz,Rh=map(np.array,(P,Rz,Rh));Rz=np.where(Rz.real<0,0,Rz) if cut else Rz;s=2j*np.pi*f;k=f<fm
    B=lambda p,c:c/(s-p)+np.conj(c)/(s-np.conj(p))
    hp=np.array([-a*w+1j*w for w in 2*np.pi*np.array([fm*1.03,fm*1.15,fm*1.4,fm*2,fm*3,fm*5]) for a in (.08,.3)]+([-2*np.pi*a+0j for a in np.geomspace(60,6000,12)] if relax else []))   # relax: non-oscillating decays (damped chamber)
    zr=Z-sum(B(p,c) for p,c in zip(P,Rz));w1=1/abs(Z)[k];A=np.array([B(p,1.) for p in hp]+[np.ones_like(s)]).T[k]*w1[:,None]
    sc=np.linalg.norm(A,axis=0);c,_=nnls(np.vstack([A.real,A.imag])/sc,np.r_[(zr[k]*w1).real,(zr[k]*w1).imag]);c=c/sc
    hr=H-sum(B(p,q) for p,q in zip(P,Rh));w2f=np.where(f<fm,1/abs(H),3/abs(H).max());D=np.array([u for p in hp for u in (B(p,1.),B(p,1j))]+[np.ones_like(s)]).T*w2f[:,None]
    D[:,8:]=0;sd=np.linalg.norm(D,axis=0)+1e-300;tg=np.where(k,hr,-(H-hr))*w2f;lam=.02;d=np.linalg.lstsq(np.vstack([D.real/sd,D.imag/sd,lam*np.eye(D.shape[1])]),np.r_[tg.real,tg.imag,np.zeros(D.shape[1])],rcond=None)[0]/sd;d[8:]=0
    pp=np.r_[P,hp];rz=np.r_[Rz,c[:-1]];rh=np.r_[Rh,d[:-1:2]+1j*d[1:-1:2]]
    fz=sum(B(p,q) for p,q in zip(pp,rz))+c[-1];fh=sum(B(p,q) for p,q in zip(pp,rh))+d[-1];lo=f<1500
    open(path,'w').write('%r %r\n'%(float(c[-1]),float(d[-1]))+''.join('%r %r %r %r %r %r\n'%tuple(float(v) for v in (p.real,p.imag,a.real,a.imag,b.real,b.imag)) for p,a,b in zip(pp,rz,rh)))
    E=lambda a,b,m:float(np.sqrt(np.mean(abs(a/b-1)[m]**2)));return dict(n=len(g),z_lo=E(fz,Z,lo),z=E(fz,Z,k),h=E(fh,H,k),minre=float((fz.real/tm.ZC).min()))
def one(a):
    n,k,out=a;m,x=load(n);r,l,R=m.elements(x,k);f=np.arange(30.,6400.,2.);Z,H=ff.zcurve(f,r,l,R);b='%s/%s_%s'%(out,n,M.FING[k][0]);o=[]
    e=modes(f,Z,H,r,l,R,b+'.modes');pk=tm.peaks(f,Z)[0];pk=pk[pk>120]
    for q in (2,3,4,5,6,8):
        fr=pk[q-2];P=2000+500*(q-2);et=M.BB*2**((M.ETC[q]-100*M.FING[k][2])/1200);lo,hi=fr*.62,fr*1.12
        def grid(P,nh):
            d=tm.play_map(b+'.modes',b+'_m',P=P,HZ=(lo,hi,nh),dur=.25,dt=1/96000);c=1200*np.log2(np.maximum(d['f0_hz'],1)/fr)
            return d,(d['status']=='ok')&(d['clarity']>.9)&(d['mouthpiece_rms_pa']>.02*d['mouth_pa'])&(abs(c)<150),c
        d,g,c=grid((P,P,1),61)
        if g.sum()<3:o.append(dict(f=M.FING[k][0],n=q,miss=1));continue
        cc=.5*(c[g].min()+c[g].max());w=c[g].max()-c[g].min();d2,g2,_=grid((100,1500,15),9);thr=d2['mouth_pa'][g2].min() if g2.any() else np.nan
        lip=d['lip_hz'][np.argmin(np.where(g,abs(c-cc),1e9))]
        subprocess.run([tm.E,'modal',b+'.modes',b+'_n%d'%q,'play',str(P),str(lip),'.6',repr(1/96000)],env=dict(os.environ,TRUMPETFORGE_LIP_PROFILE=tm.LIP),check=True,capture_output=True)
        y=resample_poly(np.fromfile(b+'_n%d.raw'%q,'<f4').astype(float),1,2);os.remove(b+'_n%d.raw'%q);s=y[14400:26400];S=abs(np.fft.rfft(s*np.hanning(len(s))))**2;F=np.fft.rfftfreq(len(s),1/48000);j=(F>80)&(F<8000)
        o.append(dict(f=M.FING[k][0],n=q,centre=1200*np.log2(fr/et)+cc,res=1200*np.log2(fr/et),width=w,thr=thr,att=float(np.median(d['attack_s'][g]))*1e3,sc=float((S*F)[j].sum()/S[j].sum()),db=float(20*np.log10(np.sqrt(np.mean(s**2))/2e-5)),played=1200*np.log2(f0(y)/et)))
        np.save(b+'_%d.npy'%q,y.astype('f4'))
    return n,k,e,o
if __name__=='__main__':
    import glob
    out=sys.argv[1];os.makedirs(out,exist_ok=True)
    if sys.argv[2]=='one':n,k=sys.argv[3],int(sys.argv[4]);_,_,e,o=one((n,k,out));json.dump(dict(e=e,o=o),open('%s/%s_%d.json'%(out,n,k),'w'));sys.exit()
    T={}
    for n in sys.argv[2:]:
        for k in range(7):
            d=json.load(open('%s/%s_%d.json'%(out,n,k)));T.setdefault(n,[]).extend(d['o']);T.setdefault('_fit',{})[n+'/'+str(k)]=d['e']
        json.dump(T[n],open('play_%s.json'%n,'w'))
    for n in sys.argv[2:]:
        v=[z for z in T[n] if not z.get('miss')];mean=np.mean([z['centre'] for z in v]);G=lambda k:np.array([z[k] for z in v])
        dev=G('centre')-mean
        print('%-7s notes %d missing %d | slot-centre spread sd %.1f max %.0f c | width %.0f c | threshold mean %.0f max %.0f Pa | attack %.1f ms | centroid %.0f Hz | level %.1f dB sd %.1f | max fit err %.2f%%'%(n,len(v),len(T[n])-len(v),dev.std(),abs(dev).max(),G('width').mean(),np.nanmean(G('thr')),np.nanmax(G('thr')),G('att').mean(),G('sc').mean(),G('db').mean(),G('db').std(),100*max(e['z'] for a,e in T['_fit'].items() if a.split('/')[0]==n)))
        for q in (2,3,4,5,6,8):print('   n%d '%q+' '.join('%s:%+.0f(res%+.0f)'%(z['f'],z['centre']-mean,z['res']) for z in v if z['n']==q)+' | sc '+' '.join('%.0f'%z['sc'] for z in v if z['n']==q))
