"""Independent check of the modal player: same lip, air column through its reflection function (no poles, no fit). refl.py FILES -> air work at 85/90/95 dB at the pitch of least work and at fixed pitches, open partials 2,4,6, next to the modal result"""
import os,sys
for k in('OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[k]='1'
P=[os.path.abspath(p) for p in sys.argv[1:]];QQ=tuple(int(v) for v in os.environ.get('QR','2,4,6').split(','));sys.argv=['ev.py','B']
import ev,numpy as np,json;from numba import njit;from multiprocessing import Pool
LIP=dict(B=(3.808,.459,.000189,1.85,0.,0.,2.302),A=(3.808,.459,.000189,2.038,0.,0.,2.302),H=(3.,.65,.000189,1.85,0.,0.,2.302))[os.environ.get('LIPN','B')];DT=1/96000;N=16384;K=8192
@njit(cache=True,fastmath=True)
def play(r,zc,Pm,hz,n,rho,lip):
    q,m,gap,ar,_,_,zo=lip;w=2*np.pi*hz;k=w*w;rr=w/q;ka=k*ar*ar;ra=np.sqrt(ka)/q;y=gap;v=0.;ax=0.;av=0.;K=len(r);g=np.zeros(n+K);u=np.zeros(n);p=0.;pp=np.zeros(n);zi=zc*(1+r[0])/(1-r[0]);rv=r[::-1].copy();dt=1/96000
    for i in range(n):
        mo=Pm*min(i*dt/.03,1.);dp=mo-p;fa=.35*dp/m;vn=((1-dt*ra/2-dt*dt*ka/4)*av+dt*(fa-ka*ax))/(1+dt*ra/2+dt*dt*ka/4);ax+=dt*(av+vn)/2;av=vn
        f=dp/m-10*k*min(y,0.);vn=((1-dt*rr/2-dt*dt*k/4)*v+dt*(f-k*(y-gap)))/(1+dt*rr/2+dt*dt*k/4);y+=dt*(v+vn)/2;v=vn
        s=0.
        for j in range(K-1):s+=rv[j]*g[i+j+1]          # g stored with offset K: g[K+i]=p+zc u ; r[m] with g[K+i-m]
        fr=s/(1-r[0]);d=mo-.5*(p+fr);c=.007*max(y-zo*ax,0.)*np.sqrt(2/rho);b=.5*zi
        U=0. if c==0 or d==0 else np.sign(d)*c*2*abs(d)/(b*c+np.sqrt((b*c)**2+4*abs(d)));p=fr+zi*U;u[i]=U;pp[i]=p;g[K+i]=p+zc*U
    return u,pp
def f0(x):
    y=x-x.mean();F=np.fft.rfft(y,2*len(y));ac=np.fft.irfft(abs(F)**2)[:len(y)//2]/np.arange(len(y),len(y)-len(y)//2,-1);l=np.arange(64,1900);a=ac[l];b=a.max();j=[i for i in range(1,len(l)-1) if a[i]>=a[i-1] and a[i]>=a[i+1] and a[i]>=.9*b]
    if not j:return 0.,0.
    j=j[0];o=.5*(a[j-1]-a[j+1])/(a[j-1]-2*a[j]+a[j+1]);return 96000/(l[j]+o),a[j]/(y**2).mean()
def one(a):
    p,q=a;import slide as SL;L=SL.L;M=L.M;ff=L.ff;m=json.load(open(p))['mp'];mp=dict(bore=[tuple(t) for t in m['bore']],br=[tuple(t) for t in m['br']]);h_,_=SL.fit(mp['bore'],mp['br']);f=np.fft.rfftfreq(N,DT);f[0]=.5;j=f<6400
    Z=np.zeros(len(f),complex);H=np.zeros(len(f),complex);zc=ff.RHO*ff.C/(np.pi*(mp['bore'][0][1]*1e-3)**2);Z[j],H[j]=ff.zcurve(f[j],*L.full(mp,0,h_));t=np.clip((6300-f)/900,0,1);t=t*t*(3-2*t);R=np.where(j,(Z-zc)/(Z+zc),0)*t;r=np.fft.irfft(R);tail=r[K:].copy();r=r[:K];neg=tail[::-1][:40];r[1:41]+=neg
    Rb=np.fft.rfft(np.r_[r,np.zeros(N-K)]);Zb=zc*(1+Rb)/(1-Rb);bd=(f>100)&(f<4000);er=float(np.sqrt(np.mean(abs(Zb/Z-1)[bd]**2)))
    fr=M.BB*2**((M.ETC[q]-M.OFF)/1200);n=24000;H2=lambda x:abs(np.interp(x,f[j],H[j].real)+1j*np.interp(x,f[j],H[j].imag))*(x<5400);rows={v:[] for v in ev.LV};Ps=np.arange(400.,4401,400.)
    for hz in np.linspace(fr*.58,fr*1.0,26):
        pr=None
        for Pm in Ps:
            u,pp=play(r,zc,Pm,hz,n,ff.RHO,LIP);s=slice(n-9600,n);F0,cl=f0(pp[s]);c=1200*np.log2(max(F0,1)/fr);x=u[s];w=np.hanning(9600);X=np.fft.rfft((x-x.mean())*w);fx=np.fft.rfftfreq(9600,DT);mic=np.sqrt(2*np.sum(abs(X*H2(fx))**2)/9600/(w**2).sum());db=20*np.log10(max(mic,1e-9)/2e-5);rm=(pp[s]-pp[s].mean()).std();ok=cl>.9 and rm>.05*Pm and abs(c)<220;cur=(db,c,np.log(max(x.mean()*1e6,1e-9)*Pm))
            if ok and pr:
                for v in ev.LV:
                    if pr[0]<=v<=db and not any(z[0]==hz for z in rows[v]):tt=(v-pr[0])/(db-pr[0]+1e-9);rows[v].append((hz,pr[1]+tt*(c-pr[1]),pr[2]+tt*(cur[2]-pr[2])))
            pr=cur if ok else None
    return p,q,er,[np.array(rows[v]).reshape(-1,3) for v in ev.LV]
if __name__=='__main__':
    with Pool(4) as Q:R=Q.map(one,[(p,q) for p in P for q in QQ],chunksize=1)
    for p,q,er,rows in R:print('%-14s partial %d Z err %.3f'%(os.path.basename(p)[:-5],q,er),' | '.join('%d dB: '%v+' '.join('%s'%('%.3f'%ev.at(a,c) if len(a)>1 and ev.at(a,c) is not None else '-') for c in(-50,-40,-30,-20,-10,0)) for v,a in zip(ev.LV,rows)),flush=True)
