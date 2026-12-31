"""Loud playing: quasi-steady loss (0.5 rho xi v|v|, xi 1.5) in the chamber necks, by equivalent linearisation. Neck speed from the played spectrum (reflection player), then resonances and air work with the added resistance. jet.py FILE"""
import os,sys;PF=os.path.abspath(sys.argv[1]);SCF=os.path.abspath('../ev/SC_366.json');sys.argv=['refl.py'];os.environ.setdefault('QR','4')
import refl as R,ev,numpy as np,json,slide as SL;from scipy.signal import find_peaks
L=SL.L;ff=L.ff;M=L.M;rho,c0=ff.RHO,ff.C;XI=1.5
m=json.load(open(PF))['mp'];S=[tuple(q) for q in m['bore']];B=[tuple(q) for q in m['br']];h,d=SL.fit(S,B)
def el0(w,r,l):
    dd=(1-1j)*np.sqrt(2*ff.NU/w)/r;rh=rho/(1-dd);co=(1+(ff.GA-1)*dd/ff.SPR)/(rho*c0*c0);k=w*np.sqrt(rh*co);zc=np.sqrt(rh/co)/(np.pi*r*r);return np.cos(k*l),1j*zc*np.sin(k*l),1j*np.sin(k*l)/zc
def curve(f,k,Rn):              # Z, H, pressure at the chamber per input flow, flow of one neck per input flow; Rn = added resistance of one neck
    r,l,_R=L.full(dict(bore=S,br=B),k,h);j=np.where(l<0)[0];a,b=j[0],j[-1]+1;Z2,H2=ff.zcurve(f,r[b:],l[b:],_R[b:]);w=2*np.pi*f;t=-l[a]+.6*r[a];ca,A,Bb=el0(w,r[a],t);Pv,Uv=1.,1j*w*_R[a]/(rho*c0*c0);Zn=(ca*Pv+A*Uv)/(Bb*Pv+ca*Uv)+Rn
    P=Z2.copy();U=1+0*Z2+(b-a)*Z2/Zn;P1,U1=P.copy(),U.copy()
    for i in range(a-1,-1,-1):ca,A,Bb=el0(w,r[i],l[i]);P1,U1=ca*P1+A*U1,Bb*P1+ca*U1
    return P1/U1,H2/U1,P/U1,(P/Zn)/U1
if __name__=='__main__':
    f=np.arange(100.,3000.,5.);Z,H,_,_=curve(f,0,0.);r=L.full(dict(bore=S,br=B),0,h);Zr,Hr=ff.zcurve(f,*r);print('check against ff: Z %.1e H %.1e'%(abs(Z/Zr-1).max(),abs(H/Hr-1).max()))
    A=np.pi*(B[0][2]*1e-3)**2;ln=[2,3,4,5,6,8]
    def refk(Rn,k):
        g=np.arange(150.,1100.,.5);z=20*np.log10(abs(curve(g,k,Rn)[0]));i,_=find_peaks(z);o=[]
        for q in ln:
            fr=M.BB*2**((M.ETC[q]-100*M.FING[k][2]-M.OFF)/1200);j=i[np.argmin(abs(np.log(g[i]/fr)))];y=z[j-1:j+2];o.append((1200*np.log2((g[j]+.25*(y[0]-y[2])/(y[0]-2*y[1]+y[2]))/fr),z[j]))
        return o
    # neck speed at each open note and level
    FQ=np.fft.rfftfreq(R.N,R.DT);T=np.clip((6300-FQ)/900,0,1);T=T*T*(3-2*T);jj=(FQ<6400)&(FQ>0);zc=rho*c0/(np.pi*(S[0][1]*1e-3)**2)
    for q in ln:
        fr=M.BB*2**((M.ETC[q]-M.OFF)/1200);out=[]
        for LV in(85,95,105):
            Rn=0.;best=None
            for it in range(4):
                Zf=np.zeros(len(FQ),complex);Zf[jj]=curve(FQ[jj],0,Rn)[0];rr=np.fft.irfft(np.where(jj,(Zf-zc)/(Zf+zc),0)*T);neg=rr[R.K:][::-1][:40];rr=rr[:R.K].copy();rr[1:41]+=neg;cand=[]
                for hz in fr*np.linspace(.66,.94,8 if it==0 else 1) if it==0 else [best[1]]:
                    for Pm in np.geomspace(500,9000,12):
                        u,pp=R.play(rr,zc,Pm,hz,24000,rho,R.LIP);x=u[-9600:];F0,cl=R.f0(pp[-9600:]);w=np.hanning(9600);X=np.fft.rfft((x-x.mean())*w);fx=np.fft.rfftfreq(9600,R.DT);n=(fx>60)&(fx<5000);X=X[n]*np.sqrt(2/9600/(w**2).sum());_,Hh,Pc,Un=curve(fx[n],0,Rn);db=20*np.log10(np.sqrt((abs(X*Hh)**2).sum())/2e-5+1e-9)
                        if cl>.9 and abs(1200*np.log2(max(F0,1)/fr))<150:cand.append((abs(db-LV),hz,db,np.sqrt((abs(X*Un)**2).sum())/A,np.sqrt((abs(X*Pc)**2).sum()),x.mean()*Pm))
                if not cand:break
                ok=[c for c in cand if c[0]<4] or [min(cand)];best=min(ok,key=lambda c:c[5]) if it==0 else min(cand);v=best[3];Rn=.5*Rn+.5*.8*rho*XI*v/A if it else .8*rho*XI*v/A
            out.append('%d dB(got %.0f): neck %.1f m/s, R added/viscous %.2f'%(LV,best[2],best[3],Rn/(float(curve(np.array([1200.]),0,0.)[0].real*0+1)*VISC)) if 'VISC' in globals() else '%d dB (got %.0f): neck %.1f m/s rms Rn %.2e'%(LV,best[2],best[3],Rn))
        print('partial',q,' | '.join(out),flush=True)
    t=(B[0][3]+.6*B[0][2])*1e-3;w=2*np.pi*1200;print('neck viscous R at 1200 Hz %.2e, reactance %.2e'%(el0(w,B[0][2]*1e-3,t)[1].real,el0(w,B[0][2]*1e-3,t)[1].imag))
    for Rn in(0,1e7,3e7,1e8,3e8,1e9,1e13):
        e=[refk(Rn,k) for k in range(5)];c=np.array([[a[0] for a in q] for q in e]);z=np.array([[a[1] for a in q] for q in e])
        if Rn==0:z0=z
        print('Rn %.0e per neck: rms30 %.2f, peak change min %.2f mean %.2f dB'%(Rn,np.sqrt(((c-c.mean())**2).mean()),(z-z0).min(),(z-z0).mean()))
