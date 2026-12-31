"""Threshold of oscillation of one outward-striking lip on the computed trumpet (open), with the flow swept by the lip surface. Vibrating width shrunk by a: opening width b~a, moving area S~a^2, mass per area unchanged.
G(w,P)=1+Z[(b v+iwS)/(mu D)+b y0/(rho v)]=0"""
import sys;sys.path.insert(0,'/home/user/resonancepiece/lab')
import sound as Z_,numpy as np;Z_.L.CW='/tmp/claude-0/s/797265838617/scratchpad/mpc';ff=Z_.ff;L=Z_.L;M=Z_.M;rho=1.15
r,l,R=L.full(Z_.mp('bach15'),0,'refT2');f=np.arange(80.,1400.,.25);X=ff.zcurve(f,r,l,R)[0];zz=lambda w:np.interp(w/2/np.pi,f,X.real)+1j*np.interp(w/2/np.pi,f,X.imag)
def G(w,P,wl,b,S,mu,Q,h0):
    D=wl*wl-w*w+1j*w*wl/Q;v=np.sqrt(2*P/rho);y0=h0+P/(mu*wl*wl);return 1+zz(w)*((b*v+1j*w*S)/(mu*D)+b*y0/(rho*v))
def thr(fr,b,S,mu,Q,h0):
    best=(np.nan,)*3;Ps=np.geomspace(60,20000,70);fs=np.arange(fr*.86,fr*1.16,.7);W,PP=np.meshgrid(2*np.pi*fs,Ps)
    for x in np.arange(.3,1.3,.02):
        wl=2*np.pi*fr*x;g=G(W,PP,wl,b,S,mu,Q,h0);a=g.real;c=g.imag     # cells where both parts change sign
        s=lambda q:(np.minimum.reduce([q[:-1,:-1],q[1:,:-1],q[:-1,1:],q[1:,1:]])<=0)&(np.maximum.reduce([q[:-1,:-1],q[1:,:-1],q[:-1,1:],q[1:,1:]])>=0)
        for i,j in np.argwhere(s(a)&s(c)):
            w,P=W[i,j],PP[i,j];ok=False
            for _ in range(25):
                g0=G(w,P,wl,b,S,mu,Q,h0);dw=1e-3*w*.01;dP=1e-4*P;gw=(G(w+dw,P,wl,b,S,mu,Q,h0)-g0)/dw;gP=(G(w,P+dP,wl,b,S,mu,Q,h0)-g0)/dP;d=np.linalg.solve([[gw.real,gP.real],[gw.imag,gP.imag]],[-g0.real,-g0.imag]);w+=np.clip(d[0],-20,20);P=max(P+np.clip(d[1],-.3*P,.3*P),20.)
                if abs(d[1])<1e-4*P and abs(d[0])<1e-4*w:ok=True;break
            if ok and fr*.86<w/2/np.pi<fr*1.16 and not P>=best[0]:best=(P,x,1200*np.log2(w/2/np.pi/fr))
    return best
if __name__=='__main__':
    pk=[]
    for q in(2,3,4,5,6,8):
        e=M.BB*2**((M.ETC[q])/1200);j=abs(f-e)<e*.06;pk.append(f[j][np.argmax(abs(X[j]))])
    print('peaks',np.round(pk,1))
    from multiprocessing import Pool
    C=[(nm,mu,Q,h0,t,a,S0) for nm,mu,Q in(('lip B',.459,3.808),('Q 5.6 mu .6 (exp. H)',.6,5.6),('Q 2.6 mu .51 (exp. L)',.51,2.6)) for h0 in(.1e-3,.19e-3) for t,a,S0 in(('no swept',1,0),('S 40',1,40e-6),('S 40 width x0.9',.9,40e-6),('S 40 width x0.8',.8,40e-6),('S 40 width x0.6',.6,40e-6),('S 20',1,20e-6),('S 20 width x0.8',.8,20e-6),('no swept, width x0.8',.8,0))]
    def go(c):return [thr(p,7e-3*c[5],c[6]*c[5]**2,c[1],c[2],c[3]) for p in pk]
    with Pool(4) as Qp:R=Qp.map(go,C,chunksize=1)
    for c,T in zip(C,R):print('%-22s h0 %.2f %-21s'%(c[0],c[3]*1e3,c[4]),'Pa',' '.join('%5.0f'%x[0] for x in T),'| lip/peak',' '.join('%.2f'%x[1] for x in T),'| pitch c',' '.join('%+4.0f'%x[2] for x in T))
    w=2*np.pi*466;print('compliance of the lips (S/mu/wl2, wl .8 of 466 Hz) against a 1.3 mL cup: S 40 -> x%.1f'%(40e-6/.459/(.8*w)**2/(1.3e-6/(1.4*101325))))
