"""Lip in the centre: air work at 90 dB averaged over lip tunings around the best one (Hann window, half width 90 cents; a tuning that does not sound counts 3 x the best).
Open and 12, partials 2-6, 8. sf.py LIP file.json ... -> sf_LIP.json (ln soft, ln best; 2x6), plus tone: rms change (dB) of mic pressure per lip flow at the harmonics below 3 kHz."""
import os,sys,json,tempfile,time;import numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/';T=sys.argv[1]
if T!='B':os.environ['TM_LIP']={'A':'3.808,0.459,0.000189,2.038,0,0,2.302','H':'3.0,0.65,0.000189,1.85,0,0,2.302'}[T]
D=os.path.dirname(W[:-1])+'/';sys.path.insert(0,D);from multiprocessing import Pool
KS=(0,1,2,3,4,5,6);QQ=(2,3,4,5,6,8);HW=90.
def ev(a):
    p,k=a;import lab as L,play;tm=play.tm;M=L.M;ff=L.ff;mp=json.load(open(p))['mp'];mp=dict(bore=[tuple(q) for q in mp['bore']],br=[tuple(q) for q in mp['br']]);C,_=L.lin(mp,keys=[k]);f=np.arange(30.,6400.,2.);o=[]
    with tempfile.TemporaryDirectory() as d:
        r,l,R=L.full(mp,k);Y,H=ff.zcurve(f,r,l,R);b=d+'/m';play.modes(f,Y,H,r,l,R,b);hd=20*np.log10(abs(H));tn=[]
        for q in QQ:
            fr=M.BB*2**((C[0,list(M.NS).index(q)]+M.ETC[q]-100*M.FING[k][2]-M.OFF)/1200);g=tm.play_map(b,b+'m',P=(400,6000,14),HZ=(fr*.55,fr*1.1,48),dur=.25,dt=1/96000);tn.append([float(np.interp(fr*h,f,hd)) for h in range(1,9) if fr*h<3000])
            ok=(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(1200*np.log2(np.maximum(g['f0_hz'],1)/fr))<150);db=20*np.log10(np.maximum(g['mic_rms_pa'],1e-9)/2e-5);U=g['mean_flow_m3_s']*1e6;P=g['mouth_pa'];hz=g['lip_hz'];u=np.unique(hz);w=np.full(len(u),np.nan)
            for i,h in enumerate(u):
                j=np.where((hz==h)&ok)[0];j=j[np.argsort(P[j])]
                for x,y in zip(j[:-1],j[1:]):
                    if db[x]<=90<=db[y] and P[y]-P[x]<450:t=(90-db[x])/(db[y]-db[x]+1e-9);w[i]=np.exp((1-t)*np.log(U[x]*P[x])+t*np.log(U[y]*P[y]));break
            if np.isfinite(w).sum()<3:o.append([np.nan,np.nan]);continue
            lw=np.log(w);c=1200*np.log2(u/u[0]);bst=np.sort(lw[np.isfinite(lw)])[:2].mean();x=np.where(np.isfinite(lw),np.minimum(lw,bst+np.log(3)),bst+np.log(3));gr=np.arange(c[0],c[-1],5.);y=np.interp(gr,c,x);h=np.cos(np.pi*np.arange(-HW,HW+1,5.)/2/HW)**2;h/=h.sum();s=np.log(np.convolve(np.exp(y),h,'valid'));o.append([float(s.min()),float(bst)])
    return o,tn
if __name__=='__main__':
    fn=W+'s42_%s.json'%T;o=json.load(open(fn)) if os.path.exists(fn) else {};nm=lambda p:os.path.basename(p)[:-5];F=[os.path.abspath(p) for p in sys.argv[2:] if nm(p) not in o]
    if 1 and "bach15" not in o:F=[D+'bach15.json']+F
    t=time.time();J=[(p,k) for p in F for k in KS]
    with Pool(4) as P:E=P.map(ev,J,chunksize=1)
    for i,p in enumerate(F):
        e=E[7*i:7*i+7];o[nm(p)]=dict(soft=[[v[0] for v in x[0]] for x in e],best=[[v[1] for v in x[0]] for x in e],tone=[x[1] for x in e])
    json.dump(o,open(fn,'w'));print(T,len(F),'designs %.0f s'%(time.time()-t))
