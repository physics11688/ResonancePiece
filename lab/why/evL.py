"""Same note (equal temperament), same loudness (85/90/95 dB), tuning slide set. Air work, open and 12, partials 2-6, 8. ev.py LIP files -> ev_LIP.json: name -> [slide mm, 2x6x3 ln work or null]"""
import os,sys,json,tempfile,time;W=os.path.dirname(os.path.abspath(__file__))+'/';T=sys.argv[1]
if T!='B':os.environ['TM_LIP']={'A':'3.808,0.459,0.000189,2.038,0,0,2.302','H':'3.0,0.65,0.000189,1.85,0,0,2.302','C40':'3.808,0.459,0.000189,1.85,0,4e-05,2.302,0.007','U6':'3.808,0.459,0.000189,1.85,0,3.26e-05,2.302,0.007105','U5':'3.808,0.459,0.000189,1.85,0,2.78e-05,2.302,0.007175','U4':'3.808,0.459,0.000189,1.85,0,2.26e-05,2.302,0.00728','R7':'3.808,0.459,0.000189,1.85,0,3.08e-05,2.302,0.00616','C40h':'3.0,0.65,0.000189,1.85,0,4e-05,2.302,0.007','U5h':'3.0,0.65,0.000189,1.85,0,2.78e-05,2.302,0.007175','R7h':'3.0,0.65,0.000189,1.85,0,3.08e-05,2.302,0.00616','C40a':'3.808,0.459,0.000189,2.038,0,4e-05,2.302,0.007','U5a':'3.808,0.459,0.000189,2.038,0,2.78e-05,2.302,0.007175','R7a':'3.808,0.459,0.000189,2.038,0,3.08e-05,2.302,0.00616','S20':'3.808,0.459,0.000189,1.85,0,2e-5,2.302,0.007','S40':'3.808,0.459,0.000189,1.85,0,4e-5,2.302,0.007','N20':'3.808,0.459,0.000189,1.85,0,1.28e-5,2.302,0.0056','N40':'3.808,0.459,0.000189,1.85,0,2.56e-5,2.302,0.0056','O20':'3.808,0.459,0.000189,1.85,0,1.28e-5,2.302,0.007','O40':'3.808,0.459,0.000189,1.85,0,2.56e-5,2.302,0.007','Q1':'4.76,0.459,0.000189,1.85,0,0,2.302','Q0':'3.05,0.459,0.000189,1.85,0,0,2.302','M0':'3.808,0.367,0.000189,1.85,0,0,2.302','M1':'3.808,0.574,0.000189,1.85,0,0,2.302','G0':'3.808,0.459,0.000151,1.85,0,0,2.302','G1':'3.808,0.459,0.000236,1.85,0,0,2.302'}[T]
import numpy as np;from multiprocessing import Pool
KS=tuple(int(v) for v in os.environ.get('KS','0,3').split(','));QQ=(2,3,4,5,6,8);LV=(85.,90.,95.)
def curves(a):
    p,k=a;p=p if p[0]=='/' else os.path.join(W,p);import slide as SL,play;L=SL.L;tm=play.tm;M=L.M;ff=L.ff;b_=json.load(open(p))['mp'];mp=dict(bore=[tuple(q) for q in b_['bore']],br=[tuple(q) for q in b_['br']]);h_,d_=SL.fit(mp['bore'],mp['br']);f=np.arange(30.,6400.,2.);o=[]
    with tempfile.TemporaryDirectory() as d:
        r,l,R=L.full(mp,k,h_);Y,H=ff.zcurve(f,r,l,R);b=d+'/m';play.modes(f,Y,H,r,l,R,b)
        for q in QQ:
            fr=M.BB*2**((M.ETC[q]-100*M.FING[k][2]-M.OFF)/1200);g=tm.play_map(b,b+'m',P=(400,6000,15),HZ=(fr*.52,fr*1.1,62),dur=.25,dt=1/96000);c=1200*np.log2(np.maximum(g['f0_hz'],1)/fr)
            ok=(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(c)<220);db=20*np.log10(np.maximum(g['mic_rms_pa'],1e-9)/2e-5);U=g['mean_flow_m3_s']*1e6;P=g['mouth_pa'];hz=g['lip_hz'];rows={v:[] for v in LV}
            for h in np.unique(hz):
                j=np.where((hz==h)&ok)[0];j=j[np.argsort(P[j])]
                for v in LV:
                    for x,y in zip(j[:-1],j[1:]):
                        if db[x]<=v<=db[y] and P[y]-P[x]<450:t=(v-db[x])/(db[y]-db[x]+1e-9);rows[v].append((h,c[x]+t*(c[y]-c[x]),(1-t)*np.log(U[x]*P[x])+t*np.log(U[y]*P[y])));break
            o.append([np.array(rows[v]).reshape(-1,3) for v in LV])
    return d_,o
def at(a,c):
    r=[y0+(c-c0)/(c1-c0)*(y1-y0) for (h0,c0,y0),(h1,c1,y1) in zip(a[:-1],a[1:]) if (c0-c)*(c1-c)<=0 and c0!=c1 and h1/h0<1.03];return float(min(r)) if r else None
def bestc(a):return a[np.argsort(a[:,2])[:3],1].mean() if len(a)>2 else np.nan
if __name__=='__main__':
    fn=W+'ev%s_%s.json'%('' if KS==(0,3) else 'all',T);o=json.load(open(fn)) if os.path.exists(fn) else {};nm=lambda p:os.path.basename(p)[:-5];F=[p for p in dict.fromkeys(sys.argv[2:]) if nm(p) not in o];t=time.time()
    with Pool(4) as Q_:E=Q_.map(curves,[(p,k) for p in F for k in KS],chunksize=1)
    n=len(KS)
    for i,p in enumerate(F):
        e=E[n*i:n*i+n];sl=np.nanmean([bestc(x[1][j][1]) for x in e for j in(1,2)]);o[nm(p)]=[e[0][0],[[[at(c,sl) if len(c)>1 else None for c in q] for q in x[1]] for x in e],float(sl)]
    json.dump(o,open(fn,'w'));print(T,len(F),'designs %.0f s'%(time.time()-t),flush=True)
