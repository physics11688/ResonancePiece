"""Same note, same loudness: air work at 85/90/95 dB when the lip is tuned so that the sounding pitch equals a common target (the pitch bach15 gives at its own best tuning at 90 dB), with the free best beside it. pm.py LIP names=files"""
import os,sys,json,tempfile,time;import numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/';T=sys.argv[1]
if T!='B':os.environ['TM_LIP']={'A':'3.808,0.459,0.000189,2.038,0,0,2.302','H':'3.0,0.65,0.000189,1.85,0,0,2.302'}[T]
D=os.path.dirname(W[:-1])+'/';sys.path.insert(0,D);from multiprocessing import Pool
KS=(0,1,3);QQ=(2,3,4,5,6,8);LV=(85.,90.,95.)
def ev(a):
    p,k=a;import lab as L,play;tm=play.tm;M=L.M;ff=L.ff;mp=json.load(open(p))['mp'];mp=dict(bore=[tuple(q) for q in mp['bore']],br=[tuple(q) for q in mp['br']]);f=np.arange(30.,6400.,2.);o=[]
    with tempfile.TemporaryDirectory() as d:
        r,l,R=L.full(mp,k);Y,H=ff.zcurve(f,r,l,R);b=d+'/m';play.modes(f,Y,H,r,l,R,b)
        for q in QQ:
            fr=M.BB*2**((M.ETC[q]-100*M.FING[k][2]-M.OFF)/1200);g=tm.play_map(b,b+'m',P=(400,6000,15),HZ=(fr*.5,fr*1.1,64),dur=.25,dt=1/96000);c=1200*np.log2(np.maximum(g['f0_hz'],1)/fr)
            ok=(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(c)<220);db=20*np.log10(np.maximum(g['mic_rms_pa'],1e-9)/2e-5);U=g['mean_flow_m3_s']*1e6;P=g['mouth_pa'];hz=g['lip_hz'];rows=[]
            for h in np.unique(hz):
                j=np.where((hz==h)&ok)[0];j=j[np.argsort(P[j])]
                for v in LV:
                    for x,y in zip(j[:-1],j[1:]):
                        if db[x]<=v<=db[y] and P[y]-P[x]<450:t=(v-db[x])/(db[y]-db[x]+1e-9);rows.append([v,h,c[x]+t*(c[y]-c[x]),(1-t)*np.log(U[x]*P[x])+t*np.log(U[y]*P[y])]);break
            o.append(np.array(rows,float).tolist())
    return o
if __name__=='__main__':
    A=[a.split('=') for a in sys.argv[2:]];t=time.time()
    with Pool(4) as Q_:E=Q_.map(ev,[(os.path.abspath(p),k) for n,p in A for k in KS],chunksize=1)
    json.dump({n:E[3*i:3*i+3] for i,(n,p) in enumerate(A)},open(W+'pm_%s.json'%T,'w'));print(T,'%.0f s'%(time.time()-t))
