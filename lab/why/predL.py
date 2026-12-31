"""Prediction table before any playing. pred.py LIP NAMES... -> pred_LIP.json: name -> list of notes.
Notes: open and valves 1-2, partials 2-6, 8, tuning slide set. Same mouth pressure per partial for all (2000+500*(q-2) Pa).
thr      lowest mouth pressure that sounds the note at any lip tuning (50 Pa steps)
thr_fix  same at the lip tuning that is best for the reference (no adjustment by the player)
att      attack, ms, median over the lip tunings that hold the note;  att_fix at the reference's lip tuning
hold     range of lip tunings that keep the note, cents;  fail = share of the grid (lip tuning x 4 pressures) that does not give the note
"""
import os,sys,json,tempfile,time;W=os.path.dirname(os.path.abspath(__file__))+'/';T=sys.argv[1]
os.environ['TM_LIP']={'B':'3.808,0.459,0.000189,1.85,0,0,2.302','A':'3.808,0.459,0.000189,2.038,0,0,2.302','H':'3.0,0.65,0.000189,1.85,0,0,2.302','C40':'3.808,0.459,0.000189,1.85,0,4e-05,2.302,0.007','U6':'3.808,0.459,0.000189,1.85,0,3.26e-05,2.302,0.007105','U5':'3.808,0.459,0.000189,1.85,0,2.78e-05,2.302,0.007175','U4':'3.808,0.459,0.000189,1.85,0,2.26e-05,2.302,0.00728','R7':'3.808,0.459,0.000189,1.85,0,3.08e-05,2.302,0.00616','C40h':'3.0,0.65,0.000189,1.85,0,4e-05,2.302,0.007','U5h':'3.0,0.65,0.000189,1.85,0,2.78e-05,2.302,0.007175','R7h':'3.0,0.65,0.000189,1.85,0,3.08e-05,2.302,0.00616','C40a':'3.808,0.459,0.000189,2.038,0,4e-05,2.302,0.007','U5a':'3.808,0.459,0.000189,2.038,0,2.78e-05,2.302,0.007175','R7a':'3.808,0.459,0.000189,2.038,0,3.08e-05,2.302,0.00616','S20':'3.808,0.459,0.000189,1.85,0,2e-5,2.302,0.007','S40':'3.808,0.459,0.000189,1.85,0,4e-5,2.302,0.007','N20':'3.808,0.459,0.000189,1.85,0,1.28e-5,2.302,0.0056','N40':'3.808,0.459,0.000189,1.85,0,2.56e-5,2.302,0.0056','O20':'3.808,0.459,0.000189,1.85,0,1.28e-5,2.302,0.007','O40':'3.808,0.459,0.000189,1.85,0,2.56e-5,2.302,0.007','Q1':'4.76,0.459,0.000189,1.85,0,0,2.302','Q0':'3.05,0.459,0.000189,1.85,0,0,2.302','M0':'3.808,0.367,0.000189,1.85,0,0,2.302','M1':'3.808,0.574,0.000189,1.85,0,0,2.302','G0':'3.808,0.459,0.000151,1.85,0,0,2.302','G1':'3.808,0.459,0.000236,1.85,0,0,2.302'}[T]
sys.path.insert(0,os.environ.get('LEN',W+'../len'));import numpy as np;from multiprocessing import Pool
QQ=(2,3,4,5,6,8);KS=(0,3)
def one(a):
    n,k,ref=a;import slide as SL,play;L=SL.L;tm=play.tm;M=L.M;b_=json.load(open(W+'d/%s.json'%n))['mp'];mp=dict(bore=[tuple(q) for q in b_['bore']],br=[tuple(q) for q in b_['br']]);h_,d_=SL.fit(mp['bore'],mp['br']);f=np.arange(30.,6400.,2.);o=[]
    with tempfile.TemporaryDirectory() as d:
        r,l,R=L.full(mp,k,h_);Z,H=L.ff.zcurve(f,r,l,R);b=d+'/m';play.modes(f,Z,H,r,l,R,b)
        for q in QQ:
            fr=M.BB*2**((M.ETC[q]-100*M.FING[k][2]-M.OFF)/1200);P0=2000+500*(q-2);ok=lambda g:(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(1200*np.log2(np.maximum(g['f0_hz'],1)/fr))<(200 if q<6 else 150))
            g=tm.play_map(b,b+'a',P=(P0*.5,P0*1.25,4),HZ=(fr*.45,fr*1.12,80),dur=.3,dt=1/96000);s=ok(g);p1=np.unique(g['mouth_pa'])[2];j=abs(g['mouth_pa']-p1)<1;hz=np.unique(g['lip_hz']);on=np.array([s[j&(g['lip_hz']==h)].any() for h in hz]);at=np.array([1e3*g['attack_s'][j&(g['lip_hz']==h)][0] for h in hz])
            c=tm.play_map(b,b+'b',P=(100,100+50*(29 if q<8 else 49),30 if q<8 else 50),HZ=(hz[on][0],hz[on][-1],14) if on.sum()>1 else (fr*.6,fr*.95,14),dur=.35,dt=1/96000);t=ok(c)
            z=dict(k=k,q=q,hold=float(on.sum()*1200*np.log2(1.12/.45)/79),fail=float(1-s.mean()),att=float(np.median(at[on])) if on.any() else None,thr=float(c['mouth_pa'][t].min()) if t.any() else None,lip=float(c['lip_hz'][t][np.argmin(c['mouth_pa'][t])]) if t.any() else None)
            lr=ref[(k,q)] if ref else z['lip']
            if lr:
                e=tm.play_map(b,b+'c',P=(100,100+50*(39 if q<8 else 59),40 if q<8 else 60),HZ=(lr,lr*1.0001,2),dur=.35,dt=1/96000);u=ok(e);z['thr_fix']=float(e['mouth_pa'][u].min()) if u.any() else None;i=np.argmin(abs(hz-lr));z['att_fix']=float(at[i]) if on[i] else None
            o.append(z)
    return n,k,o
if __name__=='__main__':
    fn=W+'pred_%s.json'%T;S=json.load(open(fn)) if os.path.exists(fn) else {};N=[n for n in sys.argv[2:] if n not in S];t0=time.time()
    with Pool(4) as Q:
        if 'B10' not in S:
            r=Q.map(one,[('B10',k,None) for k in KS]);S['B10']=sum([x[2] for x in r],[])
        ref={(z['k'],z['q']):z['lip'] for z in S['B10']}
        for n,k,o in Q.map(one,[(n,k,ref) for n in N if n!='B10' for k in KS],chunksize=1):S.setdefault(n,[]).extend(o)
    json.dump(S,open(fn,'w'));print(T,len(N),'%.0f s'%(time.time()-t0))
