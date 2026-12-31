"""Played: each note with the rim at the travel its force gives. pl.py LIP. Same pitch target (equal temperament + offset of the plain Bach 10), slide moved once per design to centre it. Open, partials 2 3 4 5 6 8.
work: ln(P U) at 85/90/95 dB; thr: lowest pressure; att at a middle pressure; hf: energy above 2 kHz and 4 kHz against total at 90 dB."""
import os,sys;W='/tmp/claude-0/s/797265838617/scratchpad/';T_=sys.argv[1];LP={'B':'3.808,0.459,0.000189,1.85,0,0,2.302','S40':'3.808,0.459,0.000189,1.85,0,0.00004,2.302','H':'3.0,0.65,0.000189,1.85,0,0.00004,2.302'}[T_];os.environ['TM_LIP']=LP
sys.path.insert(0,W+'tel');from sl import *
import tempfile,subprocess,time
QQ=(2,3,4,5,6,8);FR=np.array([0,.151,.245,.434,.623,1.])
D={'plain':(0,1.83,0),'move1a':(1,1.6,14),'move1b':(1,1.83,20),'move2a':(2,1.6,25),'move2b':(2,1.7,25),'move2.5':(2.5,1.6,30),
   'fix-throat':('f0',1.6,14),'fix-0.5':('f.5',1.6,14),'fix-1':('f1',1.6,14),'fix-1L':('f1',1.83,20),'fix-2':('f2',1.6,20),'shallow only 2':(2,1.83,0),'move2a loud':(2.4,1.6,25),'move2a soft':(1.7,1.6,25)}
if len(sys.argv)>2:D={k:v for k,v in D.items() if k in sys.argv[2].split(',')+['plain']}
def trav(d,j):return float(d[0][1:]) if isinstance(d[0],str) else d[0]*FR[j]
def one(a):
    n,j,sh=a;import slide as SL,play;L=SL.L;tm=play.tm;M=L.M;d=D[n];q=QQ[j];b_=bore(trav(d,j),d[1],d[2]) if n!='plain' else B;_,h=SL.fit(B);SL.setd(h+sh);f=np.arange(30.,6400.,2.)
    with tempfile.TemporaryDirectory() as td:
        r,l,R=L.full(dict(bore=b_,br=[]),0,'slid');Z,H=L.ff.zcurve(f,r,l,R);b=td+'/m';play.modes(f,Z,H,r,l,R,b);fr=M.BB*2**((M.ETC[q]-M.OFF)/1200)
        g=tm.play_map(b,b+'m',P=(400,6000,15),HZ=(fr*.52,fr*1.1,62),dur=.25,dt=1/96000);c=1200*np.log2(np.maximum(g['f0_hz'],1)/fr);ok=(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(c)<220);db=20*np.log10(np.maximum(g['mic_rms_pa'],1e-9)/2e-5);U=g['mean_flow_m3_s'];P=g['mouth_pa'];hz=g['lip_hz'];rows={}
        for v in(85.,90.,95.):
            o=[]
            for x_ in np.unique(hz):
                i=np.where((hz==x_)&ok)[0];i=i[np.argsort(P[i])]
                for x,y in zip(i[:-1],i[1:]):
                    if db[x]<=v<=db[y] and P[y]-P[x]<450:t=(v-db[x])/(db[y]-db[x]+1e-9);o.append((x_,c[x]+t*(c[y]-c[x]),(1-t)*np.log(U[x]*P[x])+t*np.log(U[y]*P[y]),(1-t)*P[x]+t*P[y]));break
            rows[v]=o
        on=np.unique(hz[ok]);t2=tm.play_map(b,b+'t',P=(100,100+50*(29 if q<8 else 49),30 if q<8 else 50),HZ=(on[0],on[-1],14),dur=.35,dt=1/96000);k=(t2['status']=='ok')&(t2['clarity']>.9)&(t2['mouthpiece_rms_pa']>.05*t2['mouth_pa'])&(abs(1200*np.log2(np.maximum(t2['f0_hz'],1)/fr))<200)
        P0=2000+500*(q-2);pg=np.unique(P);p0=pg[np.argmin(abs(pg-P0))];m=ok&(P==p0);att=float(np.median(g['attack_fine_s'][m])*1e3) if m.any() else np.nan
        z=dict(rows=rows,thr=float(t2['mouth_pa'][k].min()) if k.any() else np.nan,att=att,hold=len(on)*1200*np.log2(1.1/.52)/61,modes=open(b).read())
    return n,j,z
def at(o,c):
    r=[]
    for a,b in zip(o[:-1],o[1:]):
        if (a[1]-c)*(b[1]-c)<=0 and a[1]!=b[1] and b[0]/a[0]<1.03:s=(c-a[1])/(b[1]-a[1]);r.append([x+(y-x)*s for x,y in zip(a,b)])
    return min(r,key=lambda z:z[2]) if r else None
def tone(a):
    md,p,h=a;import slide,play;tm=play.tm
    with tempfile.TemporaryDirectory() as td:
        open(td+'/m','w').write(md);subprocess.run([tm.E,'modal',td+'/m',td+'/o','play',repr(float(p)),repr(float(h)),'.6',repr(1/96000)],env=dict(os.environ,TRUMPETFORGE_LIP_PROFILE=LP),check=True,capture_output=True);x=np.fromfile(td+'/o.raw','<f4').astype(float)[-28800:]
    X=abs(np.fft.rfft(x*np.hanning(len(x))))**2;f=np.fft.rfftfreq(len(x),1/96000);t=X.sum();return [10*np.log10(X[f>v].sum()/t) for v in(1000,2000,4000)]
def shft(a):
    n,j,c=a;return a,one((n,j,-c/.63))[2]
if __name__=='__main__':
    CS=(-20,-10,0,10,20,30);J=[('plain',j,c) for j in range(6) for c in CS]
    with Pool(4) as Q:R=dict(Q.map(shft,J,chunksize=1))
    bc=lambda o:np.mean([x[1] for x in sorted(o,key=lambda z:z[2])[:3]]);sl=np.mean([bc(R[('plain',j,0)]['rows'][90.]) for j in(1,2)])
    print('lip',T_,'plain mouthpiece, slide moved so that the resonances shift by c cents; air work at the SAME pitch, % (partials 2 3 4 5 6 8)')
    for c in CS:
        o=[]
        for j in range(6):
            v=[]
            for d in(85.,90.,95.):
                a,b=at(R[('plain',j,c)]['rows'][d],sl),at(R[('plain',j,0)]['rows'][d],sl)
                if a and b:v.append(100*(a[2]-b[2]))
            o.append(np.mean(v) if v else np.nan)
        print('%+3d'%c,' '.join('%+4.0f'%x for x in o),' att',' '.join('%+4.0f'%(100*np.log(R[('plain',j,c)]['att']/R[('plain',j,0)]['att'])) for j in range(6)))
