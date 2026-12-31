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
if __name__=='__main__':
    t0=time.time()
    import slide as SL;SL.L
    with Pool(4) as Q:
        A={}
        from sl import job
        base=Q.apply(job,((0,1.83,0),))[1]
        # common slide offset per design from the linear peaks at each note's travel
        J=[(n,j) for n in D for j in range(6)];C=Q.map(job,[(trav(D[n],j),D[n][1],D[n][2]) for n,j in J],chunksize=2);off={n:np.mean([c[1][j]-base[j] for (m,j),c in zip(J,C) if m==n]) for n in D};lin={n:np.array([c[1][j]-base[j] for (m,j),c in zip(J,C) if m==n]) for n in D}
        for n,j,z in Q.map(one,[(n,j,off[n]/.63) for n,j in J],chunksize=1):A[(n,j)]=z
        bc=lambda o:np.mean([x[1] for x in sorted(o,key=lambda z:z[2])[:3]]);sl=np.mean([bc(A[('plain',j)]['rows'][90.]) for j in(1,2)])
        X={(n,j,v):at(A[(n,j)]['rows'][v],sl) for n in D for j in range(6) for v in(85.,90.,95.)}
        K=[(n,j) for n in D for j in range(6) if X[(n,j,90.)]];TN=dict(zip(K,Q.map(tone,[(A[k]['modes'],X[k+(90.,)][3],X[k+(90.,)][0]) for k in K],chunksize=1)))
    s=lambda v:' '.join('%+4.0f'%x if x==x else '   -' for x in v)
    print('lip',T_,'target %.0f c'%sl,'%.0f s'%(time.time()-t0))
    for n in D:
        if n=='plain':continue
        g=lambda k:[100*np.log(A[(n,j)][k]/A[('plain',j)][k]) for j in range(6)]
        w=[[100*(X[(n,j,v)][2]-X[('plain',j,v)][2]) if X[(n,j,v)] and X[('plain',j,v)] else np.nan for j in range(6)] for v in(85.,90.,95.)]
        tn=lambda i:[TN[(n,j)][i]-TN[('plain',j)][i] if (n,j) in TN and ('plain',j) in TN else np.nan for j in range(6)]
        print('%-14s'%n,'lin c',s(lin[n]-off[n]),'| work',s(np.nanmean(w,0)),'(95dB',s(w[2]),') | att',s(g('att')),'| thr',s(g('thr')),'| hold c',s([A[(n,j)]['hold']-A[('plain',j)]['hold'] for j in range(6)]),'| >2k dB',s(tn(1)),'| >4k',s(tn(2)),flush=True)
