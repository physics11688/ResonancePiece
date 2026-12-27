"""Listen to a mouthpiece on a computed trumpet: one tune, lips tuned so that every note is in tune. Lip B, 1 m from the bell, no room, no nonlinear steepening in the tube.
sound.py render OUTDIR HORN MP k      one fingering (0-6), all its notes of the tune, at equal mouth pressure (_p) and at equal level (_l, LEVEL dB)
sound.py mix OUTDIR HORN MP...        tune as WAV per mouthpiece, and the spectra against the first one
HORN = refT2 or a file with el, W (elements of another horn)"""
import sys,json,os,subprocess,wave,numpy as np
import lab as L,play;tm=play.tm;M=L.M;ff=L.ff
from scipy.signal import resample_poly
LEVEL=float(os.environ.get('LEVEL','94'));DT=1/96000;NAMES=[f[0] for f in M.FING]
# (fingering, partial, beats), written pitch: Ode to Joy, then the open arpeggio up to high C and one long G (concert F4)
_c,_d,_e,_f,_g=('0',2),('13',3),('12',3),('1',3),('0',3)
TUNE=[(*n,b) for n,b in [(_e,1),(_e,1),(_f,1),(_g,1),(_g,1),(_f,1),(_e,1),(_d,1),(_c,1),(_c,1),(_d,1),(_e,1),(_e,1.5),(_d,.5),(_d,2),(None,1),(_c,1),(_g,1),(('0',4),1),(('0',5),1),(('0',6),1),(('0',8),2),(None,1),(_g,3)] if n]
BEAT=.42;REST={14,21}   # a rest of one beat after these notes
def horn(h):
    if h!='refT2' and h not in L.HORN:
        d=json.load(open(h));L.HORN[h]=(None,None,[tuple(np.array(a) for a in e) for e in d['el']],[np.array([complex(*v) for v in w]) for w in d['W']])
def mp(n):
    q=json.load(open(L.CW+'/'+n+'.json'))['mp'];return dict(bore=[tuple(v) for v in q['bore']],br=[tuple(v) for v in q['br']])
tag=lambda h,n:os.path.basename(h).replace('.json','').replace('horn_','')+'_'+n
def shift(h,n):horn(h);C,_=L.lin(mp(n),h);return C,float(np.mean([C[k,list(M.NS).index(q)] for k in range(7) for q in(3,4,5)]))   # where the tuning slide would put it
def f0(x,g):
    y=x[len(x)//2:len(x)//2+9600];y=y-y.mean();n=1<<16;P=np.abs(np.fft.rfft(y,n))**2;ac=np.fft.irfft(P);a,b=int(48000/g/1.1),int(48000/g*1.1)+2;l=a+int(np.argmax(ac[a:b]));p,q,r=ac[l-1:l+2];return 48000/(l+.5*(p-r)/(p-2*q+r))
def render(out,h,n,k):
    C,s=shift(h,n);r,l,R=L.full(mp(n),k,h);f=np.arange(30.,6400.,2.);Z,H=ff.zcurve(f,r,l,R);b='%s/%s_%d'%(out,tag(h,n),k);e=play.modes(f,Z,H,r,l,R,b+'.modes');o=[]
    def blow(P,lip,T):
        subprocess.run([tm.E,'modal',b+'.modes',b+'_t','play',repr(float(P)),repr(float(lip)),repr(T),repr(DT)],env=dict(os.environ,TRUMPETFORGE_LIP_PROFILE=tm.LIP),check=True,capture_output=True);return resample_poly(np.fromfile(b+'_t.raw','<f4').astype(float),1,2)
    db=lambda y:20*np.log10(np.sqrt(np.mean(y[len(y)//2:]**2))/2e-5)
    for q in sorted({z[1] for z in TUNE if z[0]==NAMES[k]}):
        et=M.BB*2**((M.ETC[q]-100*M.FING[k][2]+s-M.OFF)/1200)
        def tuned(P):
            g=tm.play_map(b+'.modes',b+'_m',P=(P,P+1,2),HZ=(et*.55,et*1.1,70),dur=.3,dt=DT);c=1200*np.log2(np.maximum(g['f0_hz'],1)/et);j=(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(c)<150)&(abs(g['mouth_pa']-P)<.5)
            if not j.any():return None
            i=np.where(j)[0][np.argmin(abs(c[j]))];x,y=g['lip_hz'][j],c[j];a=np.argsort(x);x,y=x[a],y[a];z=np.where((y[:-1]*y[1:]<=0)&(np.diff(x)<et*.02))[0]
            return (float(x[z[0]]-y[z[0]]*(x[z[0]+1]-x[z[0]])/(y[z[0]+1]-y[z[0]]+1e-12)) if len(z) else float(g['lip_hz'][i])),float(np.interp(g['lip_hz'][i],g['lip_hz'],g['mean_flow_m3_s'])*1e6)
        P0=2000.+500*(q-2);done={}
        for m in('p','l'):
            P=P0;v=tuned(P)
            if m=='l' and v:
                a,c=600.,7000.
                for _ in range(9):
                    P=(a*c)**.5;v=tuned(P);y=blow(P,v[0],.5) if v else None
                    if v is None or db(y)<LEVEL:a=P
                    else:c=P
                P=c;v=tuned(P)
            if v is None:o.append(dict(f=NAMES[k],n=q,m=m,miss=1));continue
            y=blow(P,v[0],1.6);np.save('%s_%d%s.npy'%(b,q,m),y.astype('f4'));o.append(dict(f=NAMES[k],n=q,m=m,P=P,lip=v[0],flow=v[1],db=float(db(y)),cents=float(1200*np.log2(f0(y,et)/et)),et=et,shift=s))
    json.dump(dict(fit=e['z'],o=o),open(b+'.json','w'))
def spec(y,f):
    x=y[len(y)//2:len(y)//2+24000]*np.hanning(24000);S=np.abs(np.fft.rfft(x))**2;F=np.fft.rfftfreq(24000,1/48000);return np.array([S[abs(F-i*f)<12].sum() for i in range(1,int(9000/f))])
def mix(out,h,ns):
    A=None
    for n in ns:
        J={(z['f'],z['n'],z['m']):z for k in range(7) if os.path.exists('%s/%s_%d.json'%(out,tag(h,n),k)) for z in json.load(open('%s/%s_%d.json'%(out,tag(h,n),k)))['o']};X={g:np.load('%s/%s_%d_%d%s.npy'%(out,tag(h,n),NAMES.index(g[0]),g[1],g[2])).astype(float) for g,z in J.items() if not z.get('miss')}
        for m in('p','l'):
            Y=[]
            for i,(f,q,bt) in enumerate(TUNE):
                N=int(bt*BEAT*48000);y=X[(f,q,m)][:N-1500].copy();w=np.ones(len(y));w[-2400:]=np.cos(np.linspace(0,np.pi/2,2400))**2;Y+=[y*w,np.zeros(1500+(int(BEAT*48000) if i in REST else 0))]
            Y=np.concatenate(Y);t=2**(-J[TUNE[0][:2]+(m,)]['shift']/1200);Y=np.interp(np.arange(0,len(Y)-1,t),np.arange(len(Y)),Y);np.save('%s/tune_%s_%s.npy'%(out,tag(h,n),m),Y)   # pitch standard back to the common one (tuning slide)
        print('==',tag(h,n))
        for g,z in sorted(J.items(),key=lambda a:(a[0][2],a[0][1],a[0][0])):
            if z.get('miss'):print(g,'MISS');continue
            p=spec(X[g],z['et']*2**(z['cents']/1200));fr=z['et']*np.arange(1,len(p)+1);z.update(p=10*np.log10(p/p.sum()+1e-12),cen=float((p*fr).sum()/p.sum()));B=(A or J)[g]
            print('%-4s %d %s P %4.0f flow %4.0f lip %3.0f %+4.0f c %.1f dB centroid %4.0f'%(*g,z['P'],z['flow'],z['lip'],z['cents'],z['db'],z['cen'])+('' if A is None else ' (x%.2f) harm 1-8 re first (dB): %s'%(z['cen']/B['cen'],' '.join('%+.0f'%v for v in z['p'][:8]+z['db']-B['p'][:8]-B['db']))))
        A=A or J
if __name__=='__main__':
    if sys.argv[1]=='render':render(sys.argv[2],sys.argv[3],sys.argv[4],int(sys.argv[5]))
    else:mix(sys.argv[2],sys.argv[3],sys.argv[4:])
