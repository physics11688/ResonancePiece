"""Search for a mouthpiece that needs BOTH less mouth pressure and less air at equal loudness (85, 90, 95 dB at 1 m), no chamber.
Fast version of air.py: fingerings KS (default 0 and 12), partials 2,3,4,5,6,8, lip B (TM_LIP for others). The cup down to 8.6 mm and the shank end stay.
airopt.py cmp NAME... | airopt.py sens BASE | airopt.py try OUTPREFIX BASE 'T=.05,b34=.1' ... (ln radius changes at the knots; writes OUTPREFIX1.json ...)"""
import os,sys,json,tempfile,numpy as np
from multiprocessing import Pool
KS=tuple(int(v) for v in os.environ.get('KS','0,3').split(','));QQ=(2,3,4,5,6,8);LEV=(85.,90.,95.)
KN=dict(T=(10.7,21.),b26=(26.,),b34=(34.,),b42=(42.,),b50=(50.,),b58=(58.,),b66=(66.,),b75=(75.,));REF=os.environ.get('BASE','bach15')
def shape(b,ch):
    b=np.array(b,float);z=np.unique(np.r_[b[b[:,0]<16,0],np.arange(18.,86.,3.),b[-1,0]]);r=np.interp(z,*b.T);k=[(0.,0.),(8.6,0.)]+[(q,ch.get(n,0.)) for n,v in KN.items() for q in v]+[(b[-1,0],0.)]
    return [(float(a),float(c)) for a,c in zip(z,r*np.exp(np.interp(z,*np.array(k).T)))]
def ev(mp):
    """per note and level (flow cm3/s, pressure Pa, lip Hz); linear: pitch error, residue, peak"""
    os.sched_setaffinity(0,{sorted(AFF)[os.getpid()%len(AFF)]});import lab as L,play;tm=play.tm;M=L.M;ff=L.ff
    mp=dict(bore=[tuple(q) for q in mp['bore']],br=[tuple(q) for q in mp['br']]);C,Z=L.lin(mp);S=L.RES.copy();f=np.arange(30.,6400.,2.);o=np.full((len(KS),len(QQ),len(LEV),2),np.nan)
    with tempfile.TemporaryDirectory() as d:
        for a,k in enumerate(KS):
            r,l,R=L.full(mp,k);Y,H=ff.zcurve(f,r,l,R);b=d+'/m%d'%k;play.modes(f,Y,H,r,l,R,b)
            for c,q in enumerate(QQ):
                i=list(M.NS).index(q);fr=M.BB*2**((C[k,i]+M.ETC[q]-100*M.FING[k][2]-M.OFF)/1200);g=tm.play_map(b,b+'m',P=(200,5600,13),HZ=(fr*.55,fr*1.08,22),dur=.25,dt=1/96000)
                ok=(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(1200*np.log2(np.maximum(g['f0_hz'],1)/fr))<150);db=20*np.log10(np.maximum(g['mic_rms_pa'],1e-9)/2e-5);U=g['mean_flow_m3_s']*1e6;P=g['mouth_pa'];hz=g['lip_hz']
                for e,Lv in enumerate(LEV):
                    v=[]
                    for h in np.unique(hz):
                        j=np.where((hz==h)&ok)[0];j=j[np.argsort(P[j])]
                        for x,y in zip(j[:-1],j[1:]):
                            if db[x]<=Lv<=db[y] and P[y]-P[x]<451:t=(Lv-db[x])/(db[y]-db[x]+1e-9);v.append((U[x]+t*(U[y]-U[x]),P[x]+t*(P[y]-P[x])));break
                    if len(v)>1:       # mean of the three best lip tunings in air power: smoother than the single best
                        v=np.array(v);w=np.argsort(v.prod(1))[:3];o[a,c,e]=np.exp(np.log(v[w]).mean(0))
    return o,C,Z,S
AFF=os.sched_getaffinity(0);CW=os.path.dirname(os.path.abspath(__file__));rd=lambda n:json.load(open('%s/%s.json'%(CW,n)))['mp']
def line(n,e,r):
    v=np.log(e[0]/r[0]);w=np.nanmean(v,2);dS=(e[3]-r[3])[:,:6];pit=lambda q:q[1][0,5]-q[1][0,2]
    print('%-26s flow %.3f pressure %.3f | flow by partial %s | pressure by partial %s | worst note flow %.2f p %.2f | residue 4,5,6,8 %s min %.1f | 8th-4th %+.0f c'%(n,np.exp(np.nanmean(v[...,0])),np.exp(np.nanmean(v[...,1])),np.exp(np.nanmean(v[...,0],(0,2))).round(2),np.exp(np.nanmean(v[...,1],(0,2))).round(2),np.exp(np.nanmax(w[...,0])),np.exp(np.nanmax(w[...,1])),dS.mean(0)[2:].round(1),dS[:,2:].min(),pit(e)-pit(r)),flush=True)
def run(names,mps):
    with Pool(len(AFF)) as P:E=P.map(ev,[rd(REF)]+mps,chunksize=1)
    for n,e in zip(names,E[1:]):line(n,e,E[0])
    return E
if __name__=='__main__':
    if sys.argv[1]=='cmp':run(sys.argv[2:],[rd(n) for n in sys.argv[2:]])
    elif sys.argv[1]=='sens':
        b=rd(sys.argv[2])['bore'];D=float(os.environ.get('D','.08'));N=[(n,s) for n in KN for s in(D,-D)];run(['base']+['%s %+.2f'%q for q in N],[dict(bore=shape(b,{}),br=[])]+[dict(bore=shape(b,{n:s}),br=[]) for n,s in N])
    else:
        b=rd(sys.argv[3])['bore'];T=[{q.split('=')[0]:float(q.split('=')[1]) for q in a.split(',')} for a in sys.argv[4:]];m=[dict(bore=shape(b,t),br=[]) for t in T]
        for i,q in enumerate(m):json.dump(dict(mp=q),open('%s/%s%d.json'%(CW,sys.argv[2],i+1),'w'))
        run(sys.argv[4:],m)
