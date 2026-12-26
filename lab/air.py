"""Air needed at equal loudness, note by note (7 fingerings x partials 2,3,4,5,6,8). Grid of mouth pressures x lip tunings; for 85, 90, 95 dB at 1 m keep the
lip tuning with the least pressure x flow. air.py OUTDIR NAME -> air_NAME[TAG].json | air.py cmp NAME... (against BASE, default bach15). env TM_LIP, PT_TAG as ptest.py"""
import sys,json,os,numpy as np
CW=os.getcwd();TAG=os.environ.get('PT_TAG','');Q=(2,3,4,5,6,8);LEV=(85.,90.,95.);rd=lambda n:{(d['f'],d['n']):d for d in json.load(open('%s/air_%s%s.json'%(CW,n,TAG)))}
if sys.argv[1]=='cmp':
    A=rd(os.environ.get('BASE','bach15'))
    for n in sys.argv[2:]:
        B=rd(n);r={k:np.array([[B[k]['lev'][L][i]/A[k]['lev'][L][i] for i in(0,1)] for L in A[k]['lev'] if L in B[k]['lev']]) for k in A};r={k:v for k,v in r.items() if len(v)};g=lambda v:float(np.exp(np.mean(np.log(v))))
        al=np.vstack(list(r.values()));w={k:g(v[:,0]*v[:,1]) for k,v in r.items()};x=sorted(w,key=lambda k:-w[k])[:4]
        print('%-18s%s notes %d levels %d | flow %.2f pressure %.2f air power %.2f | flow by partial %s | F4 flow %.2f pressure %.2f | air power >+5%%: %d | worst %s'%(n,TAG,len(r),len(al),g(al[:,0]),g(al[:,1]),g(al.prod(1)),' '.join('%d:%.2f'%(q,g(np.concatenate([v[:,0] for k,v in r.items() if k[1]==q]))) for q in Q),g(r[('0',3)][:,0]),g(r[('0',3)][:,1]),sum(v>1.05 for v in w.values()),' '.join('%s/%d:%.2f'%(*k,w[k]) for k in x)))
    sys.exit()
import lab as L,play;tm=play.tm;M=L.M;ff=L.ff;out,n=sys.argv[1:3];out+='/air%s_%s'%(TAG,n);os.makedirs(out,exist_ok=True)
mp=json.load(open(CW+'/'+n+'.json'))['mp'];mp['bore']=[tuple(q) for q in mp['bore']];mp['br']=[tuple(q) for q in mp['br']];C,_=L.lin(mp);f=np.arange(30.,6400.,2.);o=[]
for k in range(7):
    r,l,R=L.full(mp,k);Z,H=ff.zcurve(f,r,l,R);b='%s/%d'%(out,k);play.modes(f,Z,H,r,l,R,b)
    for q in Q:
        i=list(M.NS).index(q);fr=M.BB*2**((C[k,i]+M.ETC[q]-100*M.FING[k][2]-M.OFF)/1200);g=tm.play_map(b,b+'m',P=(200,6200,16),HZ=(fr*.5,fr*1.1,22),dur=.25,dt=1/96000)
        ok=(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(1200*np.log2(np.maximum(g['f0_hz'],1)/fr))<150);db=20*np.log10(np.maximum(g['mic_rms_pa'],1e-9)/2e-5);U=g['mean_flow_m3_s']*1e6;P=g['mouth_pa'];hz=g['lip_hz'];lev={}
        for Lv in LEV:
            for h in np.unique(hz):
                j=np.where((hz==h)&ok)[0];j=j[np.argsort(P[j])]
                for a,z in zip(j[:-1],j[1:]):
                    if db[a]<=Lv<=db[z] and P[z]-P[a]<401:
                        t=(Lv-db[a])/(db[z]-db[a]+1e-9);v=(float(U[a]+t*(U[z]-U[a])),float(P[a]+t*(P[z]-P[a])));c=lev.get(str(int(Lv)))
                        if c is None or v[0]*v[1]<c[0]*c[1]:lev[str(int(Lv))]=v
                        break
        o.append(dict(f=M.FING[k][0],n=q,lev=lev))
json.dump(o,open('%s/air_%s%s.json'%(CW,n,TAG),'w'))
