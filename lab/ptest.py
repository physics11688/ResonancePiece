"""Playing test of a mouthpiece on an ordinary trumpet, note by note: 7 fingerings, partials 2-6, 8. Resistance R, threshold (50 Pa steps), slot width,
attack, level. ptest.py OUTDIR NAME (plain = generic mouthpiece) -> pt_NAME[TAG].json | ptest.py cmp NAME... (against plain). Lip model only.
env TM_LIP other lips, PT_TAG file tag, HORN other horn, QS=6,8 only these partials (file gets _q68)"""
import sys,json,os,numpy as np;from concurrent.futures import ThreadPoolExecutor
CW=os.getcwd();TAG=os.environ.get('PT_TAG','');HN=os.environ.get('HORN','refT2');Q=tuple(int(v) for v in os.environ.get('QS','2,3,4,5,6,8').split(','));SUB='' if len(Q)==6 else '_q'+''.join(map(str,Q))
rd=lambda n:{(z['f'],z['n']):z for z in json.load(open('%s/pt_%s%s.json'%(CW,n,TAG)))}
if sys.argv[1]=='cmp':
    A=rd(os.environ.get('BASE','plain'))
    for n in sys.argv[2:]:
        B=rd(n);bad=[];g=lambda k:' '.join('%d:%.2f'%(q,np.nanmean([B[x][k]/A[x][k] for x in A if x[1]==q])) for q in Q)
        for x in A:
            a,b=A[x],B[x]
            if not(b['R']<=1.1*a['R'] and b['thr']<=max(1.15*a['thr'],a['thr']+50) and b['att']<=1.15*a['att'] and b['width']>=.8*a['width']):bad.append('%s/%d(%s)'%(*x,' '.join('%s%.2f'%(k,b[k]/a[k]) for k in('R','thr','att','width'))))
        lv=np.nanmean([B[x]['db']-A[x]['db'] for x in A]);print('%-6s fail %2d/42 | R %s | thr %s | att %s | width %s | level %+.1f dB\n       %s'%(n,len(bad),g('R'),g('thr'),g('att'),g('width'),lv,' '.join(bad)))
    sys.exit()
import lab as L,play;tm=play.tm;M=L.M;ff=L.ff;out,n=sys.argv[1:3];out+='/pt%s_%s'%(TAG,n);os.makedirs(out,exist_ok=True)
mp=L.BASE if n=='plain' else json.load(open(CW+'/'+n+'.json'))['mp'];mp['bore']=[tuple(q) for q in mp['bore']];mp['br']=[tuple(q) for q in mp['br']];C,Z0=L.lin(mp,HN);f=np.arange(30.,6400.,2.);J=[]
for k in range(7):
    r,l,R=L.full(mp,k,HN);Z,H=ff.zcurve(f,r,l,R);b='%s/%d'%(out,k);e=play.modes(f,Z,H,r,l,R,b)
    if e['z']>.05 or e['h']>.2:print(n,k,'fit',e)
    for q in Q:i=list(M.NS).index(q);J.append((k,b,q,M.BB*2**((C[k,i]+M.ETC[q]-100*M.FING[k][2]-M.OFF)/1200)))
def one(j):
    k,b,q,fr=j;P=2000+500*(q-2);c='%s_%d'%(b,q);ce=lambda g:1200*np.log2(np.maximum(g['f0_hz'],1)/fr);good=lambda g:(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(ce(g))<200)
    g=tm.play_map(b,c+'a',P=(P,P+1,2),HZ=(fr*.45,fr*1.12,60),dur=.3,dt=1/96000);s=good(g)&(abs(g['mouth_pa']-P)<.5);z=np.unique(g['lip_hz'][s]);d=dict(f=M.FING[k][0],n=q,R=np.nan,thr=np.nan,att=np.nan,width=np.nan,db=np.nan,nl=len(z))
    if len(z)<2:return d
    v=ce(g)[s&(abs(ce(g))<150)];N=30 if q<8 else 40;h=tm.play_map(b,c+'b',P=(100,100+50*N,N+1),HZ=(z[0],z[-1],12),dur=.4,dt=1/96000);t=good(h)
    d.update(R=float(P/(np.median(g['mean_flow_m3_s'][s])*1e6)),thr=float(h['mouth_pa'][t].min()) if t.any() else np.nan,att=float(1e3*np.median(g['attack_s'][s])),width=float(np.ptp(v)) if len(v)>1 else np.nan,db=float(np.median(20*np.log10(g['mic_rms_pa'][s]/2e-5))),centre=float(np.median(v)) if len(v) else np.nan);return d
with ThreadPoolExecutor(2) as E:o=list(E.map(one,J))
json.dump(o,open('%s/pt_%s%s%s.json'%(CW,n,SUB,TAG),'w'))
