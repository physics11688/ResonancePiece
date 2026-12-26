"""Fine test of the two weak points: how far a note can be bent (slot width) and how fast it starts. slot.py OUTDIR NAME -> sl_NAME[TAG].json
(as built: asbuilt.py slot.py OUTDIR) | slot.py cmp NAME... (against BASE=bach15, three lips).
ptest.py has 60 lip steps of about 20 cents and 2 ms attack steps, too coarse for ratios of 10-20 %. Here: NL=300 lip steps (about 4 cents).
width = pitch range over all sounding lip settings within 150 c of the resonance (ptest's definition); run = the same for the longest unbroken row of
lip settings; lipw = that row in cents of lip frequency; att = median over sounding lips, best = fastest tenth, both ms from the start of the 30 ms ramp.
env TM_LIP other lips, PT_TAG file tag, QS=6,8 only these partials."""
import sys,json,os,numpy as np
CW=os.getcwd();TAG=os.environ.get('PT_TAG','');Q=tuple(int(v) for v in os.environ.get('QS','2,3,4,5,6,8').split(','));F=('0','2','1','12','23','13','123');KEY=('width','run','lipw','att','best')
if sys.argv[1]=='cmp':
    TG=('','_A','_H');rd=lambda n,t:{(z['f'],z['n']):z for z in json.load(open('%s/sl_%s%s.json'%(CW,n,t)))};B={t:rd(os.environ.get('BASE','bach15'),t) for t in TG}
    for n in sys.argv[2:]:
        A={t:rd(n,t) for t in TG};print(n)
        for k in KEY:
            r=np.array([[[A[t][(f,q)][k]/B[t][(f,q)][k] for q in Q] for f in F] for t in TG]);bad=(lambda x:x) if k in KEY[:3] else (lambda x:-x);o=np.argsort(bad(r).ravel())[:5]
            print('  %-5s mean by partial %s | 8th by lip B/A/H %s | worst %s'%(k,np.nanmean(r,(0,1)).round(2),np.nanmean(r[:,:,-1],1).round(2),' '.join('%s%s/%d:%.2f'%('BAH'[a],F[i],Q[j],r[a,i,j]) for a,i,j in zip(*np.unravel_index(o,r.shape)))))
    sys.exit()
import lab as L,play;tm=play.tm;M=L.M;ff=L.ff;out,n=sys.argv[1:3];out+='/sl%s_%s'%(TAG,n);os.makedirs(out,exist_ok=True);NL=int(os.environ.get('NL','300'))
mp=json.load(open(CW+'/'+n+'.json'))['mp'];mp['bore']=[tuple(q) for q in mp['bore']];mp['br']=[tuple(q) for q in mp['br']];C,_=L.lin(mp);f=np.arange(30.,6400.,2.);o=[]
for k in range(7):
    r,l,R=L.full(mp,k);Z,H=ff.zcurve(f,r,l,R);b='%s/%d'%(out,k);e=play.modes(f,Z,H,r,l,R,b)
    for q in Q:
        i=list(M.NS).index(q);fr=M.BB*2**((C[k,i]+M.ETC[q]-100*M.FING[k][2]-M.OFF)/1200);P=2000+500*(q-2)
        g=tm.play_map(b,'%s_%d'%(b,q),P=(P,P,1),HZ=(fr*.45,fr*1.12,NL),dur=.4,dt=1/96000);c=1200*np.log2(np.maximum(g['f0_hz'],1)/fr)
        s=(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(c)<150);d=dict(f=M.FING[k][0],n=q,fit=e['z'],**{x:np.nan for x in KEY})
        if s.sum()>3:
            z=np.flatnonzero(s);u=max(np.split(z,np.flatnonzero(np.diff(z)>1)+1),key=len);a=g['attack_fine_s'][s]*1e3
            d.update(width=float(np.ptp(c[s])),run=float(np.ptp(c[u])),lipw=float(1200*np.log2(g['lip_hz'][u[-1]]/g['lip_hz'][u[0]])),att=float(np.nanmedian(a)),best=float(np.nanpercentile(a,10)),centre=float(np.median(c[s])))
        o.append(d)
json.dump(o,open('%s/sl_%s%s.json'%(CW,n,TAG),'w'))
