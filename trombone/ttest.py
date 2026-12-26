"""Playing test of a trombone mouthpiece: slide positions 1-7 x partials 2,3,4,5,6,8. How little air does a note need?
Every note is played on a grid of mouth pressures x lip tunings. For given loudness (dB at 1 m, monopole) it keeps the lip tuning that needs the
least air: U = mean flow, W = mouth pressure x flow. Also the lowest pressure that sounds and the attack. ttest.py OUTDIR NAME -> tt_NAME[TAG].json
env LIPS=T|TA|TH, POS=1,3,6 only these positions (file tag _p136), QS=2 only these partials (_q2)"""
import sys,os,json,subprocess,numpy as np
LIPS=dict(T=('3.808,0.9,0.0003,1.85,0,0,2.302','.012'),       # trumpet two-mode lip B, heavier and wider: assumption, checked against 1.4 kPa and about 200 mL/s at low Bb (Boutin 2015)
          TA=('3.808,0.9,0.0003,2.038,0,0,2.302','.012'),     # other ratio of the two lip modes
          TH=('3.0,1.3,0.0003,1.85,0,0,2.302','.012'))        # heavier, more damped
# The one-mode lip of Velut et al. (Q 5-7, 9.09 kg/m2, 0.5 mm) sounds only the lowest notes above 2.5 kPa in this model: not used.
LN=os.environ.get('LIPS','T');os.environ['TM_LIP'],os.environ['TRUMPETFORGE_LIP_WIDTH_M']=LIPS[LN][:2]
import horn as T,play;tm=play.tm;play.W0,play.DW,play.WM=20.,12.,100.;ff=T.ff;D=T.D
QN=tuple(int(v) for v in os.environ.get('QS','2,3,4,5,6,8').split(','));POS=tuple(int(v) for v in os.environ.get('POS','1,2,3,4,5,6,7').split(','));TAG='_'+LN+('' if len(POS)==7 else '_p'+''.join(map(str,POS)))+('' if len(QN)==6 else '_q'+''.join(map(str,QN)))
EXT=json.load(open(D+'/data/slide.json'))['ext'];LEV=(80.,86.,92.,98.);PR=(100.,5100.,26)
def main(out,n):
    mp=json.load(open(D+'/'+n+'.json'))['mp'];out+='/'+n+TAG;os.makedirs(out,exist_ok=True);f=np.arange(20.,3600.,2.);o=[]
    for p in POS:
        r,l,R=T.full(mp,EXT[p-1]);Z,H=ff.zcurve(f,r,l,R);b='%s/%d'%(out,p);e=play.modes(f,Z,H,r,l,R,b,2400.);pk,mg=T.peaks(f,abs(Z))
        if e['z']>.08 or e['h']>.2:print(n,p,'fit',e)
        for q in QN:
            fr=pk[q-1];g=tm.play_map(b,b+'_m',P=PR,HZ=(max(25.1,fr*.5),fr*1.12,30),dur=.45,dt=1/48000);c=1200*np.log2(np.maximum(g['f0_hz'],1)/fr)
            ok=(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(c)<150);d=dict(p=p,n=q,fr=float(fr),pk=float(20*np.log10(mg[q-1]/1e6)),thr=float(g['mouth_pa'][ok].min()) if ok.any() else None,cells=int(ok.sum()))
            db=20*np.log10(np.maximum(g['mic_rms_pa'],1e-9)/2e-5);U=g['mean_flow_m3_s']*1e6;P=g['mouth_pa'];hz=g['lip_hz'];d['lev']={}
            for L in LEV:                       # along each lip tuning, interpolate pressure and flow at the wanted loudness; keep the thriftiest
                best=None
                for h in np.unique(hz):
                    i=np.where((hz==h)&ok)[0];i=i[np.argsort(P[i])]
                    for a,z in zip(i[:-1],i[1:]):
                        if db[a]<=L<=db[z] and P[z]-P[a]<201:
                            t=(L-db[a])/(db[z]-db[a]+1e-9);v=(U[a]+t*(U[z]-U[a]),P[a]+t*(P[z]-P[a]),c[a]+t*(c[z]-c[a]),h,g['attack_s'][z]);v=tuple(map(float,v))
                            if best is None or v[0]*v[1]<best[0]*best[1]:best=v
                            break
                if best:d['lev'][str(int(L))]=best
            if '86' in d['lev']:                # tone colour at 86 dB: spectral centroid of the held note, in harmonics of the note
                v=d['lev']['86'];subprocess.run([tm.E,'modal',b,b+'_n','play',str(v[1]),str(v[3]),'.6',repr(1/48000)],env=dict(os.environ,TRUMPETFORGE_LIP_PROFILE=tm.LIP),check=True,capture_output=True)
                y=np.fromfile(b+'_n.raw','<f4').astype(float)[14400:26400];A=abs(np.fft.rfft(y*np.hanning(len(y))))**2;F=np.fft.rfftfreq(len(y),1/48000);j=(F>40)&(F<2400);d['cen']=float((A*F)[j].sum()/A[j].sum())
            i=np.where(ok&(abs(P-2100)<1))[0];d['mid']=[float(np.median(v[i])) for v in(U,db)]+[float(np.median(g['attack_s'][i])),float(np.ptp(c[i]))] if len(i) else None;o.append(d)
    json.dump(o,open(D+'/tt_%s%s.json'%(n,TAG),'w'));return o
if __name__=='__main__':
    o=main(*sys.argv[1:3]);print(sys.argv[2],TAG)
    for q in QN:
        v=[d for d in o if d['n']==q];print(' partial',q,'thr',[d['thr'] and round(d['thr']) for d in v],'| at 86 dB flow mL/s, Pa',[(round(d['lev']['86'][0]),round(d['lev']['86'][1])) if '86' in d['lev'] else None for d in v],'| at 2.1 kPa mL/s, dB, attack ms, width c',[tuple(round(x*(1e3 if j==2 else 1)) for j,x in enumerate(d['mid'])) if d['mid'] else None for d in v])
