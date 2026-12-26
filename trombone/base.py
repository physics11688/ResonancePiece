"""Baseline mouthpieces. b65 = estimate of a 6 1/2 AL: cup diameter 25.4 mm, volume 11.6 mL (measured on the mouthpiece of Boutin et al. 2013, hal-02470049, 25.3 mm),
throat .261 in = 6.63 mm (catalogue). Cup depth, backbore and length are assumptions. Then slide lengths for positions 1-7."""
import json,numpy as np,horn as T
ff=T.ff;D=T.D
def pk(mp,ext,n=9):
    r,l,R=T.full(mp,ext);f=np.arange(18.,620.,1.);p,_=T.peaks(f,abs(ff.zcurve(f,r,l,R)[0]));return p[:n]
if __name__=='__main__':
    mp=T.mpv([11.6,31.,3.315,6.,4.6,82.]);mp['bore'][-1]=(82.,6.2);json.dump(dict(mp=mp),open(D+'/b65.json','w'))
    p0=pk(mp,0);print('open peaks',p0.round(1),'cents re 4th',[round(1200*np.log2(a/p0[3]/((i+1)/4))) for i,a in enumerate(p0)],'cup power',round(mp['fit_vol'],2))
    E=[0.]
    for k in range(1,7):
        lo,hi=E[-1],E[-1]+400
        for _ in range(14):
            m=(lo+hi)/2;c=np.mean([1200*np.log2(pk(mp,m)[i]/p0[i]) for i in(2,3,4,5)]);lo,hi=(m,hi) if c>-100*k else (lo,m)
        E.append(round(m,1))
    print('slide extra tube mm',E,'= slide travel',[round(e/2) for e in E]);json.dump(dict(ext=E),open(D+'/data/slide.json','w'))
