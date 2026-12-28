"""tone and pitch of the shapes in designs/; needs length/ih6.py and ../ev (see length/inh.py); env LAB_ABS = absolute path of lab/"""
import sys;N=sys.argv[1:];sys.argv=['x','r','0','-10','1.4','.05','0']
import ih6 as I,json,numpy as np;L=I.L;P=__import__('os').environ['LAB_ABS']+'/predict/designs/';f=np.arange(200.,4000.,10.)
def g(n):
    s=[tuple(q) for q in json.load(open(P+n+'.json'))['mp']['bore']];h,_=I.SL.fit(s);H=20*np.log10(abs(L.ff.zcurve(f,*L.full(dict(bore=s,br=[]),0,h))[1]));return H,I.F((s,[]))
H0,F0=g('B10')
for n in N:
    H,F=g(n);d=H-H0;b=[d[(f>=a)&(f<c)].mean() for a,c in((200,800),(800,1500),(1500,2500),(2500,4000))];print('%-7s mic per lip flow by band 200-800/-1500/-2500/-4000 Hz dB: %s | tone distance %.1f | 30-note error %.1f c (Bach 10 %.1f) slide %.0f | onset min %.1f'%(n,np.round(b,1),I.rms(F['t']-F0['t']),I.rms(F['e']),I.rms(F0['e']),F['d'][0],(F['S']-F0['S']).min()))
