import sys;N=sys.argv[1:];sys.argv=['x','r','0','-10','1.4','.05','0']
import ih6 as I,json,numpy as np;L=I.L;f=np.arange(200.,8000.,10.)
def g(n):
    s=[tuple(q) for q in json.load(open('/tmp/claude-0/s/797265838617/scratchpad/pred/d/%s.json'%n))['mp']['bore']];h,_=I.SL.fit(s);return 20*np.log10(abs(L.ff.zcurve(f,*L.full(dict(bore=s,br=[]),0,h))[1]))
b=g('B10')
for n in N:d=g(n)-b;print(n,[round(float(d[(f>=a)&(f<a+1000)].mean()),1) for a in range(1000,8000,1000)],'dB per 1 kHz band from 1 kHz')
