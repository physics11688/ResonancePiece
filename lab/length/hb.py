"""12+12 randomly altered horns: v1, w1 and Schilke 16C4 backbore against Bach 10. env DS=v1.json"""
import sys;sys.argv=['x','horn','12'];import horns as H,numpy as np;D=__import__('os').environ['DS'].rsplit('/',1)[0]
H.D={k:H.rd(D+'/%s.json'%f) for k,f in dict(bach='B10',SC='SC',v1='v1',w1='w1').items()}
if __name__=='__main__':
    with H.Pool(4) as Q:R=[o for a,o in Q.map(H.h1,[(s,.03,c) for c,b in((.2,1),(.5,100)) for s in range(b,b+12)],chunksize=1)]
    for k in('SC','v1','w1'):
        d=np.array([o[k][0]-o['bach'][0] for o in R]);s=[(o[k][1]-o['bach'][1]).min() for o in R];print(k,'pitch error minus Bach 10: mean %.2f, range %.2f..%.2f, better in %d of %d | worst onset change: median %.2f, worst %.2f dB'%(d.mean(),d.min(),d.max(),(d<0).sum(),len(d),np.median(s),min(s)))
