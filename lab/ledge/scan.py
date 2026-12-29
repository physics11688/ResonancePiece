"""Ledge that the lip can touch and leave, against no ledge (Bach 10, open). scan.py SET. Columns: partials 2 3 4 6 8."""
import sys,os,subprocess,tempfile;W='/tmp/claude-0/s/797265838617/scratchpad/';sys.path.insert(0,W+'len');import numpy as np,slide,play
from multiprocessing import Pool
M=play.M;QQ=(2,3,4,6,8);LV=(85,90,95)
def one(a):
    (H,g,ka,td,S,lip),q=a;fr=M.BB*2**((M.ETC[q]-M.OFF)/1200);hz=fr*np.geomspace(.28,1.0,34);PP=np.r_[np.arange(100,1600,150),np.arange(1800,6300,400)];t=tempfile.mktemp()
    open(t,'w').write('%s 2.302 %g 0.007 %g %g %g'%(lip,S,ka,td,g*1e-3))
    # plate file: contact points only when H
    r=subprocess.run([W+'led/led',W+'why/chk_m',t,W+'led/plate_%d_8.txt'%H],input='\n'.join('%g %g'%(p,h) for h in hz for p in PP),capture_output=True,text=True);os.remove(t)
    d=np.array([l.split() for l in r.stdout.split('\n') if l],float).reshape(len(hz),len(PP),10);c=1200*np.log2(np.maximum(d[:,:,3],1)/fr);ok=(d[:,:,4]>.9)&(d[:,:,2]>.05*d[:,:,0])&(abs(c)<(200 if q<6 else 150));db=20*np.log10(np.maximum(d[:,:,5],1e-9)/2e-5);wk=np.log(np.maximum(d[:,:,6]*d[:,:,0],1e-12))
    P0=2000+500*(q-2);j=np.argmin(abs(PP-P0));on=ok[:,j];thr=min([PP[ok[i]].min() for i in range(len(hz)) if ok[i].any()] or [np.nan])
    rows=[]
    for v in LV:
        o=[]
        for i in range(len(hz)):
            for k in range(len(PP)-1):
                if ok[i,k] and ok[i,k+1] and db[i,k]<=v<=db[i,k+1]:
                    s=(v-db[i,k])/(db[i,k+1]-db[i,k]+1e-9);L=lambda z:z[i,k]*(1-s)+z[i,k+1]*s;o.append((c[i,k]*(1-s)+c[i,k+1]*s,L(wk),hz[i]/fr,L(d[:,:,8]),L(d[:,:,9])));break
        rows.append(o)
    return dict(thr=thr,att=np.median(d[on,j,7]) if on.any() else np.nan,hold=on.sum()*1200*np.log2(1/.28)/33,rows=rows)
def at(o,c):
    r=[]
    for a,b in zip(o[:-1],o[1:]):
        if (a[0]-c)*(b[0]-c)<=0 and a[0]!=b[0] and b[2]/a[2]<1.09:s=(c-a[0])/(b[0]-a[0]);r.append([x+(y-x)*s for x,y in zip(a,b)])
    return min(r,key=lambda z:z[1]) if r else [np.nan]*5
LB='3.808 0.459 0.000189 1.85';SETS={'l':[(5,0,1e8,.3,4e-5,LB),(5,0,1e9,.03,4e-5,LB),(5,-.3,1e9,.03,4e-5,LB),(5,-.3,1e8,.3,4e-5,LB),(5,-.3,3e6,.3,4e-5,LB),(4,0,1e9,.03,4e-5,LB)],
 'g':[(5,0,1e7,.3,4e-5,LB),(5,.3,1e7,.3,4e-5,LB),(5,.6,1e7,.3,4e-5,LB),(5,1,1e7,.3,4e-5,LB),(5,2,1e7,.3,4e-5,LB)],
 'c':[(5,0,1e7,1.,4e-5,LB),(5,0,3e6,.3,4e-5,LB),(5,0,3e6,1.,4e-5,LB),(5,0,4e7,.3,4e-5,LB),(4,0,1e7,.3,4e-5,LB),(6,0,1e7,.3,4e-5,LB)],
 's':[(5,0,1e7,.3,2e-5,LB),(5,-.3,1e7,.3,4e-5,LB),(5,-.6,1e7,.3,4e-5,LB),(5,0,1e7,.3,4e-5,'3.0 0.65 0.000189 1.85'),(5,0,1e7,.3,4e-5,'3.808 0.459 0.000189 2.038')]}
if __name__=='__main__':
    C=SETS[sys.argv[1]];base=sorted({(0,0,0,0,c[4],c[5]) for c in C});A=base+C
    with Pool(4) as Q:R=Q.map(one,[(c,q) for c in A for q in QQ],chunksize=1)
    R={c:R[5*i:5*i+5] for i,c in enumerate(A)}
    for c in C:
        b=R[(0,0,0,0,c[4],c[5])];r=R[c];f=lambda v:' '.join('%+4.0f'%x if x==x else '   -' for x in v)
        w=[];sl=[];ct=[];ws=[]
        for x,y in zip(b,r):
            u=[]
            for i in range(3):
                if not x['rows'][i]:continue
                cc=min(x['rows'][i],key=lambda z:z[1])[0];p,q=at(x['rows'][i],cc),at(y['rows'][i],cc);u.append((100*(q[1]-p[1]),100*np.log(q[2]/p[2]),100*q[3],p[4]))
            u=np.array(u,float);m=np.nanmean(u,0) if len(u) and np.isfinite(u).any() else [np.nan]*4;w.append(m[0]);sl.append(m[1]);ct.append(m[2]);ws.append(m[3])
        print('H%d gap %+.1f ka %.0e tan %.1f S%2.0f %s'%(c[0],c[1],c[2],c[3],c[4]*1e6,c[5][:10]),'| att',f([100*np.log(y['att']/x['att']) for x,y in zip(b,r)]),'| thr',f([100*np.log(y['thr']/x['thr']) for x,y in zip(b,r)]),'| work',f(w),'| tissue',f(sl),'| hold',f([y['hold']-x['hold'] for x,y in zip(b,r)]),'| contact%',f(ct),'| bulge mm',' '.join('%.1f'%v for v in ws),flush=True)
