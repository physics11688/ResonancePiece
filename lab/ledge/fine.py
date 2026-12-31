"""Pressed-in ledge with the rest opening of the lips free: does it do more than the player closing the lips? fine.py Q. Best over opening h0 and lip tuning, same pitch as no-ledge optimum."""
import sys,os,subprocess,tempfile;W='/tmp/claude-0/s/797265838617/scratchpad/';sys.path.insert(0,W+'len');import numpy as np,slide,play
from multiprocessing import Pool
M=play.M;q=int(sys.argv[1]);fr=M.BB*2**((M.ETC[q]-M.OFF)/1200);H0=(.05,.1,.15,.19,.25,.32,.4);hz=fr*np.geomspace(.45,1.0,36);PP=np.r_[np.arange(100,1500,100),np.arange(1500,5001,250)]
def run(a):
    H,g,ka,td,h0=a;t=tempfile.mktemp();open(t,'w').write('3.808 0.459 %g 1.85 2.302 4e-5 0.007 %g %g %g'%(h0*1e-3,ka,td,g*1e-3))
    r=subprocess.run([W+'led/led',W+'why/chk_m',t,W+'led/plate_%d_8.txt'%H],input='\n'.join('%g %g'%(p,h) for h in hz for p in PP),capture_output=True,text=True);os.remove(t)
    d=np.array([l.split() for l in r.stdout.split('\n') if l],float).reshape(len(hz),len(PP),10);c=1200*np.log2(np.maximum(d[:,:,3],1)/fr);ok=(d[:,:,4]>.9)&(d[:,:,2]>.05*d[:,:,0])&(abs(c)<150);db=20*np.log10(np.maximum(d[:,:,5],1e-9)/2e-5);wk=np.log(np.maximum(d[:,:,6]*d[:,:,0],1e-12));o=[]
    for v in(85,92):
        for i in range(len(hz)):
            for k in range(len(PP)-1):
                if ok[i,k] and ok[i,k+1] and db[i,k]<=v<=db[i,k+1]:s=(v-db[i,k])/(db[i,k+1]-db[i,k]+1e-9);z=lambda x:x[i,k]*(1-s)+x[i,k+1]*s;o.append((v,z(c),z(wk),z(d[:,:,7]),z(d[:,:,0]),d[i,k,9]));break
    thr=min([PP[ok[i]].min() for i in range(len(hz)) if ok[i].any()] or [np.nan]);return thr,o
def at(o,v,c):
    o=[x for x in o if x[0]==v];r=[]
    for a,b in zip(o[:-1],o[1:]):
        if (a[1]-c)*(b[1]-c)<=0 and a[1]!=b[1] and abs(a[1]-b[1])<80:s=(c-a[1])/(b[1]-a[1]);r.append([x+(y-x)*s for x,y in zip(a,b)])
    return min(r,key=lambda z:z[2]) if r else None
C=[(0,0,0,0),(5,0,1e7,.3),(5,-.3,1e7,.3),(5,-.6,1e7,.3),(5,-1.,1e7,.3),(4,-.6,1e7,.3),(5,-.6,1e7,1.),(5,-.6,3e6,.3)]
if __name__=='__main__':
    with Pool(4) as Q:R=Q.map(run,[c+(h,) for c in C for h in H0],chunksize=1)
    R={c:R[len(H0)*i:len(H0)*(i+1)] for i,c in enumerate(C)}
    cc={v:np.median([x[1] for t,o in R[C[0]] for x in o if x[0]==v] or [np.nan]) for v in(85,92)}
    print('partial',q,'target pitch',cc)
    for c in C:
        s=[]
        for v in(85,92):
            a=[(at(o,v,cc[v]),h) for (t,o),h in zip(R[c],H0)];a=[(x[2],h,x[3],x[4]) for x,h in a if x]
            if a:
                b=min(a);n=[x for x in a if x[1]==.19];s.append('%d dB: best work %+.3f at h0 %.2f att %.0f ms P %.0f (h0 .19: %s)'%(v,b[0],b[1],b[2],b[3],'%+.3f'%n[0][0] if n else '-'))
            else:s.append('%d dB: none'%v)
        print('  H%d press %.1f ka %.0e tan %.1f'%(c[0],-c[1],c[2],c[3]),'| thr by h0',' '.join('%4.0f'%t for t,_ in R[c]),'|',' | '.join(s),flush=True)
