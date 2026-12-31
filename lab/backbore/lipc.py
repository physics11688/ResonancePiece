"""C: the lip in the centre. For each note at 90 dB: air work as a function of the lip tuning. best = least work; soft = mean work when the lip is anywhere within +-60 cents of its best tuning;
width = cents of lip tuning that keep the work within 15 % of the best. lipc.py LIP file.json ... (fingerings 0 1 12 13)"""
import os,sys,json,tempfile,numpy as np
T=sys.argv[1]
if T!='B':os.environ['TM_LIP']={'A':'3.808,0.459,0.000189,2.038,0,0,2.302','H':'3.0,0.65,0.000189,1.85,0,0,2.302'}[T]
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));sys.path.insert(0,D);W=os.getcwd()
from multiprocessing import Pool
KS=(0,2,3,5);QQ=(2,3,4,5,6,8)
def ev(a):
    mp,k=a;import lab as L,play;tm=play.tm;M=L.M;ff=L.ff;mp=dict(bore=[tuple(q) for q in mp['bore']],br=[tuple(q) for q in mp['br']]);C,_=L.lin(mp,keys=[k]);f=np.arange(30.,6400.,2.);o=[]
    with tempfile.TemporaryDirectory() as d:
        r,l,R=L.full(mp,k);Y,H=ff.zcurve(f,r,l,R);b=d+'/m';play.modes(f,Y,H,r,l,R,b)
        for q in QQ:
            fr=M.BB*2**((C[0,list(M.NS).index(q)]+M.ETC[q]-100*M.FING[k][2]-M.OFF)/1200);g=tm.play_map(b,b+'m',P=(200,6200,16),HZ=(fr*.55,fr*1.1,60),dur=.25,dt=1/96000)
            ok=(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(1200*np.log2(np.maximum(g['f0_hz'],1)/fr))<150);db=20*np.log10(np.maximum(g['mic_rms_pa'],1e-9)/2e-5);U=g['mean_flow_m3_s']*1e6;P=g['mouth_pa'];hz=g['lip_hz'];u=np.unique(hz);w=np.full((len(u),3),np.nan)
            for i,h in enumerate(u):
                j=np.where((hz==h)&ok)[0];j=j[np.argsort(P[j])]
                for x,y in zip(j[:-1],j[1:]):
                    if db[x]<=90<=db[y] and P[y]-P[x]<401:t=(90-db[x])/(db[y]-db[x]+1e-9);a=U[x]+t*(U[y]-U[x]);p=P[x]+t*(P[y]-P[x]);w[i]=a*p,a,p;break
            if np.isfinite(w[:,0]).sum()<3:o.append([np.nan]*5);continue
            i=int(np.nanargmin(w[:,0]));c=1200*np.log2(u/u[i]);n=abs(c)<=60;v=np.where(np.isfinite(w[n,0]),w[n,0],3*w[i,0]);s=np.where(w[:,0]<=1.15*w[i,0])[0];a=b2=i
            while a-1 in s:a-=1
            while b2+1 in s:b2+=1
            o.append([w[i,0],float(np.mean(np.minimum(v,3*w[i,0]))),c[b2]-c[a]+1200*np.log2(u[1]/u[0]),w[i,1],w[i,2]])
    return o
if __name__=='__main__':
    F=[D+'/bach15.json']+sys.argv[2:];J=[(json.load(open(p))['mp'],k) for p in F for k in KS]
    with Pool(4) as P:E=np.array(P.map(ev,J,chunksize=1),float).reshape(len(F),len(KS),len(QQ),5)
    os.chdir(W);np.save('lipc_%s_%s.npy'%(T,os.environ.get('OUT','x')),E);g=lambda v,ax=None:np.exp(np.nanmean(np.log(v),ax))
    for p,e in zip(F[1:],E[1:]):
        r=e/E[0];print('%s %-14s best %.3f soft %.3f | soft by partial %s | worst note soft %.2f best %.2f | air %.3f press %.3f | lip width x%.2f by partial %s | lost %d'%(T,os.path.basename(p)[:-5],g(r[...,0]),g(r[...,1]),g(r[...,1],0).round(2),np.nanmax(r[...,1]),np.nanmax(r[...,0]),g(r[...,3]),g(r[...,4]),g(r[...,2]),g(r[...,2],0).round(2),int((np.isnan(e[...,0])&~np.isnan(E[0][...,0])).sum())),flush=True)
