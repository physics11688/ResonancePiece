"""equal-loudness score, 85/90/95 dB: air flow, mouth pressure, their product, spread over the register, pitch, residue. score.py LIP file.json ..."""
import os,sys,json,numpy as np
T=sys.argv[1]
if T!='B':os.environ['TM_LIP']={'A':'3.808,0.459,0.000189,2.038,0,0,2.302','H':'3.0,0.65,0.000189,1.85,0,0,2.302'}[T]
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));sys.path.insert(0,D);W=os.getcwd()
import airopt as A
from multiprocessing import Pool
def rd(p):return json.load(open(p))['mp']
def summ(e,r):
    v=np.log(e[0]/r[0]);m=np.nanmean(v,(0,2));q=np.nanmean(v,2).sum(-1)            # m: partial x (flow, pressure)
    S=(e[3]-r[3])[:,:6];pit=(e[1]-r[1]);miss=int(np.isnan(e[0]).sum()-np.isnan(r[0]).sum())//2
    ap=np.log(np.nanmean(np.exp(np.log(e[0]).sum(-1)),2)) if 0 else np.nanmean(np.log(e[0]).sum(-1),2)   # log air power per note
    return dict(flow=float(np.exp(np.nanmean(v[...,0]))),p=float(np.exp(np.nanmean(v[...,1]))),pow=float(np.exp(np.nanmean(v.sum(-1)))),powq=np.exp(m.sum(1)).round(3).tolist(),flowq=np.exp(m[:,0]).round(3).tolist(),pq=np.exp(m[:,1]).round(3).tolist(),worst=float(np.exp(np.nanmax(q))),res8=float(S[:,5].mean()),res6=float(S[:,4].mean()),oct8=float(pit[0,5]-pit[0,2]),miss=miss)
if __name__=='__main__':
    F=sys.argv[2:];M=[rd(D+'/bach15.json')]+[rd(p) for p in F]
    os.chdir(W)
    with Pool(4) as P:E=P.map(A.ev,M,chunksize=1)
    o={}
    for p,e in zip(F,E[1:]):
        n=os.path.basename(p)[:-5];s=o[n]=summ(e,E[0]);print('%-14s air %.3f press %.3f POWER %.3f | power by partial %s | worst %.2f | res6 %+.1f res8 %+.1f dB | 8-4 %+.0f c | miss %d'%(n,s['flow'],s['p'],s['pow'],s['powq'],s['worst'],s['res6'],s['res8'],s['oct8'],s['miss']),flush=True)
    json.dump(o,open(W+'/sc_%s_%s.json'%(T,os.environ.get('OUT','x')),'w'))
