"""summary of refl.py: air work against the Schilke backbore at each design's own best pitch and at equal pitch, open partials 2,3,4,5,6,8. rs.py REF FILES"""
import os,sys,numpy as np
A=sys.argv[1:];sys.argv=['refl.py']+A;os.environ.setdefault('QR','2,3,4,5,6,8')
import refl as R
if __name__=='__main__':
    P=R.P
    with R.Pool(4) as Q:o=Q.map(R.one,[(p,q) for p in P for q in R.QQ],chunksize=1)
    T={(p,q):r for p,q,_,r in o};g=np.arange(-60,31,5.)
    cur=lambda p,q,j:np.array([(lambda v:np.nan if v is None else v)(R.ev.at(T[p,q][j],c)) if len(T[p,q][j])>1 else np.nan for c in g])
    for p in P[1:]:
        D=[[np.nanmean(cur(p,q,j)-cur(P[0],q,j)) for j in range(3)] for q in R.QQ];B=[[np.nanmin(cur(p,q,j))-np.nanmin(cur(P[0],q,j)) for j in range(3)] for q in R.QQ]
        print('%-6s same pitch %.3f by partial %s | own best pitch %.3f %s'%(os.path.basename(p)[:-5],np.exp(np.nanmean(D)),np.exp(np.nanmean(D,1)).round(2),np.exp(np.nanmean(B)),np.exp(np.nanmean(B,1)).round(2)),flush=True)
