"""Rotary shutter: thin flow (Hele-Shaw) in the rear recess, fed by the deep notch of the front where the two overlap. Prints resistance against rotation."""
import numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sl
MU=1.86e-5
def res(ov,R1=4.86,RB=6.1,RA=6.8,span=76.,h=.15e-3,nr=60,dt=.5):
    """recess: r R1..RA, angle 0..span; notch overlaps angle 0..ov, r>RB. Returns Pa s/m3"""
    lr=np.linspace(np.log(R1),np.log(RA),nr);dl=lr[1]-lr[0];nt=int(span/dt);d=np.radians(dt);r=np.exp(lr);T=(np.arange(nt)+.5)*dt
    P=np.full((nr,nt),np.nan);P[0]=0;P[np.ix_(r>=RB,T<ov)]=1
    idx=np.arange(nr*nt).reshape(nr,nt);a,b,g=[],[],[]
    w=np.ones(nr);w[-1]=.5                       # half cell at the outer wall
    for A,B,c in((idx[:-1],idx[1:],np.full((nr-1,nt),d/dl)),(idx[:,:-1],idx[:,1:],np.outer(w*dl/d,np.ones(nt-1)))):a+=[A.ravel()];b+=[B.ravel()];g+=[c.ravel()]
    a,b,g=map(np.concatenate,(a,b,g));N=nr*nt;L=sp.coo_matrix((np.r_[g,g,-g,-g],(np.r_[a,b,a,b],np.r_[a,b,b,a])),(N,N)).tocsr()
    p=P.ravel();k=~np.isnan(p);x=np.where(k,p,0);x[~k]=sl.spsolve(L[~k][:,~k],-L[~k][:,k]@p[k]);q=-(L@x)[idx[0]].sum()   # flow into the bore
    return 12*MU/(h**3*q)
if __name__=='__main__':
    print('check, full overlap over the whole span: %.3e, formula %.3e'%(res(76.),6*MU*np.log(6.1/4.86)/(np.pi*(.15e-3)**3)*360/76))
    for o in(2,4,6,8,10,12,14,16,20,24,28,32,40,48,52,56,60):R=res(o);print('overlap %2d deg: R %.2e  = %.0f %% of standard strength'%(o,R,100*3.45e7/R))
