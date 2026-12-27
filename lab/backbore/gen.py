"""designs around a base; limits (note onset, pitch, wall) are checked linearly before any playing test"""
import sys,os,json,numpy as np
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));sys.path.insert(0,D);import lab as L
K=np.array((10.7,14.,18.,22.,26.,30.,35.,40.,45.,50.,55.,60.,65.,70.,75.,80.,87.3));Q=[list(L.M.NS).index(q) for q in(2,3,4,5,6,8)];KS=[0,3]
def zmax(z):return min(6.,4.87+(87.3-z)*.025-1.) if 62<z<84 else (6. if z<=62 else 4.87-.70)          # wall 1.0 mm in the shank, 0.70 at the tip
def shape(b,d,hold=8.6):
    b=np.array(b,float);z=np.unique(np.r_[b[b[:,0]<16,0],np.arange(17.,87.,1.),87.3]);r=np.interp(z,*b.T)*np.exp(np.interp(z,np.r_[0,hold,K],np.r_[0,0,d]))
    r=np.array([min(max(x,1.83),zmax(a)) if a>hold else x for a,x in zip(z,r)]);return [(float(a),float(x)) for a,x in zip(z,r)]
def helm(pos,f0,V,t=3.):
    nr=1.
    for _ in range(40):nr=np.sqrt((2*np.pi*f0/L.ff.C)**2*(t+1.2*nr)*1e-3*V*1e-6/np.pi)*1e3
    return ['helm',float(pos),float(nr),t,1,float(V)]
def lin(mp):C,Z=L.lin(dict(bore=[tuple(q) for q in mp['bore']],br=[tuple(q) for q in mp['br']]),keys=KS);return C[:,Q],Z[:,Q],L.RES[:,Q].copy()
R0=lin(json.load(open(D+'/bach15.json'))['mp'])
def good(mp,r8=0.,rm=-.8,pc=(-1.,12.)):
    try:C,Z,S=lin(mp)
    except Exception:return False,None
    d=S-R0[2];o=(C[0,5]-C[0,2])-(R0[0][0,5]-R0[0][0,2]);c=C-R0[0];c=c-c[:,1:5].mean(1)[:,None]
    return bool(np.isfinite(S).all() and d[:,5].min()>=r8 and d[:,2:].min()>=rm and pc[0]<=o<=pc[1] and abs(c[:,:5]).max()<12),(d,o)
