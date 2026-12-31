"""One lip as an elastic half plate (or stretched membrane), held along the rim and, if present, at a support inside the cup; free along the opening. Ritz, first mode.
S: swept area int w/max; b: opening width int_edge w/max; m: mass per driven area int w^2/int w * max^-1; f: pitch at the same tissue. All relative to the plain rim, inner radius 8.25 mm."""
import numpy as np
from scipy.linalg import eigh
R=8.25;nu=.45;gx,gw=np.polynomial.legendre.leggauss(60)
def solve(kind,H=1e9,A=1e9,Rr=R,plate=True,deg=9):
    # walls: rim r<Rr, support y<H (above the opening), sides |x|<A
    a=min(Rr,A);X=[];Y=[];W=[]
    for t,w in zip(gx,gw):
        x=a*np.sin(t*np.pi/2);wx=w*a*np.pi/2*np.cos(t*np.pi/2);h=min(np.sqrt(Rr**2-x*x),H);X+=[x]*60;Y+=list(h*(gx+1)/2);W+=list(wx*gw*h/2)
    X,Y,W=map(np.array,(X,Y,W));p=2 if plate else 1
    import sympy as sp
    x,y=sp.symbols('x y');ph=(1-(x*x+y*y)/Rr**2)
    if H<Rr:ph*=(1-y/H)
    if A<Rr:ph*=(1-x*x/A**2)
    ph=ph**p;B=[(i,j) for i in range(0,deg,2) for j in range(deg) if i+j<deg];F=[];ed=[]
    D=[sp.lambdify((x,y),sp.diff(ph,*d) if d else ph,'numpy') for d in((),(x,),(y,),(x,x),(y,y),(x,y))];P0=[d(X,Y)*np.ones_like(X) for d in D]
    def mono(i,j,k,l):
        c=np.prod([i-s for s in range(k)])*np.prod([j-s for s in range(l)]) if i>=k and j>=l else 0;return c*(X/R)**max(i-k,0)*(Y/R)**max(j-l,0)/R**(k+l) if c else 0*X
    V=[[],[],[],[],[],[]]
    for i,j in B:
        m,mx,my,mxx,myy,mxy=[mono(i,j,*d) for d in((0,0),(1,0),(0,1),(2,0),(0,2),(1,1))];p0,px,py,pxx,pyy,pxy=P0
        for v,q in zip(V,(p0*m,px*m+p0*mx,py*m+p0*my,pxx*m+2*px*mx+p0*mxx,pyy*m+2*py*my+p0*myy,pxy*m+px*my+py*mx+p0*mxy)):v.append(q)
    V=[np.array(v) for v in V];g=lambda u,v:(u*W)@v.T;Mm=g(V[0],V[0])
    K=g(V[3],V[3])+g(V[4],V[4])+nu*(g(V[3],V[4])+g(V[4],V[3]))+2*(1-nu)*g(V[5],V[5]) if plate else g(V[1],V[1])+g(V[2],V[2])
    s=1/np.sqrt(np.diag(Mm));e,c=eigh(K*np.outer(s,s),Mm*np.outer(s,s)+1e-12*np.eye(len(B)));c=c[:,0]*s;w=c@V[0]
    xe=a*np.sin(gx*np.pi/2);we=gw*a*np.pi/2*np.cos(gx*np.pi/2);ew=D[0](xe,0*xe)*np.array([(xe/R)**i if j==0 else 0*xe for i,j in B]).T@c if False else D[0](xe,0*xe)*(np.array([(xe/R)**i*(j==0) for i,j in B]).T@c)
    k=np.sign(w.sum());w=w*k;ew=ew*k;mx=max(ew.max(),w.max());w/=mx;ew/=mx;I=w@W;return I,we@ew,(w*w)@W/I,e[0]**.5
if __name__=='__main__':
    for pl in(True,False):
        r=np.array(solve('',plate=pl));print('plate' if pl else 'membrane','plain rim: S per lip %.0f mm2, b %.1f mm, m %.2f'%tuple(r[:3]),'| basis check f %.4f'%(solve('',plate=pl,deg=11)[3]/r[3]))
        for n,kw in [('smaller rim R %.2f'%x,dict(Rr=x)) for x in(7.75,7.25,6.6)]+[('support above opening at %.1f mm'%x,dict(H=x)) for x in(7,6,5,4)]+[('supports at the sides, %.1f mm from centre'%x,dict(A=x)) for x in(7,6,5)]:
            q=np.array(solve('',plate=pl,**kw))/r;print('  %-44s S x%.2f  width x%.2f  S/width x%.2f  mass/area x%.2f  pitch x%.2f'%(n,q[0],q[1],q[0]/q[1],q[2],q[3]))
