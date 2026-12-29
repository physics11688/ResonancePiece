"""Plate modes (Ritz, clamped at the rim, free along the opening) and the ledge points y>=H -> plate_H.txt for led.c"""
import sys;W='/tmp/claude-0/s/797265838617/scratchpad/';sys.path.insert(0,W+'why');import numpy as np
from scipy.linalg import eigh
R=8.25;nu=.45;gx,gw=np.polynomial.legendre.leggauss(40);deg=11;B=[(i,j) for i in range(0,deg,2) for j in range(deg) if i+j<deg]
def basis(x,y):
    x=x/R;y=y/R;p=1-x*x-y*y;o=[[] for _ in range(6)];pw=lambda v,n:v**n if n>=0 else 0*v
    for i,j in B:
        m=lambda a,b:(np.prod([i-s for s in range(a)] or [1])*np.prod([j-s for s in range(b)] or [1]))*pw(x,i-a)*pw(y,j-b)
        f=p*p;fx=-4*x*p;fy=-4*y*p;fxx=-4*p+8*x*x;fyy=-4*p+8*y*y;fxy=8*x*y
        for k,v in enumerate((f*m(0,0),fx*m(0,0)+f*m(1,0),fy*m(0,0)+f*m(0,1),fxx*m(0,0)+2*fx*m(1,0)+f*m(2,0),fyy*m(0,0)+2*fy*m(0,1)+f*m(0,2),fxy*m(0,0)+fx*m(0,1)+fy*m(1,0)+f*m(1,1))):o[k].append(v)
    return np.array(o)
def make(H,N=8,fn=None):
    X=[];Y=[];A=[]
    for t,w in zip(gx,gw):
        x=R*np.sin(t*np.pi/2);h=np.sqrt(R*R-x*x);X+=[x]*40;Y+=list(h*(gx+1)/2);A+=list(w*R*np.pi/2*np.cos(t*np.pi/2)*gw*h/2)
    X,Y,A=map(np.array,(X,Y,A));V=basis(X,Y);g=lambda u,v:(u*A)@v.T;M=g(V[0],V[0]);K=g(V[3],V[3])+g(V[4],V[4])+nu*(g(V[3],V[4])+g(V[4],V[3]))+2*(1-nu)*g(V[5],V[5]);s=1/np.sqrt(np.diag(M));e,c=eigh(K*np.outer(s,s),M*np.outer(s,s)+1e-13*np.eye(len(B)));c=(c*s[:,None])[:,:N]
    w=c.T@V[0];xe=R*np.sin(gx*np.pi/2);we=gw*R*np.pi/2*np.cos(gx*np.pi/2);ed=c.T@basis(xe,0*xe)[0]
    n=1/np.abs(ed).max(1)*np.sign(ed[:,20]+1e-30);w*=n[:,None];ed*=n[:,None];c=c*n;I=w@A;Mn=(w*w)@A;b=ed@we;f=np.sqrt(e[:N]/e[0]);mt=.459*I[0]/Mn[0]*1  # tissue mass per area giving modal mass per area .459
    P=[];d=.75;G=[(x,y) for x in np.arange(d/2,R,d) for y in np.arange(H+d/2,R,d) if x*x+y*y<R*R*.99] if H else []
    area=lambda:sum(2*d*d for _ in G);ph=c.T@basis(np.array([q[0] for q in G]),np.array([q[1] for q in G]))[0] if G else None
    with open(fn,'w') as o:
        o.write('%d %d\n'%(N,len(G)))
        for k in range(N):o.write('%.8g %.8g %.8g %.8g %.8g\n'%(f[k],(I[k]/Mn[k])/(I[0]/Mn[0]),b[k]/b[0],I[k]/I[0],1/(mt*Mn[k]*1e-6)))
        for k in range(len(G)):o.write('%.8g '%(2*d*d*1e-6)+' '.join('%.8g'%v for v in ph[:,k])+'\n')
    return f,area(),mt
if __name__=='__main__':
    for H in(0,4,5,6):
        for N in(1,8):
            r=make(H,N,W+'led/plate_%d_%d.txt'%(H,N))
            if N==8:print(H,'freq ratios',np.round(r[0],2),'ledge area per lip %.0f mm2'%r[1],'tissue %.2f kg/m2'%r[2])
