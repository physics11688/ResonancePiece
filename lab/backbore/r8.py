"""cup, throat and backbore free together, from N10. r7.py init OUT N SEED | r7.py opt OUT N SEED. Limits: rim (first 1.6 mm) fixed, cup volume +-0.1 mL, throat 3.6-4.6 mm, 8th-4th <= +3 c, onset 6th >= -.6 dB, 8th >= 0"""
import sys,os,json,glob,time
W=os.path.dirname(os.path.abspath(__file__))+"/"
import numpy as np;from gen import *
mode,o,N,sd=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]);os.makedirs(W+o,exist_ok=True)
B=np.array(json.load(open(W+'qtl/newbb.json'))['mp']['bore']);FIX=os.environ['CUP']=='fix';KK=np.r_[3.5,5.5,7.5,9.2,K];G=np.exp(-.5*((KK[:,None]-KK[None])/7.)**2);G[:4]*=.8;G[:,:4]*=.8;Lc=np.linalg.cholesky(G+1e-6*np.eye(len(KK)))
Z=np.unique(np.r_[B[B[:,0]<16,0],np.arange(17.,87.,1.),87.3]);R0_=np.interp(Z,*B.T);zf=np.linspace(0,14,1401);vol=lambda r,z=None:np.trapezoid(np.pi*np.interp(zf,Z if z is None else z,r)**2,zf)/1000;V0=1.306
if FIX:Lc[:4]=0
def shp(d):
    r=R0_*np.exp(np.interp(Z,np.r_[0,1.6,KK],np.r_[0,0,d]));m=np.array([zmax(a) if a>12 else 99. for a in Z]);r=np.minimum(np.maximum(r,1.8),m);c=Z<9.5;r[c]=np.minimum.accumulate(r[c]);return [(float(a),float(x)) for a,x in zip(Z,r)]
def lim(s):
    r=np.array(s)[:,1];ok,q=good(dict(bore=s,br=[]),-9,-9,(-99,99))
    if q is None:return 9.
    return max(q[1]-3,0)/3+max(-.6-q[0][:,4].min(),0)/.3+max(-q[0][:,5].min(),0)/.3+max(-1-q[0][:,2:4].min(),0)/.3+max(abs(vol(r)-V0)-.02,0)*40+max(2*r.min()-4.6,0)*10
rng=np.random.default_rng(sd);sv=lambda n,s:json.dump(dict(mp=dict(bore=s,br=[])),open(W+o+'/%s%02d.json'%(o,n+20*sd),'w'))
if sd==0:
    s=shp(np.zeros(len(KK)));print('check start: volume %.3f, limit %.2f; reference limit %.2f'%(vol(np.array(s)[:,1]),lim(s),lim([(float(a),float(x)) for a,x in zip(Z,np.interp(Z,*np.array(json.load(open(D+'/bach15.json'))['mp']['bore']).T))])))
if mode=='init':
    n=t=0
    while n<N and t<4000:
        t+=1;s=shp(.10*Lc@rng.normal(size=len(KK)))
        if lim(s)<.5:sv(n,s);n+=1
    print(n,'of',t);sys.exit()
S={t:json.load(open(W+'s3_%s.json'%t)) for t in 'BAH'};zz=np.r_[3.,5.,7.,9.,np.arange(11.,87.4,3.)];lr=lambda m:np.log(np.interp(zz,*np.array(m).T));x0=lr(B)
F={}
for n in S['H']:
    p=[q for q in glob.glob(W+'[qrs]*/%s.json'%n)+glob.glob(W+'tol/%s.json'%n)+[D+'/%s.json'%n] if os.path.exists(q)]
    if p and n in S['A'] and n in S['B']:F[n]=json.load(open(p[0]))['mp']['bore']
nm=list(F);X=np.array([lr(F[n])-x0 for n in nm]);Y=np.array([np.concatenate([np.array(S[t][n]['w'],float).ravel() for t in 'BAH']) for n in nm]);Y=np.where(np.isfinite(Y),Y,.05);mu=Y.mean(0)
ker=lambda A,C:np.exp(-.5*((A[:,None]-C[None])**2).sum(-1)/.45**2)+.6*(A@C.T)
fit=lambda X,Y:np.linalg.solve(ker(X,X)+.06*np.eye(len(X)),Y-mu);al=fit(X,Y);J=lambda y:y.mean(-1)+.5*np.maximum(y+.01,0).max(-1)+.1*y.max(-1)
if sd==0:
    pr=np.array([mu+ker(X[i:i+1],np.delete(X,i,0))@fit(np.delete(X,i,0),np.delete(Y,i,0)) for i in range(len(X))])[:,0];print('designs',len(nm),'LOO mean corr %.2f note err %.3f'%(np.corrcoef(pr.mean(1),Y.mean(1))[0,1],np.sqrt(((pr-Y)**2).mean())))
    for k in [k for k in np.argsort(J(Y)) if abs(vol(*np.array(F[nm[k]]).T[::-1])-V0)<.025][:8]:
        b=np.array(F[nm[k]]);_,q=good(dict(bore=F[nm[k]],br=[]),-9,-9,(-99,99));print('%-7s mean %s = %.3f worst %s 8-4 %+.0f on6 %.1f on8 %.1f throat %.2f cup %+.2f mL'%(nm[k],np.exp(Y[k].reshape(3,12).mean(1)).round(3),np.exp(Y[k].mean()),np.exp(Y[k].reshape(3,12).max(1)).round(3),q[1],q[0][:,4].min(),q[0][:,5].min(),2*b[:,1].min(),vol(b[:,1],b[:,0])-V0))
for r in range(N):
    def ev(d):
        s=shp(d);y=(mu+ker((lr(s)-x0)[None],X)@al)[0];return J(y)+.15*lim(s),y,s
    d=.05*Lc@rng.normal(size=len(KK));c=ev(d);sg=.05;t0=time.time()
    while time.time()-t0<14:
        e=d+sg*Lc@rng.normal(size=len(KK))
        if abs(e).max()>.3:continue
        q=ev(e)
        if q[0]<c[0]:d,c=e,q;sg=min(sg*1.3,.1)
        else:sg=max(sg*.93,.004)
    sv(r,c[2]);print(o,r+20*sd,'pred %.3f worst %.3f lim %.2f throat %.2f'%(np.exp(c[1].mean()),np.exp(c[1].max()),lim(c[2]),2*np.array(c[2])[:,1].min()),flush=True)
