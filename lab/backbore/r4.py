"""next round: GP per note and lip on the backbore changes; minimise mean air work + penalty for the predicted worst note; limits: 8th-4th <= +3 c, onset 6th >= -.6 dB, 8th >= 0. r4.py OUTDIR N SEED PITCHMAX R6MIN"""
import sys,json,os,glob,numpy as np;from gen import *
W=os.path.dirname(os.path.abspath(__file__))+'/';o,N,sd,pm,r6=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]);os.makedirs(W+o,exist_ok=True)
b=json.load(open(D+'/Q1.json'))['mp']['bore'];zz=np.arange(10.,87.4,3.);lr=lambda m:np.log(np.interp(zz,*np.array(m).T))
S={t:json.load(open(W+'s3_%s.json'%t)) for t in 'BAH'};nm=[n for n in S['H'] if n in S['B'] and n in S['A']];F={}
for n in nm:
    p=[q for q in glob.glob(W+'r*/%s.json'%n)+[D+'/%s.json'%n] if os.path.exists(q)][0];F[n]=json.load(open(p))['mp']['bore']
x0=lr(b);X=np.array([lr(F[n])-x0 for n in nm]);Y=np.array([np.r_[[np.array(S[t][n]['w']).ravel() for t in 'BAH']].ravel() for n in nm]);Y=np.where(np.isfinite(Y),Y,.05)
ker=lambda A,C:np.exp(-.5*((A[:,None]-C[None])**2).sum(-1)/.45**2)+.6*(A@C.T)
mu=Y.mean(0);Kn=ker(X,X);bs=None
def fit(X,Y,n=.06):return np.linalg.solve(ker(X,X)+n*np.eye(len(X)),Y-mu)
pr=np.array([mu+ker(X[i:i+1],np.delete(X,i,0))@fit(np.delete(X,i,0),np.delete(Y,i,0)) for i in range(len(X))])[:,0]
print('designs',len(nm),'leave-one-out: mean corr %.2f, single note rms err %.3f, worst-note corr %.2f'%(np.corrcoef(pr.mean(1),Y.mean(1))[0,1],np.sqrt(((pr-Y)**2).mean()),np.corrcoef(pr.max(1),Y.max(1))[0,1]))
al=fit(X,Y);J=lambda y:y.mean(-1)+.5*np.maximum(y-.0,0).max(-1)+.1*y.max(-1)
i=np.argsort(J(Y))[:8]
for k in i:
    m=dict(bore=F[nm[k]],br=[]);_,q=good(m);print(nm[k],'mean B/A/H',np.exp(Y[k].reshape(3,12).mean(1)).round(3),'worst',np.exp(Y[k].reshape(3,12).max(1)).round(3),'8-4 %+.0f on6 %.1f on8 %.1f'%(q[1],q[0][:,4].min(),q[0][:,5].min()))
rng=np.random.default_rng(sd);G=np.exp(-.5*((K[:,None]-K[None])/7.)**2);Lc=np.linalg.cholesky(G+1e-6*np.eye(len(K)))
def lims(m):
    ok,q=good(m,-9,-9,(-99,99))
    if q is None:return 9.
    return max(q[1]-pm,0)/3+max(r6-q[0][:,4].min(),0)/.3+max(-q[0][:,5].min(),0)/.3+max(-1.-q[0][:,2:4].min(),0)/.3
P=[(np.zeros(len(K)),None)];out=[]
def ev(d):
    s=shape(b,d);x=(lr(s)-x0)[None];y=(mu+ker(x,X)@al)[0];return J(y)+.0+.02*0+ .15*lims(dict(bore=s,br=[])),y,s
import time
R=[]
for r in range(N):
    t0=time.time();d=.06*Lc@rng.normal(size=len(K));c=ev(d);sg=.05
    while time.time()-t0<float(os.environ.get('SEC','6')):
        e=d+sg*Lc@rng.normal(size=len(K));
        if abs(e).max()>.28:continue
        q=ev(e)
        if q[0]<c[0]:d,c=e,q;sg=min(sg*1.3,.1)
        else:sg=max(sg*.93,.004)
    R.append((c[0],r));json.dump(dict(mp=dict(bore=c[2],br=[])),open(W+o+'/%s%02d.json'%(o,r+100*0+sd*20),'w'));print(o,r+sd*20,'pred %.3f worst %.3f lim %.2f'%(np.exp(c[1].mean()),np.exp(c[1].max()),lims(dict(bore=c[2],br=[]))),flush=True)
