"""op.py init|opt OUT N SEED: backbore (from 8.6 mm) free, cup = bach15 exactly. Objective: soft work, three lips; limits: pitch 8th-4th -4..+3 c, onset 6th >= -.6, 8th >= -.1 dB, tone <= TONE dB, every partial <= 6 c, wall."""
import sys,os,json,glob,time
W=os.path.dirname(os.path.abspath(__file__))+'/';mode,o,N,sd=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]);TONE=float(os.environ.get('TONE','1.0'))
sys.path.insert(0,W);import numpy as np;from gen import *
os.makedirs(W+o,exist_ok=True);rd=lambda p:np.array(json.load(open(p))['mp']['bore']);B=rd(D+'/bach15.json')
Z=np.unique(np.r_[B[B[:,0]<16,0],np.arange(9.,17.,1.),np.arange(17.,87.,1.),87.3]);Rb=np.interp(Z,*B.T);KK=np.r_[10.,12.,14.5,17.,20.,23.,26.,30.,34.,38.,42.,46.,50.,55.,60.,65.,70.,75.,80.,87.3];zz=np.r_[9.5,10.5,12,np.arange(14.,87.4,3.)]
G=np.exp(-.5*((KK[:,None]-KK[None])/6.)**2);Lc=np.linalg.cholesky(G+1e-6*np.eye(len(KK)));wm=np.array([zmax(a) if a>12 else 99. for a in Z])
def shp(d,b=None):
    r=(Rb if b is None else b)*np.exp(np.interp(Z,np.r_[0,8.6,KK],np.r_[0,0,d]));r=np.minimum(np.maximum(r,1.8),wm);r[Z<=8.6]=Rb[Z<=8.6];return [(float(a),float(x)) for a,x in zip(Z,r)]
FQ=np.arange(30.,3000.,30.)
def tones(s):
    out=[]
    for k in KS:
        C,_=L.lin(dict(bore=s,br=[]),keys=[k]);r,l,R=L.full(dict(bore=s,br=[]),k);H=20*np.log10(abs(L.ff.zcurve(np.arange(100.,3000.,20.),r,l,R)[1]))
        for q in(2,3,4,5,6,8):
            fr=L.M.BB*2**((C[0,list(L.M.NS).index(q)]+L.M.ETC[q]-100*L.M.FING[k][2]-L.M.OFF)/1200);x=np.interp(fr*np.arange(1,int(2900//fr)+1)[:8],np.arange(100.,3000.,20.),H);out.append(x)
    return out
T0=tones([tuple(q) for q in B])
def tone(s):
    d=[x[:min(len(x),len(y))]-y[:min(len(x),len(y))] for x,y in zip(tones(s),T0)];return float(np.sqrt(np.concatenate([(v-v.mean())**2 for v in d]).mean()))
def lim(s,full=False):
    ok,q=good(dict(bore=s,br=[]),-9,-9,(-99,99))
    if q is None:return 9.
    C=lin(dict(bore=s,br=[]))[0]-R0[0];C=C-C[:,1:4].mean(1)[:,None];t=tone(s)
    v=max(q[1]-float(os.environ.get('PM','3')),0)/3+max(-4-q[1],0)/3+max(-float(os.environ.get('R6','.6'))-q[0][:,4].min(),0)/.3+max(-.1-q[0][:,5].min(),0)/.3+max(-1-q[0][:,2:4].min(),0)/.3+max(t-TONE,0)/.3+max(abs(C).max()-float(os.environ.get('CM','6')),0)/4
    return (v,q[1],q[0][:,4].min(),q[0][:,5].min(),t) if full else v
rng=np.random.default_rng(sd);sv=lambda n,s:json.dump(dict(mp=dict(bore=s,br=[])),open(W+o+'/%s%02d.json'%(o,n+20*sd),'w'))
if __name__=='__main__':
    if mode=='init':
        bs=[Rb]+[np.interp(Z,*rd(W+p).T) for p in('../ev/SC_366.json','../ev/B117_366.json','../abc/sfC/sfC01.json','../abc/sfA/sfA01.json')];n=t=0
        while n<N and t<3000:
            t+=1;w=rng.dirichlet(np.ones(5)*.6);b=np.exp(sum(a*np.log(x) for a,x in zip(w,bs)));s=shp(.08*Lc@rng.normal(size=len(KK)),b)
            if lim(s)<1.5:sv(n,s);n+=1
        print(n,'of',t);sys.exit()
    S={t:json.load(open(W+'sf_%s.json'%t)) for t in 'BAH'};lr=lambda m:np.log(np.interp(zz,*np.array(m).T));x0=lr(B);F={}
    for n in S['H']:
        p=[q for q in glob.glob(W+'*/%s.json'%n)+glob.glob(W+'../ev/%s.json'%n)+glob.glob(W+'../abc/s*/%s.json'%n)+[D+'/%s.json'%n] if os.path.exists(q)]
        if p and n in S['A'] and n in S['B']:F[n]=rd(p[0]).tolist()
    nm=list(F);X=np.array([lr(F[n])-x0 for n in nm]);Y=np.array([np.concatenate([(np.array(S[t][n]['soft'],float)-np.array(S[t]['bach15']['soft'],float)).ravel() for t in 'BAH']) for n in nm]);Y=np.where(np.isfinite(Y),Y,.3);mu=np.zeros(36)
    ker=lambda A,C:np.exp(-.5*((A[:,None]-C[None])**2).sum(-1)/.45**2)+.6*(A@C.T)
    def fit(X,Y):
        return np.linalg.solve(ker(X,X)+.12*np.eye(len(X)),Y)
    al=fit(X,Y);J=lambda y:y.mean(-1)+.4*np.maximum(y-.0,0).max(-1)+.05*y.max(-1)
    if sd==0:
        pr=np.array([ker(X[i:i+1],np.delete(X,i,0))@fit(np.delete(X,i,0),np.delete(Y,i,0)) for i in range(len(X))])[:,0];print('designs',len(nm),'LOO mean corr %.2f rms mean %.3f note err %.3f'%(np.corrcoef(pr.mean(1),Y.mean(1))[0,1],np.sqrt(((pr-Y).mean(1)**2).mean()),np.sqrt(((pr-Y)**2).mean())));R=[]
        for k in range(len(nm)):
            v=lim([tuple(q) for q in F[nm[k]]],True);R.append((J(Y[k])+.1*(v[0] if v!=9. else 9),k,v))
        for _,k,v in sorted(R,key=lambda a:a[0])[:9]:print('%-7s soft %s = %.3f worst %s | limit %.2f 8-4 %+.0f on6 %.1f on8 %.1f tone %.2f'%(nm[k],np.exp(Y[k].reshape(3,12).mean(1)).round(3),np.exp(Y[k].mean()),np.exp(Y[k].reshape(3,12).max(1)).round(2),*v))
    st=[np.interp(KK,zz,x) for x in X[np.argsort(J(Y))[:12]]]
    for r in range(N):
        def ev(d):
            s=shp(d);y=(ker((lr(s)-x0)[None],X)@al)[0];return J(y)+.15*lim(s),y,s
        d=st[rng.integers(len(st))]*rng.uniform(.2,1)+.04*Lc@rng.normal(size=len(KK));c=ev(d);sg=.05;t0=time.time()
        while time.time()-t0<22:
            e=d+sg*Lc@rng.normal(size=len(KK))
            if abs(e).max()>.45:continue
            q=ev(e)
            if q[0]<c[0]:d,c=e,q;sg=min(sg*1.3,.1)
            else:sg=max(sg*.94,.004)
        sv(r,c[2]);print(o,r+20*sd,'pred %.3f worst %.3f lim %.2f throat %.2f'%(np.exp(c[1].mean()),np.exp(c[1].max()),lim(c[2]),2*np.array(c[2])[:,1].min()),flush=True)
