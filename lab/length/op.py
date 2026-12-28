"""op.py init|opt OUT N SEED. Free: cup shape at fixed volume (rim 1.6 mm fixed), throat, backbore, length (-13..+6 mm, taken between 10 and 60 mm). Slide set. Limits: 8th-4th -PM..+PM c, 6th-3rd +-6, all partials 7 c, onset 6th -.6, 8th -.1, 3rd-5th -1 dB, tone 1 dB, wall."""
import sys,os,json,glob,time
W=os.path.dirname(os.path.abspath(__file__))+'/';mode,o,N,sd=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]);E_=lambda k,v:float(os.environ.get(k,v));PM=E_('PM',3);TONE=E_('TONE',1);FIXCUP=E_('FIXCUP',0);SEC=E_('SEC',26);RMIN=E_('RMIN',1.8)
sys.path.insert(0,W);import numpy as np,slide as SL
L=SL.L;D=SL.D;Q=[list(L.M.NS).index(q) for q in(2,3,4,5,6,8)];KS=[0,3];B=np.array(SL.B0);os.makedirs(W+o,exist_ok=True)
Z=np.unique(np.r_[B[B[:,0]<9.,0],np.arange(9.,17.,.5),np.arange(17.,87.,1.),87.3]);Rb=np.interp(Z,*B.T);KC=np.r_[3.2,4.8,6.4,8.];KB=np.r_[10.,12.,14.5,17.,20.,23.,26.,30.,34.,38.,42.,46.,50.,55.,60.,65.,70.,75.,80.,87.3];nC,nB=len(KC),len(KB)
g_=lambda K,s:np.linalg.cholesky(np.exp(-.5*((K[:,None]-K[None])/s)**2)+1e-6*np.eye(len(K)));LC,LB=g_(KC,2.5),g_(KB,6.)
wm=np.array([min(6.,4.87+(87.3-a)*.025-1.) if 62<a<84 else (99. if a<12 else (6. if a<=62 else 4.17)) for a in Z])
zf=np.linspace(0,14,701);vol=lambda z,r:np.trapezoid(np.pi*np.interp(zf,z,r)**2,zf)/1000;V0=vol(*B.T);bump=np.interp(Z,[0,1.6,5,8,10],[0,0,1,1,0])
def shp(x):
    dc,db,dl=x[:nC]*(0 if FIXCUP else 1),x[nC:nC+nB],x[-1];z=np.interp(Z,[0,10,60,87.3],[0,10,60+dl,87.3+dl])
    r=Rb*np.exp(np.interp(Z,np.r_[0,1.6,KC,KB],np.r_[0,0,dc,db]));r=np.minimum(np.maximum(r,RMIN),wm);c=Z<=9.;s=0.
    if FIXCUP:r[Z<=8.6]=Rb[Z<=8.6]
    else:
        for _ in range(4):
            v=vol(z,r*np.exp(s*bump));s-=(v-V0)/(2*V0*.75)
        r=r*np.exp(s*bump);r[c]=np.minimum.accumulate(r[c]);r=np.maximum(r,RMIN)
    return [(float(a),float(q)) for a,q in zip(z,r)]
fq=np.arange(100.,3000.,20.)
def info(s,tone=True):
    h,d=SL.fit(s);C,_=L.lin(dict(bore=s,br=[]),h,keys=KS);res=L.RES[:,Q].copy();C=C[:,Q];t=[]
    if tone:
        for i,k in enumerate(KS):
            r,l,R=L.full(dict(bore=s,br=[]),k,h);H=20*np.log10(abs(L.ff.zcurve(fq,r,l,R)[1]))
            for j,q in enumerate((2,3,4,5,6,8)):
                fr=L.M.BB*2**((L.M.ETC[q]-100*L.M.FING[k][2]-L.M.OFF)/1200);x=np.interp(fr*np.arange(1,int(2900//fr)+1)[:8],fq,H);t.append(x-x.mean())
    return d,C,res,t
I0=info([tuple(q) for q in B])
def lim(s,full=False):
    try:d,C,S,t=info(s)
    except Exception:return 9.
    if not np.isfinite(S).all():return 9.
    c=C-I0[1];c=c-c[:,1:4].mean(1)[:,None];S=S-I0[2];o8=c[:,5]-c[:,2];o6=c[:,4]-c[:,1];tn=float(np.sqrt(np.concatenate([(x-y)**2 for x,y in zip(t,I0[3])]).mean()))
    P=lambda v:max(float(v),0.);v=P(abs(o8).max()-PM)/3+P(abs(o6).max()-6*E_('PX',1))/3+P(abs(c).max()-7*E_('PX',1))/3+(0. if E_('NOATT',0) else P(-.6-S[:,4].min())/.3+P(-.1-S[:,5].min())/.3+P(-1-S[:,1:4].min())/.3)+P(tn-TONE)/.3+P(abs(vol(*np.array(s).T)-V0)-.012)*40
    return (v,d,o8.mean(),o6.mean(),S[:,4].min(),S[:,5].min(),tn) if full else v
rng=np.random.default_rng(sd)
def sv(n,s,x):json.dump(dict(mp=dict(bore=s,br=[]),x=list(map(float,x))),open(W+o+'/%s%02d.json'%(o,n+20*sd),'w'))
rnd=lambda a:np.r_[a*LC@rng.normal(size=nC),a*LB@rng.normal(size=nB),a*60*rng.normal()]
clip=lambda x:np.r_[np.clip(x[:-1],-.45,.45),np.clip(x[-1],-13.,6.)]
def xof(p):                     # knots of a stored design
    d=json.load(open(p))
    if 'x' in d and len(d['x'])==nC+nB+1:return np.array(d['x'])
    b=np.array(d['mp']['bore']);dl=b[-1,0]-87.3;z=np.interp(b[:,0],[0,10,60+dl,87.3+dl],[0,10,60,87.3]);return np.r_[[np.log(np.interp(q,z,b[:,1])/np.interp(q,*B.T)) for q in np.r_[KC,KB]],dl]
def feat(s,dl):
    b=np.array(s);z=np.interp(b[:,0],[0,10,60+dl,87.3+dl],[0,10,60,87.3]);q=np.r_[3.,4.5,6.,7.5,9.,10.5,12.,np.arange(14.,87.4,3.)];return np.r_[np.log(np.interp(q,z,b[:,1])/np.interp(q,*B.T)),dl/25.]
if __name__=='__main__':
    if mode=='init':
        n=t=0;t0=time.time();bs=[np.zeros(nC+nB+1),xof(D+'/soft/designs/g341.json') if os.path.exists(D+'/soft/designs/g341.json') else xof(W+'../soft/g3/g341.json'),xof(W+'../ev/SC_366.json'),xof(W+'../ev/B117_366.json')]
        while n<N and time.time()-t0<150:
            t+=1;x=sum(a*b for a,b in zip(rng.dirichlet(np.ones(4)*.7),bs));x[-1]=rng.uniform(-12,4);x=clip(x+rnd(.06)-np.r_[np.zeros(nC+nB),0]);s=shp(x);v=lim(s)
            if v<3.:sv(n,s,x);n+=1
        print(n,'of',t);sys.exit()
    S={t:json.load(open(W+'ev_%s.json'%t)) for t in 'BAH'};a=lambda t,n:np.array(S[t][n][1],float).ravel();F={}
    for n in S['H']:
        p=[q for q in glob.glob(W+'*/%s.json'%n)+glob.glob(W+'../ev/%s.json'%n)+glob.glob(W+'../soft/*/%s.json'%n)+[D+'/%s.json'%n] if os.path.exists(q)]
        if p and n in S['A'] and n in S['B']:F[n]=np.array(json.load(open(p[0]))['mp']['bore'])
    nm=list(F);X=np.array([feat(F[n],F[n][-1,0]-87.3) for n in nm]);R0=np.concatenate([a(t,'bach15') for t in 'BAH']);use=np.isfinite(R0);RAW=np.array([np.concatenate([a(t,n) for t in 'BAH'])-R0 for n in nm])[:,use];Y=np.where(np.isfinite(RAW),np.clip(RAW,-.25,.2),.12)
    ker=lambda A,C:np.exp(-.5*((A[:,None]-C[None])**2).sum(-1)/.5**2)+.6*(A@C.T);fit=lambda X,Y:np.linalg.solve(ker(X,X)+.1*np.eye(len(X)),Y);al=fit(X,Y)
    J=lambda y:y.mean(-1)+.5*np.sqrt((np.maximum(y-.01,0)**2).mean(-1))+.08*np.sort(y,-1)[...,-5:].mean(-1)
    if sd==0:
        pr=np.array([ker(X[i:i+1],np.delete(X,i,0))@fit(np.delete(X,i,0),np.delete(Y,i,0)) for i in range(len(X))])[:,0];print('designs',len(nm),'LOO mean corr %.2f rms %.3f cond err %.3f'%(np.corrcoef(pr.mean(1),Y.mean(1))[0,1],np.sqrt(((pr-Y).mean(1)**2).mean()),np.sqrt(((pr-Y)**2).mean())));T=[]
        for i,n in enumerate(nm):
            v=lim([tuple(q) for q in F[n]],True);T.append((J(Y[i])+.1*(v if v==9. else v[0]),i,v))
        for _,i,v in sorted(T,key=lambda q:q[0])[:9]:
            q=RAW[i];print('%-7s work %.3f worst %.2f >5%% %d lost %d | len %.1f lim %.2f slide %+.0f 8-4 %+.0f 6-3 %+.0f on6 %.1f on8 %.1f tone %.2f'%(nm[i],np.exp(np.nanmean(q)),np.exp(np.nanmax(q)),(q>.05).sum(),np.isnan(q).sum(),F[nm[i]][-1,0],*v))
    od=np.argsort(J(Y))[:14];st=[]
    for i in od:
        p=[q for q in glob.glob(W+'*/%s.json'%nm[i])+glob.glob(W+'../ev/%s.json'%nm[i])+glob.glob(W+'../soft/*/%s.json'%nm[i])+[D+'/%s.json'%nm[i]] if os.path.exists(q)][0];st.append(xof(p))
    for r in range(N):
        def ev(x):
            s=shp(x);y=(ker(feat(s,x[-1])[None],X)@al)[0];return J(y)+.15*lim(s),y,s
        x=clip(st[rng.integers(len(st))]*rng.uniform(.4,1)+rnd(.03));c=ev(x);sg=.04;t0=time.time()
        while time.time()-t0<SEC:
            e=clip(x+rnd(sg));q=ev(e)
            if q[0]<c[0]:x,c=e,q;sg=min(sg*1.3,.08)
            else:sg=max(sg*.94,.003)
        sv(r,c[2],x);print(o,r+20*sd,'pred %.3f top5 %.3f lim %.2f len %.1f throat %.2f'%(np.exp(c[1].mean()),np.exp(np.sort(c[1])[-5:].mean()),lim(c[2]),c[2][-1][0],2*np.array(c[2])[:,1].min()),flush=True)
