import json,numpy as np
LV=(85.,90.,95.);QQ=(2,3,4,5,6,8);F=('0','2','12')
def curve(x,v):
    a=np.array([r[1:] for r in x if r[0]==v]);return a[np.argsort(a[:,0])] if len(a)>2 else None
def best(a):
    i=np.argsort(a[:,2])[:3];return a[i,2].mean(),a[i,1].mean()
def at(a,c):
    r=[y0+(c-c0)/(c1-c0)*(y1-y0) for (h0,c0,y0),(h1,c1,y1) in zip(a[:-1],a[1:]) if (c0-c)*(c1-c)<=0 and c0!=c1 and h1/h0<1.03];return min(r) if r else np.nan
tot={}
for t in 'BAH':
    S=json.load(open('pm_%s.json'%t));R=S['bach15'];print('lip',t)
    for n in S:
        sh=[]
        for i in range(3):
            for j in range(6):
                a,b=curve(R[i][j],90.),curve(S[n][i][j],90.)
                if a is not None and b is not None:sh.append(best(b)[1]-best(a)[1])
        sl=np.median(sh);fr=[];pm=[];k=[];lost=[]
        for i in range(3):
            for j in range(6):
                for v in LV:
                    a,b=curve(R[i][j],v),curve(S[n][i][j],v)
                    if a is None:continue
                    if b is None:lost.append((F[i],QQ[j],v));continue
                    wa,ca=best(a);fr.append(best(b)[0]-wa);x=at(a,ca);y=at(b,ca+sl)
                    if np.isfinite(x) and np.isfinite(y):pm.append(y-x);k.append((F[i],QQ[j],int(v)))
                    else:lost.append((F[i],QQ[j],int(v)))
        pm=np.array(pm);o=np.argsort(-pm)[:3];tot.setdefault(n,[]).append((np.exp(np.mean(fr)),np.exp(pm.mean()),(pm>.05).sum(),len(pm)))
        print(' %-7s free best %.3f max %.2f | same pitch %.3f (90: %.3f) >1.05: %d/%d worst %s | pitch of best tuning: spread %.0f c | not reached %s'%(n,np.exp(np.mean(fr)),np.exp(max(fr)),np.exp(pm.mean()),np.exp(np.mean([p for p,q in zip(pm,k) if q[2]==90])),(pm>.05).sum(),len(pm),[(round(float(np.exp(pm[i])),2),*k[i]) for i in o],np.std(sh),lost[:4]))
