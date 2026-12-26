"""Which notes get heavier than bach15, and what in the linear response goes with it. heavy.py list NAME... | heavy.py fit"""
import sys,os,json,numpy as np,glob;np.set_printoptions(linewidth=180,suppress=True)
Q=(2,3,4,5,6,8);F=('0','2','1','12','23','13','123');TG=('','_A','_H')
def rd(n,t):
    p='pt_%s%s.json'%(n,t);return {(q['f'],q['n']):q for q in json.load(open(p))} if os.path.exists(p) else None
B={t:rd('bach15',t) for t in TG}
def ratio(n):                          # lips x fingering x partial
    return {t:np.array([[a[(f,q)]['R']/B[t][(f,q)]['R'] for q in Q] for f in F]) for t in TG for a in[rd(n,t)] if a}
if __name__=='__main__' and sys.argv[1]=='list':
    for n in sys.argv[2:]:
        r=ratio(n);m=np.exp(np.mean([np.log(v) for v in r.values()],0));w=np.max(list(r.values()),0)
        print(n,'lips',len(r),'| mean R %.3f | heavier than 1.03: mean over lips %d, any lip %d of 42 | worst mean %.2f any %.2f'%(m.mean(),(m>1.03).sum(),(w>1.03).sum(),m.max(),w.max()),'| notes(mean):',' '.join('%s/%d:%.2f'%(F[i],Q[j],m[i,j]) for i,j in zip(*np.where(m>1.03))))
elif __name__=='__main__':
    import lab as L;rm=lambda n:json.load(open(L.CW+'/%s.json'%n))['mp'];N=['N3pB_h150_c15w','N3pB_h150_c15m','N3pB_h150_c15s','W0','W1','W4','W6','N5pB_h150_s1','N5pB_h150_s2','N5pB_h150_s3']
    F_=os.getcwd();os.chdir(L.CW);RT={n:ratio(n) for n in N};os.chdir(F_)
    C0,Q0=L.lin(rm('bach15'));S0=L.RES.copy();X=[];Y=[];G=[]
    for n in N:
        C,Z=L.lin(rm(n));dq=(Z-Q0)[:,:6];ds=(L.RES-S0)[:,:6];dc=(C-C0);r=RT[n];m=np.mean([np.log(v) for v in r.values()],0)
        for j in range(6):
            for i in range(7):X.append([dq[i,j],ds[i,j]]);Y.append(m[i,j]);G.append(j)
    X=np.array(X);Y=np.array(Y);G=np.array(G)
    for j in range(6):
        k=G==j;A=np.c_[X[k],np.ones(k.sum())];c,*_=np.linalg.lstsq(A,Y[k],rcond=None);print('partial',Q[j],'ln R = %+.3f dPeak %+.3f dResidue %+.3f'%tuple(c),'r=%.2f rms %.3f'%(np.corrcoef(A@c,Y[k])[0,1],np.std(A@c-Y[k])))
