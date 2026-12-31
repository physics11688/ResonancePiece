import json,re,os,numpy as np;from gen import *
W=os.path.dirname(os.path.abspath(__file__))+'/';os.makedirs(W+'r2',exist_ok=True)
X=np.array(json.load(open(W+'r1/X.txt')));s=json.load(open(W+'sc_B_b1.json'));y=np.array([np.log(s['b%02d'%i]['pow']) for i in range(len(X))])
G=np.exp(-.5*((K[:,None]-K[None])/7.)**2)*.01;y0=np.log(.931);M=X@G@X.T+np.eye(len(X))*.05
al=np.linalg.solve(M,y-y0);g=G@X.T@al;pr=[]
for i in range(len(X)):
    j=np.arange(len(X))!=i;pr.append((X[i]@G@X[j].T)@np.linalg.solve(M[np.ix_(j,j)],y[j]-y0))
print('leave-one-out corr %.2f'%np.corrcoef(pr,y)[0,1]);print('slope: % power per +10%% radius',dict(zip(K.tolist(),(g*0+ (np.linalg.pinv(G)@g if 0 else np.linalg.lstsq(X,y-y0,rcond=.2)[0])*10).round(1))))
b=json.load(open(D+'/Q1.json'))['mp']['bore'];rng=np.random.default_rng(3);Lc=np.linalg.cholesky(G+1e-8*np.eye(len(K)));x25=X[25];u=g/np.abs(g).max();n=t=0;O=[]
while n<36 and t<900:
    t+=1;c=rng.choice([0,1]);d=(x25 if c else 0)+rng.uniform(0,.3)*u*-1+.6*Lc@rng.normal(size=len(K))
    if d@np.linalg.lstsq(X,y-y0,rcond=.2)[0]>-.02:continue
    m=dict(bore=shape(b,d),br=[])
    if good(m,r8=-.1,rm=-1.)[0]:json.dump(dict(mp=m),open(W+'r2/c%02d.json'%n,'w'));O.append(d.tolist());n+=1
print(n,'of',t);json.dump(O,open(W+'r2/X.txt','w'))
