import json,os,numpy as np;from gen import *
rng=np.random.default_rng(1);b=json.load(open(D+'/Q1.json'))['mp']['bore'];W=os.path.dirname(os.path.abspath(__file__))+'/';os.makedirs(W+'r1',exist_ok=True);n=t=0;X=[]
G=np.exp(-.5*((K[:,None]-K[None])/7.)**2);Lc=np.linalg.cholesky(G+1e-6*np.eye(len(K)))
while n<56 and t<6000:
    t+=1;d=Lc@rng.normal(size=len(K))*.10;m=dict(bore=shape(b,d),br=[])
    if good(m)[0]:json.dump(dict(mp=m),open(W+'r1/b%02d.json'%n,'w'));X.append(d.tolist());n+=1
print('B',n,'of',t);n=t=0
while n<48 and t<4000:
    t+=1;br=[helm(rng.uniform(11,62),np.exp(rng.uniform(np.log(180),np.log(3200))),np.exp(rng.uniform(np.log(.1),np.log(3.)))) for _ in range(rng.integers(1,3))]
    if any(q[2]>3. or q[2]<.35 for q in br):continue
    m=dict(bore=[list(q) for q in b],br=br)
    if good(m)[0]:json.dump(dict(mp=m),open(W+'r1/a%02d.json'%n,'w'));n+=1
print('A',n,'of',t);json.dump(X,open(W+'r1/X.txt','w'))
