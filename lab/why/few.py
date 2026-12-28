import json,numpy as np,os
W='/tmp/claude-0/s/797265838617/scratchpad/';P={t:json.load(open(W+'pred/pred_%s.json'%t)) for t in 'BAH'};E={t:json.load(open(W+'len/ev_%s.json'%t)) for t in 'BAH'}
N=[n for n in P['B'] if n in E['B'] and all(n in P[t] and n in E[t] for t in 'AH') and os.path.exists(W+'pred/d/%s.json'%n) and n!='B10' and not (n[-2]=='e' and n[-1].isdigit()) and not n.startswith('null')]
def feat(n):
    z,r=np.array(json.load(open(W+'pred/d/%s.json'%n))['mp']['bore']).T;x=np.linspace(0,z[-1],4000);q=np.interp(x,z,r);S=np.pi*q*q;d=x[1]-x[0];C=np.cumsum(S)*d;I=np.cumsum(1/S)*d
    return np.array([np.interp(14,x,C),I[-1],(C/S).sum()*d/(C[-1]*I[-1]),C[-1],(1/q**3).sum()*d])   # cup volume, inertance, order of the two, total volume, wall loss
B=feat('B10');X=np.array([np.log(feat(n)/B) for n in N]);nm=['cup V','inertance','order','total V','loss'];print(len(N),'shapes',N);print('spread (sd of ln) ',dict(zip(nm,X.std(0).round(3))))
def y(t,n,m):
    if m=='work':return np.nanmean(np.array(E[t][n][1],float)-np.array(E[t]['B10'][1],float))
    b={(z['k'],z['q']):z[m] for z in P[t]['B10']};return np.nanmean([np.log(z[m]/b[z['k'],z['q']]) if z[m] and b[z['k'],z['q']] else np.nan for z in P[t][n]])
for m in('work','att','thr'):
    for t in 'BAH':
        v=np.array([y(t,n,m) for n in N]);o=[]
        for S_ in([0],[1],[0,1],[0,1,2],[0,1,2,3],[0,1,2,3,4]):
            A=np.c_[X[:,S_],np.ones(len(N))];h=A@np.linalg.pinv(A);res=(v-h@v)/(1-np.diag(h));o.append('%s %.2f'%('+'.join(nm[i] for i in S_),1-(res**2).sum()/((v-v.mean())**2).sum()))
        A=np.c_[X[:,:3],np.ones(len(N))];c=np.linalg.lstsq(A,v,rcond=None)[0];print(m,t,'left-out R2:',' | '.join(o),'|| slopes V,I,order',c[:3].round(2))
