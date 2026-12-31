import sys,os,json,numpy as np;W='/tmp/claude-0/s/797265838617/scratchpad/';sys.path.insert(0,W+'len');import slide as SL;L=SL.L
b=lambda n:[tuple(q) for q in json.load(open(W+'pred/d/%s.json'%n))['mp']['bore']]
h,d=SL.fit(b('B10'));A=None
print('peaks, cents, same slide, open 2 3 4 5 6 8')
i=[list(L.M.NS).index(q) for q in(2,3,4,5,6,8)];z=L.lin(dict(bore=b('B10'),br=[]),h,keys=[0])[0][0,i]
for n in('tp2','tp1','tm1','tm2','tm3'):print(n,np.round(L.lin(dict(bore=b(n),br=[]),h,keys=[0])[0][0,i]-z,1))
q=(2,3,4,5,6,8)
for t in('B','S40'):
    E=json.load(open(W+'len/ev_%s.json'%t));P=json.load(open(W+'pred/pred_%s.json'%t));w0=np.array(E['B10'][1],float);r={(z['k'],z['q']):z for z in P['B10']}
    for n in('tp2','tp1','tm1','tm2','tm3'):
        p={(z['k'],z['q']):z for z in P[n]};g=lambda m:np.array([100*np.nanmean([np.log(p[k,x][m]/r[k,x][m]) if p[k,x][m] and r[k,x][m] else np.nan for k in(0,3)]) for x in q])
        print(t,n,'work',np.round(100*np.nanmean(np.array(E[n][1],float)-w0,axis=(0,2))),'att',np.round(g('att')),'thr',np.round(g('thr')))
