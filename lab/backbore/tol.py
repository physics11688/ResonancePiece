import json,os;W=os.getcwd()+'/';from gen import *
B=json.load(open(W+'r5/r504.json'))['mp']['bore'];b=np.array(B)
def w(n,r):json.dump(dict(mp=dict(bore=[(float(z),float(x)) for z,x in zip(b[:,0],r)],br=[])),open(W+'tol/%s.json'%n,'w'))
j=b[:,0]>8.6
w('tp05',b[:,1]+.05*j);w('tm05',b[:,1]-.05*j);w('twav',b[:,1]+.05*j*np.sin(2*np.pi*(b[:,0]-8.6)/25.));w('tste',np.where(j,np.interp(b[:,0],np.r_[b[~j,0],np.arange(9.,90.,3.)],np.r_[b[~j,1],np.interp(np.arange(9.,90.,3.),*b.T)]),b[:,1]))
for p in('r5/r504.json','r5/r561.json'):
    m=json.load(open(W+p))['mp'];q=np.array(m['bore']);C,Z=L.lin(dict(bore=[tuple(x) for x in m['bore']],br=[]));R,_=L.lin(dict(bore=[tuple(x) for x in json.load(open(D+'/bach15.json'))['mp']['bore']],br=[]));d=(C-R)[:,Q];d-=np.median(d)
    print(p,'pitch change re reference by partial 2 3 4 5 6 8 (mean of 7 fingerings)',d.mean(0).round(0),'max',abs(d).max().round(0))
    print('  dia',[(z,round(2*float(np.interp(z,*q.T)),2)) for z in(12,18,24,30,36,42,48,54,60,66,72,78,84,87.3)],'throat min',round(2*q[:,1].min(),2),'shank wall min',min(round(4.87+(87.3-z)*.025-r,2) for z,r in q if z>62),'max taper deg',round(float(np.degrees(np.arctan(np.abs(np.gradient(q[:,1],q[:,0])[q[:,0]>10.7]).max()))),1))
