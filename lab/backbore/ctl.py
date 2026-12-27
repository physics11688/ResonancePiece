import json,os;W=os.getcwd()+'/';from gen import *
rd=lambda p:np.array(json.load(open(p))['mp']['bore']);b=rd(D+'/bach15.json');n=rd(W+'rq4/rq401.json');os.makedirs(W+'qtl',exist_ok=True)
def sv(k,z,r):json.dump(dict(mp=dict(bore=[(float(a),float(c)) for a,c in zip(z,r)],br=[])),open(W+'qtl/%s.json'%k,'w'))
z=n[:,0];rb=np.interp(z,*b.T);f=np.clip((z-9.)/2.,0,1)
sv('refcup',z,np.exp((1-f)*np.log(n[:,1])+f*np.log(rb)))       # new cup, reference backbore
sv('newbb',z,np.exp((1-f)*np.log(rb)+f*np.log(n[:,1])))         # reference cup, new backbore
j=z>8.6;sv('qp05',z,n[:,1]+.05*j);sv('qm05',z,n[:,1]-.05*j);sv('qp025',z,n[:,1]+.025*j)
print('z new ref',[(q,round(2*float(np.interp(q,*n.T)),2),round(2*float(np.interp(q,*b.T)),2)) for q in(1,2,3,4,5,6,7,8,9,10,12,15,18,24,30,36,42,48,54,60,66,72,78,84,87.3)])
print('throat min at',z[n[:,1].argmin()],'wall',min(round(4.87+(87.3-a)*.025-r,2) for a,r in n if a>62))
