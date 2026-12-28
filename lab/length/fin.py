import os,sys;os.environ['NOCH']='1';sys.argv=['mk8.py','x','-10','62']
import mk8 as K,json,numpy as np;I=K.I
#      throat end, taper end, D1, D2, knee, Dk, tip, length
T=dict(R1=[23.5,27.5,6.25,8.9,69.,8.7,8.15,88.3],R2=[23.5,27.5,6.25,8.8,75.,8.5,8.15,88.3],R3=[23.5,28.,6.25,8.75,87.,8.16,8.15,88.3],R4=[23.5,29.5,6.25,8.75,87.,8.16,8.15,88.3])
for n,p in T.items():
    s,_=K.shape(np.r_[p,0.,0.,3.6]);json.dump(dict(mp=dict(bore=s,br=[])),open('fin/%s.json'%n if os.path.isdir('fin') else K.W+'fin/%s.json'%n,'w'));f=I.F((s,[]));print(n,p,[round(v,2) for v in I.met(f)],'open',np.round(f['e'][:6]),'wall',round(min(4.87+(p[7]-z)*.025-r for z,r in s if z>62.6),2))
