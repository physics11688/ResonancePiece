"""Better 1-1/2C estimate and a baseline from measured data -> data/cup15c.json, bach15.json
inside diameter 16.97 mm at .042 in (published 1.5C measurement); cup volume 1.3 mL: a measured Bach 7C holds 1.1 cc (US 7,078,605), scaled by (17/16.2)^2 = 1.2, by the cube 1.3;
backbore: Bach 10 as measured by M. R. Frost (Univ. of Washington dissertation 2014, appendix A, data/bach10_backbore.json); length 87.3 mm (same source). Bowl shape is ASSUMED."""
import json,os,numpy as np;from scipy.interpolate import PchipInterpolator
D=os.path.dirname(os.path.abspath(__file__));V=1.3;ZB,R=1.07,16.97/2;L=87.3
old=np.array([(2,8.35),(4,7.8),(6,6.7),(7.5,5.4),(9,3.9),(10.5,2.8),(12,2.1),(13.5,1.85),(21,1.85)]);t=np.linspace(0,np.pi/2,9)
rim=np.array([(ZB*(1-np.sin(a)),R+(10.6-R)*(1-np.cos(a))) for a in t[::-1]])
def cup(s):
    k=np.vstack([[ZB,R],np.c_[ZB+(old[:,0]-ZB)*s,old[:,1]]]);f=PchipInterpolator(*k.T);e=ZB+(13.5-ZB)*s;z=np.r_[np.arange(ZB,e-.1,.5),e];return z,f(z)
def vol(s):z,r=cup(s);z=np.r_[rim[:-1,0],z];r=np.r_[rim[:-1,1],r];return np.trapezoid(np.pi*r**2,z)*1e-3
lo,hi=.4,1.2
for _ in range(40):m=(lo+hi)/2;lo,hi=(m,hi) if vol(m)<V else (lo,m)
z,r=cup(lo);c=[(0.,8.5)]+[(float(a),float(b)) for a,b in zip(z,r)]
json.dump(dict(cup=c,volume_mL=float(vol(lo)),depth_mm=c[-1][0]),open(D+'/data/cup15c.json','w'))
p=sorted(map(tuple,json.load(open(D+'/data/bach10_backbore.json'))),reverse=True);q=[]                       # (radius, distance from the shank end), radius falling
for a,d in p:
    if not q or d>q[-1][1]+.3:q.append((a,d))
bb=[(L-d,max(a,1.83)) for a,d in q[::-1]];bore=c[:-1]+[(c[-1][0],1.83),(bb[0][0]-.5,1.83)]+bb
json.dump(dict(mp=dict(bore=bore,br=[])),open(D+'/bach15.json','w'));print('cup depth %.1f mm, volume %.2f mL (old shape %.2f)'%(c[-1][0],vol(lo),vol(1.)),'| points',len(bore),'| monotone',all(bore[i+1][0]>bore[i][0] for i in range(len(bore)-1)),bore[len(c)-2:len(c)+4],bore[-2:])
o=[(3.*(1-np.sin(a)),13.5-2.9*(1-np.cos(a))) for a in t]                                                      # outer half of the rim, up to the highest point (assumed)
np.savetxt(D+'/data/cup15c.csv',np.vstack([o,rim[1:],np.c_[z,r][1:]]),delimiter=',',fmt='%.4f')              # contour for dial.py
