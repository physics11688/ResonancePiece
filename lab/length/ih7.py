"""Least rms pitch error of 30 notes (5 fingerings x partials 2-6,8, about ET) with nothing worse than the Schilke 16C4 (SC): onset of every one of the 30 notes, tone distance from bach15, slide, wall. Successive linear steps.
ih3.py NAME FIXCUP SLIDE(least mm) TONE(dB) SLACK(dB onset) START"""
import sys,os,time;nm_,fx,SL_,TN,SK,st=sys.argv[1:7];os.environ['FIXCUP']=fx;sys.argv=['x','init','zz%s'%os.getpid(),'0','1']
from op import *
os.rmdir(W+o);from scipy.optimize import minimize
HM=os.environ.get("HELM");VOL=float(os.environ.get("VOL","0"));ne=(3 if HM else 0)+(1 if VOL else 0);n0=nC+nB+1;import op as MM;V00=V0
if HM:HP,HF,HV,HA=map(float,HM.split(","));NN=int(os.environ.get('NN','9'))
SL_,TN,SK=float(SL_),float(TN),float(SK);K5=[0,1,2,3,4]
def X(x):                       # extended vector: shape knots, [ln volume, ln frequency of the resonator], [cup volume change mL]
    MM.V0=V00+(x[-1] if VOL else 0.);b=[]
    if HM:
        V=HV*np.exp(x[n0]);fr=HF*np.exp(x[n0+1]);k=(2*np.pi*fr/L.ff.C)**2*V*1e-6;a=HA;Ln=np.clip(NN*np.pi*(a*1e-3)**2/k*1e3-1.2*a,4.,22.)   # six necks of radius a (free: it sets the damping), their length sets the frequency
        b=[('helm',HP,float(a),float(Ln),NN,V)]
    q=np.array(shp(x[:n0]));z,r=q.T;t=(z>10.2)&(z<=HP);u=z>HP;MO=os.environ.get('MONO','fr')
    if 'f' in MO:r[t]=np.maximum.accumulate(r[t])
    if 'r' in MO:r[u]=np.maximum.accumulate(r[u][::-1])[::-1]      # front bored from the joint, rear bored from the joint
    if HM:r[t]=np.minimum(r[t],3.65)                      # spigot 8.9 mm outside, wall 0.8
    return [(float(a),float(c)) for a,c in zip(z,r)],b
QH=[list(L.M.NS).index(q) for q in(9,10,12)]
def F(s):
    s,b=s if isinstance(s,tuple) else (s,[]);h,d=SL.fit(s,b);C,Zp=L.lin(dict(bore=s,br=b),h,keys=K5,steps=3);S=L.RES[:,Q+QH].copy();e=C[:,Q];m0=e.mean();eh=(C[:,QH]-m0)[:3].ravel();e=(e-m0).ravel();t=[]
    for k in KS:
        r,l,R=L.full(dict(bore=s,br=b),k,h);H=20*np.log10(abs(L.ff.zcurve(fq,r,l,R)[1]))
        for q in (2,3,4,5,6,8):
            fr=L.M.BB*2**((L.M.ETC[q]-100*L.M.FING[k][2]-L.M.OFF)/1200);v=np.interp(fr*np.arange(1,int(2900//fr)+1)[:8],fq,H);t.append(v-v.mean())
    return dict(e=e,z=Zp[:,Q+QH].ravel(),h=eh,S=S.ravel(),t=np.concatenate(t),d=np.array([d]))
SCb=SL.bore(W+'../ev/SC_366.json');Rf=F(SCb);B_=F([tuple(q) for q in B]);rms=lambda v:float(np.sqrt((np.asarray(v)**2).mean()))
ZS=float(os.environ.get('ZS','.3'))
def met(f):return rms(f['e']),float((f['S']-Rf['S']).min()),rms(f['t']-B_['t']),float(f['d'][0]),rms(f['h'])-rms(Rf['h']),float((f['z']-Rf['z']).min())
if __name__=='__main__':
    MX=np.zeros((n0+ne,)*2);MX[:nC,:nC]=LC*.05;MX[nC:nC+nB,nC:nC+nB]=LB*.05;MX[n0-1,n0-1]=2.;n=len(MX)
    for i in range(n0,n):MX[i,i]=.05
    lo,hi=np.r_[-.45*np.ones(n0-1),-13.,([-5.,-1.,-1.2] if HM else []),([-.11] if VOL else [])],np.r_[.45*np.ones(n0-1),6.,([1.,1.,1.2] if HM else []),([.09] if VOL else [])]
    x={'0':np.zeros(n),'SC':xof(W+'../ev/SC_366.json'),'ih':xof(W+'ih/ih1.2_1_2.json')};x=x[st] if st in x else np.array(json.load(open(W+st))['x']);x=np.clip(np.r_[x,np.zeros(max(n-len(x),0))],lo,hi)
    mer=lambda m:m[0]+20*(max(-SK-m[1],0)+max(m[2]-TN,0))+3*max(SL_-m[3],0)+3*max(m[4],0)+20*max(-ZS-m[5],0);f=F(X(x));c=mer(met(f));tr=1.;t0=time.time()
    while time.time()-t0<float(os.environ.get('SEC','75')) and tr>.04:
        J={k:[] for k in f}
        for i in range(n):
            g=F(X(x+MX[:,i]*.2))
            for k in f:J[k].append((g[k]-f[k])/.2)
        J={k:np.array(v).T for k,v in J.items()}
        while tr>.04:
            obj=lambda y:rms(f['e']+J['e']@y[:-1])+30*y[-1]+.02*(y[:-1]@y[:-1])/n
            con=[dict(type='ineq',fun=lambda y:f['z']+J['z']@y[:-1]-Rf['z']+ZS-.02+y[-1]),dict(type='ineq',fun=lambda y:f['S']+J['S']@y[:-1]-Rf['S']+SK-.02+y[-1]),dict(type='ineq',fun=lambda y:TN-.02-rms(f['t']+J['t']@y[:-1]-B_['t'])+y[-1]),dict(type='ineq',fun=lambda y:rms(Rf['h'])-rms(f['h']+J['h']@y[:-1])+3*y[-1]),dict(type='ineq',fun=lambda y:f['d']+J['d']@y[:-1]-SL_+y[-1]*5),
                 dict(type='ineq',fun=lambda y:np.r_[hi-x-MX@y[:-1],x+MX@y[:-1]-lo])]
            r=minimize(obj,np.r_[np.zeros(n),5.],constraints=con,bounds=[(-tr,tr)]*n+[(0,None)],method='SLSQP',options=dict(maxiter=80));e=np.clip(x+MX@r.x[:-1],lo,hi);g=F(X(e));q=mer(met(g))
            if q<c-.002:x,f,c=e,g,q;tr=min(tr*1.6,3.);break
            tr*=.4
    s,b=X(x);m=met(f);D_=(f['S']-Rf['S']).reshape(5,9);A_=(f['S']-B_['S']).reshape(5,9);os.makedirs(W+'i7',exist_ok=True);json.dump(dict(mp=dict(bore=s,br=b),x=x.tolist()),open(W+'i7/%s.json'%nm_,'w'))
    print('%-6s cupfix %s: rms30 %.2f  onset vs SC min %.2f  tone %.2f slide %.1f high %.1f peak %.2f | len %.1f throat %.2f | re bach onset min by partial %s | open errors %s | %s | %.0fs tr %.2f'%(nm_,fx,*m,s[-1][0],2*min(r for z,r in s),A_.min(0).round(1),f['e'][:6].round(0),str([round(v,2) if not isinstance(v,str) else v for q in b for v in q])+' V %.3f'%MM.V0,time.time()-t0,tr),flush=True)
