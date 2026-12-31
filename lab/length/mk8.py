"""Shape made of a few straight pieces: reference cup, throat, one taper, cylinder, step at the joint, straight taper(s) to the tip; three slots as the chamber's necks. mk8.py NAME SLIDE JOINT START(json list or -)"""
import sys,os,json,time;nm,SLD,JO=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]);sys.argv=['x','r','0',str(SLD),'1.4','.05','0']
import ih6 as I,numpy as np;from scipy.optimize import minimize
SL,L,W=I.SL,I.L,I.W;B0=np.array(SL.B0);cup=B0[B0[:,0]<=8.6];N,RH=6,.2069
#      throat end, taper end, D cyl, D after the step, z of knee, D knee, D tip, length, ln V, ln f, throat D
NOCH=os.environ.get('NOCH');CUP=float(os.environ.get('CUP','0'))      # CUP: allowed fullness of the cup (ln radius: -c at 3.2 mm, +c at 6.2 mm, volume kept)
P0=np.array([16.,24.,5.4,8.7,78.,8.5,5.7,91.,np.log(.18),np.log(1250.),3.62,0.]);lo=np.array([13.,20.,4.8,7.,69.,6.5,5.2,84.,np.log(.05),np.log(800.),3.6,-CUP-1e-9]);hi=np.array([24.,45.,7.2,8.9,84.,8.7,8.3,93.,np.log(.22),np.log(3000.),3.8,CUP+1e-9]);sc=np.array([.6,1.5,.15,.15,1.5,.15,.2,.6,.08,.05,.03,.03])
def cupf(c):
    z=np.unique(np.r_[cup[:,0],np.arange(1.6,8.7,.35)]);z=z[z<=8.6];r=np.interp(z,*cup.T);v0=np.trapezoid(np.pi*r*r,z);w=np.interp(z,[0,1.6,3.2,4.7,6.2,7.4,8.6],[0,0,-1,0,1,0,0]);b=np.interp(z,[0,1.6,4.7,8.6],[0,0,1,0]);q=r*np.exp(c*w);k=0.
    for _ in range(5):y=q*np.exp(k*b);k-=(np.trapezoid(np.pi*y*y,z)-v0)/(2*np.trapezoid(np.pi*y*y*b,z))
    return [(float(u),float(v)) for u,v in zip(z,q*np.exp(k*b))]
def shape(p):
    p=np.r_[p,np.zeros(12-len(p))];a,b,D1,D2,zk,Dk,Dt,Ln,lv,lf,T,cf=p;s=cupf(cf)+[(9.2,T/2+.04),(10.2,T/2),(a,T/2),(b,D1/2),(JO,D1/2),(JO+.6,D2/2),(zk,Dk/2),(Ln,Dt/2)];V=np.exp(lv);k=(2*np.pi*np.exp(lf)/L.ff.C)**2*V*1e-6;l=float(np.clip(N*np.pi*(RH*1e-3)**2/k*1e3-1.2*RH,5.,20.))
    s=np.array(s);z=np.unique(np.r_[s[:,0],np.arange(9,Ln,1.)]);return [(float(q),float(np.interp(q,*s.T))) for q in z],([] if NOCH else [('helm',JO,RH,l,N,float(V))])
# joint step free when there is no chamber
con_=lambda p:np.array([p[1]-p[0]-4,p[7]-p[4]-4,p[3]-p[5],p[5]-p[6],(4.87+(p[7]-p[4])*.025-p[5]/2-1.)*3,(4.87-p[6]/2-.8)*3,(4.87+(p[7]-JO)*.025-p[3]/2-1.)*3])      # walls 1.0, tip 0.8, against a 9.74 mm tip with 1:20 taper
def mer(m):return m[0]+20*(max(-.05-m[1],0)+max(m[2]-1.4,0)+max(-.3-m[5],0))+3*max(SLD-m[3],0)+3*max(m[4],0)
if __name__=='__main__':
    x=np.array(json.loads(open(st).read())) if (st:=os.environ.get('ST')) else P0;x=np.clip(np.r_[x,np.zeros(12-len(x))],lo,hi);f=I.F(shape(x));c=mer(I.met(f));tr=1.;t0=time.time();n=len(x);Rf,B_=I.Rf,I.B_;rms=I.rms
    while tr>.03 and time.time()-t0<50:
        J={k:[] for k in f}
        for i in range(n):
            d=np.zeros(n);d[i]=sc[i]*.3*(1 if x[i]+sc[i]*.3<=hi[i] else -1);g=I.F(shape(x+d))
            for k in f:J[k].append((g[k]-f[k])/(d[i]/sc[i]))
        J={k:np.array(v).T for k,v in J.items()}
        while tr>.03:
            cs=[lambda y:f['S']+J['S']@y[:-1]-Rf['S']+.03+y[-1],lambda y:f['z']+J['z']@y[:-1]-Rf['z']+.28+y[-1],lambda y:1.38-rms(f['t']+J['t']@y[:-1]-B_['t'])+y[-1],lambda y:rms(Rf['h'])-rms(f['h']+J['h']@y[:-1])+3*y[-1],lambda y:f['d']+J['d']@y[:-1]-SLD+5*y[-1],lambda y:con_(x+sc*y[:-1])]
            r=minimize(lambda y:rms(f['e']+J['e']@y[:-1])+30*y[-1],np.r_[np.zeros(n),5.],constraints=[dict(type='ineq',fun=q) for q in cs],bounds=[(max(-tr,(a-b)/s),min(tr,(q-b)/s)) for a,b,q,s in zip(lo,x,hi,sc)]+[(0,None)],method='SLSQP',options=dict(maxiter=80));e=np.clip(x+sc*r.x[:-1],lo,hi);g=I.F(shape(e));q=mer(I.met(g))
            if q<c-.002:x,f,c=e,g,q;tr=min(tr*1.6,3.);break
            tr*=.4
    s,b=shape(x);os.makedirs(W+'i8',exist_ok=True);json.dump(dict(mp=dict(bore=s,br=b),p=x.tolist()),open(W+'i8/%s.json'%nm,'w'));m=I.met(f)
    print('%-4s rms30 %.2f onset %.2f tone %.2f slide %.1f high %.1f peak %.2f |'%(nm,*m),'throat to %.1f taper to %.1f D1 %.2f D2 %.2f knee %.1f Dk %.2f tip %.2f len %.1f throat %.2f'%(*x[:8],x[10]),'| V %.3f slot %.1f'%((b[0][5],b[0][3]) if b else (0,0)),'cup %.3f'%x[11],'cup vol %.3f'%np.trapezoid(np.pi*np.interp(I.zf,*np.array(s).T)**2,I.zf).__truediv__(1000),flush=True)
