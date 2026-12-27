"""Optimise a mouthpiece (inner shape + side branches) for an ORDINARY trumpet. mopt.py OUT KEY=VAL...
kind=helm|damp|both|none pos= V= f0= wp (peak weight) lo (allowed peak loss dB) wr (shape change weight) horn=. Cost: pitch of 7 fingerings, partials 2-10, tuning slide
free, 3rd slide used on 13/123, against equal temperament + half player offset + common 3D correction; peaks not lower than plain - lo, 2nd/3rd not higher.
base=NAME: reference mouthpiece NAME.json instead of the generic one; t5,t6,t8: extra residue wanted on partials 5,6,8 (dB).
thr: throat radius (mm) of the design, from the cup exit to 22 mm, fading out at 45 (0 = as the reference).
w8: factor on the weight of the pitch of the 8th.
wall: least wall (mm) wanted in the shank, 62-86 mm (outer radius 4.85 at 87.3 mm, 1:40 on radius).
ang: largest wall half-angle (deg) of widening parts behind the throat, wa: its weight."""
import sys,json,numpy as np,lab as L;from scipy.optimize import least_squares
CW=L.CW;M=L.M;A=dict(kind='helm',pos=56.,V=1.,f0=860.,wp=1.5,lo=1.,wr=1.,horn='refT2',shape=1,len=1,t=20.,p8=0.,mix=0,rs=1e8,pr=0.,tol=.3,cup=1,fine=0,sh=-99.,p0='',rmin=0.,t8=0.,t6=0.,vd=3.,lmax=6.,ang=0.,wa=0.,base='',t5=0.,thr=0.,w8=1.,wall=0.);out=sys.argv[1] if len(sys.argv)>1 else ''
for a in sys.argv[2:]:k,v=a.split('=');A[k]=type(A[k])(float(v)) if not isinstance(A[k],str) else v
NN=len(M.NS);FW=np.array([M.FW[f[0]] for f in M.FING]);PW=np.array(M.WN if not isinstance(M.WN,dict) else [M.WN[n] for n in M.NS],float);PW=np.where(np.array(M.NS)>10,0,PW)
W=np.sqrt(FW)[:,None]*np.sqrt(PW)[None];W[5:,5:]=0;W[:,5]*=np.sqrt(A['w8']);OFS=M.C3D+.5*M.POFF
if A['base']:L.BASE=json.load(open(CW+'/'+A['base']+'.json'))['mp']      # other reference mouthpiece
b0=np.array(L.BASE['bore'],float);LB=float(b0[-1,0])
if A['base']:z_=np.unique(np.r_[b0[b0[:,0]<16,0][:-1],16.,np.arange(18.,LB-1,3.),LB]);b0=np.c_[z_,np.interp(z_,*b0.T)]
if A['fine'] and not A['base']:z_=np.unique(np.r_[b0[:,0],np.arange(24,85,3.)]);b0=np.c_[z_,np.interp(z_,*b0.T)]
if A['thr']:b0[:,1]=[r if z<8.5 else max(r,A['thr']) if z<=22 else r+max(0.,A['thr']-1.83)*max(0.,(45-z)/23) for z,r in b0]      # start shape only, the reference keeps its throat
Q0=L.lin(L.BASE,A['horn'])[1];S0=L.RES.copy()
KN=[0,6,12,18,30,45,58,85]            # shape knots (mm): ln radius change; ends of the cup rim and shank fixed
if A['fine']:KN=[0,6,12,18,26,34,42,50,58,66,75,85]
KN[-1]=LB;NK=len(KN)-2
def mk(p):
    i=0;b=b0.copy()
    if A['shape']:g=np.interp(b[:,0],KN,np.r_[0,p[:NK],0]);b[:,1]*=np.exp(g);i=NK
    if A['len']:b[:,0]=np.where(b[:,0]>21,b[:,0]+p[i]*np.clip((b[:,0]-21)/64,0,1),b[:,0]);i+=1
    br=[]
    if A['kind'] in('helm','both'):br.append(('helm',A['pos'],float(np.exp(p[i])),A['t'],1,float(np.exp(p[i+1]))));i+=2
    if A['kind'] in('damp','both'):br.append(('damp',A['pos']-2.,float(np.exp(p[i])),A['vd']));i+=1
    return dict(bore=[tuple(map(float,q)) for q in b],br=br)
def x0():
    p=[0]*NK*A['shape']+[0]*A['len']
    if A['kind'] in('helm','both'):
        n=.5
        for _ in range(9):n=np.sqrt((2*np.pi*A['f0']/L.ff.C)**2*(A['t']+1.2*n)*1e-3*A['V']*1e-6/np.pi)*1e3
        p+=[np.log(n),np.log(A['V'])]
    if A['kind'] in('damp','both'):p+=[np.log(A['rs'])]
    return np.array(p,float)
def ev(mp,W0=None):
    if W0 is None:return L.lin(mp,A['horn'])
    C=[];Q=[]
    for k in range(7):
        w,Z,_,_=L.ff.solve(W0[k],*L.full(mp,k,A['horn']));C.append([1200*np.log2(v.real/2/np.pi/M.BB)-(M.ETC[q]-100*M.FING[k][2])+M.OFF for v,q in zip(w,M.NS)]);Q.append(Z)
    return np.array(C),np.array(Q)
def err(C):
    P=C+OFS;P=P-P[0,1:5].mean();E=P.copy();v=W[5:]**2;E[5:]-=np.clip((P[5:]*v).sum(1)/v.sum(1),0,70)[:,None];return P,E
def res(p):
    C,Q=ev(mk(p));rl=A['pr']*(np.sqrt(FW)[:,None]*np.clip(S0-L.RES-A['tol']+A['t8']*(np.arange(NN)==5)+A['t6']*(np.arange(NN)==4)+A['t5']*(np.arange(NN)==3),0,None)[:,1:6]);rl[5:,4]=0;P,E=err(C);d=Q-Q0;E=E if not A['mix'] else np.r_[E,err(C-.5*PB)[1]]*.7;W_=W if not A['mix'] else np.r_[W,W];g8=A['p8']*np.sqrt(FW)[:5]*np.clip(-d[:5,5],0,None);lowr=np.clip(-A['lo']-d,0,None);lowr[:,8:]=0;hi=np.clip(d[:,:2]-0,0,None);w=np.sqrt(FW)[:,None]
    s=p[:NK] if A['shape'] else np.zeros(0);reg=[A['wr']*10*s,A['wr']*20*np.diff(np.r_[0,s,0],2)] if A['shape'] else []
    reg.append([3.*max(0.,A['sh']-float((C+OFS)[0,1:5].mean()))]);
    if A['wa']:q=np.array(mk(p)['bore']);q=q[q[:,0]>20];reg.append(A['wa']*np.clip(np.degrees(np.arctan(np.diff(q[:,1])/np.diff(q[:,0])))-A['ang'],0,None))
    if A['wall']:q=np.array(mk(p)['bore']);reg.append(60*np.clip(A['wall']-(4.85+(87.3-q[:,0])*.025-q[:,1]),0,None)*((q[:,0]>62)&(q[:,0]<86)))
    return np.r_[(W_*E).ravel(),rl.ravel(),g8,(A['wp']*w*lowr).ravel(),(A['wp']*w*hi).ravel(),*reg,([A['wr']*.4*p[NK*A['shape']]] if A['len'] else [])]
PB=err(L.lin(L.BASE,A['horn'])[0])[0]
def rep(mp,nm):
    C,Q=ev(mp);P,E=err(C);d=Q-Q0;z=lambda a:float(np.sqrt((W**2*a**2).sum()/(W**2).sum()));r_=(L.RES-S0)[0][:8];o=dict(res=r_.tolist(),rms=z(E),open=P[0][:8].round(1).tolist(),shift=float((C+OFS)[0,1:5].mean()),dQ=d[0][:8].round(1).tolist(),worst=d[:,:8].min(0).round(1).tolist(),E=E.tolist())
    print('%-8s rms %.1f | open 2 3 4 5 6 8 9 10: %s | tuning shift %+.0f c | open peak change %s | residue %s'%(nm,o['rms'],' '.join('%+.0f'%v for v in o['open']),o['shift'],' '.join('%+.1f'%v for v in o['dQ']),' '.join('%+.1f'%v for v in r_)),flush=True);return o
if __name__=='__main__':
    if A['kind']=='plain':rep(L.BASE,'plain');sys.exit()
    p=x0()
    if A['p0']:p=np.array(json.load(open(CW+'/'+A['p0']+'.json'))['p'])
    if A['p0'] and A['rs']!=1e8:p[-1]=np.log(A['rs'])
    lo=np.full(len(p),-np.inf);hi=-lo;i=0
    if A['shape']:
        lo[:NK]=-.3;hi[:NK]=.3;hi[0]=.05;lo[1:3]=-.001;lo[3]=-.001 if A['fine'] else -.3;
        if not A['cup']:lo[:2]=-.001;hi[:2]=.001
        i=NK
    if A['len']:lo[i],hi[i]=-10,A['lmax'];i+=1
    if A['kind'] in('helm','both'):lo[i:i+2]=np.log([.5,.1]);hi[i:i+2]=np.log([3.5,5.]);i+=2
    if A['rmin']:lo[-1]=np.log(A['rmin'])
    p=np.clip(p,lo+1e-6,hi-1e-6);r=least_squares(res,p,bounds=(lo,hi),x_scale=np.where(np.arange(len(p))<NK,.05,.1) if A['shape'] else 'jac',diff_step=1e-3,max_nfev=9 if A['fine'] else 12)
    mp=mk(r.x);o=rep(mp,out);o.update(mp=mp,args=A,cost=float(2*r.cost),p=r.x.tolist());json.dump(o,open(CW+'/'+out+'.json','w'))
    for q in mp['br']:print('   ',out,q,'f0 %.0f'%L.fhelm(q) if q[0]=='helm' else '')
