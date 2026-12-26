"""Parametrised trumpet: free bore nodes + valve architecture -> elements -> poles, with exact Jacobians.
Baseline shape = digitised Yamaha 6335 bore. Bends and valve block dimensions are the project's hypotheses."""
import numpy as np,ff
X,RY=ff.FM.X,ff.FM.R*1.;P90=np.pi/2*.008;PAS=2*P90+.005;KN=np.pi*.010;MPL=.085
BB=116.5409;OFF=1200*np.log2(466.164/464.70)   # measured mean 4th resonance of 8 trumpets tuned by blowing
FING=(('0',(),0),('2',(2,),1),('1',(1,),2),('12',(1,2),3),('23',(2,3),4),('13',(1,3),5),('123',(1,2,3),6))
NS=(2,3,4,5,6,8,9,10,12);NN=len(NS);ETC={2:1200,3:1900,4:2400,5:2800,6:3100,8:3600,9:3800,10:4000,12:4300}   # 9,10,12 added 2026-12-26 (2nd pass)
FW={'0':2.,'2':1.,'1':1.,'12':1.,'23':1.,'13':.7,'123':.7};WN={2:.35,3:1.,4:1.,5:1.,6:1.,8:.7,9:.35,10:.35,12:.15}
# measured on players (Petiot et al. 2014, hal-01106940, Table VI: 4 players, 3 leadpipes, one trumpet body): playing frequency minus
# resonance, cents re the open 4th, partials 2..6 for 0, 1, 12, 123; other fingerings interpolated in tube length; 0 above the 6th
_L=(0.,.187,.281,.60);_O=((9.7,1.,3.3,7.7,28.3),(33.3,-2.7,6.7,1.,9.7),(42.3,-3.,5.7,-1.7,3.3),(81.7,-7.,2.3,3.,-4.))
POFF=np.zeros((7,NN));POFF[:,:5]=np.array([[np.interp(q,_L,[o[j] for o in _O]) for j in range(5)] for q in (0.,.094,.187,.281,.366,.503,.60)])-3.3
# 3D minus 1D (c), mean of G1 and S1 for partials 2..9 (check3d_win.py); 10 and 12 extrapolated; assumed equal for all fingerings
C3D=np.array([-.8,-2.5,-2.1,-3.1,-2.6,-5.2,-7.9,-10.,-14.])
XA=.62;XB=.775                                  # 6335 bore: assumed valve block position
class Model:
    """groups: A = mouthpiece shank -> block, V = block bore, B = block -> rim, loops 1,2,3, comp 1,2.
    params: ln r nodes A (na), ln rV, ln r nodes B (nb), ln r loops (3), lengths a,b,l1,l2,l3,c1,c2."""
    def __init__(s,comp=False,na=22,nb=34,crook=(.44-.085),bow=.26,wrap=False,mp=None):
        s.comp=comp;s.na,s.nb=na,nb;s.i_r=na+1+nb+3;s.n=s.i_r+7
        s.ga=np.linspace(0,1,na);t=np.linspace(0,1,nb);s.gb=1-(1-t)**1.6          # denser at the rim
        s.a0=XA-MPL;s.b0=X[-1]-XB
        if wrap:s.a0,s.b0=.282,.857
        s.crook=None if wrap else crook;s.bow=bow;s.wrap=wrap
        # wrap=True: straight leadpipe into valve 3; air leaves valve 1 toward the player, 50 mm back, tuning-slide U-turn
        # (R 25), 80 mm forward, U-turn (R 25), back, bell bow (R 38) ending 330 mm before the rim, bell forward.
        # TS = tuning-slide zone on B that must stay cylindrical.
        s.TS=(.015,.050+np.pi*.025+.035) if wrap else None
        a,b=ff.FM.mpr(ff.MPV if mp is None else np.array(mp,float));k=17;e=np.linspace(0,MPL,2*k+1);s.mr=np.interp((e[1:]+e[:-1])/2,a,b);s.ml=np.diff(e)
        s.x0=np.r_[np.log(np.interp(MPL+s.ga*s.a0,X,RY)),np.log(.00582),np.log(np.interp(X[-1]-s.b0+s.gb*s.b0,X,RY)),np.log([.00582]*3),
                   s.a0-.008,s.b0-.008,.168,.082,.262,.045,.030]
        s.fr=[s._skeleton(f[1]) for f in FING];s.W=None
        for (Rs,p,V) in getattr(mp,'branch',()):    # damped chamber: flow resistance Rs into a closed volume V mL, p mm from the mouthpiece rim (ff.el, l<0)
            for f in s.fr:
                i=int(np.searchsorted(np.cumsum(f['l0']+f['Ml']@s.x0),p*1e-3))+1
                for k,v in (('r0',np.log(Rs)),('l0',-1e-9),('R',V*1e-6)):f[k]=np.insert(f[k],i,v)
                for k in('Mr','Ml'):f[k]=np.insert(f[k],i,0.,axis=0)
    # skeleton: list of (group, fraction interval) straight or bent elements
    def _skeleton(s,pressed):
        """element list: (kind, u0,u1, R) with kind A/B (u = normalised position), or fixed-length pieces with bore V/loop."""
        el=[];nA,nB=90,150
        for i in range(nA):el.append(('A',i/nA,(i+1)/nA,0))
        def bend(g,L,R,m):[el.append((g,L/m,None,R)) for _ in range(m)]
        def passage(g):bend(g,P90,.008,2);bend(g,.005,0,1);bend(g,P90,.008,2)
        def loop(v,inner=()):
            sr={1:.015,2:.010,3:.015}[v];g='l%d'%v
            bend(g,P90,.008,2);bend(g,P90,.008,2)
            fixed=4*P90+np.pi*sr
            if v==3 and s.comp:fixed+=2*PAS+2*KN
            m=8 if v!=2 else 4
            for i in range(m):el.append((g,'str',(1/(2*m),fixed-PAS),0))
            bend(g,np.pi*sr,sr,6)
            if v==3 and s.comp:
                for w in (1,2):
                    if w in inner:
                        for i in range(8):el.append(('c%d'%w,'comp',1/8,0 if i in(2,3,4,5) else .008))
                    passage('l3') if w not in inner else [el.append((g,PAS/4,None,.008)) for _ in range(4)]
                    bend(g,KN,.010,4)
            for i in range(m):el.append((g,'str',(1/(2*m),fixed-PAS),0))
            bend(g,P90,.008,2);bend(g,P90,.008,2)
        for j,v in enumerate((3,2,1)):
            if v in pressed:loop(v,pressed)
            else:passage('V')
            if j<2:bend('V',KN,.010,4)
        d=1-(1-np.linspace(0,1,nB+1))**1.35
        for i in range(nB):el.append(('B',d[i],d[i+1],0))
        # linear maps: ln r = Mr x, l = Ml x + l0
        n=len(el);Mr=np.zeros((n,s.n));Ml=np.zeros((n,s.n));l0=np.zeros(n);R=np.zeros(n);iV=s.na;iB=s.na+1;iL=iB+s.nb;I=s.i_r
        for k,(g,u,v,Rb) in enumerate(el):
            R[k]=Rb
            if g in('A','B'):
                gr,o=(s.ga,0) if g=='A' else (s.gb,iB);c=(u+v)/2;j=min(np.searchsorted(gr,c)-1,len(gr)-2);t=(c-gr[j])/(gr[j+1]-gr[j]);Mr[k,o+j]=1-t;Mr[k,o+j+1]=t
                Ml[k,I+(g=='B')]=v-u
                if g=='A' and s.crook is not None and s.crook<=c*s.a0<s.crook+np.pi*.025:R[k]=.025
                if g=='B' and s.wrap:
                    if .050<=c*s.b0<.050+np.pi*.025 or .2085<=c*s.b0<.2085+np.pi*.025:R[k]=.025
                    if .330<=(1-c)*s.b0<.330+np.pi*.038:R[k]=.038
                elif g=='B' and s.bow is not None and s.bow-np.pi*.035<(1-c)*s.b0<=s.bow:R[k]=.035
            else:
                q=dict(V=iV,l1=iL,l2=iL+1,l3=iL+2,c1=iL,c2=iL+1)[g];Mr[k,q]=1
                if u=='str':w=int(g[1]);Ml[k,I+1+w]=v[0];l0[k]=-v[0]*v[1]
                elif u=='comp':w=int(g[1]);Ml[k,I+4+w]=v;l0[k]=v*PAS*0
                else:l0[k]=u
        m=len(s.mr);return dict(r0=np.r_[np.log(s.mr),np.zeros(n)],l0=np.r_[s.ml,l0],Mr=np.vstack([np.zeros((m,s.n)),Mr]),Ml=np.vstack([np.zeros((m,s.n)),Ml]),R=np.r_[np.zeros(m),R])
    def elements(s,x,k):
        f=s.fr[k];return np.exp(f['r0']+f['Mr']@x),f['l0']+f['Ml']@x,f['R']
    def start(s,x):
        s.W=[]
        for k in range(7):
            r,l,R=s.elements(x,k);f=np.arange(40.,1600.,3.);pk,_=ff.FM.tm.peaks(f,ff.zcurve(f,r,l,R)[0]);e=np.arange(len(pk[:8])+1,14)*pk[6]/7;pk=np.r_[pk[:8],[min(pk,key=lambda v:abs(v-q)) if abs(pk-q).min()<.3*pk[6]/7 else q for q in e]];s.W.append(2*np.pi*pk[[n-1 for n in NS]]*(1+.03j))   # above the 8th: the peak nearest to n x spacing, or that value if the peak is missing
    def solve(s,x):
        """cents errors (7,NN), peak dB (7,NN), jac cents, jac dB (7,6,n), poles"""
        if s.W is None:s.start(x)
        C=np.empty((7,NN));D=np.empty((7,NN));JC=np.empty((7,NN,s.n));JD=np.empty((7,NN,s.n));Wn=[];s.E=np.empty((7,NN));s.JE=np.empty((7,NN,s.n))
        for k,(nm,_,semi) in enumerate(FING):
            r,l,R=s.elements(x,k);W,Z,dc,dz,e,de=ff.solveE(s.W[k],r,l,R);f=s.fr[k];Wn.append(W)
            C[k]=[1200*np.log2(w.real/2/np.pi/BB)-(ETC[n]-100*semi)+OFF for w,n in zip(W,NS)];D[k]=Z
            JC[k]=dc[:,0]@f['Mr']+dc[:,1]@f['Ml'];JD[k]=dz[:,0]@f['Mr']+dz[:,1]@f['Ml'];s.E[k]=e;s.JE[k]=de[:,0]@f['Mr']+de[:,1]@f['Ml']
        s.Wn=Wn;return C,D,JC,JD
    def brass(s,x):                      # brassiness-type integral of r0/r over the open horn after the mouthpiece
        r,l,R=s.elements(x,0);m=len(s.mr);q=.0058/r[m:]*l[m:];f=s.fr[0];return q.sum(),-(q@f['Mr'][m:])+(.0058/r[m:])@f['Ml'][m:]
    def bore(s,x):
        r,l,R=s.elements(x,0);k=l>0;r,l=r[k],l[k];e=np.cumsum(l);return e-l/2,r

class MPV(np.ndarray):branch=()
def mpvec(spec,base=None):
    """mouthpiece vector with factors, spec 'back:0.8/neck:3' (vol, throat, neck, back); 'branch:Rs_pos_mL' adds a damped chamber"""
    v=np.array(ff.MPV if base is None else base,float).view(MPV);v.branch=tuple(getattr(base,'branch',()))
    for q in spec.split('/') if spec else ():
        k,f=q.split(':')
        if k=='branch':v.branch+=(tuple(map(float,f.split('_'))),)
        else:v[dict(vol=0,throat=2,neck=3,back=4)[k]]*=float(f)
    return v
def load(n):
    import json
    d=json.load(open(n+'.json'));A=d['args'];return Model(bool(A['comp']),wrap=bool(A.get('wrap',0)),mp=mpvec(A.get('mp',''))),np.array(d['x'])

import os
if os.environ.get("BR") and __name__=="model":import switch   # optional side branches, see switch.py
