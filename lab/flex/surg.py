"""Does the resonance one octave above a note set how far it can be bent? Changes one resonance of the computed trumpet (bach15, open) at a time.
surg.py B|A|H OUTDIR -> surg_<lip>.json in the current folder, about 100 s each | table: surg_table.py. env QS=2,3 only these partials."""
import sys,json,os,numpy as np
T,O=sys.argv[1:3];CW=os.getcwd();HERE=os.path.dirname(os.path.abspath(__file__));LP={'B':'','A':'3.808,0.459,0.000189,2.038,0,0,2.302','H':'3.0,0.65,0.000189,1.85,0,0,2.302'}[T]
if LP:os.environ['TM_LIP']=LP
sys.path.insert(0,HERE+'/..')
import lab as L,play;tm=play.tm;M=L.M;ff=L.ff;out=os.path.join(CW,O,'w'+T);os.makedirs(out,exist_ok=True)
mp=json.load(open(HERE+'/../bach15.json'))['mp'];C,_=L.lin(mp,keys=[0]);f=np.arange(30.,6400.,2.)
r,l,R=L.full(mp,0);Z,H=ff.zcurve(f,r,l,R);b=out+'/base';play.modes(f,Z,H,r,l,R,b);ln=open(b).read().splitlines();D=np.array([list(map(float,x.split())) for x in ln[1:]])
def run(q,name,own=1,ownw=1,k2=1,s2=0,k3=1):
    fr=M.BB*2**((C[0,list(M.NS).index(q)]+M.ETC[q]-M.OFF)/1200);d=D.copy();fp=d[:,1]/2/np.pi;sharp=abs(d[:,0]/d[:,1])<.05
    def near(x):i=np.argmin(abs(fp-x)+1e9*~sharp);return i
    i=near(fr);d[i,2:4]*=own*ownw;d[i,0]*=ownw          # ownw: same peak, wider; own: same width, lower/higher
    i=near(2*fr);w2=d[i,1];d[i,2:4]*=k2;d[i,1]*=2**(s2/1200);c2=1200*np.log2(fp[i]/2/fr);i=near(3*fr);d[i,2:4]*=k3
    p='%s/%d_%s'%(out,q,name);open(p,'w').write('\n'.join([ln[0]]+[' '.join(map(repr,map(float,x))) for x in d])+'\n')
    P=2000+500*(q-2);g=tm.play_map(p,p+'m',P=(P,P,1),HZ=(fr*.45,fr*1.12,300),dur=.4,dt=1/96000);c=1200*np.log2(np.maximum(g['f0_hz'],1)/fr)
    s=(g['status']=='ok')&(g['clarity']>.9)&(g['mouthpiece_rms_pa']>.05*g['mouth_pa'])&(abs(c)<150);z=np.flatnonzero(s)
    if len(z)<4:return dict(n=q,case=name)
    u=max(np.split(z,np.flatnonzero(np.diff(z)>1)+1),key=len)
    return dict(n=q,case=name,c2=c2,run=float(np.ptp(c[u])),lo=float(c[u].min()),hi=float(c[u].max()),lipw=float(1200*np.log2(g['lip_hz'][u[-1]]/g['lip_hz'][u[0]])),att=float(np.nanmedian(g['attack_fine_s'][s])*1e3),flow=float(np.median(g['mean_flow_m3_s'][s])))
K=dict(base={},own_low=dict(own=.7),own_high=dict(own=1.4),own_wide=dict(ownw=1.4),oct_weak=dict(k2=.5),oct_strong=dict(k2=1.5),oct_dn=dict(s2=-50),oct_up=dict(s2=50),tw_weak=dict(k3=.5),tw_strong=dict(k3=1.5))
o=[run(q,n,**k) for q in map(int,os.environ.get('QS','2,3,4,5,6,8').split(',')) for n,k in K.items()];json.dump(o,open('%s/surg_%s.json'%(CW,T),'w'))
