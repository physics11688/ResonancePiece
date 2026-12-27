"""Dial version of N3: front, rear, captive ring nut. The rear face has three shallow windows (narrow, middle, wide) open to the bore; the front has one deep notch open to the
chamber. Turning the rear in 90 deg steps puts window 0 (none), 1, 2 or 3 under the notch. Four keys fix the steps. MP=N8 python3 dial.py OUTDIR (N8: current shape, N9: faster 8th, N7, N6, N5, N3: earlier)
SLIM=1 (default): the chamber follows the bore, 27 mm across; SLIM=0: first version with a plain ring chamber, 33 mm
CUP=file.csv: rim and cup of a real mouthpiece, lines "depth_mm,radius_mm" from the outer edge of the rim over its highest point (depth 0) down to the throat
(default: the 1-1/2C estimate of ../lab/cup15.py; CUP=old: the first generic cup, 1.6 mL, too large)"""
import sys,os,numpy as np,cadquery as cq,trimesh,geom as G
from shutter import MU
O=sys.argv[1];os.makedirs(O,exist_ok=True);ZJ=G.ZJ;b=np.array(G.BORE);R1=G.R1
RI,RO,ZD=7.5,10.3,12.7;RB_,RA=6.1,6.8;H=.15;NOTCH,ND=44.,1.2     # chamber; notch bottom radius, window outer radius; window depth; notch angle and depth
SLIM=os.environ.get('SLIM','1')=='1'
WIN=[float(q) for q in os.environ.get('WIN','12.05,18.1,24.1' if SLIM else '12.5,18.8,25').split(',')]        # window angles for steps 1,2,3
P,DEP,CR=4.,1.,.7;RT=13.;RFL=12.8;TF=3.;CL=.2;Z0,Z1=ZJ-10.,ZJ-1.;RN=16.5;LIP=2.5;K0,K1,KW,KH=11.3,12.6,4.,1.2       # keys: radii, width, height
RS,WALL,FL=15.,1.1,2.1                 # shoulder radius, wall between bore and chamber, flute cutter radius
if SLIM:RI,RO,RB_,RA=7.3,8.9,6.05,6.7;DEP,RT,RFL,RN=.8,11.,10.8,13.4;K0,K1,KW=9.65,10.8,3.5;RS,FL=13.,1.9
if G.NAME in('N5','N6','N7','N8','N9'):                    # narrower joint: wider sealing faces and walls inside the same 27 mm; windows from the wanted resistances
    RB_,RA,RI,RO,WALL=R1+1.4,6.15,6.95,8.7,1.3;WIN=[6*MU*np.log(RB_/R1)/(np.pi*(H*1e-3)**3)*360/q for q in((1.3e8,9e7,6.3e7) if G.NAME in('N8','N9') else (1.6e8,1.2e8,8e7) if G.NAME in('N6','N7') else (8e7,5.5e7,4e7))]
def rev(p):return cq.Workplane('XZ').polyline([(r,z) for z,r in p]).close().revolve(360,(0,0,0),(0,1,0))
def cyl(r,a,c):return cq.Workplane('XY',origin=(0,0,a)).circle(r).extrude(c-a)
def sec(r0,r1,mid,deg,a,c):
    t=np.radians(np.linspace(mid-deg/2,mid+deg/2,24));Q=lambda r,ts:[(r*np.cos(u),r*np.sin(u)) for u in ts]
    wedge=cq.Workplane('XY',origin=(0,0,a)).polyline([(0,0)]+Q(2*r1,t)).close().extrude(c-a);return wedge.intersect(cyl(r1,a,c).cut(cyl(r0,a-1,c+1)))
bore=lambda a,c:[(z,r) for z,r in sorted(set([(z,r) for z,r in G.BORE if a<=z<=c]+[(z,float(np.interp(z,*b.T))) for z in(a,c)]))]
def ridge(g,a,c):
    r0=RT-.3;h=CR/2+g;w=h+DEP+.3;n=int((ZJ+1-Z0)/P)+3
    s=cq.Workplane('XZ').polyline([(r0,-w-g),(RT+DEP+g,-h),(RT+DEP+g,h),(r0,w+g)]).close().sweep(cq.Workplane(cq.Wire.makeHelix(P,n*P,r0)),isFrenet=True)
    return s.translate((0,0,Z0-P)).intersect(cyl(RT+DEP+2,a,c))
v=lambda q:q.val().Volume() if q.solids().size() else 0.
def keys(g,a,c):
    s=None
    for k in range(4):
        q=cq.Workplane('XY',origin=(0,0,a)).center((K0-g+K1+5*g)/2,0).rect(K1-K0+6*g,KW+2*g).extrude(c-a).rotate((0,0,0),(0,0,1),90*k+45);s=q if s is None else s.union(q)
    return s
def grip(s,r,a,c):return s.cut(cq.Workplane('XY',origin=(0,0,a)).polarArray(r+1.4,0,360,16).circle(FL).extrude(c-a))
if SLIM:                             # chamber outline: full wall 2 mm below the face, then 45 deg down to bore+WALL, as deep as the volume needs
    zz=np.linspace(0,22,221);ri_=np.maximum(np.interp(ZJ-zz,*b.T)+WALL,RI-np.maximum(0,zz-2.));ri_=np.minimum(ri_,RI);cv=np.r_[0,np.cumsum(np.pi*(RO**2-((ri_[1:]+ri_[:-1])/2)**2)*.1)]
    ZD=float(np.interp(G.VOL*1e3-np.pi*(RI**2-RB_**2)*ND*NOTCH/360,cv,zz));q=[(ZJ-a,float(np.interp(a,zz,ri_))) for a in np.r_[0,np.arange(2.,ZD,1.),ZD]];cham=rev([(ZJ,RO)]+q+[(ZJ-ZD,RO)]);print('chamber depth %.1f, inner radius at the bottom %.2f'%(ZD,q[-1][1]))
else:cham=cyl(RO,ZJ-ZD,ZJ).cut(cyl(RI,ZJ-ZD-1,ZJ+1))
t=np.linspace(0,np.pi/2,9);inner=bore(1.2,ZJ);ZB,ri=1.07,16.97/2     # inside of the rim: 16.97 mm at .042 in depth (published measurement of a 1.5C-size piece; Bach nominal 17.00)
ZG=ZJ-ZD-3.4
rim=[(ZB*(1-np.sin(a)),ri+(10.6-ri)*(1-np.cos(a))) for a in t][1:]+[(3.*(1-np.cos(a)),10.6+2.9*np.sin(a)) for a in t][1:]
RTH={'N6':2.1,'N7':2.2,'N8':2.35,'N9':2.35}.get(G.NAME,1.85);TH=next(z for z,r in G.BORE if r<=RTH+.01)  # start of the throat
CUP=os.environ.get('CUP',os.path.dirname(os.path.abspath(__file__))+'/../lab/data/cup15c.csv')
if CUP!='old':                       # contour file
    c=np.loadtxt(CUP,delimiter=',');k=int(np.argmin(c[:,0]));c[:,0]-=c[k,0];assert c[0,1]>c[-1,1],'start at the outer edge';out=[tuple(q) for q in c[:k+1]];cup=c[k:]
    j=len(cup) if cup[-1,1]>RTH else int(np.argmax(cup[:,1]<=RTH));cup=cup[:j];assert cup[-1,1]<max(2.6,RTH+.35),'contour must reach the throat (radius below %.2f mm)'%max(2.6,RTH+.35)
    TH=max(TH,cup[-1,0]+.3);inner=[tuple(q) for q in cup]+[(TH,RTH)]+[q for q in bore(1.2,ZJ) if q[0]>TH+.05]
    rim=[] if len(out)<2 else out[::-1][1:];RIMR=out[0][1];ZR=out[0][0]
else:                                # generic: the same points as in the acoustic model, joined by a smooth curve
    from scipy.interpolate import PchipInterpolator
    f=PchipInterpolator(*np.vstack([[ZB,ri],b[(b[:,0]>1.5)&(b[:,0]<=TH+8)]]).T);inner=[(z,float(f(z))) for z in np.r_[np.arange(ZB,TH-.1,.4),TH]]+[q for q in bore(1.2,ZJ) if q[0]>TH+.05];RIMR=13.5;ZR=3.
zz_=np.linspace(0,TH,600);q_=np.array(inner);q_=q_[q_[:,0]<=TH];vol=lambda x:np.trapezoid(np.pi*np.interp(zz_,*np.array(x).T)**2,zz_)*1e-3
print('cup: inside diameter 1.07 mm below the top %.2f, depth to throat %.1f, volume %.3f mL (acoustic model %.3f) | rim outside dia %.1f'%(2*np.interp(1.07,*q_.T),TH,vol(q_),vol(b[b[:,0]<=TH]),2*RIMR))
front=rev(inner[::-1]+rim+[(max(7,ZR+2),min(13.2,RIMR-.3)),(13,11.),(20,8.6),(28,7.4),(ZG-(RS-7.4),7.4),(ZG,RS),(Z0-1.2,RS),(Z0-1.2+.01,RT),(ZJ,RT)]).union(ridge(0,Z0,Z1))
front=front.cut(cham);v0=v(front);front=front.cut(sec(RB_,RI+.5,90,NOTCH,ZJ-ND,ZJ+1));vn=v0-v(front)
front=front.union(keys(0,ZJ-.5,ZJ+KH));front=grip(front,RS,ZG-8,Z0-1.2);front=front.cut(cq.Workplane('XZ',origin=(0,20,0)).center(0,20.).circle(1.).extrude(12.2))
re=lambda z:4.85+(G.LEN-z)*.025;E=ZJ+TF;C=E+LIP
rear=rev(bore(ZJ,G.LEN)[::-1]+[(ZJ,RFL),(E,RFL),(E,7.5),(C,7.5),(C+.01,re(C)),(G.LEN,re(G.LEN))]).cut(keys(.12,ZJ-1,ZJ+KH+.3))
STEP=[90,0,-90,180]                   # angle on the rear where step 0,1,2,3 sits (step n is chosen by turning this place under the notch at +90)
wv=[]
for n,w in zip((1,2,3),WIN):q=v(rear);rear=rear.cut(sec(R1-1.,RA,STEP[n],w,ZJ-1,ZJ+H));wv.append(q-v(rear))
for n in(1,2,3):                      # dots on the collar end face
    for j in range(n):a=np.radians(STEP[n]+(j-(n-1)/2)*17);rear=rear.cut(cq.Workplane('XY',origin=(6.5*np.cos(a),6.5*np.sin(a),C-.5)).circle(.55).extrude(1))
A=Z0-.2;pv=np.pi*(RN**2-(RT+CL)**2)*(E-A)
for e in(.8,.37,.61):
    skirt=cyl(RN,A,E).cut(ridge(CL,A-1,ZJ+e).union(cyl(RT+CL,A-2,E+1)))
    if v(skirt)<pv-150:break
else:raise SystemExit('thread not cut')
ring=grip(skirt.union(cyl(RN,E,E+LIP).cut(cyl(7.8,E-1,E+LIP+1))),RN,A-1,E+LIP+1)
for n,s in dict(front=front,rear=rear,ring=ring).items():
    cq.exporters.export(s,O+'/%s.step'%n);cq.exporters.export(s,O+'/%s.stl'%n,tolerance=.008,angularTolerance=.08);m=trimesh.load(O+'/%s.stl'%n)
    print(n,'valid',s.val().isValid(),'watertight',m.is_watertight,'bodies',m.body_count,'vol %.0f / cad %.0f'%(m.volume,v(s)),'size',m.extents.round(1))
turn=lambda s,a:s.rotate((0,0,0),(0,0,1),a)
print('ring: overlap front %.4f rear %.4f | pulled 0.6 mm %.1f (holds)'%(v(front.intersect(ring)),v(rear.intersect(ring)),v(front.intersect(ring.translate((0,0,.6))))))
print('chamber+notch %.0f mm3, target %.0f'%(v(cham)+vn,G.VOL*1e3))
nt=sec(RB_,RI+.5,90,NOTCH,ZJ-ND,ZJ+.0);thin=lambda q:q.translate((0,0,-.05))
for n in range(4):
    r=turn(rear,90-STEP[n]);open_=[]
    for a in(-4,0,4):                 # which windows lie under the notch, also when 4 deg off
        hit=[k+1 for k,w in enumerate(WIN) if abs((STEP[k+1]-STEP[n]+a+180)%360-180)<(w+NOTCH)/2];open_.append(hit)
    R=6*MU*np.log(RB_/R1)/(np.pi*(H*1e-3)**3)*360/WIN[n-1] if n else np.inf
    print('step',n,'overlap front-rear %.4f mm3'%v(front.intersect(r)),'| turned 10 deg off: %.2f (keys stop it)'%v(front.intersect(turn(r,10))),'| windows under notch at -4,0,+4 deg',open_,'| R %.2e'%R)
print('window angles',np.round(WIN,1),'window volumes',np.round(wv,3),'| seal widths: notch-bore %.2f, window-chamber %.2f, chamber-key slot %.2f'%(RB_-R1,RI-RA,K0-.12-RO),'| release: pull %.1f mm = %.2f turn of the ring'%(KH,KH/P),'| dia %.0f length %.0f'%(2*max(RN,RS,13.5),G.LEN),'| ring cover over thread %.2f, chamber outer wall %.1f'%(RN-(FL-1.4)-(RT+DEP+CL),RT-RO))
