"""Dimensions (mm) of the prototype: z from the rim plane toward the trumpet, r = radius. Bore is a GENERIC 1-1/2C-size mouthpiece, not a copy of any product."""
import os,json,numpy as np
MU=1.86e-5
BORE=[(0, 8.5), (2, 8.35), (4, 7.8), (6, 6.7), (7.5, 5.4), (9, 3.9), (10.5, 2.8), (12, 2.1), (13.5, 1.85), (21, 1.85), (32, 2.35), (45, 3.1), (56, 3.6), (70, 3.98), (85, 4.12)]
ZJ=56.          # joint = chamber mouth
RI,RO,ZD=6.5,11.5,10.6   # chamber: inner, outer radius, depth (opens toward the joint face)
VOL=np.pi*(RO**2-RI**2)*ZD*1e-3
R1=3.6
RB,RF=15.,19.   # bolt circle, flange radius
LEN=85.;NAME=os.environ.get('MP','')
if NAME=='N2':   # adopted ordinary-trumpet design (../lab): joint at the widest point, both halves open to it
    _b=np.array(json.load(open(os.path.dirname(os.path.abspath(__file__))+'/../lab/N2.json'))['mp']['bore']);LEN=91.;_b[-1,0]=LEN;ZJ=60.;R1=float(np.interp(ZJ,*_b.T))
    BORE=[tuple(q) for q in _b if q[0]<ZJ-.3]+[(ZJ,R1)]+[tuple(q) for q in _b if q[0]>ZJ+.3]
def Rs(deg,h):  # viscous radial flow between flat faces, sector of deg degrees, gap h (m)
    return 6*MU*np.log(RI/R1)/(np.pi*h**3)*360/deg
FILMS={'0':0,'A':37.5,'B':75,'C':150}
if NAME=='N2':FILMS={'0':0,'A':52,'B':103,'C':206}   # B = the design value 3.5e7 Pa s/m3
if NAME=='N3':   # shorter, smaller chamber (2 mL), gentler widening
    _b=np.array(json.load(open(os.path.dirname(os.path.abspath(__file__))+'/../lab/%s.json'%os.environ.get('N3SRC','N3')))['mp']['bore']);_b[-1,0]=LEN;ZJ=57.;R1=float(np.interp(ZJ,*_b.T))
    BORE=[tuple(q) for q in _b if q[0]<ZJ-.3]+[(ZJ,R1)]+[tuple(q) for q in _b if q[0]>ZJ+.3]
    RI,RO,ZD=6.5,10.,11.;RB,RF=13.2,17.2;VOL=np.pi*(RO**2-RI**2)*ZD*1e-3;FILMS={'0':0,'A':47,'B':float(os.environ.get('N3DEG','94')),'C':188}   # B = 4.0e7 Pa s/m3
if NAME in('N5','N6','N7','N8','N9'):   # N3 idea re-tuned on the 1-1/2C estimate and a measured Bach 10 backbore (N5.json); length 87.3; strength given directly as resistance RS5
    _b=np.array(json.load(open(os.path.dirname(os.path.abspath(__file__))+('/../lab/%s.json'%os.environ.get('N7SRC',NAME) if NAME in('N7','N8','N9') else '/../lab/N5.json')))['mp']['bore']);LEN=float(_b[-1,0]);ZJ=57.;R1=float(np.interp(ZJ,*_b.T))
    BORE=[tuple(q) for q in _b if q[0]<ZJ-.3]+[(ZJ,R1)]+[tuple(q) for q in _b if q[0]>ZJ+.3]
    RI,RO,ZD=6.5,10.,11.;VOL=np.pi*(RO**2-RI**2)*ZD*1e-3;RS5=float(os.environ.get('RS5','4e7'));Rs=lambda deg,h:RS5;FILMS={'0':0,'B':94}
if NAME=='N6':   # N5 with the throat opened to 4.2 mm, fading out from 22 to 45 mm: no note heavier than the 1-1/2C reference
    BORE=[(z,r if z<8.5 else max(r,2.1) if z<=22 else r+.27*max(0.,(45-z)/23)) for z,r in BORE];RS5=float(os.environ.get('RS5','8e7'))
if NAME=='N7':RS5=float(os.environ.get('RS5','8e7'))   # N6 re-optimised with the 4.2 mm throat already in the shape (lab/N7.json): attack of the 8th restored
if NAME=='N9':RS5=float(os.environ.get('RS5','6.3e7'))   # N8 with the attack of the 8th restored, wall of the shank kept (lab/N9.json)
if NAME=='N8':RS5=float(os.environ.get('RS5','6.3e7'))   # attack, F4 and the pitch of the 8th together: throat 4.7 mm, stronger windows (lab/N8.json)
