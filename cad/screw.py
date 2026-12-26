"""Twist-ring version of the prototype: front (outside thread), film, rear (flange), ring nut that slides over the shank and pulls the flange on. No bolts; two pins stop
the rear from turning, so the film is never dragged. Bore, chamber and film gap are the same as in build.py. MP=N3 python3 screw.py OUTDIR"""
import sys,os,numpy as np,cadquery as cq,trimesh,ezdxf,geom as G
O=sys.argv[1];os.makedirs(O,exist_ok=True);ZJ,RI,RO,ZD=G.ZJ,G.RI,G.RO,G.ZD;b=np.array(G.BORE)
P,DEP,CR=4.,1.,.7                    # thread: pitch, depth, crest width; 45 deg flanks (prints without support)
RT=13.;RFL=12.8;TF=3.;CL=.2         # thread root radius, flange/film radius, flange thickness, clearance (radial and axial)
Z0,Z1=ZJ-10.,ZJ-1.;RN=16.5;LIP=2.5;RP,DP=11.4,1.6;FILM=.1   # thread range, ring radius, ring lip, pin circle and hole (1.5 mm rod)
def rev(p):return cq.Workplane('XZ').polyline([(r,z) for z,r in p]).close().revolve(360,(0,0,0),(0,1,0))
def cyl(r,a,c):return cq.Workplane('XY',origin=(0,0,a)).circle(r).extrude(c-a)
bore=lambda a,c:[(z,r) for z,r in sorted(set([(z,r) for z,r in G.BORE if a<=z<=c]+[(z,float(np.interp(z,*b.T))) for z in(a,c)]))]
def ridge(g,a,c):                    # helical ridge grown by g on every side, cut to a..c
    r0=RT-.3;h=CR/2+g;w=h+DEP+.3+0*g;top=RT+DEP+g;n=int((ZJ+1-Z0)/P)+3;pr=[(r0,-w-g),(top,-h),(top,h),(r0,w+g)]
    hx=cq.Wire.makeHelix(P,n*P,r0,center=cq.Vector(0,0,0));s=cq.Workplane('XZ').polyline(pr).close().sweep(cq.Workplane(hx),isFrenet=True)
    return s.translate((0,0,Z0-P)).intersect(cyl(RT+DEP+2,a,c))
t=np.linspace(0,np.pi/2,9);inner=bore(1.2,ZJ);ri=inner[0][1]
rim=[(1.2*(1-np.sin(a)),ri+(10.6-ri)*(1-np.cos(a))) for a in t][1:]+[(3.*(1-np.cos(a)),10.6+2.9*np.sin(a)) for a in t][1:]
ZG=ZJ-ZD-3.4                         # holding ring of the front
front=rev(inner[::-1]+rim+[(7,13.2),(13,11.),(20,8.6),(28,7.4),(ZG-7.6,7.4),(ZG,15.),(Z0-1.2,15.),(Z0-1.2+.01,RT),(ZJ,RT)])
front=front.union(ridge(0,Z0,Z1)).cut(cyl(RO,ZJ-ZD,ZJ).cut(cyl(RI,ZJ-ZD-1,ZJ+1)))
pins=[(RP,0),(-RP,0)];hole=lambda a,c:cq.Workplane('XY',origin=(0,0,a)).pushPoints(pins).circle(DP/2).extrude(c-a)
front=front.cut(hole(ZJ-4,ZJ+1))
re=lambda z:4.85+(G.LEN-z)*.025;E=ZJ+TF
rear=rev(bore(ZJ,G.LEN)[::-1]+[(ZJ,RFL),(E,RFL),(E,7.5),(E+1.5,7.5),(E+3.5,re(E+3.5)),(G.LEN,re(G.LEN))]).cut(hole(ZJ-1,ZJ+2.))
A=Z0-.2;zf=E+FILM                    # ring in the tightened position (film in place)
ring=cyl(RN,A,zf+LIP).cut(cyl(7.9,A-1,zf+LIP+1)).cut(cyl(RT+CL,A-1,zf)).cut(ridge(CL,A-1,ZJ+.8))
for z,q in((A,ring),):               # grip: 16 shallow flutes
    ring=ring.cut(cq.Workplane('XY',origin=(0,0,A-1)).polarArray(RN+1.4,0,360,16).circle(2.1).extrude(zf+LIP-A+2))
front=front.cut(cq.Workplane('XY',origin=(0,0,ZG-8)).polarArray(15.+1.4,0,360,16).circle(2.1).extrude(Z0-1.2-ZG+8))
doc=ezdxf.new(units=4);ms=doc.modelspace();R1=G.R1
for k,(name,deg) in enumerate(G.FILMS.items()):
    c=(k*32.,0.);ms.add_circle(c,RFL-.1);[ms.add_circle((c[0]+x,y),.9) for x,y in pins];ms.add_text(name,height=2.5).set_placement((c[0]-1,8.3))
    if not deg:ms.add_circle(c,R1);continue
    a0,a1=270-deg/2,270+deg/2;Q=lambda r,a:(c[0]+r*np.cos(np.radians(a)),r*np.sin(np.radians(a)));K=RI+1.5
    ms.add_arc(c,R1,a1,a0);ms.add_arc(c,K,a0,a1);ms.add_line(Q(R1,a0),Q(K,a0));ms.add_line(Q(R1,a1),Q(K,a1))
doc.saveas(O+'/films.dxf')
rs=rear.translate((0,0,FILM))        # as assembled
parts=dict(front=front,rear=rear,ring=ring)
for n,s in parts.items():
    cq.exporters.export(s,O+'/%s.step'%n);cq.exporters.export(s,O+'/%s.stl'%n,tolerance=.01,angularTolerance=.08);m=trimesh.load(O+'/%s.stl'%n)
    print(n,'valid',s.val().isValid(),'watertight',m.is_watertight,'bodies',m.body_count,'solids',s.solids().size(),'vol %.0f / cad %.0f'%(m.volume,s.val().Volume()),'size',m.extents.round(1))
v=lambda q:q.val().Volume() if q.solids().size() else 0.
print('overlap mm3: front-ring %.4f rear-ring %.4f front-rear %.4f'%(v(front.intersect(ring)),v(rs.intersect(ring)),v(front.intersect(rs))))
print('holds: ring pulled back by 0.6 mm hits the thread, overlap %.1f mm3'%v(front.intersect(ring.translate((0,0,.6)))))
print('ring passes over the shank: shank max r %.2f < 7.9; flange r %.2f < ring thread %.2f'%(7.5,RFL,RT+CL))
print('chamber mL %.3f'%(v(cyl(RO,ZJ-ZD,ZJ).cut(cyl(RI,ZJ-ZD,ZJ)))/1e3),'outer dia %.0f'%(2*RN),'length %.1f'%G.LEN)
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt;from matplotlib.patches import Circle
fig=plt.figure(figsize=(210/25.4,297/25.4));ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,210);ax.set_ylim(0,297);ax.axis('off')
for k,(n,deg) in enumerate(G.FILMS.items()):
    for j in range(3):
        x,y=45+k*40,225-j*36;ax.add_patch(Circle((x,y),RFL-.1,fill=False,lw=.4));[ax.add_patch(Circle((x+u,y),.9,fill=False,lw=.4)) for u,_ in pins];ax.text(x,y+8.3,n,ha='center',fontsize=9)
        if not deg:ax.add_patch(Circle((x,y),R1,fill=False,lw=.4));continue
        p=np.radians(np.linspace(270+deg/2,270-deg/2+360,200));q=np.radians(np.linspace(270-deg/2,270+deg/2,60));ax.fill(x+np.r_[R1*np.cos(p),(RI+1.5)*np.cos(q)],y+np.r_[R1*np.sin(p),(RI+1.5)*np.sin(q)],fill=False,lw=.4)
ax.plot([45,145],[125,125],'k',lw=.8);[ax.plot([u,u],[123,127],'k',lw=.8) for u in(45,145)];ax.text(95,129,'100 mm - check with a ruler (print at 100 %)',ha='center',fontsize=9)
ax.text(105,265,'Twist-ring version: film templates 1:1, cut from 0.10 mm PET film (OHP sheet)',ha='center',fontsize=11);ax.text(105,257,'0 = blank (chamber shut)   A = weak   B = standard   C = strong',ha='center',fontsize=10);fig.savefig(O+'/films.pdf');fig.savefig(O+'/films.png',dpi=90)
