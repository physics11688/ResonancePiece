"""CAD of the prototype: front.step/stl, rear.step/stl, film templates (films.dxf 1:1), checks. build.py OUTDIR"""
import sys,os,numpy as np,cadquery as cq,geom as G
O=sys.argv[1];os.makedirs(O,exist_ok=True)
ZJ,RI,RO,ZD=G.ZJ,G.RI,G.RO,G.ZD;RB,RF=G.RB,G.RF          # bolt circle, flange radius
TF=3.;HB=3.2                                             # rear flange thickness; bolt holes also align the parts (both joint faces stay flat, to be lapped)
b=np.array(G.BORE);zz=lambda a,c,n:[(z,float(np.interp(z,*b.T))) for z in np.linspace(a,c,n)]
def rev(p):return cq.Workplane('XY').polyline([(r,z) for z,r in p]).close().revolve(360,(0,0,0),(0,1,0))
bore=lambda a,c:[(z,r) for z,r in sorted(set([(z,r) for z,r in G.BORE if a<=z<=c]+zz(a,c,2)))]
# front: rim (rounded), cup, body, flange with the chamber groove open to the joint face
t=np.linspace(0,1,13);inner=bore(1.2,ZJ);ri=inner[0][1]
rim=[(1.2*(1-np.sin(a))+0*a,ri+(10.6-ri)*(1-np.cos(a))) for a in np.linspace(0,np.pi/2,9)][1:]          # inner edge -> crown
rim+=[(3.*(1-np.cos(a)),10.6+2.9*np.sin(a)) for a in np.linspace(0,np.pi/2,9)][1:]                       # crown -> outer edge r 13.5
ZF=ZJ-ZD-2.4                                                                                            # flange start
outer=[(7,13.2),(13,11.0),(20,8.6),(28,7.4),(ZF-6,7.4),(ZF,RF-3.),(ZF+.01,RF)]
p=inner[::-1]+rim+outer+[(ZJ,RF)]
front=rev(p).cut(cq.Workplane('XZ',origin=(0,ZJ,0)).circle(RO).circle(RI).extrude(ZD))
ang=[90,210,330];pts=[(RB*np.cos(np.radians(a)),RB*np.sin(np.radians(a))) for a in ang]
def holes(z0,z1,d):return cq.Workplane('XZ',origin=(0,z1,0)).pushPoints(pts).circle(d/2).extrude(z1-z0)
front=front.cut(holes(ZF-8,ZJ+1,HB)).cut(holes(ZF-8,ZF,7.2))                                           # room for M3 nuts
# rear: flange with aligning lip, shank taper 1:20, small end 9.7 mm diameter
re=lambda z:4.85+(G.LEN-z)*.025
CO=[(ZJ+TF,7.5),(ZJ+TF+1.5,7.5),(ZJ+TF+3.5,re(ZJ+TF+3.5))] if G.NAME else [(ZJ+TF,re(ZJ+TF))]     # collar where the bulge leaves a thin wall
p=bore(ZJ,G.LEN)[::-1]+[(ZJ,RF),(ZJ+TF,RF)]+CO+[(G.LEN,re(G.LEN))]
rear=rev(p).cut(holes(ZJ-3,ZJ+TF+1,HB))
for n,s in(('front',front),('rear',rear)):
    cq.exporters.export(s,O+'/%s.step'%n);cq.exporters.export(s,O+'/%s.stl'%n,tolerance=.01,angularTolerance=.05)
# films: cut from 0.1 mm PET. notch = sector from the bore over the inner land into the chamber
import ezdxf
doc=ezdxf.new(units=4);ms=doc.modelspace();R1=float(np.interp(ZJ,*b.T));k=0
for name,deg in G.FILMS.items():
    c=(k*45.,0.);k+=1;ms.add_circle(c,RF-.2);[ms.add_circle((c[0]+x,c[1]+y),1.7) for x,y in pts];ms.add_text(name,height=3).set_placement((c[0]-1,c[1]-16))
    if not deg:ms.add_circle(c,R1);continue
    a0,a1=270-deg/2,270+deg/2;P=lambda r,a:(c[0]+r*np.cos(np.radians(a)),c[1]+r*np.sin(np.radians(a)));RN=RI+1.5
    ms.add_arc(c,R1,a1,a0);ms.add_arc(c,RN,a0,a1);ms.add_line(P(R1,a0),P(RN,a0));ms.add_line(P(R1,a1),P(RN,a1))
doc.saveas(O+'/films.dxf')
import trimesh
F,Q=[trimesh.load(O+'/%s.stl'%n) for n in('front','rear')]
for n,m,s in(('front',F,front),('rear',Q,rear)):print(n,'watertight',m.is_watertight,'bodies',m.body_count,'volume mm3 %.0f (cad %.0f)'%(m.volume,s.val().Volume()),'size',m.extents.round(1),'solids',s.solids().size())
print('overlap mm3',front.intersect(rear).val().Volume() if front.intersect(rear).solids().size() else 0)
sec=lambda m,y:sorted(round(float(np.hypot(p[:,0],p[:,2]).mean()),2) for p in m.section([0,1,0],[0,y,0]).discrete)
for z in(5,12,20,40,50,ZJ-1):print('front z',z,'mean loop radii',sec(F,z)[:6])
for z in(ZJ+2,ZJ+9,G.LEN-11,G.LEN-1):print('rear z',z,sec(Q,z))
w=[(z,re(z)-float(np.interp(z,*b.T))) for z in np.arange(ZJ+TF+3.5,G.LEN+.1,1)];print('shank wall min %.2f mm at z %.0f'%min((t,z) for z,t in w));print('bore volume mL %.2f'%(np.trapezoid(np.pi*b[:,1]**2,b[:,0])/1e3))
