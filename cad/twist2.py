"""Two-part, film-free prototype: front and rear screw directly together. The narrow gap into the chamber is a shallow recess in the end face of the front.
MP=N3 python3 twist2.py OUTDIR   (env H gap depth mm, N3DEG its angle)"""
import sys,os,numpy as np,cadquery as cq,trimesh,geom as G
O=sys.argv[1];os.makedirs(O,exist_ok=True);ZJ,RI,RO,ZD=G.ZJ,G.RI,G.RO,G.ZD;b=np.array(G.BORE);H=float(os.environ.get('H','0.15'));DEG=float(os.environ.get('N3DEG','32'))
P,DEP,CR=4.,1.,.7;RT=12.;CL=.2;Z0,Z1=ZJ-10.,ZJ-1.;RN=15.5;TF=3.5
def rev(p):return cq.Workplane('XZ').polyline([(r,z) for z,r in p]).close().revolve(360,(0,0,0),(0,1,0))
def cyl(r,a,c):return cq.Workplane('XY',origin=(0,0,a)).circle(r).extrude(c-a)
bore=lambda a,c:[(z,r) for z,r in sorted(set([(z,r) for z,r in G.BORE if a<=z<=c]+[(z,float(np.interp(z,*b.T))) for z in(a,c)]))]
def ridge(g,a,c):
    r0=RT-.3;h=CR/2+g;w=h+DEP+.3;n=int((ZJ+1-Z0)/P)+3
    s=cq.Workplane('XZ').polyline([(r0,-w-g),(RT+DEP+g,-h),(RT+DEP+g,h),(r0,w+g)]).close().sweep(cq.Workplane(cq.Wire.makeHelix(P,n*P,r0)),isFrenet=True)
    return s.translate((0,0,Z0-P)).intersect(cyl(RT+DEP+2,a,c))
t=np.linspace(0,np.pi/2,9);inner=bore(1.2,ZJ);ri=inner[0][1]
rim=[(1.2*(1-np.sin(a)),ri+(10.6-ri)*(1-np.cos(a))) for a in t][1:]+[(3.*(1-np.cos(a)),10.6+2.9*np.sin(a)) for a in t][1:]
ZG=ZJ-ZD-3.4;RG=14.2
front=rev(inner[::-1]+rim+[(7,13.2),(13,11.),(20,8.6),(28,7.4),(ZG-6.8,7.4),(ZG,RG),(Z0-1.2,RG),(Z0-1.2+.01,RT),(ZJ-.3,RT),(ZJ,RT-.3)])
front=front.union(ridge(0,Z0,Z1)).cut(cyl(RO,ZJ-ZD,ZJ).cut(cyl(RI,ZJ-ZD-1,ZJ+1)))
front=front.cut(cq.Workplane('XY',origin=(0,0,ZG-8)).polarArray(RG+1.4,0,360,16).circle(2.1).extrude(Z0-1.2-ZG+8))
a=np.radians(np.linspace(90-DEG/2,90+DEG/2,16));R8=(RI+RO)/2
gap=cq.Workplane('XY',origin=(0,0,ZJ-H)).polyline([(0,0)]+[(R8*np.cos(u),R8*np.sin(u)) for u in a]).close().extrude(H+1);v0=front.val().Volume();front=front.cut(gap);vg=v0-front.val().Volume()
vd=front.val().Volume();front=front.cut(cq.Workplane('XZ',origin=(0,20,0)).center(0,20.).circle(1.).extrude(12.2));print('dimple depth about 0.8 mm, volume %.2f mm3'%(vd-front.val().Volume()))   # on the neck, in line with the gap; keep it up
re=lambda z:4.85+(G.LEN-z)*.025;E=ZJ+TF;A=Z0-.2
pv=np.pi*(RN**2-(RT+CL)**2)*(ZJ-A)
for e in(.8,.37,-.05,.61):           # OCC sometimes returns the uncut body: check, and move the hidden end of the cutter
    for d in(1.,.73,1.31):
        cutter=ridge(CL,A-d,ZJ+e).union(cyl(RT+CL,A-2,ZJ+1.5));skirt=cyl(RN,A,ZJ).cut(cutter);vs=skirt.val().Volume()
        if vs<pv-150:break
    else:continue
    break
else:raise SystemExit('thread not cut')
rear=rev(bore(ZJ,G.LEN)[::-1]+[(ZJ,RN),(E-1,RN),(E,RN-1),(E,7.),(E+1.2,re(E+1.2)),(G.LEN,re(G.LEN))]).union(skirt)
print('skirt volume %.0f (plain %.0f)'%(vs,pv))
rear=rear.cut(cq.Workplane('XY',origin=(0,0,A-1)).polarArray(RN+1.4,0,360,16).circle(2.1).extrude(E-A+2))
for n,s in(('front',front),('rear',rear)):
    cq.exporters.export(s,O+'/%s.step'%n);cq.exporters.export(s,O+'/%s.stl'%n,tolerance=.008,angularTolerance=.08);m=trimesh.load(O+'/%s.stl'%n)
    print(n,'valid',s.val().isValid(),'watertight',m.is_watertight,'bodies',m.body_count,'vol %.0f / cad %.0f'%(m.volume,s.val().Volume()),'size',m.extents.round(1))
v=lambda q:q.val().Volume() if q.solids().size() else 0.
print('overlap %.4f mm3 | rear pulled off by 0.6 mm: %.1f mm3 (thread holds)'%(v(front.intersect(rear)),v(front.intersect(rear.translate((0,0,.6))))))
print('recess volume %.3f mm3, expected %.3f'%(vg,np.pi*(RI**2-G.R1**2)*DEG/360*H),'| resistance %.2e'%G.Rs(DEG,H*1e-3),'| gap width %.1f mm'%(np.radians(DEG)*(RI+G.R1)/2))
w=[re(z)-float(np.interp(z,*b.T)) for z in np.arange(E+1.2,G.LEN+.1,.5)];print('shank wall min %.2f, thread cover min %.2f, chamber outer wall %.1f, outer dia %.0f, length %.0f'%(min(w),RN-.7-(RT+DEP+CL),RT-RO,2*RN,G.LEN))
