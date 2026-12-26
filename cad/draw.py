"""Section drawing and 1:1 film template (A4 PDF, PNG preview). draw.py OUTDIR"""
import sys,numpy as np,trimesh,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt;from matplotlib.patches import Circle;import geom as G
O=sys.argv[1];F,Q=[trimesh.load(O+'/%s.stl'%n) for n in('front','rear')]
fig=plt.figure(figsize=(297/25.4,210/25.4));ax=fig.add_axes([20/297,45/210,G.LEN*2.8/297+20/297,130/210]);ax.set_aspect('equal')
for m,c in((F,'#4477aa'),(Q,'#cc7733')):
    for p in m.section([1,0,0],[0,0,0]).discrete:ax.fill(p[:,1],p[:,2],fc='white',ec=c,lw=1.3)
def loops(m,c):
    s,T=m.section([1,0,0],[0,0,0]).to_2D()
    for g in s.polygons_full:
        P=trimesh.transform_points(np.c_[np.array(g.exterior.coords),np.zeros(len(g.exterior.coords))],T);ax.fill(P[:,1],P[:,2],fc=c,ec='k',lw=.8,alpha=.55)
loops(F,'#4477aa');loops(Q,'#cc7733')
def note(t,xy,xt):ax.annotate(t,xy,xt,fontsize=9,ha='center',arrowprops=dict(arrowstyle='->',lw=.8))
note('film 0.1 mm (joint z = %.0f)'%G.ZJ,(G.ZJ,G.RF-2),(66,26));note('chamber %.1f mL\nr %.1f-%.1f, depth %.1f'%(G.VOL,G.RI,G.RO,G.ZD),(G.ZJ-6,9),(34,26));note('throat dia 3.7',(17,1.8),(17,-17));note('nut pocket M3 x3',(G.ZJ-G.ZD-3.4,G.RB-.5),(22,20))
note('shank taper 1:20\nend dia 9.7, bore 8.24',(G.LEN-.5,-4.8),(78,-17));note('cup dia 17.0',(0.2,-8.5),(0,-19));note('front',(30,-5.5),(33,-17));note('rear, flange 3.0',(G.ZJ+1.5,1-G.RF),(60,-27))
ax.plot([0,G.LEN],[-31,-31],'k-',lw=.8);ax.text(42,-34.5,'%.1f'%G.LEN,ha='center',fontsize=9);ax.set_xlim(-6,G.LEN+7);ax.set_ylim(-37,32);ax.set_xlabel('z mm (from the rim)');ax.set_title('Prototype mouthpiece with damped chamber - section, generic 1-1/2C size, computed, never built');fig.savefig(O+'/drawing.pdf');fig.savefig(O+'/drawing.png',dpi=170)
fig=plt.figure(figsize=(210/25.4,297/25.4));ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,210);ax.set_ylim(0,297);ax.axis('off')
R1=float(np.interp(G.ZJ,*np.array(G.BORE).T))
for k,(n,deg) in enumerate(G.FILMS.items()):
  for j in range(2):
    x,y=30+k*49,215-j*50;ax.add_patch(Circle((x,y),G.RF-.2,fill=False,lw=.4))
    for a in(90,210,330):ax.add_patch(Circle((x+G.RB*np.cos(np.radians(a)),y+G.RB*np.sin(np.radians(a))),1.7,fill=False,lw=.4))
    if not deg:ax.add_patch(Circle((x,y),R1,fill=False,lw=.4))
    else:
        a=np.radians(np.linspace(270+deg/2,270-deg/2+360,200));b=np.radians(np.linspace(270-deg/2,270+deg/2,60));X=np.r_[R1*np.cos(a),(G.RI+1.5)*np.cos(b)];Y=np.r_[R1*np.sin(a),(G.RI+1.5)*np.sin(b)];ax.fill(x+X,y+Y,fill=False,lw=.4)
    ax.text(x,y+7,n,ha='center',fontsize=11)
ax.plot([30,130],[130,130],'k',lw=.8);[ax.plot([v,v],[128,132],'k',lw=.8) for v in(30,130)];ax.text(80,133,'100 mm - check with a ruler (print at 100 %)',ha='center',fontsize=9)
ax.text(105,270,'Film templates 1:1, cut from 0.10 mm PET film (OHP sheet)',ha='center',fontsize=12);ax.text(105,262,'0 = blank (chamber shut)   A = weak   B = standard   C = strong',ha='center',fontsize=10);fig.savefig(O+'/films.pdf');fig.savefig(O+'/films.png',dpi=100)
