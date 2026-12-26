"""Pictures of the two-part film-free version: assembled, apart, cut, end face with the gap. xvfb-run python3 render_twist2.py DIR (after twist2.py)"""
import sys,numpy as np,vtk,subprocess,cadquery as cq,geom as G
from vtk.util.numpy_support import vtk_to_numpy
from PIL import Image,ImageDraw,ImageFont
O=sys.argv[1];W,H=1700,560
def shot(parts,cut=False,scale=22,cz=42.5,az=30):
    ren=vtk.vtkRenderer();ren.SetBackground(1,1,1)
    for n,c,dz in parts:
        r=vtk.vtkSTLReader();r.SetFileName(O+'/%s.stl'%n);s=r
        if cut:
            pl=vtk.vtkPlane();pl.SetNormal(0,1,0);pl.SetOrigin(0,0,0);pc=vtk.vtkPlaneCollection();pc.AddItem(pl);s=vtk.vtkClipClosedSurface();s.SetInputConnection(r.GetOutputPort());s.SetClippingPlanes(pc);s.SetScalarModeToColors();s.SetBaseColor(*c);s.SetClipColor(*[min(1,v*.45+.5) for v in c])
        q=vtk.vtkPolyDataNormals();q.SetInputConnection(s.GetOutputPort());q.SetFeatureAngle(35);q.SplittingOn();m=vtk.vtkPolyDataMapper();m.SetInputConnection(q.GetOutputPort())
        if not cut:m.ScalarVisibilityOff()
        p=vtk.vtkActor();p.SetMapper(m);k=p.GetProperty();k.SetColor(*c);k.SetSpecular(.25);k.SetSpecularPower(25);k.SetAmbient(.25);p.SetPosition(0,0,dz);ren.AddActor(p)
    w=vtk.vtkRenderWindow();w.SetOffScreenRendering(1);w.SetMultiSamples(8);w.SetSize(W,H);w.AddRenderer(ren);cam=ren.GetActiveCamera();cam.ParallelProjectionOn();t=np.radians(az)
    cam.SetFocalPoint(0,0,cz);cam.SetPosition(0 if cut else 60,-200*np.cos(t),cz-200*np.sin(t));cam.SetViewUp(1,0,0);cam.SetParallelScale(scale);ren.ResetCameraClippingRange();w.Render()
    g=vtk.vtkWindowToImageFilter();g.SetInput(w);g.ReadFrontBufferOff();g.Update();i=g.GetOutput();d=i.GetDimensions();return Image.fromarray(vtk_to_numpy(i.GetPointData().GetScalars()).reshape(d[1],d[0],-1)[::-1,:,:3].copy())
B,Q,Y,N=(.36,.55,.78),(.88,.55,.28),(.95,.85,.25),(.45,.68,.42)
GAP=float(__import__('os').environ.get('H','0.15'));DEG=float(__import__('os').environ.get('N3DEG','32'))
def face():                           # end face drawn to scale from the dimensions (plan view)
    k=17;im=Image.new('RGB',(W,560),'white');d=ImageDraw.Draw(im);cx,cy=600,280;c=lambda r,f:d.ellipse([cx-r*k,cy-r*k,cx+r*k,cy+r*k],fill=f,outline=(40,40,40),width=2)
    c(14.2,(92,140,199));c(13,(120,165,215));c(12,(165,200,236));c(G.RO,(62,84,115));c(G.RI,(165,200,236))
    q=[270-DEG/2,270+DEG/2];p=[(cx+r*k*np.cos(np.radians(t)),cy+r*k*np.sin(np.radians(t))) for r,ts in((G.RI,np.linspace(*q,20)),(G.R1,np.linspace(*q[::-1],20))) for t in ts];d.polygon(p,fill=(214,60,50));c(G.R1,(255,255,255))
    for y,t,x,r in((cy-5.7*k,'赤：すき間（深さ%.2f mm、幅%.1f mm）'%(GAP,np.radians(DEG)*(G.RI+G.R1)/2),cx,0),(cy-1.*k,'中央の穴：息の通り道',cx+3*k,0),(cy+3.7*k,'濃い青の溝：小部屋',cx+7.4*k,0)):d.line([(x,y),(930,y)],fill=(40,40,40),width=2);d.text((945,y-19),t,font=F,fill='black')
    return im
I=[shot([('front',B,0),('rear',Q,0)]),shot([('front',B,-14),('rear',Q,18)],scale=24,cz=44),shot([('front',B,0),('rear',Q,0)],cut=True,az=0)]
F=ImageFont.truetype(subprocess.run(['fc-match','-f','%{file}','IPAPGothic'],capture_output=True,text=True).stdout,38);T=['① 組み立てた形（右が口、左がトランペット側）','② ひねって外した形（青＝前、橙＝後ろ。部品は2つだけ）','③ 半分に切った中身','④ 前の部品の端面を正面から見た図']
I.append(face())
P=Image.new('RGB',(W,4*(H+60)),'white');d=ImageDraw.Draw(P)
for k,(i,t) in enumerate(zip(I,T)):P.paste(i,(0,k*(H+60)+60));d.text((40,k*(H+60)+14),t,font=F,fill='black')
P.save(O+'/render.png')
