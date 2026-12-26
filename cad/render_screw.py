"""Pictures of the twist-ring version: assembled, exploded, cut. xvfb-run python3 render_screw.py DIR (after screw.py)"""
import sys,numpy as np,vtk,subprocess,cadquery as cq,geom as G
from vtk.util.numpy_support import vtk_to_numpy
from PIL import Image,ImageDraw,ImageFont
O=sys.argv[1];W,H=1700,560
a=np.radians(np.linspace(270-G.FILMS['B']/2,270+G.FILMS['B']/2,24));f=cq.Workplane('XY',origin=(0,0,G.ZJ)).circle(12.7).circle(G.R1).extrude(.3).cut(cq.Workplane('XY',origin=(0,0,G.ZJ-1)).polyline([(0,0)]+[(8*np.cos(t),8*np.sin(t)) for t in a]).close().extrude(3)).cut(cq.Workplane('XY',origin=(0,0,G.ZJ-1)).pushPoints([(11.4,0),(-11.4,0)]).circle(.9).extrude(3))
cq.exporters.export(f,O+'/_film.stl',tolerance=.02,angularTolerance=.05)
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
I=[shot([('front',B,0),('rear',Q,.1),('ring',N,0)]),shot([('front',B,-22),('_film',Y,-8),('rear',Q,4),('ring',N,42)],scale=27,cz=47),shot([('front',B,0),('rear',Q,.1),('ring',N,0)],cut=True,az=0)]
F=ImageFont.truetype(subprocess.run(['fc-match','-f','%{file}','IPAPGothic'],capture_output=True,text=True).stdout,38);T=['① 組み立てた形（右が口、左がトランペット側）。緑のリングを回して締める','② ばらした形（青＝前、黄＝フィルム、橙＝後ろ、緑＝リング）','③ 半分に切った中身']
P=Image.new('RGB',(W,3*(H+60)),'white');d=ImageDraw.Draw(P)
for k,(i,t) in enumerate(zip(I,T)):P.paste(i,(0,k*(H+60)+60));d.text((40,k*(H+60)+14),t,font=F,fill='black')
P.save(O+'/render.png')
