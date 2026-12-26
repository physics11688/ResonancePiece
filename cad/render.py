"""Shaded pictures of the prototype: assembled, exploded, cut open. render.py OUTDIR"""
import sys,numpy as np,vtk,geom as G
from vtk.util.numpy_support import vtk_to_numpy
from PIL import Image,ImageDraw,ImageFont
O=sys.argv[1];W,H=1700,620
def film():
    import cadquery as cq
    R1=G.R1;f=cq.Workplane('XZ',origin=(0,G.ZJ,0)).circle(G.RF-.2).circle(R1).extrude(-.3)
    a=np.radians(np.linspace(270-G.FILMS['B']/2,270+G.FILMS['B']/2,20));p=[(0,0)]+[(8*np.cos(t),8*np.sin(t)) for t in a]
    f=f.cut(cq.Workplane('XZ',origin=(0,G.ZJ-1,0)).polyline(p).close().extrude(-3)).cut(cq.Workplane('XZ',origin=(0,G.ZJ-1,0)).pushPoints([(G.RB*np.cos(np.radians(t)),G.RB*np.sin(np.radians(t))) for t in(90,210,330)]).circle(1.7).extrude(-3))
    cq.exporters.export(f,O+'/_film.stl',tolerance=.02,angularTolerance=.05)
film()
def shot(parts,cut=False,scale=30,cx=42.5,az=28):
    ren=vtk.vtkRenderer();ren.SetBackground(1,1,1)
    for n,c,dx in parts:
        r=vtk.vtkSTLReader();r.SetFileName(O+'/%s.stl'%n);src=r
        if cut:
            pl=vtk.vtkPlane();pl.SetNormal(-1,0,0);pl.SetOrigin(0,0,0);pc=vtk.vtkPlaneCollection();pc.AddItem(pl);k=vtk.vtkClipClosedSurface();k.SetInputConnection(r.GetOutputPort());k.SetClippingPlanes(pc);k.SetScalarModeToColors();k.SetBaseColor(*c);k.SetClipColor(*[min(1,v*.45+.5) for v in c]);src=k
        nm=vtk.vtkPolyDataNormals();nm.SetInputConnection(src.GetOutputPort());nm.SetFeatureAngle(35);nm.SplittingOn();m=vtk.vtkPolyDataMapper();m.SetInputConnection(nm.GetOutputPort())
        if not cut:m.ScalarVisibilityOff()
        a=vtk.vtkActor();a.SetMapper(m);a.GetProperty().SetColor(*c);a.GetProperty().SetSpecular(.25);a.GetProperty().SetSpecularPower(25);a.GetProperty().SetAmbient(.25);a.SetPosition(0,dx,0);ren.AddActor(a)
    w=vtk.vtkRenderWindow();w.SetOffScreenRendering(1);w.SetMultiSamples(8);w.SetSize(W,H);w.AddRenderer(ren);cam=ren.GetActiveCamera();cam.ParallelProjectionOn();t=np.radians(az)
    cam.SetFocalPoint(0,cx,0);cam.SetPosition(200*np.cos(t),cx-200*np.sin(t),70 if not cut else 25);cam.SetViewUp(0,0,1);cam.SetParallelScale(scale);ren.ResetCameraClippingRange();w.Render()
    g=vtk.vtkWindowToImageFilter();g.SetInput(w);g.ReadFrontBufferOff();g.Update();im=g.GetOutput();d=im.GetDimensions();return Image.fromarray(vtk_to_numpy(im.GetPointData().GetScalars()).reshape(d[1],d[0],-1)[::-1,:,:3].copy())
B,Q,Y=(.36,.55,.78),(.88,.55,.28),(.95,.85,.25)
I=[shot([('front',B,0),('rear',Q,0)]),shot([('front',B,-12),('_film',Y,4),('rear',Q,20)],scale=30,cx=46),shot([('front',B,0),('rear',Q,0)],cut=True,scale=26,az=8)]
import subprocess;FT=subprocess.run(['fc-match','-f','%{file}','IPAPGothic'],capture_output=True,text=True).stdout;F=lambda s:ImageFont.truetype(FT,s);T=['① 組み立てた形（左が口、右がトランペット側）','② ばらした形（青＝前、黄＝フィルム、橙＝後ろ）','③ 半分に切った中身（ドーナツ形の空洞が「小部屋」）']
P=Image.new('RGB',(W,3*(H+60)),'white');d=ImageDraw.Draw(P)
for k,(i,t) in enumerate(zip(I,T)):P.paste(i,(0,k*(H+60)+60));d.text((40,k*(H+60)+14),t,font=F(38),fill='black')
P.save(O+'/render.png')
