"""Pictures of the dial version: assembled, apart, cut, the four positions. xvfb-run python3 render_dial.py DIR (after dial.py)"""
import sys,os,numpy as np,vtk,subprocess,cadquery as cq,geom as G
from vtk.util.numpy_support import vtk_to_numpy
from PIL import Image,ImageDraw,ImageFont
O=sys.argv[1];W,H=1700,560;F=ImageFont.truetype(subprocess.run(['fc-match','-f','%{file}','IPAPGothic'],capture_output=True,text=True).stdout,38)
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
STEP=[90,0,-90,180];WN8=6*G.MU*np.log((G.R1+1.4)/G.R1)/(np.pi*(.15e-3)**3)*360;N5=G.NAME in('N5','N6','N7','N8','N9');WIN=[WN8*v for v in(1/1.3e8,1/9e7,1/6.3e7)] if G.NAME in('N8','N9') else [8.05,10.7,16.1] if G.NAME=='N7' else [7.,9.35,14.] if G.NAME=='N6' else [14.,20.4,28.] if N5 else [12.05,18.1,24.1];rb,ra,ri,ro=(G.R1+1.4,6.15,6.95,8.7) if N5 else (6.05,6.7,7.3,8.9)
def face():                           # the four positions, plan view of the joint to scale
    im=Image.new('RGB',(W,560),'white');d=ImageDraw.Draw(im);k=17
    for n,name in enumerate(('0 閉じる','1 少し軽い','2 軽い','3 一番軽い')):
        cx,cy=225+n*415,225;c=lambda r,f,o=(40,40,40):d.ellipse([cx-r*k,cy-r*k,cx+r*k,cy+r*k],fill=f,outline=o,width=2)
        def sec(r0,r1,m,w,f):
            p=[(cx+r*k*np.cos(np.radians(t)),cy-r*k*np.sin(np.radians(t))) for r,ts in((r1,np.linspace(m-w/2,m+w/2,30)),(r0,np.linspace(m+w/2,m-w/2,30))) for t in ts];d.polygon(p,fill=f)
        c(11,(165,200,236));c(ro,(62,84,115));c(ri,(165,200,236));sec(rb,ri+.2,90,44,(62,84,115))
        for q in(1,2,3):sec(G.R1,ra,90+STEP[q]-STEP[n],WIN[q-1],(214,60,50) if q==n else (236,190,130))
        c(G.R1,(255,255,255));d.text((cx,cy+11.7*k),name,font=F,fill='black',anchor='ma')
    d.text((W/2,488),'濃い青＝小部屋、赤＝開いた窓、薄い橙＝閉じている窓、白＝息の通り道',font=F,fill='black',anchor='ma');return im
def pair():                           # first version (left) and slim version (right), same scale
    a=shot([('_of',B,0),('_or',Q,0),('_on',N,0)],scale=32);c=shot([('front',B,0),('rear',Q,0),('ring',N,0)],scale=32);w=W//2;o=Image.new('RGB',(W,H),'white')
    for x,q in((0,a),(w,c)):o.paste(q.crop((W//2-w//2-10,0,W//2+w//2-10,H)),(x,0))
    d=ImageDraw.Draw(o);d.text((w//2,H-50),'前の版：直径33 mm',font=F,fill='black',anchor='ma');d.text((w+w//2,H-50),'新しい版：直径27 mm',font=F,fill='black',anchor='ma');return o
OLD=os.path.exists(O+'/_of.stl')   # comparison with an earlier version only when its parts are there
I=[pair() if OLD else shot([('front',B,0),('rear',Q,0),('ring',N,0)],scale=27),shot([('front',B,-22),('rear',Q,4),('ring',N,38)],scale=27,cz=46),shot([('front',B,0),('rear',Q,0),('ring',N,0)],cut=True,az=0)]
T=['① 大きさの比較（同じ縮尺。どちらも右が口、左がトランペット側）' if OLD else '① 組み立てた形（右が口、左がトランペット側。直径27 mm）','② ばらした形（青＝前、橙＝後ろ、緑＝締めるリング）','③ 半分に切った中身','④ 合わせ目を正面から見た図。90度ずつ回して選ぶ']
I.append(face())
P=Image.new('RGB',(W,4*(H+60)),'white');d=ImageDraw.Draw(P)
for k,(i,t) in enumerate(zip(I,T)):P.paste(i,(0,k*(H+60)+60));d.text((40,k*(H+60)+14),t,font=F,fill='black')
P.save(O+'/render.png')
