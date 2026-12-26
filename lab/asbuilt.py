"""N2 (or MP=N3) exactly as in the CAD (../cad): chamber at the joint, slit film with its inertance. Writes N2p<film>.json, then runs a script.
FILM=0|A|B|C [H=0.1 film mm] python3 asbuilt.py lin | python3 asbuilt.py ptest.py ARGS"""
import os,sys,json,types,runpy
os.environ.setdefault('MP','N2');D=os.path.dirname(os.path.abspath(__file__));P=D+'/../cad';sys.path[:0]=[D,P,P+'/../core']
import geom as G
FL=os.environ.get('FILM','B');h=float(os.environ.get('H','0.1'))*1e-3;t=1.2*1.177*h*h/(12*G.MU);p=os.path.abspath(P+'/../core/ff.py');src=open(p).read();a="if r>1:return 1+0j,0j,1/(r+(";assert a in src
f=types.ModuleType('ff');f.__file__=p;sys.modules['ff']=f;exec(compile(src.replace(a,"if r>1:return 1+0j,0j,1/(r*(1+1j*w*%r)+("%t).replace('cache=True','cache=False'),p,'exec'),f.__dict__)
if os.environ.get('CUP15')=='1':c=json.load(open(D+'/data/cup15c.json'))['cup'];G.BORE=[tuple(q) for q in c]+[q for q in G.BORE if q[0]>15]
if os.environ.get('THR'):            # wider throat: radius THR from the cup exit, fading out from 22 to 45 mm
    T=float(os.environ['THR']);G.BORE=[(z,r if z<8.5 else max(r,T) if z<=22 else r+max(0.,T-1.83)*max(0.,(45-z)/23)) for z,r in G.BORE]
sys_mp=dict(bore=[tuple(map(float,q)) for q in G.BORE],br=[] if FL=='0' else [('damp',G.ZJ,float(G.Rs(G.FILMS[FL],h)),float(G.VOL))]);name=os.environ.get('N3SRC',os.environ['MP'])+'p'+FL+('' if h==1e-4 else '_h%.0f'%(h*1e6))+os.environ.get('NTAG','')
json.dump(dict(mp=sys_mp),open(D+'/'+name+'.json','w'))
if sys.argv[1]=='lin':
    import numpy as np,lab as L;C0,Q0=L.lin(dict(bore=[(0,8.5),(2,8.35),(4,7.8),(6,6.7),(7.5,5.4),(9,3.9),(10.5,2.8),(12,2.1),(13.5,1.85),(21,1.85),(32,2.35),(45,3.1),(56,3.6),(70,3.98),(85,4.12)],br=[]),keys=[0]);R0=L.RES.copy()
    C,Q=L.lin(sys_mp,keys=[0]);T=(C+L.M.C3D+.5*L.M.POFF)[0];print('%-9s open 2 3 4 5 6 8 9 10'%name,(T-T[1:5].mean())[:8].round(0),'shift %.0f'%(T[1:5].mean()-(C0+L.M.C3D+.5*L.M.POFF)[0][1:5].mean()),'dPeak',(Q-Q0)[0][:8].round(1),'dResidue',(L.RES-R0)[0][:8].round(1))
else:sys.argv=sys.argv[1:]+([] if len(sys.argv)>3 else [name]);runpy.run_path(D+'/'+sys.argv[0],run_name='__main__')
