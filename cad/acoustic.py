"""Prototype mouthpiece with a damped chamber: 1D acoustics of the REAL-shaped bore (geom.py) on a design, slit film 0.1 mm with its inertance.
python3 protomp/acoustic.py lin | python3 protomp/acoustic.py run SCRIPT ARGS...   env FILM=deg (0 = blank film), H=film thickness mm. Computed only."""
import os,sys,types,runpy,numpy as np
D=os.path.dirname(os.path.abspath(__file__));sys.path[:0]=[D+'/../core',D];os.chdir(D+'/../core')
import geom as G
deg=float(os.environ.get('FILM','0'));h=float(os.environ.get('H','0.1'))*1e-3;TAU=1.2*1.177*h*h/(12*G.MU)
src=open('ff.py').read();a="if r>1:return 1+0j,0j,1/(r+(";assert a in src
src=src.replace(a,"if r>1:return 1+0j,0j,1/(r*(1+1j*w*%r)+("%TAU).replace('cache=True','cache=False')
f=types.ModuleType('ff');f.__file__=os.path.abspath('ff.py');sys.modules['ff']=f;exec(compile(src,f.__file__,'exec'),f.__dict__)
_mpr=f.FM.mpr
PROTO=lambda v:(np.array(G.BORE)[:,0]*1e-3,np.array(G.BORE)[:,1]*1e-3)
f.FM.mpr=PROTO;import model as M
M.MPL=.085;_l=M.load
def load(n):
    m,x=_l(n);b=() if not deg else ((G.Rs(deg,h),G.ZJ,G.VOL),);v=M.mpvec('');v.branch=b
    import json;A=json.load(open(n+'.json'))['args'];return M.Model(bool(A['comp']),wrap=bool(A.get('wrap',0)),mp=v),x
if __name__=='__main__':
    if sys.argv[1]=='lin':
        f.FM.mpr=_mpr;r,y=_l('refT2');c,g,_,_=r.solve(y);f.FM.mpr=PROTO;m,x=load('refT2');m.start(x);C,Q,_,_=m.solve(x);print('film %3.0f deg Rs %.2e'%(deg,G.Rs(deg,h) if deg else np.inf),'cents - fitted mouthpiece',(C-c)[0][:8].round(0),'dB',(Q-g)[0][:8].round(1))
    else:M.load=load;sys.argv=sys.argv[2:];runpy.run_path(sys.argv[0],run_name='__main__')
