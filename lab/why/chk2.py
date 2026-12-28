"""Cross-check of ap.py (linear) with the time-domain player: growth or decay just below / above the linear threshold; and thresholds of the two-mode lip on a fine grid."""
import os,sys,subprocess;W='/tmp/claude-0/s/797265838617/scratchpad/';sys.path.insert(0,W+'len');sys.path.insert(0,W+'why')
import numpy as np,slide,play;tm=play.tm;M=play.M;b=W+'why/chk_m';from multiprocessing import Pool
def run(a):
    prof,P0,P1,n,h0,h1,nh,dur,tag=a;o=b+'_'+tag
    subprocess.run([tm.E,'modal',b,o,'map',*[str(x) for x in(P0,P1,n,h0,h1,nh,dur)],repr(1/96000)],env=dict(os.environ,TRUMPETFORGE_LIP_PROFILE=prof),check=True,capture_output=True)
    return np.genfromtxt(o+'.csv',delimiter=',',names=True,dtype=None,encoding=None)
if sys.argv[1]=='lin':
    import ap;import contextlib
    f=ap.f
    for q in(4,8):
        e=M.BB*2**(M.ETC[q]/1200);j=abs(f-e)<e*.06;pk=f[j][np.argmax(abs(ap.X[j]))]
        for S in(0,8e-6,20e-6):
            T=ap.thr(pk,7e-3,S,.6,5.6,.189e-3);x=T[1]*pk;d=run(('5.6,0.6,0.000189,1.85,0,%g,0,0.007'%S,T[0]*.6,T[0]*2.6,11,x,x*1.0001,1,1.2,'l'))
            print('q',q,'S',S*1e6,'linear thr %.0f lip %.0f Hz pitch %+.0f |'%(T[0],x,T[2]),' '.join('%.1f:%.0f/%.0f'%(v['mouth_pa']/T[0],v['mouthpiece_rms_pa'],v['f0_hz']) for v in d))
else:
    lip,mu,z={'B':('3.808','0.459','2.302'),'H':('3.0','0.65','2.302'),'Z1':('3.808','0.459','1.2')}[sys.argv[1]]
    for S,w in((0,7e-3),(0,5.6e-3),(20e-6,7e-3),(12.8e-6,5.6e-3),(40e-6,7e-3),(25.6e-6,5.6e-3)):
        o=[]
        for q in(2,3,4,5,6,8):
            fr=M.BB*2**((M.ETC[q]-M.OFF)/1200);d=run((','.join([lip,mu,'0.000189,1.85,0','%g'%S,z,'%g'%w]),50,2500,50,fr*.55,fr*1.0,16,.4,sys.argv[1]))
            k=(d['status']=='ok')&(d['clarity']>.9)&(d['mouthpiece_rms_pa']>.05*d['mouth_pa'])&(abs(1200*np.log2(np.maximum(d['f0_hz'],1)/fr))<200);o.append('%5.0f'%d['mouth_pa'][k].min() if k.any() else '  -  ')
        print('lip',sys.argv[1],'S %4.1f w %.1f'%(S*1e6,w*1e3),' '.join(o),flush=True)
