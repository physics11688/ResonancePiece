"""Loudest note and bell sound per mouth pressure: B10 open, partials 2-6, 8; best lip tuning at 2, 4, 6 kPa, dB at the microphone."""
import os,sys,re,numpy as np;W='/tmp/claude-0/s/797265838617/scratchpad/';sys.path.insert(0,W+'len');t=sys.argv[1]
os.environ['TM_LIP']=re.search("'%s':'([^']*)'"%t,open(W+'len/evL.py').read()).group(1)
import slide,play;tm=play.tm;M=play.M;o=[]
for q in(2,3,4,5,6,8):
    fr=M.BB*2**((M.ETC[q]-M.OFF)/1200);g=tm.play_map(W+'why/chk_m',W+'why/ld_'+t,P=(2000,6000,3),HZ=(fr*.5,fr*1.1,40),dur=.3,dt=1/96000);k=(g['status']=='ok')&(g['clarity']>.9)&(abs(1200*np.log2(np.maximum(g['f0_hz'],1)/fr))<200);d=20*np.log10(np.maximum(g['mic_rms_pa'],1e-9)/2e-5);o.append([d[k&(abs(g['mouth_pa']-p)<1)].max() if (k&(abs(g['mouth_pa']-p)<1)).any() else np.nan for p in(2000,4000,6000)])
print(t,'| '.join(' '.join('%5.1f'%x for x in r) for r in np.array(o).T))
