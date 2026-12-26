"""Does the damped chamber have to sit mid-shank? N6 (step 3) with the chamber moved from the cup to the shank end; open notes, change against the shut mouthpiece."""
import json,sys,numpy as np;sys.argv=['x'];import lab as L
mp=json.load(open(L.CW+'/N5pB_h150_s1t21.json'))['mp'];b=[q for q in mp['br'] if q[0]=='damp'];print('branches',mp['br'])
import copy;s=dict(mp,br=[]);C0,Q0=L.lin(s,keys=[0]);R0=L.RES.copy();np.set_printoptions(suppress=True,linewidth=160);print('partials 2 3 4 5 6 8: peak change dB | residue change dB')
for p in(3,8,14,25,40,57,75,84):
    q=copy.deepcopy(s);q['br']=[['damp',p]+list(v[2:]) for v in b[:1]];C,Q=L.lin(q,keys=[0]);print('chamber at %2d mm'%p,(Q-Q0)[0,:6].round(1),(L.RES-R0)[0,:6].round(1),'pitch',(C-C0)[0,:6].round(0))
