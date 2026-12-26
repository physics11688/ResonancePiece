"""Does a mouthpiece also help other trumpets? Pitch rms (as mopt) and open errors, plain -> mouthpiece, on several horns: refT2 (6335 bore), 'half'
(6335 whose misfit is halved: 8th about -27 c, like the two measured trumpets), S6, R3 (already in tune). rob.py NAME..."""
import sys,json,numpy as np
N=sys.argv[1:];sys.argv=['x'];import mopt as O,lab as L
def z(E):return np.sqrt((O.W**2*E**2).sum()/(O.W**2).sum())
for n in ['plain']+N:
    mp=L.BASE if n=='plain' else json.load(open(L.CW+'/'+n+'.json'))['mp'];t='%-6s'%n
    for h in('refT2','half','S6','R3'):
        C,_=L.lin(mp,'refT2' if h=='half' else h)
        if h=='half':C0,_=L.lin(L.BASE,'refT2');C=C-.5*O.err(C0)[0]
        P,E=O.err(C);t+=' | %s rms %4.1f open 3-6,8,9,10 %s'%(h,z(E),' '.join('%+.0f'%v for v in P[0][1:8]))
    print(t)
