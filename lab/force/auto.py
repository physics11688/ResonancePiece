"""One moving part: the rim sinks with the measured mouthpiece force (Kenny, 95 dB), the bore is fixed with a longer narrow throat. Cents (against plain Bach 10, common offset removed = tuning slide) and peak dB for every note at ITS travel."""
import sys;W='/tmp/claude-0/s/797265838617/scratchpad/';sys.path.insert(0,W+'tel');from sl import *
F=np.array([.7,1.1,1.35,1.85,2.35,3.35]);fr=(F-.7)/(3.35-.7);TS=np.arange(0,3.01,.5)
if __name__=='__main__':
    G=[(rs,l) for rs in(1.83,1.7,1.6) for l in(0,14,20,25,30,36)];A=[(0,1.83,0)]+[(t,rs,l) for rs,l in G for t in TS]
    with Pool(4) as Q:R=Q.map(job,A,chunksize=4)
    c0,q0=R[0][1:];D={a:(c-c0,q-q0) for a,c,q in R};o=[]
    for rs,l in G:
        C=np.array([D[(t,rs,l)][0] for t in TS]);K=np.array([D[(t,rs,l)][1] for t in TS])
        for T in(0,1,1.5,2,2.5,3):
            at=lambda M,s=1.:np.array([np.interp(min(3,s*T*fr[j]),TS,M[:,j]) for j in range(6)])
            c=at(C);k=at(K);w=np.array([1,1,1,1,1,1.]);d=c-c.mean();lo,hi=at(C,.8),at(C,1.25);o.append((d.std(),T,rs,l,d,k,(hi-lo)[-2:]))
    json.dump([[float(x) for x in v[:4]] for v in o],open(W+'tel/auto.json','w'))
    for T in(0,1,1.5,2,2.5,3):
        for v in sorted([v for v in o if v[1]==T],key=lambda v:v[0])[:4]:print('travel %.1f mm throat r %.2f len %2.0f'%v[1:4],'cents',np.round(v[4]).astype(int),'rms %.1f'%v[0],'| peak dB',np.round(v[5],1),'| force 0.8->1.25 x: G5, C6 move',np.round(v[6]).astype(int))
