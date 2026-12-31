"""rms inharmonicity of the open resonances 2,3,4,5,6,8 (cents about their own mean), as the players' intonation score follows it (Petiot, Poirson, Gilbert 2005); also over all fingerings re equal temperament"""
# needs ../ev/*_366.json (Frost backbores made with ../backbore/mk.py), ../soft/*, r0/*; adjust the paths
import json,glob,os,numpy as np,slide as SL
L=SL.L;W=os.path.dirname(os.path.abspath(__file__))+'/';q=[list(L.M.NS).index(k) for k in(2,3,4,5,6,8)];n=np.array((2,3,4,5,6,8.));ET=np.array([L.M.ETC[k] for k in(2,3,4,5,6,8)])
D=SL.D+'/';P=[('bach15',D+'bach15.json'),('v12',D+'bach15_v12.json')]+[(x,W+'../ev/%s_366.json'%x) for x in 'SC B117 SX G7C YC B24 B7 B76 YA YMG SA'.split()]+[('SC420',W+'../ev/SC_420.json'),('SA420',W+'../ev/SA_420.json'),('Q1',D+'Q1.json'),('N8s1',D+'N8pB_h150_s1.json'),('N9s2',D+'N9pB_h150_s2.json'),('g341',W+'../soft/g3/g341.json'),('p0720',W+'../soft/p07/p0720.json'),('len80',W+'r0/len80.json'),('len95',W+'r0/len95.json')]
print('ETC',ET,'C3D',np.round(np.atleast_1d(L.M.C3D),1)[:8],'POFF',np.round(np.atleast_1d(L.M.POFF),1)[:8],'OFF',L.M.OFF)
R=[]
for nm,p in P:
    m=json.load(open(p))['mp'];mp=dict(bore=[tuple(a) for a in m['bore']],br=[tuple(a) for a in m['br']]);C,Z=L.lin(mp,keys=[0]);abscent=C[0,q]+ET                    # cents above BB
    h=abscent-1200*np.log2(n);h=h-h.mean();R.append((float(np.sqrt((h**2).mean())),nm,h.round(0),(abscent[5]-abscent[2]-1200).round(0),(abscent[2]-abscent[0]-1200).round(0),Z[0,q].round(1)))
for r in sorted(R,key=lambda r:r[0]):print('%-7s rms %.1f  each %s 8/4 %+.0f 4/2 %+.0f peaks %s'%(r[1],r[0],r[2],r[3],r[4],r[5]))
