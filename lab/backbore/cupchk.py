import json,os;W=os.getcwd()+'/'
import numpy as np
D=os.path.dirname(W[:-1])+'/';z=np.linspace(0,14,2801)
P=dict(bach15=D+'bach15.json',v12=D+'bach15_v12.json',Q1=D+'Q1.json',N10=D+'N10.json',N9=D+'N9pB_h150_s2.json',c08='r2/c08.json',SC='../ev/SC_366.json',B24='../ev/B24_366.json',rq401='rq4/rq401.json',newbb='qtl/newbb.json')
B={k:np.array(json.load(open(p if p[0]=='/' else W+p))['mp']['bore']) for k,p in P.items()}
for k,b in B.items():
    r=np.interp(z,*b.T);e=z[np.argmax(r<=2.0)];v=lambda q:np.trapezoid(np.pi*r[z<=q]**2,z[z<=q])/1000
    print('%-7s cup to 8.6 mm %.3f mL, to 14 mm %.3f mL, depth where dia<4 mm: %.1f, dia at 3/5/7/9 mm %s'%(k,v(8.6),v(14),e,[round(2*float(np.interp(q,z,r)),2) for q in(3,5,7,9)]))
