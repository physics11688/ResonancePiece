import re,json,numpy as np
N='SC B117 SX G7C YC B24 B7 B76 B10 YA YMG SA'.split();L=open('../lit/frost.txt').read().split('\n')[5050:6474];T={};c=None
for s in L:
    w=s.split()
    if w and w[0] in N and len(w)==1:c=w[0];T.setdefault(c,[])
    elif w and w[0] in N:c=w[0];T.setdefault(c,[]);w=w[1:]
    if c and len(w)==6:
        try:v=[float(x) for x in w]
        except ValueError:continue
        if .06<v[1]<.18:T[c].append((v[1]*25.4,v[3]*25.4))
json.dump(T,open('frost12.json','w'));D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));cup=json.load(open(D+'/data/cup15c.json'))['cup']
V={}
for n in N:
    p=sorted(set(T[n]),key=lambda q:(q[1],-q[0]));LT=88.8 if n in('SX','SA') else 87.3;q=[]
    for a,d in sorted(p,reverse=True):
        if not q or d>q[-1][1]+.1:q.append((a,d))
    bb=[(LT-d,a) for a,d in q[::-1]];z=np.array([b[0] for b in bb]);r=np.array([b[1] for b in bb])
    V[n]=np.trapezoid(np.pi*r*r,z)/16387*1
    for t in(1.83,2.0,2.1):
        B=[(a,max(b,t if a>6 else 0)) for a,b in cup[:-1]]+[(cup[-1][0],t),(z[0]-.5,t)]+[(float(a),float(max(b,t))) for a,b in zip(z,r)]
        assert all(B[i+1][0]>B[i][0] for i in range(len(B)-1)),n
        json.dump(dict(mp=dict(bore=[(float(a),float(b)) for a,b in B],br=[])),open('%s_%d.json'%(n,round(t*200)),'w'))
    print(n,len(T[n]),'pts vol in3 %.4f'%V[n],'z0 %.1f r0 %.2f rend %.2f'%(z[0],r[0],r[-1]),'r at 30/45/60/75',np.interp([30,45,60,75],z,r).round(2))
b=json.load(open(D+'/bach15.json'))['mp']['bore'];a=json.load(open('B10_366.json'))['mp']['bore'];x=np.linspace(0,87,300);print('B10 vs bach15 max dr',np.max(abs(np.interp(x,*zip(*a))-np.interp(x,*zip(*b)))))
