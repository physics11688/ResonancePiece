"""ordinary shapes (cup 1.2 / 1.4 mL, throat 4.0 mm, backbore up to 10 % wider) against bach15: bending range, lip range, attack.
The sl_ files come from: cd lab/flex; python3 ../slot.py OUTDIR cup12 (lip H: TM_LIP and PT_TAG=_H). Lips B and H only."""
import json,numpy as np,sys,os
CW=os.path.dirname(os.path.abspath(__file__));D=CW+'/..';sys.path.insert(0,D)
import lab as L;M=L.M;ff=L.ff
Q=(2,3,4,5,6,8);F=('0','2','1','12','23','13','123')
def rd(p):
    e={(z['f'],z['n']):z for z in json.load(open(p))};return np.array([[[e[f,q][k] for k in('run','lipw','att')] for q in Q] for f in F])
def sup(p):
    mp=json.load(open(p))['mp'];C,_=L.lin(mp);x=np.zeros((7,6))
    for k in range(7):
        r,l,R=L.full(mp,k)
        for j,q in enumerate(Q):
            fr=M.BB*2**((C[k,list(M.NS).index(q)]+M.ETC[q]-100*M.FING[k][2]-M.OFF)/1200);x[k,j]=np.log(np.mean(ff.zcurve(fr*2*2**(np.arange(-80,81,2)/1200),r,l,R)[0].real))
    return x
B={t:rd(D+'/sl_bach15%s.json'%t) for t in('','_H')};b0=sup(D+'/bach15.json');Dx=[];Dy=[]
for n in('cup12','cup14','thr40','back_wide'):
    s=sup(CW+'/%s.json'%n)-b0;y=np.array([np.log(rd(CW+'/sl_%s%s.json'%(n,t))/B[t]) for t in B]);Dx.append(s);Dy.append(np.nanmean(y,0))
    print('%-9s octave support %s | run %s mean %.3f | lipw %s | att %s'%(n,np.exp(s.mean(0)).round(2),np.exp(np.nanmean(y[...,0],(0,1))).round(2),np.exp(np.nanmean(y[...,0])),np.exp(np.nanmean(y[...,1],(0,1))).round(2),np.exp(np.nanmean(y[...,2],(0,1))).round(2)))
Dx=np.array(Dx);Dy=np.array(Dy)
for j,q in enumerate(Q):
    print(q,'corr support vs run %+.2f, lipw %+.2f'%tuple(np.corrcoef(Dx[:,:,j].ravel(),Dy[:,:,j,k].ravel())[0,1] for k in(0,1)))
S=lambda t,a:np.nanstd(np.log(rd(D+'/sl_bach15_%s%s.json'%(a,t))/B[t])[...,0]) 
for a in('n1','n2'):
    try:print('repeat',a,[round(float(S(t,a)),3) for t in B])
    except Exception as e:print(a,repr(e))
