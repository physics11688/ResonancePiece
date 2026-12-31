"""Does the gain hold on other trumpets and with machining errors? horns.py horn|mach N : 30-note rms error (c) and onset/peak against the Schilke backbore; env DS = absolute path of the design (shown as n57)"""
import sys,os;mode,N=sys.argv[1],int(sys.argv[2]);sys.argv=['x','r','0','-10','1.4','.05','0']
import ih6 as I,json,numpy as np;from multiprocessing import Pool
SL,L,W=I.SL,I.L,I.W;E00=[tuple(a.copy() for a in e) for e in SL.E0]
def rd(p):m=json.load(open(p))['mp'];return [tuple(q) for q in m['bore']],[tuple(q) for q in m['br']]
D=dict(bach=rd(I.D+'/bach15.json'),B117=rd(W+'../ev/B117_366.json'),SC=rd(W+'../ev/SC_366.json'),e0=rd(W+'i6/e0.json'),n57=rd(os.environ['DS']))
def fields(sd,amp,corr):       # one smooth random log-radius error along the horn, common to all fingerings where the elements are common (before the slide, bell)
    g=np.random.default_rng(sd);kn=np.arange(0,1.0001,corr);return kn,g.normal(size=len(kn))*amp
def horn(sd,amp,corr):
    kn,v=fields(sd,amp,corr);o=[]
    for r,l,R in E00:
        x=np.cumsum(l)-l/2;a=x/.30;b=(x[-1]+l[-1]/2-x)/.60;w=np.zeros(len(r))          # first 30 cm (leadpipe) and last 60 cm (bell); the end rim is kept
        i=a<1;w[i]=np.interp(a[i],kn,v)*np.minimum(1,(1-a[i])*5);j=b<1;w[j]=np.interp(b[j],kn,v[::-1]*1.)*np.minimum(1,(1-b[j])*5)*np.minimum(1,b[j]*5);o.append((r*np.exp(np.where(l>0,w,0)),l,R))
    return o
def h1(a):
    sd,amp,corr=a;SL.E0[:]=horn(sd,amp,corr) if amp else E00;SL.P0=0.;SL.P0=L.lin(dict(bore=SL.B0,br=[]),SL.setd(0.),keys=[0])[0][0,SL.q3].mean();o={}
    for n,p in D.items():
        f=I.F(p);o[n]=(I.rms(f['e']),f['S'],f['z'],float(f['d'][0]))
    return a,o
def m1(sd):
    g=np.random.default_rng(sd);s,b=D['n57'];z,r=np.array(s).T
    if sd:
        k=np.arange(0,95,8.);dr=np.interp(z,k,g.normal(size=len(k))*.025);r=np.where(z>1.6,r+dr,r);b=[tuple(b[0][:2])+(b[0][2]*(1+g.normal()*.06),b[0][3]*(1+g.normal()*.02),b[0][4],b[0][5]*(1+g.normal()*.04))] if b else []
    f=I.F(([(float(a),float(c)) for a,c in zip(z,r)],b));return sd,I.met(f)
if __name__=='__main__':
    with Pool(4) as Q:
        if mode=='mach':
            R=Q.map(m1,range(N+1));a=np.array([r[1] for r in R]);print('nominal',a[0].round(2),'\nrms30 with errors: mean %.2f sd %.2f worst %.2f | onset loss vs SC worst %.2f | peak loss worst %.2f'%(a[1:,0].mean(),a[1:,0].std(),a[1:,0].max(),a[1:,1].min(),a[1:,5].min()))
        else:
            J=[(0,0,.2)]+[(s,.03,.2) for s in range(1,N+1)]+[(s,.03,.5) for s in range(100,100+N)];R=Q.map(h1,J,chunksize=1);n=list(D)
            for a,o in R[:1]+R[1:9]:print(a,' '.join('%s %.1f'%(k,o[k][0]) for k in n),'slide n57 %.0f'%o['n57'][3])
            for c in(.2,.5):
                S=[o for a,o in R if a[2]==c and a[1]];x=np.array([[o[k][0] for k in n] for o in S]);print('corr',c,'horns',len(S),'mean',dict(zip(n,x.mean(0).round(1))),'n57 better than SC in %d, e0 in %d; n57-SC mean %.2f range %.2f..%.2f'%((x[:,4]<x[:,2]).sum(),(x[:,3]<x[:,2]).sum(),(x[:,4]-x[:,2]).mean(),(x[:,4]-x[:,2]).min(),(x[:,4]-x[:,2]).max()),'| onset loss %.2f peak loss %.2f (worst note, median horn)'%(np.median([(o['n57'][1]-o['SC'][1]).min() for o in S]),np.median([(o['n57'][2]-o['SC'][2]).min() for o in S])))
