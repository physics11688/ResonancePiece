"""Air work of n57 against the Schilke backbore on other horns (lip B, open partials 3,4,6), and on the first horn with the added neck resistance of loud playing"""
import os,sys;os.environ['QR']='3,4,6';W=os.getcwd()+'/';sys.argv=['refl.py']
import refl as R,numpy as np,slide as SL,json;L=SL.L;E00=[tuple(a.copy() for a in e) for e in SL.E0]
def horn(sd,amp=.03,corr=.2):
    kn=np.arange(0,1.0001,corr);v=np.random.default_rng(sd).normal(size=len(kn))*amp;o=[]
    for r,l,R_ in E00:
        x=np.cumsum(l)-l/2;a=x/.30;b=(x[-1]+l[-1]/2-x)/.60;w=np.zeros(len(r));i=a<1;w[i]=np.interp(a[i],kn,v)*np.minimum(1,(1-a[i])*5);j=b<1;w[j]=np.interp(b[j],kn,v[::-1])*np.minimum(1,(1-b[j])*5)*np.minimum(1,b[j]*5);o.append((r*np.exp(np.where(l>0,w,0)),l,R_))
    return o
def go(a):
    sd,p,q,Rn=a;SL.E0[:]=horn(sd) if sd else E00;SL.P0=0.;SL.P0=L.lin(dict(bore=SL.B0,br=[]),SL.setd(0.),keys=[0])[0][0,SL.q3].mean()
    if Rn:
        import types;f0=L.ff.zcurve;sys.argv=['jet',W+'i6/n57.json'];import jet;L.ff.zcurve=lambda f,*r:jet_curve(jet,f0,f,Rn)
    r=R.one((p,q))
    if Rn:L.ff.zcurve=f0
    return a,r[3]
def jet_curve(jet,f0,f,Rn):
    s=jet.ff.zcurve;jet.ff.zcurve=f0;o=jet.curve(f,0,Rn);jet.ff.zcurve=s;return o[0],o[1]
if __name__=='__main__':
    SC,N=W+'../ev/SC_366.json',W+'i6/n57.json';J=[(s,p,q,0.) for s in(0,2,4,5,8) for p in(SC,N) for q in(3,4,6)]+[(0,N,q,2e8) for q in(3,4,6)]
    with R.Pool(4) as Q:T=dict(Q.map(go,J,chunksize=1))
    g=np.arange(-60,31,5.);c=lambda a,j:np.array([np.nan if R.ev.at(a[j],x) is None else R.ev.at(a[j],x) for x in g]) if len(a[j])>1 else g*np.nan
    for s,p,Rn in[(s,N,0.) for s in(0,2,4,5,8)]+[(0,N,2e8)]:
        D=[[np.nanmean(c(T[s,p,q,Rn],j)-c(T[s,SC,q,0.],j)) for j in range(3)] for q in(3,4,6)];B=[[np.nanmin(c(T[s,p,q,Rn],j))-np.nanmin(c(T[s,SC,q,0.],j)) for j in range(3)] for q in(3,4,6)];print('horn',s,'added R %.0e'%Rn,'n57/SC same pitch %.3f best pitch %.3f'%(np.exp(np.nanmean(D)),np.exp(np.nanmean(B))),np.exp(np.nanmean(D,1)).round(2))
