import sys;sys.path.insert(0,'/home/user/resonancepiece/lab')
import sound as Z,numpy as np,json;S='/tmp/claude-0/s/797265838617/scratchpad/';Z.L.CW=S+'mpc';ff=Z.ff;L=Z.L
def chain(f,r,l,R,nm):
    w=2*np.pi*f+0j;P=ff.zrad(w,r[-1]);U=1+0j;rad=.5*P.real;e=None
    for i in range(len(r)-1,-1,-1):
        c,a,b=ff.el(w,r[i],l[i],R[i]);P,U=c*P+a*U,b*P+c*U
        if i==nm:e=.5*(P*np.conj(U)).real
    return .5*(P*np.conj(U)).real/abs(U)**2,e/abs(U)**2,rad/abs(U)**2
for m in sys.argv[1:]:
    print(m,'note level | breath W | % of breath: into mouthpiece, lost in mouthpiece, lost in the trumpet, radiated')
    for k in(0,2,3,5):
        r,l,R=L.full(Z.mp(m),k,'refT2');nm=len(L.tube(Z.mp(m))[0])
        for z in json.load(open(S+'snd3/refT2_%s_%d.json'%(m,k)))['o']:
            if z['m']!='l':continue
            y=np.load(S+'snd3/refT2_%s_%d_%dl.npy'%(m,k,z['n'])).astype(float);p=Z.spec(y,z['et']*2**(z['cents']/1200));tot=np.mean(y[len(y)//2:len(y)//2+24000]**2);p=p/p.sum()*tot;fr=z['et']*2**(z['cents']/1200)*np.arange(1,len(p)+1);j=fr<8000;p,fr=p[j],fr[j]
            H=ff.zcurve(fr,r,l,R)[1];U2=2*p/abs(H)**2;q=np.array([chain(f,r,l,R,nm) for f in fr]);E=(U2[:,None]*q).sum(0);B=z['P']*z['flow']*1e-6;x=100*E/B
            print('%-3s %d %.0f dB | %.2f | into %5.1f  mp %4.1f  horn %5.1f  rad %4.1f'%(z['f'],z['n'],z['db'],B,x[0],x[0]-x[1],x[1]-x[2],x[2]))
