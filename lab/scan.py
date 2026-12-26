import numpy as np,lab as L
C0,Q0=L.lin(L.BASE,keys=[0]);print('partials',list(L.M.NS)[:8]);T=C0+L.M.C3D+.5*L.M.POFF;print('plain re mean 3-6',(T[0]-T[0,1:5].mean())[:8].round(0),'dB',Q0[0][:8].round(1))
for pos in(6,20,40,56,72,82):
    for f in(700,780,860):
        for V in(1.,3.):
            nr=1.;t=3.;A=(2*np.pi*f/L.ff.C)**2*(t+1.2*nr)*1e-3*V*1e-6;n=max(1,round(A/(np.pi*1e-6)));nr=np.sqrt(A/n/np.pi)*1e3
            for _ in range(5):nr=np.sqrt((2*np.pi*f/L.ff.C)**2*(t+1.2*nr)*1e-3*V*1e-6/n/np.pi)*1e3
            q=('helm',pos,nr,t,n,V);C,Q=L.lin(dict(bore=L.BASE['bore'],br=[q]),keys=[0]);d=(C-C0)[0][:8]
            print('pos %2d f0 %.0f V %.0f (n %d r %.2f) d cents %s | d dB %s'%(pos,L.fhelm(q),V,n,nr,' '.join('%+4.0f'%v for v in d),' '.join('%+5.1f'%v for v in (Q-Q0)[0][:8])),flush=True)
