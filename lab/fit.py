import sys,json,numpy as np,lab as L,play
f=np.arange(30.,6400.,2.)
for n in sys.argv[1:]:
    mp=json.load(open(L.CW+'/'+n+'.json'))['mp'];o=[]
    for k in range(7):r,l,R=L.full(mp,k);Z,H=L.ff.zcurve(f,r,l,R);e=play.modes(f,Z,H,r,l,R,__import__('tempfile').gettempdir()+'/ft%s'%n);o.append('%.3f/%.3f/%.2f'%(e['z'],e['h'],e['minre']))
    print(n,'z/h/minre',' '.join(o))
