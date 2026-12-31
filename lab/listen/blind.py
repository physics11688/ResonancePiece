import sys,json,os,hashlib,secrets,random;sys.path.insert(0,'/home/user/resonancepiece/lab')
import sound as Z,numpy as np;from scipy.io import wavfile
S='/tmp/claude-0/s/797265838617/scratchpad/';D=S+'snd3/';NM=Z.NAMES;T=Z.TUNE[8:];R={14-8,21-8}   # second half: from the low C up to high C, then the long G
def tune(n):
    J={(z['f'],z['n']):z for k in(0,2,3,5) for z in json.load(open(D+'refT2_%s_%d.json'%(n,k)))['o'] if z['m']=='l'};Y=[]
    for i,(f,q,b) in enumerate(T):
        z=J[f,q];y=np.load(D+'refT2_%s_%d_%dl.npy'%(n,NM.index(f),q)).astype(float);t=2**(-(z['cents']+z['shift'])/1200);y=np.interp(np.arange(0,len(y)-1,t),np.arange(len(y)),y)   # every note exactly in tune
        N=int(b*Z.BEAT*48000);y=y[:N-1500].copy();y[-2400:]*=np.cos(np.linspace(0,np.pi/2,2400))**2;y*=10**((97-z['db'])/20);Y+=[y,np.zeros(1500+(int(Z.BEAT*48000) if i in R else 0))]
    return np.concatenate(Y)
A={n:tune(n) for n in('bach15','z1','v1')};g=.85/max(abs(y).max() for y in A.values());r=random.SystemRandom()
P=[['bach15','z1'],['bach15','z1'],['bach15','v1'],['bach15','v1'],['bach15','bach15']]
r.shuffle(P)
for i,p in enumerate(P):
    r.shuffle(p);wavfile.write(S+'blind/kikikurabe_%d.wav'%(i+1),48000,(np.r_[A[p[0]],np.zeros(57600),A[p[1]]]*g*32767).astype('<i2'))
key=json.dumps(dict(pairs=P,salt=secrets.token_hex(16)));open(S+'blind_key.json','w').write(key);print('sha256',hashlib.sha256(key.encode()).hexdigest(),'length of one tune %.1f s'%(len(A['z1'])/48000),{k:round(20*np.log10(np.sqrt((v**2).mean())/2e-5),2) for k,v in A.items()})
