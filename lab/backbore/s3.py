"""per-note equal-loudness numbers for one lip, kept in s3_LIP.json (name -> 2 fingerings x 6 partials: ln air work re bach15, ln air, ln pressure). s3.py LIP file.json ..."""
import os,sys,json,numpy as np
T=sys.argv[1]
import score as S
if __name__=='__main__':
    W=os.getcwd() if os.path.exists('gen.py') else S.W;o=json.load(open(S.W+'/s3_%s.json'%T)) if os.path.exists(S.W+'/s3_%s.json'%T) else {}
    F=[p for p in sys.argv[2:] if os.path.basename(p)[:-5] not in o];M=[S.rd(S.D+'/bach15.json')]+[S.rd(os.path.join(S.W,p)) for p in F]
    with S.Pool(4) as P:E=P.map(S.A.ev,M,chunksize=1)
    for p,e in zip(F,E[1:]):
        v=np.nanmean(np.log(e[0]/E[0][0]),2);o[os.path.basename(p)[:-5]]=dict(w=v.sum(-1).tolist(),air=v[...,0].tolist(),p=v[...,1].tolist(),miss=int(np.isnan(e[0]).sum()-np.isnan(E[0][0]).sum())//2)
    json.dump(o,open(S.W+'/s3_%s.json'%T,'w'));print(T,len(o),'done')
