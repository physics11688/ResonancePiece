import json,os,sys,numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/';F=sys.argv[1] if len(sys.argv)>1 and sys.argv[1].startswith('ev') else 'ev'
S={t:json.load(open(W+F+'_%s.json'%t)) for t in 'BAH' if os.path.exists(W+F+'_%s.json'%t)};A=lambda t,n:np.array(S[t][n][1],float)
def row(n):
    r=[]
    for t in S:
        if n not in S[t]:continue
        a,b=A(t,'bach15'),A(t,n);d=b-a;r.append((np.exp(np.nanmean(d)),np.exp(np.nanmax(d)),int((d>.05).sum()),int(np.isfinite(b).sum()-np.isfinite(a).sum()),int((np.isfinite(a)&np.isnan(b)).sum())))
    print('%-8s work %s | worst %s | >5%% %s | playable %s lost %s | slide %+.1f mm'%(n,' '.join('%.3f'%x[0] for x in r),' '.join('%.2f'%x[1] for x in r),' '.join(str(x[2]) for x in r),' '.join('%+d'%x[3] for x in r),' '.join(str(x[4]) for x in r),S['B'][n][0]))
if __name__=='__main__':
    for n in ([a for a in sys.argv[1:] if not a.startswith('ev')] or S['B']):row(n)
