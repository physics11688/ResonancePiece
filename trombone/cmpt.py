"""Compare trombone tests with a baseline, note by note. cmpt.py NAME... ; env LIPS, POS as ttest.py, BASE=b65. Ratios at equal loudness (80, 86, 92 dB)."""
import json,os,sys,numpy as np
D=os.path.dirname(os.path.abspath(__file__));P=os.environ.get('POS');Q=(2,3,4,5,6,8)
def rd(n,l):
    for t in(['_p'+P.replace(',','')] if P else [''])+['']:
        p=D+'/tt_%s_%s%s.json'%(n,l,t)
        if os.path.exists(p):return {(d['p'],d['n']):d for d in json.load(open(p))}
for n in sys.argv[1:]:
    for l in os.environ.get('LIPS','T').split(','):
        A,B=rd(os.environ.get('BASE','b65'),l),rd(n,l)
        if not B:continue
        K=[k for k in A if k in B];a=lambda f:np.array([f(A[k],B[k],k) for k in K],float)
        def lev(i,j=None):return np.array([[ (np.prod([B[k]['lev'][L][x] for x in i])/np.prod([A[k]['lev'][L][x] for x in i])) if L in A[k]['lev'] and L in B[k]['lev'] else np.nan for L in('80','86','92')] for k in K])
        U,W=lev([0]),lev([0,1]);p=lev([1]);g=lambda M:np.exp(np.nanmean(np.log(M)));q=np.array([k[1] for k in K]);th=a(lambda x,y,k:(y['thr'] or np.nan)-(x['thr'] or np.nan));at=a(lambda x,y,k:y['mid'][2]/x['mid'][2] if x['mid'] and y['mid'] else np.nan);gm=np.exp(np.nanmean(np.log(W),1));um=np.exp(np.nanmean(np.log(U),1))
        ce=a(lambda x,y,k:y.get('cen',np.nan)/x.get('cen',np.nan));c=a(lambda x,y,k:1200*np.log2(y['fr']/x['fr']));sh=np.nanmean(c);c=c-sh
        lost=[k for k in K if A[k]['cells'] and not B[k]['cells']];i=np.argsort(-gm)[:3]
        print('%-10s %-2s flow %.3f pressure %.3f air power %.3f | flow by partial'%(n,l,g(U),g(p),g(W)),' '.join('%d:%.2f'%(z,g(U[q==z])) for z in Q),'| worst notes (air power)',' '.join('%d/%d:%.2f'%(*K[j],gm[j]) for j in i),'| notes worse than +5%%: %d/%d'%((gm>1.05).sum(),len(K)),'| thr mean %+.0f max %+.0f Pa | attack %.2f max %.2f'%(np.nanmean(th),np.nanmax(th),g(at),np.nanmax(at)),'| tone centroid %.2f max %.2f | pitch shift %+.0f c, by partial '%(g(ce),np.nanmax(ce),sh)+' '.join('%d:%+.0f'%(z,c[q==z].mean()) for z in Q),'LOST '+str(lost) if lost else '')
