"""Apply RULE.md to pred_*.json and the air work ev_*.json; writes predictions.json and prints the table"""
import json,os,sys,numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/';EV=os.environ.get('EVD',W+'../length/');Q=(2,3,4,5,6,8);D='B24 B7 B76 B117 G7C SX SC SA YC YA YMG R1'.split();NU=['null%d'%i for i in range(6)];M=('thr','thr_fix','att','att_fix','hold','fail','work')
P={t:json.load(open(W+'pred_%s.json'%t)) for t in 'BAH'};E={t:json.load(open(EV+'ev_%s.json'%t)) for t in 'BAH'}
def val(t,n,m,q):
    if m=='work':v=np.array(E[t][n][1],float)[:,Q.index(q)].ravel();return v
    v=[z.get(m) for z in P[t][n] if z['q']==q];return np.array([np.nan if x is None else (x if m in('hold','fail') else np.log(x)) for x in v],float)
def diff(t,n,m,q):
    d=val(t,n,m,q)-val(t,'B10',m,q);return float(np.nanmean(d)) if np.isfinite(d).any() else np.nan
R={};lost={}
for m in M:
    for q in Q:
        s={t:float(np.sqrt(np.nanmean([diff(t,n,m,q)**2 for n in NU]))) for t in 'BAH'}
        for n in D+NU:
            d=[diff(t,n,m,q) for t in 'BAH'];ok=np.isfinite(d).all() and (np.sign(d)==np.sign(d[0])).all() and d[0]!=0 and all(abs(x)>2*s[t] for x,t in zip(d,'BAH'));R[n,m,q]=(ok,d,[s[t] for t in 'BAH'])
        for t in 'BAH':
            for n in ['B10']+D:
                k=int(np.isnan(val(t,n,m,q)).sum())
                if k:lost['%s %s %s %d'%(n,m,t,q)]=k
f=lambda m,d:('%+.0f%%'%(100*(np.exp(np.mean(d))-1)) if m not in('hold','fail') else ('%+.0fc'%np.mean(d) if m=='hold' else '%+.0fpt'%(100*np.mean(d))))
for m in M:
    print('\n## %s   null rms by partial (mean of lips): %s'%(m,' '.join(f(m,[np.mean(R['B24',m,q][2])]) for q in Q)));print('%-5s'%'',' '.join('%7d'%q for q in Q))
    for n in D:print('%-5s'%n,' '.join('%7s'%(f(m,R[n,m,q][1]) if R[n,m,q][0] else '.') for q in Q))
    print('false alarms among the null copies: %d of %d; predicted cells %d of %d'%(sum(R[n,m,q][0] for n in NU for q in Q),len(NU)*6,sum(R[n,m,q][0] for n in D for q in Q),len(D)*6))
print('\nmissing notes (count of 2, for work of 6):',{k:v for k,v in lost.items() if 'work' not in k});w={}
for k,v in lost.items():
    if ' work ' in k:n=k.split()[0];w[n]=w.get(n,0)+v
print('work: missing conditions of 108:',w)
json.dump({'%s|%s|%d'%k:dict(predicted=bool(v[0]),diff_BAH=v[1],null_BAH=v[2]) for k,v in R.items()},open(W+'predictions.json','w'),indent=0)
