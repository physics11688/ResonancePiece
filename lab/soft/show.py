import json,sys,os,numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/';S={t:json.load(open(W+'sf_%s.json'%t)) for t in 'BAH' if os.path.exists(W+'sf_%s.json'%t)}
def tone(a,b):
    d=np.concatenate([np.array(x)-np.array(y)-np.mean(np.array(x)-np.array(y)) for i in(0,1) for x,y in ((x[:min(len(x),len(y))],y[:min(len(x),len(y))]) for x,y in zip(a['tone'][i],b["tone"][i]))]);return float(np.sqrt((d**2).mean()))
for n in sys.argv[1:] or S['B']:
    v={t:np.array(S[t][n]['soft'],float)-np.array(S[t]['bach15']['soft'],float) for t in S if n in S[t]};b={t:np.array(S[t][n]['best'],float)-np.array(S[t]['bach15']['best'],float) for t in v}
    g=lambda x:' '.join('%.3f'%np.exp(np.nanmean(x[t])) for t in x);print('%-9s soft %s | worst %s | best %s | tone %.2f dB'%(n,g(v),' '.join('%.2f'%np.exp(np.nanmax(v[t])) for t in v),g(b),tone(S['B'][n],S['B']['bach15'])))
