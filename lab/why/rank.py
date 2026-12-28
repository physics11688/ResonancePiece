"""Do the rankings of bores survive the swept flow? Relative to B10 with the same lip: attack, threshold, air work, ln %, and what the area and width of the lips do on B10."""
import json,numpy as np;W='/tmp/claude-0/s/797265838617/scratchpad/'
QQ=(2,3,4,5,6,8);PR=lambda t:json.load(open(W+'pred/pred_%s.json'%t));EV=lambda t:json.load(open(W+'len/ev_%s.json'%t))
def vec(p,m,b,qs=QQ):
    p={(z['k'],z['q']):z for z in p};b={(z['k'],z['q']):z for z in b};return np.array([[np.log(p[k,q][m]/b[k,q][m]) if p[k,q][m] and b[k,q][m] else np.nan for q in qs] for k in(0,3)])
D='B7 B117 B24 B76 G7C SA SC SX YA YC YMG t386 v1 z1 cL cS null0 null1 null2 null3'.split();T={}
for t in('B','S20','S40'):
    p,e=PR(t),EV(t);b=np.array(e['B10'][1],float)
    T[t]={n:[100*np.nanmean(vec(p[n],m,p['B10'])) for m in('att','thr')]+[100*np.nanmean(np.array(e[n][1],float)-b)]+[np.mean([z['hold'] for z in p[n]])-np.mean([z['hold'] for z in p['B10']])] for n in D}
print('%-6s'%'','  '.join('%-23s'%('S '+t+': att thr work hold') for t in T))
for n in D:print('%-6s'%n,'  '.join('%+5.1f %+5.1f %+5.1f %+5.0f '%tuple(T[t][n]) for t in T))
N=[n for n in D if n[:4]!='null'];from scipy.stats import spearmanr as s
for t in('S20','S40'):print(t,'rank corr. with S=0:',' '.join('%s %.2f'%(m,s([T['B'][n][i] for n in N],[T[t][n][i] for n in N])[0]) for i,m in enumerate(('att','thr','work','hold'))))
print('null spread (sd)',{t:[round(float(np.std([T[t]['null%d'%i][j] for i in range(4)])),1) for j in range(4)] for t in T})
import sys
for a,r,l in(('S20','B','S 0->20'),('S40','B','S 0->40'),('N20','S20','S20: width & area narrower'),('N40','S40','S40: width & area narrower'),('O20','S20','S20: area only -36 %'),('O40','S40','S40: area only -36 %')):
    p,b=PR(a)['B10'],PR(r)['B10'];d=np.array(EV(a)['B10'][1],float)-np.array(EV(r)['B10'][1],float);o=[]
    for m in('att','thr'):v=100*np.nanmean(vec(p,m,b),axis=0);o.append(m+' '+' '.join('%+4.0f'%x for x in v)+' (%+.0f)'%np.nanmean(v))
    print('%-28s'%l,' | '.join(o),'| work',' '.join('%+4.0f'%x for x in 100*np.nanmean(d,axis=(0,2))),'(%+.0f)'%(100*np.nanmean(d)),'95 dB %+.0f'%(100*np.nanmean(d[:,:,2])),'lost',int(np.isnan(np.array(EV(a)['B10'][1],float)).sum()),'| hold %+.0f'%np.mean([x['hold']-y['hold'] for x,y in zip(p,b)]))
