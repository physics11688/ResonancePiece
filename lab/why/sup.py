"""(supports) of bores survive the swept flow? Relative to B10 with the same lip: attack, threshold, air work, ln %, and what the area and width of the lips do on B10."""
import json,numpy as np;W='/tmp/claude-0/s/797265838617/scratchpad/'
QQ=(2,3,4,5,6,8);PR=lambda t:json.load(open(W+'pred/pred_%s.json'%t));EV=lambda t:json.load(open(W+'len/ev_%s.json'%t))
def vec(p,m,b,qs=QQ):
    p={(z['k'],z['q']):z for z in p};b={(z['k'],z['q']):z for z in b};return np.array([[np.log(p[k,q][m]/b[k,q][m]) if p[k,q][m] and b[k,q][m] else np.nan for q in qs] for k in(0,3)])
for a,r,l in(('U6','C40','support 6 mm'),('U5','C40','support 5 mm'),('U4','C40','support 4 mm'),('R7','C40','round rim 1 mm smaller radius'),('U5h','C40h','lip H support 5'),('R7h','C40h','lip H smaller rim'),('U5a','C40a','lip A support 5'),('R7a','C40a','lip A smaller rim')):
    p,b=PR(a)['B10'],PR(r)['B10'];d=np.array(EV(a)['B10'][1],float)-np.array(EV(r)['B10'][1],float);o=[]
    for m in('att','thr'):v=100*np.nanmean(vec(p,m,b),axis=0);o.append(m+' '+' '.join('%+4.0f'%x for x in v)+' (%+.0f)'%np.nanmean(v))
    print('%-28s'%l,' | '.join(o),'| work',' '.join('%+4.0f'%x for x in 100*np.nanmean(d,axis=(0,2))),'(%+.0f)'%(100*np.nanmean(d)),'95 dB %+.0f'%(100*np.nanmean(d[:,:,2])),'lost',int(np.isnan(np.array(EV(a)['B10'][1],float)).sum()),'| hold %+.0f'%np.mean([x['hold']-y['hold'] for x,y in zip(p,b)]))
