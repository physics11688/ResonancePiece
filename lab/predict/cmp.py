import json,sys,numpy as np
W=__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/../'
for t in sys.argv[1].split(','):
    P=json.load(open(W+'predict/pred_%s.json'%t));E=json.load(open(W+'length/ev_%s.json'%t));B={(z['k'],z['q']):z for z in P['B10']}
    print('lip',t,'  att | thr | work, by partial 2 3 4 5 6 8, % against Bach 10; hold c')
    for n in sys.argv[2:]:
        o=[]
        for m in('att','thr'):
            v=[np.nanmean([np.log(z[m]/B[z['k'],z['q']][m]) if z[m] and B[z['k'],z['q']][m] else np.nan for z in P[n] if z['q']==q]) for q in(2,3,4,5,6,8)];o.append(' '.join('%+3.0f'%(100*(np.exp(x)-1)) for x in v)+' (%+.1f)'%(100*(np.exp(np.nanmean(v))-1)))
        d=np.array(E[n][1],float)-np.array(E['B10'][1],float);v=np.nanmean(d,axis=(0,2));o.append(' '.join('%+3.0f'%(100*(np.exp(x)-1)) for x in v)+' (%+.1f)'%(100*(np.exp(np.nanmean(d))-1)))
        o.append(' '.join('%+3.0f'%np.mean([z['hold']-B[z['k'],z['q']]['hold'] for z in P[n] if z['q']==q]) for q in(2,3,4,5,6,8)));print('%-8s'%n,' | '.join(o))
