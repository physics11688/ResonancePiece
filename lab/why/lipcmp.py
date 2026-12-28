import json,numpy as np;W='/tmp/claude-0/s/797265838617/scratchpad/'
P=lambda t:{(z['k'],z['q']):z for z in json.load(open(W+'pred/pred_%s.json'%t))['B10']}
def E(t):
    d=json.load(open(W+'len/ev_%s.json'%t));return np.array(d.get('B10',d.get('bach15'))[1],float)
b,e=P('B'),E('B');L=dict(Q1='less lip damping (Q x1.25)',Q0='more lip damping (Q x0.8)',M0='lighter lip x0.8',M1='heavier lip x1.25',G0='smaller rest opening x0.8',G1='larger rest opening x1.25')
for t,l in L.items():
    p=P(t);o=[]
    for m in('att','thr'):
        v=[np.nanmean([np.log(p[k,q][m]/b[k,q][m]) if p[k,q][m] and b[k,q][m] else np.nan for k in(0,3)]) for q in(2,3,4,5,6,8)];o.append(m+' '+' '.join('%+3.0f'%(100*np.expm1(x)) for x in v)+' (%+.0f%%)'%(100*np.expm1(np.nanmean(v))))
    d=E(t)-e;o.append('work '+' '.join('%+3.0f'%(100*np.expm1(x)) for x in np.nanmean(d,axis=(0,2)))+' (%+.0f%%)'%(100*np.expm1(np.nanmean(d))));o.append('hold %+.0f c'%np.mean([p[k]['hold']-b[k]['hold'] for k in b]));print('%-28s'%l,' | '.join(o))
