"""table of surg_*.json (run in this folder)"""
import json,numpy as np
d={t:{(x['n'],x['case']):x for x in json.load(open('surg_%s.json'%t))} for t in 'BAH'};Q=(2,3,4,5,6,8)
print('base run',[[round(d[t][q,'base'].get('run',np.nan)) for q in Q] for t in d],'c2',[round(d['B'][q,'base']['c2']) for q in Q])
cs=[c for q,c in d['B'] if q==2 and c!='base']
for k in('run','lipw','att','flow'):
    print(k)
    for c in cs:
        r=np.array([[d[t][q,c].get(k,np.nan)/d[t][q,'base'].get(k,np.nan) for q in Q] for t in d]);print('  %-10s mean %.2f | B %s | A %s | H %s'%(c,np.nanmean(r),*r.round(2)))
