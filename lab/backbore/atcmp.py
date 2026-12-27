import json,sys,glob,os,numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__))+'/at')
for t,T in(('B',''),('A','_A'),('H','_H')):
    rd=lambda n:{(z['f'],z['n']):z['att'] for z in json.load(open('pt_%s_q68%s.json'%(n,T)))}
    if not os.path.exists('pt_bach15_q68%s.json'%T):continue
    a=rd('bach15')
    for n in sys.argv[1:]:
        if not os.path.exists('pt_%s_q68%s.json'%(n,T)):continue
        b=rd(n);u=('0','2','1','12','23');print(t,n,' '.join('%d: mean %.2f open %.2f worst %.2f'%(q,np.mean([b[f,q]/a[f,q] for f in u]),b['0',q]/a['0',q],max(b[f,q]/a[f,q] for f in u)) for q in(6,8)))
