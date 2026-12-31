"""vs.py NAMES: air work and attack against the Schilke 16C4 and against bach15, note by note"""
import json,sys,os,numpy as np
AT='../soft/at/pt_%s_q68%s.json';g=lambda v:float(np.exp(np.nanmean(v)))
for t in 'BAH':
    S=json.load(open('ev_%s.json'%t));A=lambda n:np.array(S[n][1],float)
    for n in sys.argv[1:]:
        if n not in S:continue
        o='%s %-5s'%(t,n)
        for R in('SC_366','bach15'):
            d=A(n)-A(R);o+=' | re %s work %.3f worst %.2f >5%% %d lost %d won %d by partial %s'%(R[:4],g(d),np.exp(np.nanmax(d)),(d>.05).sum(),(np.isfinite(A(R))&np.isnan(A(n))).sum(),(np.isnan(A(R))&np.isfinite(A(n))).sum(),np.exp(np.nanmean(d,axis=(0,2))).round(2))
        print(o)
        T='' if t=='B' else '_'+t;rd=lambda n:{(z['f'],z['n']):z['att'] for z in json.load(open(AT%(n,T)))}
        if os.path.exists(AT%(n,T)):
            b=rd(n)
            for R in('SC_366','bach15'):
                a=rd(R);print('        attack re %s'%R[:4],' '.join('%d: mean %.2f open %.2f worst %.2f nan %d'%(q,np.nanmean([b[k]/a[k] for k in a if k[1]==q]),b['0',q]/a['0',q],np.nanmax([b[k]/a[k] for k in a if k[1]==q]),sum(np.isnan(b[k]) for k in a if k[1]==q)) for q in(6,8)))
