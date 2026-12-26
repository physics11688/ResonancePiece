"""Figures for README_ja.md: inside shapes and air needed per note (all lips, geometric mean of 80/86/92 dB). figure.py NAME"""
import sys,json,os,subprocess,numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt;from matplotlib import font_manager as fm
n=sys.argv[1];D=os.path.dirname(os.path.abspath(__file__));fp=subprocess.run(['fc-match','-f','%{file}','IPAPGothic'],capture_output=True,text=True).stdout;fm.fontManager.addfont(fp);plt.rcParams['font.family']=fm.FontProperties(fname=fp).get_name();plt.rcParams['axes.unicode_minus']=False
C=['#8a8f98','#1f6fb2'];fig,ax=plt.subplots(figsize=(9,3.4))
for name,c,t in((n,C[1],'新しい形'),('b65e',C[0],'比べた形（6½ALの推定）')):
    b=np.array(json.load(open(D+'/%s.json'%name))['mp']['bore']);ax.plot(b[:,0],b[:,1],color=c,lw=2.4,label=t);ax.plot(b[:,0],-b[:,1],color=c,lw=2.4)
ax.set_aspect('equal');ax.set_xlabel('口からの距離（mm）');ax.set_ylabel('中心からの距離（mm）');ax.legend(frameon=False,loc='upper right');ax.spines[['top','right']].set_visible(False);fig.tight_layout();fig.savefig(D+'/shape.png',dpi=170);plt.close(fig)
Q=(2,3,4,5,6,8);R=np.full((3,7,6),np.nan)
for i,l in enumerate(('T','TA','TH')):
    g=lambda m:{(d['p'],d['n']):d for d in json.load(open(D+'/tt_%s_%s.json'%(m,l)))}
    A,B=g('b65e'),g(n)
    for k in A:
        v=[np.log(B[k]['lev'][L][0]/A[k]['lev'][L][0]) for L in('80','86','92') if L in A[k]['lev'] and L in B[k]['lev']]
        if v:R[i,k[0]-1,Q.index(k[1])]=np.mean(v)
M=100*(np.exp(np.nanmean(R,0))-1);fig,ax=plt.subplots(figsize=(8,4.6));im=ax.imshow(M,cmap='RdBu_r',vmin=-30,vmax=30,aspect='auto')
for i in range(7):
    for j in range(6):
        if np.isfinite(M[i,j]):ax.text(j,i,'%+.0f'%M[i,j],ha='center',va='center',color='white' if abs(M[i,j])>19 else '#222')
ax.set_xticks(range(6),['第%d倍音'%q for q in Q]);ax.set_yticks(range(7),['%d番ポジション'%p for p in range(1,8)]);ax.set_title('同じ音量に必要な息の量の変化（%）。青＝少なくて済む');fig.colorbar(im,label='%');fig.tight_layout();fig.savefig(D+'/air.png',dpi=170);print(M.round(0))
