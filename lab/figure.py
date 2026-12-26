"""Section through the plain and the bulged-backbore mouthpiece (inner shape only). figure.py OUT.png"""
import sys,json,subprocess,numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt;from matplotlib import font_manager as fm
fp=subprocess.run(['fc-match','-f','%{file}','IPAPGothic'],capture_output=True,text=True).stdout;fm.fontManager.addfont(fp);plt.rcParams['font.family']=fm.FontProperties(fname=fp).get_name()
import lab as L
a=np.array(L.BASE['bore'],float);b=np.array(json.load(open(L.CW+'/N2.json'))['mp']['bore'])
f,ax=plt.subplots(2,1,figsize=(9,5.4),sharex=True,layout='constrained')
for x,(p,t,c) in zip(ax,((a,'普通のマウスピースの内側','#7a869a'),(b,'今回の案「N2」：大きく膨らんでからくびれる＋小部屋','#d9702b'))):
    x.fill_between(p[:,0],p[:,1],-p[:,1],color=c,alpha=.85,lw=0);x.set_title(t,loc='left',fontsize=13);x.set_aspect('equal');x.set_ylim(-12,12);x.set_xlim(-2,94);x.set_yticks([]);[x.spines[s].set_visible(False) for s in('top','right','left')]
for u in(1,-1):ax[1].add_patch(plt.Rectangle((48.4,min(u*7.,u*11.5)),10.6,4.5,color='#3f7fbf',lw=0));ax[1].plot([54,54],[u*4.5,u*7],color='#3f7fbf',lw=1.2)
ax[1].text(46.5,9.2,'小部屋（位置は模式図）',ha='right',va='center',fontsize=11)
for z,t in((60.,'膨らみ'),(80.,'くびれ')):
    r=np.interp(z,*b.T);ax[1].annotate('%s 直径%.1f mm'%(t,2*r),(z,-r if z<70 else r),(z+3 if z<70 else z-4,-11 if z<70 else 9.3),fontsize=11,arrowprops=dict(arrowstyle='-',lw=.8))
ax[1].set_xlabel('唇からの距離（mm）');f.savefig(L.CW+'/'+sys.argv[1],dpi=200)
