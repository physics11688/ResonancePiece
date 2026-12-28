"""Section drawing of a design: draw.py FILE.json OUT.png (bore from the file; the outside is schematic except the 1:20 shank with a 9.74 mm tip)"""
import sys,json,numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt;from matplotlib import font_manager as fm
J=[f.name for f in fm.fontManager.ttflist if any(k in f.name for k in('CJK JP','IPA','Noto Sans JP','TakaoGothic','WenQuanYi','CJK'))];plt.rcParams['font.family']=(J[:1] or [])+['DejaVu Sans'];ja=bool(J)
b=np.array(json.load(open(sys.argv[1]))['mp']['bore']);z,r=b.T;E=z[-1];d=lambda q:2*float(np.interp(q,z,r))
oz=np.array([0,1.5,4,9,14,20,30,45,62,E]);o=np.array([10.,13.4,13.6,13.2,10.5,8.0,6.8,6.4,4.87+(E-62)*.025,4.87])
fig,ax=plt.subplots(figsize=(13,5.6));Z=np.linspace(0,E,2000);R=np.interp(Z,z,r);O=np.interp(Z,oz,o)
for s in(1,-1):ax.fill_between(Z,s*R,s*O,color='#c9b27a',ec='#4a3f22',lw=1.1)
ax.axhline(0,color='#777',lw=.6,ls='-.');ax.set_aspect('equal')
def dia(q,y,t):ax.annotate(t,(q,-d(q)/2),(q,y),ha='center',va='top',fontsize=10,arrowprops=dict(arrowstyle='-',lw=.7,color='#333'))
dia(4,-16.5,'φ14.8');dia(17,-16.5,'φ3.60');dia(45,-16.5,'φ6.25');dia(63.2,-16.5,'φ8.90');dia(69,-19.5,'φ8.70');dia(E-.2,-16.5,'φ8.15')
def ln(a,c,y,t):ax.annotate('',(a,y),(c,y),arrowprops=dict(arrowstyle='<->',lw=.8));ax.text((a+c)/2,y+.4,t,ha='center',va='bottom',fontsize=10)
for q in(0,10.2,23.5,27.5,62,E):ax.plot([q,q],[np.interp(q,oz,o)+.3,19],color='#999',lw=.5)
ln(0,10.2,17,'10.2');ln(10.2,23.5,17,'13.3');ax.text(25.5,17.4,'4.0',ha='center',fontsize=10);ln(27.5,62,17,'34.5');ln(62,E,17,'26.3');ln(0,E,21.5,'%.1f'%E);ax.plot([0,0],[19,22.5],color='#999',lw=.5);ax.plot([E,E],[19,22.5],color='#999',lw=.5)
ax.set_xlim(-3,E+4);ax.set_ylim(-23,25);ax.set_xlabel('リムからの距離 (mm)' if ja else 'distance from the rim (mm)');ax.set_yticks([]);[ax.spines[k].set_visible(False) for k in('left','top','right')]
ax.set_title(('R1 断面図（計算上の設計・未製作）　カップは推定形、外形はテーパー部以外は参考' if ja else 'R1 section (computed design, never built). Bore as designed; outside is schematic except the shank taper'),fontsize=12)
fig.tight_layout();fig.savefig(sys.argv[2],dpi=170);print('ja',J[:1])
b0=[(q,round(d(q),2)) for q in(0,1.6,2,3,4,5,6,7,8,9.2,10.2,23.5,27.5,62,62.6,69,E)];print(b0)
