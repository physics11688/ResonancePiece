"""Read the measured bore (Fig. 1.6) and measured input impedance (Fig. 1.5) of one Courtois T149 tenor trombone, slide in, from the vector figures
of L. Velut's thesis (Aix-Marseille 2016, HAL tel-01475123). usage: digitise.py thesis.pdf  -> data/t149.json. The plotted 'perce' is taken as a
diameter drawn on both sides of the axis (cylinder 13-15 mm, bell 237 mm); a radius would be twice any tenor trombone."""
import sys,json,os,numpy as np,pymupdf
D=os.path.dirname(os.path.abspath(__file__));d=pymupdf.open(sys.argv[1]);pts=lambda q:np.array([q['items'][0][1]]+[i[2] for i in q['items']])
lab=lambda p,t,x0=0,x1=600,y0=0,y1=800:next(((w[0]+w[2])/2,(w[1]+w[3])/2) for w in d[p].get_text('words') if w[4]==t and x0<w[0]<x1 and y0<w[1]<y1)
def segs(p):return [(i[1],i[2]) for q in d[p].get_drawings() for i in q['items'] if i[0]=='l' and len(q['items'])==1]
def ticks(p,ax,lo,hi,a,b):           # tick positions along axis ax (0 x, 1 y) of short segments inside the box
    o=[]
    for u,v in segs(p):
        u,v=np.array(u),np.array(v);n=abs(v-u)
        if n[1-ax]>1 and n[1-ax]<8 and n[ax]<.05 and lo<u[ax]<hi and a<min(u[1-ax],v[1-ax])<b:o.append(round(float(u[ax]),3))
    return sorted(set(o))
if __name__=='__main__':
    P=22;c=[pts(q) for q in d[P].get_drawings() if len(q['items'])==42];y0=(c[0][:,1]+c[1][:,1]).mean()/2
    tx=ticks(P,0,180,470,85,225);ty=ticks(P,1,85,226,170,470);print('ticks x',tx,'y',ty)
    sx=(tx[-1]-tx[0])/2500;sy=(ty[-1]-ty[0])/600;x=(c[0][:,0]-tx[0])/sx;dia=abs(c[0][:,1]-c[1][:,1])/2/sy
    Q=21;z=[pts(q) for q in d[Q].get_drawings() if len(q['items']) in(91,299)];m=np.vstack([z[1],z[0][1:]]);a=np.vstack([z[3],z[2][1:]])
    fx=ticks(Q,0,175,445,440,505);yy=ticks(Q,1,440,512,165,450);print('imp ticks',fx,yy)
    json.dump(dict(raw_x=x.tolist(),dia=dia.tolist(),mx=m[:,0].tolist(),my=m[:,1].tolist(),ay=a[:,1].tolist(),fx=fx,yy=yy),open(D+'/data/t149_raw.json','w'))
    print(np.c_[x,dia].round(2).tolist())
