/* Played note with a plate lip (N modes) that can touch a ledge. led MODES LIP PLATE < jobs ; job: P hz ; out: P hz rms f0 clarity micrms flow attack contactfrac wstat
 LIP numbers: q mass h0 axratio zopen S width ka(N/m3) tand gap(m) wc(contact ref rad/s = lip w) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define RHO 1.15
static double an(const double*x,int n,double dt,double*f0,double*cl){int k=4;n/=k;double*v=malloc(n*8);double m=0;for(int i=0;i<n;i++){double s=0;for(int j=0;j<k;j++)s+=x[i*k+j];v[i]=s/k;m+=v[i];}m/=n;double e=0;for(int i=0;i<n;i++){v[i]-=m;e+=v[i]*v[i];}dt*=k;int lo=1/1500./dt,hi=1/70./dt;if(hi>n/2)hi=n/2;double*r=calloc(hi+2,8),b=-1;for(int l=lo;l<=hi;l++){double s=0,p=0,q=0;for(int i=0;i<n-l;i++){s+=v[i]*v[i+l];p+=v[i]*v[i];q+=v[i+l]*v[i+l];}r[l]=p>0&&q>0?s/sqrt(p*q):0;if(r[l]>b)b=r[l];}*f0=0;*cl=b;for(int l=lo+1;l<hi;l++)if(r[l]>=r[l-1]&&r[l]>=r[l+1]&&r[l]>=.9*b){double d=r[l-1]-2*r[l]+r[l+1],o=d?.5*(r[l-1]-r[l+1])/d:0;*f0=1/((l+o)*dt);*cl=r[l];break;}free(v);free(r);return sqrt(e/n);}
int main(int c,char**a){
 double L[10];FILE*g=fopen(a[2],"r");for(int i=0;i<10;i++)if(fscanf(g,"%lf",L+i)!=1)return 2;fclose(g);
 double q=L[0],ms=L[1],h0=L[2],ax=L[3],zo=L[4],S=L[5],wd=L[6],ka=L[7],td=L[8],gap=L[9];
 int N,K;double R[16],F[16],E[16],SN[16],MU[16];g=fopen(a[3],"r");if(fscanf(g,"%d %d",&N,&K)!=2)return 2; /* per mode: freq ratio, drive, edge, sweep, 1/(mut*M) */
 for(int n=0;n<N;n++)if(fscanf(g,"%lf %lf %lf %lf %lf",R+n,F+n,E+n,SN+n,MU+n)!=5)return 2;double*A=malloc(K*8+8),*PH=malloc(K*N*8+8);for(int j=0;j<K;j++){if(fscanf(g,"%lf",A+j)!=1)return 2;for(int n=0;n<N;n++)if(fscanf(g,"%lf",PH+j*N+n)!=1)return 2;}fclose(g);
 double dt=1/96000.;static double ar[200],ai[200],er[200],ei[200],zr[200],zi[200],hr[200],hi[200];int M=0;double z0,hh;g=fopen(a[1],"r");if(fscanf(g,"%lf %lf",&z0,&hh)!=2)return 2;double u6[6];
 while(fscanf(g,"%lf %lf %lf %lf %lf %lf",u6,u6+1,u6+2,u6+3,u6+4,u6+5)==6){double m=exp(u6[0]*dt),x=m*cos(u6[1]*dt),y=m*sin(u6[1]*dt),d=u6[0]*u6[0]+u6[1]*u6[1],fr=((x-1)*u6[0]+y*u6[1])/d,fi=(y*u6[0]-(x-1)*u6[1])/d;er[M]=x;ei[M]=y;zr[M]=u6[2]*fr-u6[3]*fi;zi[M]=u6[2]*fi+u6[3]*fr;hr[M]=u6[4]*fr-u6[5]*fi;hi[M]=u6[4]*fi+u6[5]*fr;z0+=2*zr[M];hh+=2*hr[M];M++;}fclose(g);
 int T=.35/dt,st=T*.6;double*pp=malloc(T*8),*mc=malloc(T*8);double P,hz;
 while(scanf("%lf %lf",&P,&hz)==2){double w=2*M_PI*hz,Y[16]={0},V[16]={0},x=0,xv=0,p=0,fl=0,ct=0,ws=0;static double Xr[200],Xi[200],Hr[200],Hi[200];memset(Xr,0,sizeof Xr);memset(Xi,0,sizeof Xi);memset(Hr,0,sizeof Hr);memset(Hi,0,sizeof Hi);int bad=0;
  for(int s=0;s<T;s++){double t=s*dt,mo=P*(t/.03<1?t/.03:1),old=p,fz=0,fm=0;
   for(int k=0;k<M;k++){double b=er[k]*Xr[k]-ei[k]*Xi[k];Xi[k]=er[k]*Xi[k]+ei[k]*Xr[k];Xr[k]=b;fz+=b;b=er[k]*Hr[k]-ei[k]*Hi[k];Hi[k]=er[k]*Hi[k]+ei[k]*Hr[k];Hr[k]=b;fm+=b;}fz*=2;fm*=2;
   double fc[16]={0};int tc=0;for(int j=0;j<K;j++){double d=-gap,v=0;for(int n=0;n<N;n++){d+=Y[n]*PH[j*N+n];v+=V[n]*PH[j*N+n];}if(d>0){double f=ka*(d+td/w*v);if(f>0){f*=A[j];tc++;for(int n=0;n<N;n++)fc[n]-=f*PH[j*N+n];}}}
   double yo=h0;for(int n=0;n<N;n++)yo+=Y[n]*E[n];double cl=yo<0?-10*w*w*yo:0; /* closing contact as in the solver, on mode 1 */
   double Y2[16],V2[16],x2=x,xv2=xv,pn=old,u=0,sw=0;for(int it=0;it<(S>0?3:1);it++){double dp=mo-(S>0?.5*(old+pn):old);sw=0;double o=h0;
    for(int n=0;n<N;n++){double k=w*w*R[n]*R[n],r=w*R[n]/q,f=dp*F[n]/ms+fc[n]*MU[n]+(n?0:cl);V2[n]=((1-dt*r/2-dt*dt*k/4)*V[n]+dt*(f-k*Y[n]))/(1+dt*r/2+dt*dt*k/4);Y2[n]=Y[n]+dt*(V[n]+V2[n])/2;o+=Y2[n]*E[n];sw+=S*SN[n]*.5*(V[n]+V2[n]);}
    double k=w*w*ax*ax,r=w*ax/q;xv2=((1-dt*r/2-dt*dt*k/4)*xv+dt*(.35*dp/ms-k*x))/(1+dt*r/2+dt*dt*k/4);x2=x+dt*(xv+xv2)/2;sw+=S*.35*.5*(xv+xv2);
    double op=o-zo*x2;if(op<0)op=0;double ba=fz+z0*sw,de=mo-.5*(old+ba),B=.5*z0,kk=wd*op*sqrt(2/RHO),d=fabs(de),bk=B*kk;u=kk==0||d==0?0:copysign(kk*2*d/(bk+sqrt(bk*bk+4*d)),de);pn=ba+z0*u;}
   memcpy(Y,Y2,sizeof Y);memcpy(V,V2,sizeof V);x=x2;xv=xv2;double Q=u+sw;for(int k=0;k<M;k++){Xr[k]+=zr[k]*Q;Xi[k]+=zi[k]*Q;Hr[k]+=hr[k]*Q;Hi[k]+=hi[k]*Q;}p=fz+z0*Q;pp[s]=p;mc[s]=fm+hh*Q;if(!(fabs(p)<1e6)){bad=1;break;}if(s>=st){fl+=u;ct+=K?(double)tc/K:0;ws+=Y[0];}}
  if(bad){printf("%g %g 0 0 0 0 0 nan 0 0\n",P,hz);continue;}
  double f,cc,f2,c2,rm=an(pp+st,T-st,dt,&f,&cc),mm=an(mc+st,T-st,dt,&f2,&c2),att=NAN;if(f>0){int W=1/f/dt+.5;double s1=0,s2=0;for(int i=0;i<T;i++){s1+=pp[i];s2+=pp[i]*pp[i];if(i>=W){s1-=pp[i-W];s2-=pp[i-W]*pp[i-W];}if(i+1>=W){double e=s2/W-s1/W*s1/W;if(e>=.81*rm*rm){att=i*dt;break;}}}}
  int n=T-st;printf("%g %g %g %g %g %g %g %g %g %g\n",P,hz,rm,f,cc,mm,fl/n,att*1e3,ct/n,ws/n*1e3);}
 return 0;}
