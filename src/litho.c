/* Bayesian fit of a truncated-Gaussian clay/sand model to the drill logs.
   latent Y(hole,z) = a + b*exp(-z/ZS) + G,  clay where Y>0
   cov(G) = Ch x Cz,  Cz=exp(-dz/l),  Ch = w + (1-w) exp(-h/lam)                     */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define NH 5
#define NZ 60
#define DZ 1.524
#define ZS 7.62
static unsigned long long s[2];
static double U(void){unsigned long long a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return ((s[1]+b)>>11)*1.1102230246251565e-16+1e-17;}
static double N(void){return sqrt(-2*log(U()))*cos(6.283185307179586*U());}
/* standard normal above c */
static double tail(double c){double x,u;if(c<0.5){do x=N();while(x<c);return x;}
  double al=(c+sqrt(c*c+4))/2;do{x=c-log(U())/al;u=U();}while(u>exp(-(x-al)*(x-al)/2));return x;}
static double inv(int n,double A[NH][NH],double Q[NH][NH]){double L[NH][NH]={{0}},ld=0;
  for(int i=0;i<n;i++)for(int j=0;j<=i;j++){double t=A[i][j];for(int k=0;k<j;k++)t-=L[i][k]*L[j][k];
    if(i==j){L[i][i]=sqrt(t);ld+=2*log(L[i][i]);}else L[i][j]=t/L[j][j];}
  for(int c=0;c<n;c++){double y[NH],x[NH];for(int i=0;i<n;i++){y[i]=(i==c);for(int k=0;k<i;k++)y[i]-=L[i][k]*y[k];y[i]/=L[i][i];}
    for(int i=n-1;i>=0;i--){x[i]=y[i];for(int k=i+1;k<n;k++)x[i]-=L[k][i]*x[k];x[i]/=L[i][i];}
    for(int i=0;i<n;i++)Q[i][c]=x[i];}
  return ld;}
static double qh(int nh,const double*D,double w,double lam,double Q[NH][NH]){double A[NH][NH];
  for(int i=0;i<nh;i++)for(int j=0;j<nh;j++)A[i][j]=(i==j)?1.0:w+(1-w)*exp(-D[i*nh+j]/lam);return inv(nh,A,Q);}
static double lpost(int nh,double Y[NH][NZ],double a,double b,double l,double Q[NH][NH],double ldh){
  double r=exp(-DZ/l),v=1-r*r,E[NH][NZ],ss=0;
  for(int h=0;h<nh;h++){double p=0;for(int z=0;z<NZ;z++){double g=Y[h][z]-a-b*exp(-(z+.5)*DZ/ZS);E[h][z]=z?(g-r*p)/sqrt(v):g;p=g;}}
  for(int i=0;i<nh;i++)for(int j=0;j<nh;j++){double t=0;for(int z=0;z<NZ;z++)t+=E[i][z]*E[j][z];ss+=Q[i][j]*t;}
  return -.5*ss-.5*NZ*ldh-.5*nh*(NZ-1)*log(v)-.5*a*a/4-.5*b*b/16;}
/* out: per kept draw a,b,l,w,lam then Y (nh*NZ) */
int fit(int nh,const int*c,const double*D,int burn,int keep,int thin,unsigned long long seed,double lmin,double lmax,double*out){
  s[0]=seed*0x9E3779B97F4A7C15ULL+1;s[1]=seed^0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)U();
  double Y[NH][NZ],Q[NH][NH],P[NH][NH],a=0,b=1,l=3,w=.3,lam=sqrt(lmin*lmax),ld=qh(nh,D,w,lam,Q);
  for(int h=0;h<nh;h++)for(int z=0;z<NZ;z++)Y[h][z]=c[h*NZ+z]?.5:-.5;
  int k=0;
  for(int it=0;it<burn+keep*thin;it++){
    double r=exp(-DZ/l),v=1-r*r,m[NZ];for(int z=0;z<NZ;z++)m[z]=a+b*exp(-(z+.5)*DZ/ZS);
    for(int h=0;h<nh;h++)for(int z=0;z<NZ;z++){
      double qz=(z==0||z==NZ-1)?1/v:(1+r*r)/v,qo=-r/v,t=0;
      for(int j=0;j<nh;j++){double g=qz*(j==h?0:Y[j][z]-m[z]);if(z)g+=qo*(Y[j][z-1]-m[z-1]);if(z<NZ-1)g+=qo*(Y[j][z+1]-m[z+1]);t+=Q[h][j]*g;}
      double pr=Q[h][h]*qz,mu=m[z]-t/pr,sd=1/sqrt(pr);
      Y[h][z]=c[h*NZ+z]?mu+sd*tail(-mu/sd):mu-sd*tail(mu/sd);}
    for(int rep=0;rep<4;rep++){
      double L0=lpost(nh,Y,a,b,l,Q,ld),a1=a+.15*N(),b1=b+.4*N();
      if(log(U())<lpost(nh,Y,a1,b1,l,Q,ld)-L0){a=a1;b=b1;}
      L0=lpost(nh,Y,a,b,l,Q,ld);double l1=l*exp(.2*N());
      if(l1>.5&&l1<60&&log(U())<lpost(nh,Y,a,b,l1,Q,ld)-L0)l=l1;
      if(nh>1){L0=lpost(nh,Y,a,b,l,Q,ld);double w1=w+.2*N(),g1=lam*exp(.8*N());
        if(w1<0)w1=-w1;if(w1>1)w1=2-w1;
        if(w1>0&&w1<.995&&g1>lmin&&g1<lmax){double ld1=qh(nh,D,w1,g1,P);
          if(log(U())<lpost(nh,Y,a,b,l,P,ld1)-L0){w=w1;lam=g1;ld=ld1;memcpy(Q,P,sizeof Q);}}}}
    if(it>=burn&&(it-burn)%thin==thin-1){double*o=out+(size_t)k*(5+nh*NZ);o[0]=a;o[1]=b;o[2]=l;o[3]=w;o[4]=lam;
      for(int h=0;h<nh;h++)memcpy(o+5+h*NZ,Y[h],sizeof Y[h]);k++;}
  }return k;}
