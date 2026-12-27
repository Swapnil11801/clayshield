/* Steady groundwater flow in a box of sand and clay cells, and backward tracking from one well.
   Box: NX x NY columns, NL layers. k = 0 is the top layer. The top face is held at head 0.
   Two solutions are made and added together, because the equations are linear:
     A  natural downward flow (head at the base held at hb), no wells
     B  every well takes 1 m3/s; the base is closed (or held at 0 if open_base)              */
#include <math.h>
#include <stdlib.h>
#include <string.h>
typedef long L;
static void solve(int nx,int ny,int nl,const double*cx,const double*cy,const double*cz,const double*ct,const double*cb,
                  double hb,const double*src,double*h,double tol,int*iters){
  L P=(L)nx*ny,N=P*nl;double*d=malloc(N*8),*w=malloc(N*8),*r=malloc(N*8),*z=malloc(N*8),*p=malloc(N*8),*q=malloc(N*8);
  for(L n=0;n<N;n++){L m=n%P;int i=m%nx,j=m/nx,k=n/P;double t=0;
    if(i)t+=cx[n-1];if(i<nx-1)t+=cx[n];if(j)t+=cy[n-nx];if(j<ny-1)t+=cy[n];if(k)t+=cz[n-P];if(k<nl-1)t+=cz[n];
    if(!k)t+=ct[m];if(k==nl-1&&cb)t+=cb[m];d[n]=t;r[n]=src[n]+((k==nl-1&&cb)?cb[m]*hb:0);h[n]=0;}
  /* vertical lines are solved exactly in the preconditioner */
  for(L m=0;m<P;m++)w[m]=1/d[m];
  for(int k=1;k<nl;k++)for(L m=0;m<P;m++){L n=k*P+m;double c=cz[n-P];w[n]=1/(d[n]-c*c*w[n-P]);}
  double rz=0,r0=0,rr;for(L n=0;n<N;n++)r0+=r[n]*r[n];
  int it=0;if(r0==0){*iters=0;free(d);free(w);free(r);free(z);free(p);free(q);return;}
  for(;it<4000;it++){
    for(L m=0;m<P;m++)z[m]=r[m]*w[m];
    for(int k=1;k<nl;k++){double*a=z+k*P,*b=a-P;const double*c=cz+(k-1)*P,*rk=r+k*P,*wk=w+k*P;for(L m=0;m<P;m++)a[m]=(rk[m]+c[m]*b[m])*wk[m];}
    for(int k=nl-2;k>=0;k--){double*a=z+k*P,*b=a+P;const double*c=cz+k*P,*wk=w+k*P;for(L m=0;m<P;m++)a[m]+=c[m]*wk[m]*b[m];}
    double s=0;for(L n=0;n<N;n++)s+=r[n]*z[n];
    double be=it?s/rz:0;rz=s;for(L n=0;n<N;n++)p[n]=z[n]+be*p[n]*(it>0);
    for(L n=0;n<N;n++)q[n]=d[n]*p[n];
    for(int k=0;k<nl;k++)for(int j=0;j<ny;j++){L b=k*P+(L)j*nx;for(int i=0;i<nx-1;i++){double c=cx[b+i];q[b+i]-=c*p[b+i+1];}for(int i=1;i<nx;i++)q[b+i]-=cx[b+i-1]*p[b+i-1];}
    for(int k=0;k<nl;k++){L b=k*P;for(L m=0;m<P-nx;m++)q[b+m]-=cy[b+m]*p[b+m+nx];for(L m=nx;m<P;m++)q[b+m]-=cy[b+m-nx]*p[b+m-nx];}
    for(L n=0;n<N-P;n++)q[n]-=cz[n]*p[n+P];for(L n=P;n<N;n++)q[n]-=cz[n-P]*p[n-P];
    s=0;for(L n=0;n<N;n++)s+=p[n]*q[n];double al=rz/s;rr=0;
    for(L n=0;n<N;n++){h[n]+=al*p[n];r[n]-=al*q[n];}for(L n=0;n<N;n++)rr+=r[n]*r[n];
    if(rr<tol*tol*r0){it++;break;}}
  *iters=it;free(d);free(w);free(r);free(z);free(p);free(q);}
/* one step of a particle (Pollock): time to leave the cell along one axis */
static double leave(double v0,double v1,double x,double dx,double*v,int*side){
  double g=(v1-v0)/dx,u=v0+g*x;*v=u;
  if(u==0)return 1e300;*side=u>0;double ve=u>0?v1:v0;
  if(ve*u<=0)return 1e300;double s=u>0?dx-x:-x;
  if(fabs(g)*dx<1e-9*fabs(u))return s/u;return log(ve/u)/g;}
static double move(double v0,double v1,double x,double dx,double u,double t){double g=(v1-v0)/dx;
  double y=(fabs(g)*dx<1e-9*fabs(u)||fabs(g*t)<1e-12)?x+u*t:x+u*(exp(g*t)-1)/g;return y<0?0:y>dx?dx:y;}
/* clay: nl*ny*nx (1 clay). well: per column first screened layer or -1, nscr layers each.
   out: for each of nq rates, np travel times (s) sorted by launch; 1e300 = came from below or never left */
int run(int nx,int ny,int nl,double dx,double dz,const int*clay,double ks,double ani,double kc,double por,
        const int*wtop,const int*wn,int wi,int wj,double hb,int open_base,int nq,const double*Q,int np,double*out,double*info){
  L P=(L)nx*ny,N=P*nl;double A=dx*dx;
  double*cx=calloc(N,8),*cy=calloc(N,8),*cz=calloc(N,8),*ct=calloc(P,8),*cb=calloc(P,8),*sa=calloc(N,8),*sb=calloc(N,8),*ha=malloc(N*8),*hw=malloc(N*8);
  #define KH(n) (clay[n]?kc:ks)
  #define KV(n) (clay[n]?kc:ks*ani)
  for(L n=0;n<N;n++){L m=n%P;int i=m%nx,j=m/nx,k=n/P;
    if(i<nx-1)cx[n]=dz*2*KH(n)*KH(n+1)/(KH(n)+KH(n+1));
    if(j<ny-1)cy[n]=dz*2*KH(n)*KH(n+nx)/(KH(n)+KH(n+nx));
    if(k<nl-1)cz[n]=A/dz*2*KV(n)*KV(n+P)/(KV(n)+KV(n+P));
    if(!k)ct[m]=2*A*KV(n)/dz;if(k==nl-1)cb[m]=2*A*KV(n)/dz;}
  int nw=0;for(L m=0;m<P;m++)if(wn[m]>0){nw++;for(int s=0;s<wn[m];s++)sb[(wtop[m]+s)*P+m]=-1.0/wn[m];}
  int i1,i2;solve(nx,ny,nl,cx,cy,cz,ct,cb,hb,sa,ha,1e-9,&i1);
  solve(nx,ny,nl,cx,cy,cz,ct,open_base?cb:0,0,sb,hw,1e-9,&i2);
  L mc=(L)wj*nx+wi;double ta=0,tb=0;for(L m=0;m<P;m++){ta-=ct[m]*ha[m];tb-=ct[m]*hw[m];}
  info[0]=i1;info[1]=i2;info[2]=nw;info[3]=ta;info[4]=tb;info[5]=hw[wtop[mc]*P+mc];info[6]=ta/(P*A)/(-hb/(nl*dz));
  double ds=0;for(L m=0;m<P;m++)if(wn[m]>0)ds+=hw[wtop[m]*P+m];info[7]=ds/nw;
  double*h=malloc(N*8);unsigned long long sd=88172645463325252ULL;
  #define RN (sd^=sd<<13,sd^=sd>>7,sd^=sd<<17,(sd>>11)*1.1102230246251565e-16)
  for(int iq=0;iq<nq;iq++){double qq=Q[iq];for(L n=0;n<N;n++)h[n]=ha[n]+qq*hw[n];
    double ax=dx*dz*por,az=A*por;
    /* face velocities, positive towards +x, +y, +k(down) */
    #define VX(i,j,k) ((i)<=0||(i)>=nx?0.0:cx[(k)*P+(L)(j)*nx+(i)-1]*(h[(k)*P+(L)(j)*nx+(i)-1]-h[(k)*P+(L)(j)*nx+(i)])/ax)
    #define VY(i,j,k) ((j)<=0||(j)>=ny?0.0:cy[(k)*P+(L)((j)-1)*nx+(i)]*(h[(k)*P+(L)((j)-1)*nx+(i)]-h[(k)*P+(L)(j)*nx+(i)])/ax)
    #define VB(m) (open_base?cb[m]*(h[(nl-1)*P+(m)]-hb)/az:cb[m]*(ha[(nl-1)*P+(m)]-hb)/az)
    #define VZ(i,j,k) ((k)<=0?-ct[(L)(j)*nx+(i)]*h[(L)(j)*nx+(i)]/az:(k)>=nl?VB((L)(j)*nx+(i)):cz[((k)-1)*P+(L)(j)*nx+(i)]*(h[((k)-1)*P+(L)(j)*nx+(i)]-h[(k)*P+(L)(j)*nx+(i)])/az)
    /* inflow through the faces of the screened block */
    int kt=wtop[mc],ns=wn[mc],nf=0;double fl[64];int fk[64],ft[64];double tot=0;
    for(int s=0;s<ns;s++)for(int f=0;f<6;f++){int k=kt+s;double v;
      if(f==0)v=VX(wi,wj,k)*ax;else if(f==1)v=-VX(wi+1,wj,k)*ax;else if(f==2)v=VY(wi,wj,k)*ax;else if(f==3)v=-VY(wi,wj+1,k)*ax;
      else if(f==4){if(s)continue;v=VZ(wi,wj,k)*az;}else{if(s<ns-1)continue;v=-VZ(wi,wj,k+1)*az;}
      if(v>0){fl[nf]=v;fk[nf]=k;ft[nf]=f;tot+=v;nf++;}}
    info[8+iq]=tot/qq;
    for(int n=0;n<np;n++){double u=(n+.5)/np*tot;int f=0;while(f<nf-1&&u>fl[f]){u-=fl[f];f++;}
      int i=wi,j=wj,k=fk[f];double x=RN*dx,y=RN*dx,z=RN*dz,t=0;
      if(ft[f]==0){i--;x=dx;}else if(ft[f]==1){i++;x=0;}else if(ft[f]==2){j--;y=dx;}else if(ft[f]==3){j++;y=0;}else if(ft[f]==4){k--;z=dz;}else{k++;z=0;}
      int st=0;double res=1e300;
      if(k<0)res=0;else if(k>=nl)res=1e300;else
      for(;st<200000;st++){double vx,vy,vz;int sx=0,sy=0,sz=0;
        double x0=-VX(i,j,k),x1=-VX(i+1,j,k),y0=-VY(i,j,k),y1=-VY(i,j+1,k),z0=-VZ(i,j,k),z1=-VZ(i,j,k+1);
        double tx=leave(x0,x1,x,dx,&vx,&sx),ty=leave(y0,y1,y,dx,&vy,&sy),tz=leave(z0,z1,z,dz,&vz,&sz);
        double tm=tx<ty?tx:ty;if(tz<tm)tm=tz;if(tm>1e299)break;
        x=move(x0,x1,x,dx,vx,tm);y=move(y0,y1,y,dx,vy,tm);z=move(z0,z1,z,dz,vz,tm);t+=tm;
        if(tm==tx){if(sx){i++;x=0;}else{i--;x=dx;}}else if(tm==ty){if(sy){j++;y=0;}else{j--;y=dx;}}else{if(sz){k++;z=0;}else{k--;z=dz;}}
        if(k<0){res=t;break;}if(k>=nl||i<0||j<0||i>=nx||j>=ny)break;}
      out[(L)iq*np+n]=res;}}
  free(cx);free(cy);free(cz);free(ct);free(cb);free(sa);free(sb);free(ha);free(hw);free(h);return 0;}
