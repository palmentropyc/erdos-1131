// Second check for n = 4,...,7 by a different method (no kernels).  Checked claim: among ordered systems -1 = x_1 < ... < x_n = 1 there is at
// most one critical point of I with I <= U, and it lies in the small cube N0.  Every box outside N0 is discarded by one of
//   (G) a gap <= 1/sqrt(M), M = sum_j (2j+1)/2 (j(j+1)/2)^2 : then I >= 2;      (V) I > U on the box;      (D) grad I != 0 on the box.
// On N0 the preconditioned Hessian is strictly diagonally dominant, so grad I is injective there.
// Reason for (G): |p'(t)|^2 <= M int p^2 for deg p < n and |t| <= 1; l_k and l_{k+1} both have a slope 1/gap between x_k and x_{k+1}.
// Outward rounded double intervals; only + - * / enter the bounds.    usage: crit n U rho threads
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <thread>
#include <mutex>
#include <atomic>
#include <algorithm>
using namespace std;
struct I{double lo,hi;I(double a=0):lo(a),hi(a){}I(double a,double b):lo(a),hi(b){}};
static inline double dn(double x){return nextafter(x,-INFINITY);} static inline double up(double x){return nextafter(x,INFINITY);}
static inline I operator+(I a,I b){return I(dn(a.lo+b.lo),up(a.hi+b.hi));}
static inline I operator-(I a,I b){return I(dn(a.lo-b.hi),up(a.hi-b.lo));}
static inline I operator*(I a,I b){double p=a.lo*b.lo,q=a.lo*b.hi,r=a.hi*b.lo,s=a.hi*b.hi;return I(dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s))));}
static inline I inv(I b){if(b.lo<=0&&b.hi>=0)abort();return I(dn(1/b.hi),up(1/b.lo));}
static inline I sqr(I a){double p=a.lo*a.lo,q=a.hi*a.hi;if(a.lo<=0&&a.hi>=0)return I(0,up(max(p,q)));return I(max(0.0,dn(min(p,q))),up(max(p,q)));}
static inline I meet(I a,I b){return I(max(a.lo,b.lo),min(a.hi,b.hi));}
static inline double mag(I a){return max(fabs(a.lo),fabs(a.hi));}
static inline double mid(I a){return 0.5*(a.lo+a.hi);}
static int n,d; static I gq[8],wq[8]; static double U,gap; static const int NM=8;
static void legendre(int m,I x,I&p,I&dp){I a(1),b=x,da(0),db(1);for(int k=1;k<m;k++){I ik=inv(I(k+1));I c=(I(2*k+1)*x*b-I(k)*a)*ik;I dc=(I(2*k+1)*(b+x*db)-I(k)*da)*ik;a=b;b=c;da=db;db=dc;}p=b;dp=db;}
static bool gauss(){for(int i=0;i<n;i++){double x=cos(M_PI*(i+0.75)/(n+0.5));for(int k=0;k<50;k++){I p,q;legendre(n,I(x),p,q);x-=mid(p)/mid(q);}
  if(n%2&&i==n/2)x=0;double e=2e-14;I a,b,q;legendre(n,I(x-e),a,q);legendre(n,I(x+e),b,q);
  if(!((a.hi<0&&b.lo>0)||(a.lo>0&&b.hi<0)))return false;            // sign change: a root lies in [x-e,x+e]
  gq[i]=I(x-e,x+e);I p,dp;legendre(n,gq[i],p,dp);wq[i]=I(2)*inv((I(1)-sqr(gq[i]))*sqr(dp));}
  for(int i=0;i+1<n;i++)if(!(gq[i+1].hi<gq[i].lo))return false;return true;}
struct Out{double low;I g[NM];I H[NM][NM];I val;};
// interval enclosures of I, gradient, Hessian over the node box X (all n nodes, disjoint)
static void eval(const I*X,Out&o,bool hess){
  static thread_local I iD[NM][NM],lq[NM][NM],D1[NM][NM],B[NM][NM],S[NM][NM];
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j)iD[i][j]=inv(X[i]-X[j]);
  for(int k=0;k<n;k++)for(int q=0;q<n;q++){I p(1);for(int i=0;i<n;i++)if(i!=k){I f=(gq[q]-X[i])*iD[k][i];I f2=I(1)+(gq[q]-X[k])*iD[k][i];p=p*meet(f,f2);}lq[k][q]=p;}
  for(int j=0;j<n;j++)for(int k=j;k<n;k++){I s(0);for(int q=0;q<n;q++)s=s+wq[q]*(j==k?sqr(lq[j][q]):lq[j][q]*lq[k][q]);B[j][k]=B[k][j]=s;}
  I v(0);for(int k=0;k<n;k++)v=v+B[k][k];o.val=v;
  for(int i=0;i<n;i++)for(int k=0;k<n;k++){if(i==k){I s(0);for(int m=0;m<n;m++)if(m!=k)s=s+iD[k][m];D1[i][k]=s;}
    else{I p=iD[k][i];for(int m=0;m<n;m++)if(m!=k&&m!=i){I f=(X[i]-X[m])*iD[k][m];I f2=I(1)+(X[i]-X[k])*iD[k][m];p=p*meet(f,f2);}D1[i][k]=p;}}
  for(int i=0;i<n;i++){I s(0);for(int k=0;k<n;k++)s=s+D1[i][k]*B[i][k];o.g[i]=I(-2)*s;}
  if(!hess)return;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){I s(0);for(int k=0;k<n;k++)s=s+B[i][k]*D1[j][k];S[i][j]=s;}
  for(int i=0;i<n;i++)for(int j=i;j<n;j++){I t(0);for(int k=0;k<n;k++)t=t+(i==j?sqr(D1[i][k]):D1[i][k]*D1[j][k]);
    I h=D1[i][j]*S[i][j]+D1[j][i]*S[j][i]+B[i][j]*t;
    if(i==j){I s(0);for(int k=0;k<n;k++){I c;if(k==i){I a(0),b(0);for(int m=0;m<n;m++)if(m!=k){a=a+iD[k][m];b=b+sqr(iD[k][m]);}c=sqr(a)-b;}
        else{I a(0);for(int m=0;m<n;m++)if(m!=k&&m!=i)a=a+iD[i][m];c=I(2)*D1[i][k]*a;}s=s+c*B[i][k];}h=h-s;}
    o.H[i][j]=o.H[j][i]=I(2)*h;}}
static bool invert(double A[NM][NM],double R[NM][NM],int m){double M[NM][2*NM];for(int i=0;i<m;i++)for(int j=0;j<m;j++){M[i][j]=A[i][j];M[i][m+j]=i==j;}
  for(int c=0;c<m;c++){int p=c;for(int i=c;i<m;i++)if(fabs(M[i][c])>fabs(M[p][c]))p=i;if(fabs(M[p][c])<1e-12)return false;for(int j=0;j<2*m;j++)swap(M[p][j],M[c][j]);
    double q=1/M[c][c];for(int j=0;j<2*m;j++)M[c][j]*=q;for(int i=0;i<m;i++)if(i!=c){double f=M[i][c];for(int j=0;j<2*m;j++)M[i][j]-=f*M[c][j];}}
  for(int i=0;i<m;i++)for(int j=0;j<m;j++)R[i][j]=M[i][m+j];return true;}
struct Box{double lo[6],hi[6];int depth;};
static double N0lo[6],N0hi[6];
static atomic<long long> cG{0},cV{0},cD{0},cN{0},cE{0},cS{0},cBad{0};
static void nodes(const double*lo,const double*hi,I*X){X[0]=I(-1);X[n-1]=I(1);for(int k=0;k<d;k++)X[k+1]=I(lo[k],hi[k]);}
static void work(vector<Box> st){Out o,oc;I X[NM],C[NM];
  while(!st.empty()){Box b=st.back();st.pop_back();
    for(int k=1;k<d;k++)b.lo[k]=max(b.lo[k],b.lo[k-1]);for(int k=d-2;k>=0;k--)b.hi[k]=min(b.hi[k],b.hi[k+1]);
    bool empty=false;for(int k=0;k<d;k++)if(b.lo[k]>b.hi[k])empty=true;if(empty){cE++;continue;}
    bool in=true;for(int k=0;k<d;k++)if(b.lo[k]<N0lo[k]||b.hi[k]>N0hi[k])in=false;if(in){cN++;continue;}
    nodes(b.lo,b.hi,X);bool small=false;int ov=-1;double ow=0;
    for(int k=0;k+1<n;k++){if(up(X[k+1].hi-X[k].lo)<=gap)small=true;if(X[k+1].lo-X[k].hi<=0){for(int s=k;s<=k+1;s++)if(s>0&&s<n-1&&X[s].hi-X[s].lo>ow){ow=X[s].hi-X[s].lo;ov=s-1;}}}
    if(small){cG++;continue;}
    int sp=ov;
    if(ov<0){eval(X,o,true);if(o.val.lo>U){cV++;continue;}
      double c[6];for(int k=0;k<d;k++)c[k]=0.5*(b.lo[k]+b.hi[k]);nodes(c,c,C);eval(C,oc,false);
      I dx[6];for(int k=0;k<d;k++)dx[k]=I(b.lo[k],b.hi[k])-I(c[k]);
      I v=oc.val;for(int k=0;k<d;k++)v=v+o.g[k+1]*dx[k];if(v.lo>U){cV++;continue;}
      bool out=false;for(int i=0;i<d&&!out;i++){I s=oc.g[i+1];for(int j=0;j<d;j++)s=s+o.H[i+1][j+1]*dx[j];s=meet(s,o.g[i+1]);if(s.lo>0||s.hi<0)out=true;}
      if(!out){double A[NM][NM],R[NM][NM];for(int i=0;i<d;i++)for(int j=0;j<d;j++)A[i][j]=mid(o.H[i+1][j+1]);
        if(invert(A,R,d))for(int i=0;i<d&&!out;i++){I s(0);for(int k=0;k<d;k++)s=s+I(R[i][k])*oc.g[k+1];
          for(int j=0;j<d;j++){I e(0);for(int k=0;k<d;k++)e=e+I(R[i][k])*o.H[k+1][j+1];s=s+e*dx[j];}if(s.lo>0||s.hi<0)out=true;}}
      if(out){cD++;continue;}
      double best=-1;for(int j=0;j<d;j++){double w=0;for(int i=0;i<d;i++)w=max(w,mag(o.H[i+1][j+1]));double g=min(X[j+1].lo-X[j].hi,X[j+2].lo-X[j+1].hi);w=(b.hi[j]-b.lo[j])*(0*w+1/(g+0.02));if(w>best){best=w;sp=j;}}}
    if(b.depth>200){cBad++;continue;}
    cS++;double m=0.5*(b.lo[sp]+b.hi[sp]);Box l=b,r=b;l.hi[sp]=m;r.lo[sp]=m;l.depth++;r.depth++;st.push_back(l);st.push_back(r);}}
int main(int ac,char**av){n=atoi(av[1]);U=atof(av[2]);double rho=atof(av[3]);int T=atoi(av[4]);d=n-2;if(n<4||n>7)return 2;
  I M(0);for(int j=1;j<n;j++)M=M+I((2*j+1)*0.5)*sqr(I(j*(j+1)*0.5));gap=dn(dn(1/sqrt(M.hi)));
  while(!(up(gap*gap)*M.hi*(1+1e-15)<=1))gap=dn(gap)*(1-1e-15);
  if(!gauss()){puts("gauss nodes failed");return 1;}
  double c[6];for(int k=0;k<d;k++)c[k]=-cos(M_PI*(k+1)/(n-1));I X[NM];Out o;
  for(int it=0;it<60;it++){nodes(c,c,X);eval(X,o,true);double A[NM][NM],R[NM][NM];for(int i=0;i<d;i++)for(int j=0;j<d;j++)A[i][j]=mid(o.H[i+1][j+1]);if(!invert(A,R,d))return 1;
    for(int i=0;i<d;i++){double s=0;for(int j=0;j<d;j++)s+=R[i][j]*mid(o.g[j+1]);c[i]-=max(-0.05,min(0.05,s));}}
  double q=1<<20;for(int k=0;k<d;k++){double z=round((c[k]-c[d-1-k])/2*q)/q;N0lo[k]=z-rho;N0hi[k]=z+rho;}
  // N0: R*H(N0) strictly diagonally dominant => grad I injective on N0 (convex)
  nodes(N0lo,N0hi,X);eval(X,o,true);double A[NM][NM],R[NM][NM];for(int i=0;i<d;i++)for(int j=0;j<d;j++)A[i][j]=mid(o.H[i+1][j+1]);invert(A,R,d);bool dom=true;double worst=0;
  for(int i=0;i<d;i++){double off=0,dia=0;for(int j=0;j<d;j++){I e(0);for(int k=0;k<d;k++)e=e+I(R[i][k])*o.H[k+1][j+1];if(i==j)dia=e.lo;else off=up(off+mag(e));}if(!(dia>off))dom=false;worst=max(worst,off/dia);}
  printf("n=%d U=%.9f gap=%.6f rho=%g N0 centre:",n,U,gap,rho);for(int k=0;k<d;k++)printf(" %.8f",0.5*(N0lo[k]+N0hi[k]));printf("\n  injective on N0: %s (off/diag %.3f)\n",dom?"yes":"NO",worst);
  vector<Box> init;Box b;for(int k=0;k<d;k++){b.lo[k]=-1;b.hi[k]=1;}b.depth=0;init.push_back(b);
  // pre-split into many boxes, then distribute
  for(int s=0;s<11;s++){vector<Box> nx;for(auto&x:init){int k=s%d;double m=0.5*(x.lo[k]+x.hi[k]);Box l=x,r=x;l.hi[k]=m;r.lo[k]=m;nx.push_back(l);nx.push_back(r);}init.swap(nx);}
  vector<vector<Box>> part(T);for(size_t i=0;i<init.size();i++)part[(i*7919)%T].push_back(init[i]);
  vector<thread> th;for(int t=0;t<T;t++)th.emplace_back(work,part[t]);for(auto&t:th)t.join();
  printf("  gap %lld  value %lld  gradient %lld  in N0 %lld  empty %lld  split %lld  undecided %lld\n",(long long)cG,(long long)cV,(long long)cD,(long long)cN,(long long)cE,(long long)cS,(long long)cBad);
  bool ok=dom&&cBad==0&&cN>0;puts(ok?"  CONFIRMED: at most one critical point with I <= U, inside N0":"  NOT CONFIRMED");return ok?0:1;}
