// Certificate for n=3 and lambda_2>=2 lambda_1 (see the note).
// usage: cert REGION CHART THREADS [seconds: estimate the number of boxes instead]
#include <bits/stdc++.h>
#include <cfenv>
#include <thread>
#include <atomic>
#include <mutex>
using namespace std;
struct I{double n,h;I(double x=0):n(-x),h(x){}I(double a,double b):n(-a),h(b){}double lo()const{return -n;}};   // rounding mode is upward throughout
static inline I operator+(I a,I b){I r;r.n=a.n+b.n;r.h=a.h+b.h;return r;}
static inline I operator-(I a){I r;r.n=a.h;r.h=a.n;return r;}
static inline I operator-(I a,I b){return a+(-b);}
static inline I operator*(I a,I b){I r;if(!(fabs(a.n)+fabs(a.h)+fabs(b.n)+fabs(b.h)<INFINITY)){r.n=r.h=INFINITY;return r;} /* 0*inf */ double al=-a.n,bl=-b.n;r.h=max(max(al*bl,al*b.h),max(a.h*bl,a.h*b.h));r.n=max(max((a.n)*bl,(a.n)*b.h),max((-a.h)*bl,(-a.h)*b.h));return r;}
static I inv(I a){if(!(a.lo()>0))throw 1;I r;r.h=1/a.lo();r.n=(-1)/a.h;return r;}
static I lg(I a){I r;double l=log(a.lo()),h=log(a.h);r.h=h+fabs(h)*1e-15+1e-300;r.n=-l+fabs(l)*1e-15+1e-300;return r;}
// Third-order Taylor models.  f(e)=sum c[k] e^k + [-r,r] for e in [-1,1]^NV.  Rounding mode is upward throughout; rounding errors go into r.
#ifndef NV
#define NV 4
#endif
constexpr int N2=NV*(NV+1)/2,N3=NV*(NV+1)*(NV+2)/6,NC=1+NV+N2+N3,O2=1+NV,O3=1+NV+N2;
static int I2[NV][NV],I3[NV][N2],EX[NC][NV];
static void mtinit();
static void tabs(){memset(EX,0,sizeof EX);int k=O2;for(int i=0;i<NV;i++)EX[1+i][i]=1;for(int i=0;i<NV;i++)for(int j=i;j<NV;j++){I2[i][j]=I2[j][i]=k;EX[k][i]++;EX[k][j]++;k++;}
 k=O3;map<vector<int>,int>m;for(int i=0;i<NV;i++)for(int j=i;j<NV;j++)for(int l=j;l<NV;l++){EX[k][i]++;EX[k][j]++;EX[k][l]++;m[vector<int>(EX[k],EX[k]+NV)]=k;k++;}
 for(int i=0;i<NV;i++)for(int j=0;j<N2;j++){vector<int>v(EX[O2+j],EX[O2+j]+NV);v[i]++;I3[i][j]=m[v];}mtinit();}
struct D0_{};
struct D{double c[NC];double r;D(D0_){}D(double x=0){memset(c,0,sizeof c);c[0]=x;r=0;}
 double a1()const{double s=0;for(int i=1;i<O2;i++)s+=fabs(c[i]);return s;}double a2()const{double s=0;for(int i=O2;i<O3;i++)s+=fabs(c[i]);return s;}double a3()const{double s=0;for(int i=O3;i<NC;i++)s+=fabs(c[i]);return s;}
 double dev()const{double s=r;for(int i=1;i<NC;i++)s+=fabs(c[i]);return s;}
 I rng()const{double s=dev();return I(-(s-c[0]),c[0]+s);}};
static const double UFL=1e-318; // covers the absolute rounding errors of products that underflow
static inline bool nz_(const D&a,double k){if(k==0)return false;if(a.c[0]!=0||a.r>0)return true;for(int i=1;i<NC;i++)if(a.c[i]!=0)return true;return false;}
static D ofI(I a){D x;double m=.5*(a.lo()+a.h);if(!(fabs(m)<1e300)){x.c[0]=1;x.r=INFINITY;return x;}x.c[0]=m;x.r=max(a.h-m,m+a.n);return x;}
#ifdef __AVX512F__
#include <immintrin.h>
static inline D operator+(const D&a,const D&b){D r{D0_()};__m512d s=_mm512_setzero_pd();for(int i=0;i<NC;i+=8){__mmask8 m=NC-i>=8?0xff:(1<<(NC-i))-1;__m512d v=_mm512_add_pd(_mm512_maskz_loadu_pd(m,a.c+i),_mm512_maskz_loadu_pd(m,b.c+i));_mm512_mask_storeu_pd(r.c+i,m,v);s=_mm512_add_pd(s,_mm512_abs_pd(v));}r.r=a.r+b.r+3e-16*_mm512_reduce_add_pd(s);if(!(r.r<INFINITY))r.r=INFINITY;return r;}
#else
static inline D operator+(const D&a,const D&b){D r;double s=0;for(int i=0;i<NC;i++){r.c[i]=a.c[i]+b.c[i];s+=fabs(r.c[i]);}r.r=a.r+b.r+3e-16*s;if(!(r.r<INFINITY))r.r=INFINITY;return r;}
#endif
static inline D operator-(const D&a){D r{D0_()};for(int i=0;i<NC;i++)r.c[i]=-a.c[i];r.r=a.r;return r;}
static inline D operator-(const D&a,const D&b){return a+(-b);}
#ifdef __AVX512F__
#include <immintrin.h>
// vector form of the product: coefficient of degree 2: sum of the (one or two) placements; degree 3: sum of the (up to three) placements of a factor of degree 1
struct MT{alignas(64) long long p2a[2][16],p2b[2][16];alignas(64) long long p3a[3][40],p3b[3][40];__mmask8 m2[2][2],m3[3][5];MT(){}
 void init(){memset(p2a,0,sizeof p2a);memset(p2b,0,sizeof p2b);memset(p3a,0,sizeof p3a);memset(p3b,0,sizeof p3b);memset(m2,0,sizeof m2);memset(m3,0,sizeof m3);int n2[16]={},n3[40]={};
  for(int i=0;i<NV;i++)for(int j=0;j<NV;j++){int d=I2[i][j]-O2,t=n2[d]++;p2a[t][d]=i;p2b[t][d]=j;m2[t][d/8]|=1<<(d%8);}
  for(int i=0;i<NV;i++)for(int j=0;j<N2;j++){int d=I3[i][j]-O3,t=n3[d]++;p3a[t][d]=i;p3b[t][d]=j;m3[t][d/8]|=1<<(d%8);}}};
static MT MT_;
static inline double hs_(__m512d v){return _mm512_reduce_add_pd(_mm512_abs_pd(v));}
static D operator*(const D&a,const D&b){D r{D0_()};double a0=a.c[0],b0=b.c[0];const __mmask8 mv=(1<<NV)-1,h2=(1<<(N2-8))-1;const __m512d va0=_mm512_set1_pd(a0),vb0=_mm512_set1_pd(b0);
 __m512d x=_mm512_maskz_loadu_pd(mv,a.c+1),y=_mm512_maskz_loadu_pd(mv,b.c+1),al=_mm512_loadu_pd(a.c+O2),ah=_mm512_maskz_loadu_pd(h2,a.c+O2+8),bl=_mm512_loadu_pd(b.c+O2),bh=_mm512_maskz_loadu_pd(h2,b.c+O2+8);
 _mm512_mask_storeu_pd(r.c+1,mv,_mm512_fmadd_pd(va0,y,_mm512_mul_pd(vb0,x)));
 for(int q=0;q<2;q++){__m512d A2=q?ah:al,B2=q?bh:bl,s=_mm512_fmadd_pd(va0,B2,_mm512_mul_pd(vb0,A2));for(int t=0;t<2;t++)s=_mm512_mask3_fmadd_pd(_mm512_permutexvar_pd(_mm512_load_epi64(MT_.p2a[t]+8*q),x),_mm512_permutexvar_pd(_mm512_load_epi64(MT_.p2b[t]+8*q),y),s,MT_.m2[t][q]);_mm512_mask_storeu_pd(r.c+O2+8*q,q?h2:0xff,s);}
 __m512d sa=_mm512_setzero_pd(),sb=sa;for(int q=0;8*q<N3;q++){__mmask8 m=N3-8*q>=8?0xff:(1<<(N3-8*q))-1;__m512d A3=_mm512_maskz_loadu_pd(m,a.c+O3+8*q),B3=_mm512_maskz_loadu_pd(m,b.c+O3+8*q);sa=_mm512_add_pd(sa,_mm512_abs_pd(A3));sb=_mm512_add_pd(sb,_mm512_abs_pd(B3));__m512d s=_mm512_fmadd_pd(va0,B3,_mm512_mul_pd(vb0,A3));
  for(int t=0;t<3;t++){__m512i ia=_mm512_load_epi64(MT_.p3a[t]+8*q),ib=_mm512_load_epi64(MT_.p3b[t]+8*q);__mmask8 k=MT_.m3[t][q];s=_mm512_mask3_fmadd_pd(_mm512_permutexvar_pd(ia,x),_mm512_permutex2var_pd(bl,ib,bh),s,k);s=_mm512_mask3_fmadd_pd(_mm512_permutexvar_pd(ia,y),_mm512_permutex2var_pd(al,ib,ah),s,k);}
  _mm512_mask_storeu_pd(r.c+O3+8*q,m,s);}
 r.c[0]=a0*b0;double A1=hs_(x),B1=hs_(y),A2=hs_(_mm512_add_pd(_mm512_abs_pd(al),_mm512_abs_pd(ah))),B2=hs_(_mm512_add_pd(_mm512_abs_pd(bl),_mm512_abs_pd(bh))),A3=_mm512_reduce_add_pd(sa),B3=_mm512_reduce_add_pd(sb),At=fabs(a0)+A1+A2+A3,Bt=fabs(b0)+B1+B2+B3;
 double t=0;if(a.r>0&&Bt>0)t+=a.r*Bt;if(b.r>0&&At>0)t+=b.r*At;if(a.r>0&&b.r>0)t+=a.r*b.r;
 r.r=t+(A1*B3+A3*B1+A2*(B2+B3)+A3*(B2+B3)+1e-14*At*Bt)+(At>0&&Bt>0?UFL:0);if(!(At*Bt<1e290)||a.r!=a.r||b.r!=b.r)r.r=INFINITY;return r;} // the products did not overflow
#define MTINIT MT_.init();
#else
static inline D operator*(const D&a,const D&b){D r;double a0=a.c[0],b0=b.c[0];r.c[0]=a0*b0;for(int i=1;i<NC;i++)r.c[i]=a0*b.c[i]+b0*a.c[i];
 for(int i=0;i<NV;i++){double x=a.c[1+i],y=b.c[1+i];if(x!=0)for(int j=0;j<NV;j++)r.c[I2[i][j]]+=x*b.c[1+j];if(x!=0||y!=0)for(int j=0;j<N2;j++)r.c[I3[i][j]]+=x*b.c[O2+j]+y*a.c[O2+j];}
 double A1=a.a1(),A2=a.a2(),A3=a.a3(),B1=b.a1(),B2=b.a2(),B3=b.a3(),At=fabs(a0)+A1+A2+A3,Bt=fabs(b0)+B1+B2+B3;
 double t=0;if(a.r>0&&Bt>0)t+=a.r*Bt;if(b.r>0&&At>0)t+=b.r*At;if(a.r>0&&b.r>0)t+=a.r*b.r;
 r.r=t+(A1*B3+A3*B1+A2*(B2+B3)+A3*(B2+B3)+1e-14*At*Bt)+(At>0&&Bt>0?UFL:0);if(!(At*Bt<1e290)||a.r!=a.r||b.r!=b.r)r.r=INFINITY;return r;} // the products did not overflow
#define MTINIT
#endif
static void mtinit(){MTINIT}
#ifdef __AVX512F__
static inline D sc(const D&a,double k){D r{D0_()};__m512d s=_mm512_setzero_pd(),kk=_mm512_set1_pd(k);for(int i=0;i<NC;i+=8){__mmask8 m=NC-i>=8?0xff:(1<<(NC-i))-1;__m512d v=_mm512_mul_pd(kk,_mm512_maskz_loadu_pd(m,a.c+i));_mm512_mask_storeu_pd(r.c+i,m,v);s=_mm512_add_pd(s,_mm512_abs_pd(v));}r.r=(a.r>0?fabs(k)*a.r:0)+3e-16*_mm512_reduce_add_pd(s)+(nz_(a,k)?UFL:0);if(!(r.r<INFINITY))r.r=INFINITY;return r;}
#else
static inline D sc(const D&a,double k){D r;double s=0;for(int i=0;i<NC;i++){r.c[i]=k*a.c[i];s+=fabs(r.c[i]);}r.r=(a.r>0?fabs(k)*a.r:0)+3e-16*s+(nz_(a,k)?UFL:0);if(!(r.r<INFINITY))r.r=INFINITY;return r;}
#endif
static D better(const D&x,const D&y){return !(x.dev()<=1.5*y.dev())?y:x;}
static D ser(const D&t,double k0,double k1,double k2,double k3,double E){D u=t*t,z(k0);z.r=E;return sc(t,k1)+sc(u,k2)+sc(u*t,k3)+z;}
static D inv(const D&a){I g=a.rng();bool ng=g.h<0;if(!(g.lo()>0||ng)||!(a.r<INFINITY)){D x(1.);x.r=INFINITY;return x;}
 double a0=a.c[0],i0=1/a0;D t=a;t.c[0]=0;t=sc(t,i0);t.r=t.r*(1+1e-14)+1e-15*t.dev();double q=t.dev();I h=ng?-g:g;D f=ofI(inv(h));if(ng)f=-f;
 if(q<.9){D r=sc(ser(t,1,-1,1,-1,q*q*q*q/(1-q)*(1+1e-13)),i0);r.r+=4e-15*fabs(i0);return better(r,f);}return f;}
static D log(const D&a){I g=a.rng();if(!(g.lo()>0)||!(a.r<INFINITY)){D x(1.);x.r=INFINITY;return x;}double a0=a.c[0],i0=1/a0;D t=a;t.c[0]=0;t=sc(t,i0);t.r=t.r*(1+1e-14)+1e-15*t.dev();double q=t.dev();D f=ofI(lg(g));
 if(q<.9){I l=lg(I(a0));double m=.5*(l.lo()+l.h);D r=ser(t,m,1,-.5,1./3,q*q*q*q/(4*(1-q))*(1+1e-13)+(l.h-l.lo())+1e-15*q);return better(r,f);}return f;}
// phi(t)=log(1+t)/t=int_0^1 ds/(1+ts), t>=0.  k-th Taylor coefficient (-1)^k J_k, J_k(t)=int s^k/(1+ts)^(k+1) ds; J_4(t)<=min(1/5,(1+t)^-4)
static D phi(const D&t){if(!(t.r<INFINITY)){D x(.5);x.r=.5;return x;}double t0=max(0.,t.c[0]),J[4],er=0;
 if(t0<.25){for(int k=0;k<4;k++){double s=0,p=1;for(int m=0;m<60;m++){double term=p/(m+k+1);s+=m&1?-term:term;p*=t0*(m+k+1)/(m+1);}J[k]=s;}er=1e-13;}
 else{J[0]=log(1+t0)/t0;for(int k=1;k<4;k++)J[k]=(J[k-1]-pow(1+t0,-k)/k)/t0;er=1e-12;}
 D d=t;d.c[0]=t.c[0]-t0;d.r+=1e-15*(fabs(t.c[0])+t0);double q=d.dev()+fabs(d.c[0]);I g=t.rng();double lo=max(0.,g.lo());
 auto v=[](double z,bool up){if(z<=1e-9)return up?1.:1-z;I s(z);I r=lg(I(1.)+s)*inv(s);return up?min(1.,r.h):max(0.,r.lo());};D f=ofI(I(g.h<1e300?v(g.h,false):0.,v(lo,true)));f.r+=1e-15;
 if(!(q<1e6))return f;double w=1/(1+lo),j4=min(.2,w*w*w*w);D r=ser(d,J[0],-J[1],J[2],-J[3],j4*q*q*q*q*(1+1e-13)+er*(1+q+q*q+q*q*q));return better(r,f);}
// psi(z)=(1-exp(-z))/z=int_0^1 exp(-zs) ds, z>=0 at the centre and z>=-1 on the box.  k-th Taylor coefficient (-1)^k K_k/k!, K_k=int s^k exp(-zs) ds; the fourth derivative is <=e/5
static D psiT(const D&z){if(!(z.r<INFINITY)||z.rng().lo()<-1||!(z.c[0]>=0)){D x(1.);x.r=INFINITY;return x;}double z0=z.c[0],K[4];
 if(z0<2){for(int k=0;k<4;k++){double t=1,s=0;for(int n=0;n<40;n++){s+=t/(n+k+1);t*=-z0/(n+1);}K[k]=s;}}else{double e0=exp(-z0);K[0]=(1-e0)/z0;for(int k=1;k<4;k++)K[k]=(k*K[k-1]-e0)/z0;}
 D t=z;t.c[0]=0;double q=t.dev();D r=D(K[2]/2)-sc(t,K[3]/6);r=D(-K[1])+t*r;r=D(K[0])+t*r;r.r+=(1e-14*(1+q+q*q+q*q*q)+q*q*q*q*.0227)*(1+1e-14);return r;}
static D expT(const D&a){if(!(a.r<INFINITY)||!(a.rng().h<100)){D x(1.);x.r=INFINITY;return x;}double a0=a.c[0];D t=a;t.c[0]=0;double q=t.dev(),e0=exp(a0);D f=ofI(I(exp(a.rng().lo())*(1-1e-14),exp(a.rng().h)*(1+1e-14)));f.r+=1e-300;
 if(q<3){D r=sc(ser(t,1,1,.5,1./6,q*q*q*q/24*exp(q)*(1+1e-13)+1e-15*q*q*q),e0);r.r+=1e-15*e0*exp(q)+1e-300;return better(r,f);}return f;}
#include "pairs.inc"
static bool SEP=false; // keep the A,B,C parts apart
struct Tab{int np;struct Q{int n3,n4;double c[144],e[144],ac[144];};vector<PT>t;vector<Q>q;int E3[10][10][3][3],E4[10][10][3][3];bool has[10][10];
 void init(int chart){memset(has,0,sizeof has);for(int i=0;i<10;i++)for(int j=0;j<10;j++)for(int k=0;k<9;k++)E3[i][j][k/3][k%3]=E4[i][j][k/3][k%3]=99;t.clear();q.clear();for(const PT&p:TB)if(p.ch==chart){for(int i=0;i<=p.n3;i++)for(int j=0;j<=p.n4;j++)if(CO[p.o+i*(p.n4+1)+j]!=0){int l=SEP?p.L:0;int&u=E3[p.a][p.b][p.c][l],&w=E4[p.a][p.b][p.c][l];u=min(u,i);w=min(w,j);}has[p.a][p.b]=true;t.push_back(p);}
  for(const PT&p:t){Q k;int l=SEP?p.L:0,e3=E3[p.a][p.b][p.c][l],e4=E4[p.a][p.b][p.c][l];k.n3=p.n3-e3;k.n4=p.n4-e4;for(int i=0;i<=k.n3;i++)for(int j=0;j<=k.n4;j++)k.c[i*(k.n4+1)+j]=CO[p.o+(i+e3)*(p.n4+1)+j+e4];
   // rounding-error bounds for the re-expansion below: centres lie in [0,1]; every coefficient is formed by at most n3+n4 nested multiply-adds,
   // so its error is below 2(n3+n4+1) 2^-52 times the same expression with |c| and centre (1,1); 1e-14 is a generous replacement
   int m=k.n4+1;for(int i=0;i<(k.n3+1)*m;i++)k.e[i]=k.ac[i]=fabs(k.c[i]);for(int i=0;i<=k.n3;i++)for(int s=0;s<k.n4;s++)for(int j=k.n4-1;j>=s;j--)k.e[i*m+j]+=k.e[i*m+j+1];for(int j=0;j<=k.n4;j++)for(int s=0;s<k.n3;s++)for(int i=k.n3-1;i>=s;i--)k.e[i*m+j]+=k.e[(i+1)*m+j];for(int i=0;i<(k.n3+1)*m;i++)k.e[i]*=1e-14;
   q.push_back(k);}}};
typedef D PV;
// all pair polynomials at x3=cx+dx, x4=cy+dy
static void polys(const Tab&T,const D&X3,const D&X4,vector<PV>&out){out.resize(T.t.size());double cx=min(1.,max(0.,X3.c[0])),cy=min(1.,max(0.,X4.c[0]));D dx=X3+D(-cx),dy=X4+D(-cy);double rx=dx.dev()+fabs(dx.c[0]),ry=dy.dev()+fabs(dy.c[0]);
 D P[4][4];P[0][0]=D(1.);for(int i=0;i<4;i++)for(int j=0;i+j<4;j++)if(i+j)P[i][j]=i?(i+j==1?dx:P[i-1][j]*dx):(j==1?dy:P[0][j-1]*dy);
 double px[12],py[12];px[0]=py[0]=1;for(int i=1;i<12;i++){px[i]=px[i-1]*rx;py[i]=py[i-1]*ry;}
 for(size_t z=0;z<T.t.size();z++){const Tab::Q&k=T.q[z];int n3=k.n3,n4=k.n4,m=n4+1;double a[144];memcpy(a,k.c,sizeof(double)*(n3+1)*m);const double*ke=k.e;double e2[144];
  if(cx<.01||cy<.01){memcpy(e2,k.ac,sizeof(double)*(n3+1)*m);for(int i=0;i<=n3;i++)for(int s=0;s<n4;s++)for(int j=n4-1;j>=s;j--)e2[i*m+j]+=e2[i*m+j+1]*cy;for(int s=0;s<n3;s++)for(int i=n3-1;i>=s;i--)for(int j=0;j<=n4;j++)e2[i*m+j]+=e2[(i+1)*m+j]*cx;for(int i=0;i<(n3+1)*m;i++)e2[i]=e2[i]*1e-14+1e-300;ke=e2;}
  for(int i=0;i<=n3;i++)for(int s=0;s<n4;s++)for(int j=n4-1;j>=s;j--)a[i*m+j]+=a[i*m+j+1]*cy;
  for(int s=0;s<n3;s++)for(int i=n3-1;i>=s;i--)for(int j=0;j<=n4;j++)a[i*m+j]+=a[(i+1)*m+j]*cx;
  D r(0.);double rm=0;for(int i=0;i<=n3;i++)for(int j=0;j<=n4;j++){double w=px[i]*py[j];rm+=ke[i*m+j]*w;double v=a[i*m+j];if(i+j>3){rm+=fabs(v)*w;continue;}if(v==0)continue;const D&p=P[i][j];for(int q=0;q<NC;q++)r.c[q]+=v*p.c[q];rm+=fabs(v)*(p.r+1e-14*w);}
  r.r=rm>0?rm+UFL:0;out[z]=r;}}
static const int NI[4][4]={{0,1,2,3},{1,4,5,6},{2,5,7,8},{3,6,8,9}};
struct Path{vector<int>ord;string p;vector<vector<array<int,3>>>pat;vector<pair<int,int>>st;};
// patterns: list of (row,sign); rows 0..8 are the states of the path; first state negative, last state ('01','11') negative
Path mkpath(vector<int>ord,string p){Path P;P.ord=ord;P.p=p;int i=0,j=9;P.st.push_back({0,9});for(char c:p){if(c=='B')i++;else j--;P.st.push_back({i,j});}int nb=count(p.begin(),p.end(),'B');
 // raw differences: Q01<Q00, Q11>Q01; with a second bottom drop the last state (02,11) carries the sign of Q02-Q11
 for(int m=0;m<512;m++){if(m&1||(nb==1&&m>>8&1)||(nb==0&&!(m>>8&1)))continue;int z=0,bs=0;for(int k=0;k<8;k++){int d=(m>>k&1)!=(m>>(k+1)&1);if(p[k]=='B'){bs++;d=(bs==1?1:(m>>8&1))-d;}z+=d;}if(z<7)continue;vector<array<int,3>>v;for(int k=1;k<8+(nb>1);k++)v.push_back({k,m>>k&1?1:-1,0});P.pat.push_back(v);}return P;}
static const int THC[5][3]={{0,0,0},{0,0,1},{0,1,2},{0,1,1},{0,0,2}};
// large u: everything is divided by u.  g=1/u.  Regions: a (x=u+z,0<=z<=1), B (x=u+z,1<=z<=4), c (x=2u-1+z): coordinates (g,z);
// h (x=u(1+h), 1/z=k<=1/4): coordinates (h,k), g=hk.  A quantity is y0^e0 y1^e1 v.
struct G{int e0,e1;D v;};
static G operator*(const G&a,const G&b){return {a.e0+b.e0,a.e1+b.e1,a.v*b.v};}
static thread_local int MM[5][5]; // y0,y1,x3,x4 as monomials in the chart coordinates
static thread_local int EL[3][3];
struct Rate{char r;D y0,y1,g,x,xu;};
static const int XC[10]={0,0,0,1,0,0,1,0,1,2},UC[10]={0,0,1,0,0,1,0,2,1,0},OC[10]={0,1,0,0,2,1,1,0,0,0};
// finite u (FIN): x = k0+k1 u+m, forms o+u*U+x*X without division
static bool FIN=false;
static G form(const Rate&q,int o,int u,int x){ // o*g+u+x*(x/u)
 if(FIN){int k0=q.r=='b'?1:q.r=='c'?-1:0,k1=(q.r=='c'||q.r=='2')?2:1,cu=u+x*k1,c0=o+x*k0;if(cu==0&&c0==0&&x&&(q.r=='a'||q.r=='c'))return {0,1,D(double(x))};D r(double(c0)+0.);if(cu)r=r+D(double(cu))*q.y0;if(x)r=r+D(double(x))*q.g;return {0,0,r};}
 if(q.r=='h'){int c=u+x;if(c==0&&x==0)return {1,1,D(double(o))};if(c==0)return {1,0,D(double(x))+D(double(o))*q.y1};D r=D(double(c));if(x)r=r+D(double(x))*q.y0;if(o)r=r+D(double(o))*q.g;return {0,0,r};}
 int c=q.r=='c'?u+2*x:u+x,k=q.r=='c'?o-x:o;if(c==0){if(k==0)return {1,1,D(double(x))};D r=D(double(k));if(x)r=r+D(double(x))*q.y1;return {1,0,r};}D r=D(double(c));if(k)r=r+D(double(k))*q.g;if(x)r=r+D(double(x))*q.y0*q.y1;return {0,0,r};}
static G Sd(const Rate&q,int a,int b){return form(q,OC[a]-(b<0?0:OC[b]),UC[a]-(b<0?0:UC[b]),XC[a]-(b<0?0:XC[b]));}
static Rate mapux(char r,const D&a,const D&b){Rate q;q.r=r;q.y0=a;q.y1=b;D o(1.);
 if(FIN){switch(r){case 'a':q.g=b;q.xu=b;break;case 'b':q.g=b*(a-D(2.));q.xu=q.g+o;break;case 'c':q.g=b;q.xu=(a-o)+b;break;default:q.g=a*(b-D(2.));q.xu=q.g+a;}q.x=q.xu+a;return q;} // g holds m
 if(r=='h'){q.g=a*b;q.x=o+a;q.xu=a;}else{q.g=a;if(r=='c'){q.xu=o-a+a*b;q.x=q.xu+o;}else{q.xu=a*b;q.x=o+q.xu;}}return q;}
// the inner products are divided by A; rho=1/A is the fifth variable
static void logs(const Rate&q,const D&rho,D&A,D&B,D&C){D o(1.);memset(EL,0,sizeof EL);
 // B=EB*log(1+EB' t): t has the factor f = x-u (y1 in region a, y0 in region h, y0*y1 in regions a,B for large u), which is taken out
 if(FIN){const D&u=q.y0,&x=q.x;D um=u-o;A=log(o+um*um*inv(u*D(4.)));D tc=inv(u*x*D(4.)),tb=um*inv((o+u)*(u+x));if(q.r=='a'){C=tc*phi(q.xu*q.xu*tc);B=tb*phi(q.xu*tb);EL[1][1]=1;EL[2][1]=2;}else{C=log(o+q.xu*q.xu*tc);B=log(o+q.xu*tb);}return;}
 A=o;D tc=inv(q.x*D(4.)),tb=(o-q.g)*inv((o+q.g)*(o+q.x));if(q.r=='c'){EL[1][2]=EL[2][2]=1;C=log(o+q.xu*q.xu*tc);B=log(o+q.xu*tb);return;}
 EL[1][2]=EL[2][2]=1;C=tc*phi(q.xu*q.xu*tc);B=tb*phi(q.xu*tb);EL[1][0]=1;EL[2][0]=2;if(q.r!='h'){EL[1][1]=1;EL[2][1]=2;}}
static double rhoof(double g,bool up){if(g<=0)return 0;I t(g);I a=lg((I(1.)+t)*(I(1.)+t)*inv(I(4.)*t));I r=inv(a);return up?r.h:r.lo();}
// rows of the listed states (order ord): centre values when ctr, else value and gradient over the box
// The weights of a row may be divided by the weight factors of one of its terms (the reference, chosen by size at the centre), factor by factor.
static thread_local int REF[72];static thread_local bool RMK[72][10];static bool USEREF=true;
static D ypow(const Rate&q,const G&g){D r=g.v;for(int i=0;i<g.e0;i++)r=r*q.y0;for(int i=0;i<g.e1;i++)r=r*q.y1;return r;}
// (t-a)/(t-f) for a removed exponent t above (up) or (a-t)/(f-t) below
static G wrat(const Rate&q,int a,int f,int t,bool up){if(a==f)return {0,0,D(1.)};G ga=up?Sd(q,t,a):Sd(q,a,t),gf=up?Sd(q,t,f):Sd(q,f,t);
 if(ga.e0||ga.e1||gf.e0||gf.e1){return {ga.e0-gf.e0,ga.e1-gf.e1,ga.v*inv(gf.v)};}
 G d=up?Sd(q,f,a):Sd(q,a,f);return {0,0,D(1.)+ypow(q,d)*inv(gf.v)};}
static void pickref(const vector<int>&ord,const vector<pair<int,int>>&st,const Rate&qb,const double*om){double S[10][10];bool pos[10][10];
 for(int a=0;a<10;a++)for(int b=0;b<10;b++)if(a!=b){G g=Sd(qb,a,b);pos[a][b]=g.v.rng().lo()>1e-3;S[a][b]=fabs(ypow(qb,g).c[0]);}
 for(size_t s=0;s<st.size();s++){auto[i,j]=st[s];double bw=-1;for(int k=i;k<=j;k++){double w=om[ord[k]];for(int t=0;t<10;t++)if(t<i||t>j)w*=S[ord[k]][ord[t]]/S[ord[t]][0==ord[t]?1:0];if(w>bw){bw=w;REF[s]=ord[k];}}
  for(int t=0;t<10;t++)if(t<i||t>j){int z=ord[t];RMK[s][z]=t>j?pos[z][REF[s]]:pos[REF[s]][z];}}}
struct F4{int e[5];};struct OF{int o[3][5];int t;};static vector<OF>OFS;static const int RV[6][3]={{1,0,0},{0,1,1},{0,0,1},{1,1,0},{0,1,0},{1,0,1}};
static void mkofs(){for(int t:{0,1,2,3,4}){OF f;memset(&f,0,sizeof f);for(int c=0;c<3;c++)for(int m=0;m<4;m++)f.t=t;OFS.push_back(f);}for(int m=4;m>=0;m--)for(auto&r:RV){OF f;memset(&f,0,sizeof f);for(int c=0;c<3;c++)f.o[c][m]=r[c];OFS.push_back(f);}}
static F4 conv(int a,int b,int r,int g,int h,const int*o){F4 f;for(int m=0;m<5;m++)f.e[m]=a*MM[0][m]+b*MM[1][m]+g*MM[2][m]+h*MM[3][m]+r*MM[4][m]+o[m];return f;}
struct TM{F4 f;D v;}; // one power of the chart coordinates with its coefficient
typedef vector<TM> Row[3];
static void addt(vector<TM>&w,const F4&f,const D&v){for(auto&t:w)if(!memcmp(&t.f,&f,sizeof f)){t.v=t.v+v;return;}w.push_back({f,v});}
// rows of the listed states: -(sum over pairs of weight products times value differences), D(k,b) included
static void rows(const Tab&T,const vector<PV>&pv,const vector<int>&ord,const vector<pair<int,int>>&st,const Rate&qq,const D&A,const D&B,const D&C,vector<array<vector<TM>,3>>&out,const D*gx=0,double tc=0){D one(1.);const D*LL[3]={&A,&B,&C};
 bool sp=SEP;int nL=sp?3:1;static const int o0[5]={0,0,0,0,0};
 static thread_local D V[10][10][3][3];static thread_local bool hv[10][10][3][3];memset(hv,0,sizeof hv);
 for(size_t z=0;z<T.t.size();){const PT&t=T.t[z];D s=pv[z];size_t y=z+1;while(y<T.t.size()&&T.t[y].a==t.a&&T.t[y].b==t.b&&T.t[y].c==t.c&&T.t[y].L==t.L)s=s+pv[y++];int l=sp?t.L:0;s=s*(*LL[t.L]);if(hv[t.a][t.b][t.c][l])V[t.a][t.b][t.c][l]=V[t.a][t.b][t.c][l]+s;else{V[t.a][t.b][t.c][l]=s;hv[t.a][t.b][t.c][l]=true;}z=y;}
 static thread_local G SS[10][10];for(int a=0;a<10;a++)for(int b=0;b<10;b++)if(a!=b)SS[a][b]=Sd(qq,a,b);
 static thread_local G RT[10][10][10];static thread_local bool hr[10][10][10];memset(hr,0,sizeof hr);
 for(size_t s=0;s<st.size();s++){auto[i,j]=st[s];for(int c=0;c<3;c++)out[s][c].clear();
  G w[10];for(int k=i;k<=j;k++){int a=ord[k];w[k]={0,0,one};for(int t=0;t<10;t++)if(t<i||t>j){int z=ord[t];if(RMK[s][z]){if(a!=REF[s]){int f=REF[s];if(!hr[a][f][z]){hr[a][f][z]=true;RT[a][f][z]=wrat(qq,a,f,z,t>j);}w[k]=w[k]*RT[a][f][z];}}else w[k]=w[k]*(t>j?SS[z][a]:SS[a][z]);}}
  if(gx)for(int k=i;k<=j;k++)if(ord[k]!=REF[s])w[k].v=w[k].v*expT(sc(ypow(qq,SS[ord[k]][REF[s]])*(*gx),-tc));
  for(int k=i;k<=j;k++)for(int t=k+1;t<=j;t++){int a=ord[k],b=ord[t];G q=j==i+1?G{0,0,D(1.)}:w[k]*w[t]*SS[b][a];bool sw=a>b;if(sw)swap(a,b);if(!T.has[a][b])continue;
   for(int c=0;c<3;c++)for(int l=0;l<nL;l++)if(hv[a][b][c][l]){F4 f=conv(q.e0+(sp?EL[l][0]:0),q.e1+(sp?EL[l][1]:0),(sp?EL[l][2]:0),T.E3[a][b][c][l],T.E4[a][b][c][l],o0);D y=q.v*V[a][b][c][l];addt(out[s][c],f,sw?y:-y);}}}}
// H = c^e * v: a quantity with a power of the chart coordinates c0..c4 taken out; z marks an exact zero
struct H{int e[5];D v;bool z;};
static thread_local vector<D>PWT[5];static thread_local const D*CC;
static const D& pwr(int m,int e){while((int)PWT[m].size()<=e)PWT[m].push_back(PWT[m].back()*CC[m]);return PWT[m][e];}
static inline D mulv(const D&a,const D&b){return a*b;}
static inline D addv(const D&a,const D&b){return a+b;}
static H HZ(){H r;memset(r.e,0,sizeof r.e);r.v=D(0.);r.z=true;return r;}
static H mk(int a,int b,int r,int g,int h,const D&v){H q;for(int m=0;m<5;m++)q.e[m]=a*MM[0][m]+b*MM[1][m]+g*MM[2][m]+h*MM[3][m]+r*MM[4][m];q.v=v;q.z=false;return q;}
static H operator*(const H&a,const H&b){if(a.z||b.z)return HZ();H r;for(int m=0;m<5;m++)r.e[m]=a.e[m]+b.e[m];r.v=mulv(a.v,b.v);r.z=false;return r;}
static H operator+(const H&a,const H&b){if(a.z)return b;if(b.z)return a;H r;D x=a.v,y=b.v;for(int m=0;m<5;m++){int k=min(a.e[m],b.e[m]);r.e[m]=k;if(a.e[m]>k)x=mulv(x,pwr(m,a.e[m]-k));if(b.e[m]>k)y=mulv(y,pwr(m,b.e[m]-k));}r.v=addv(x,y);r.z=false;return r;}
static H neg(const H&a){H r=a;r.v=-a.v;return r;}
static H num(double k){if(k==0)return HZ();return mk(0,0,0,0,0,D(k));}
static H ofG(const G&g){return mk(g.e0,g.e1,0,0,0,g.v);}
// Row of a state [i,j]: sign of r'(0) for the kept terms with weights omega_a*pi(sigma_a), pi(s)=prod over removed t of |t-s|.
// With mu(s)=pi(s)*M(s), M(s)=sum_b W_b (s-s_b), the row is -sum_a omega_a mu(s_a) Q_a, and mu vanishes at the removed exponents.
// At the three vertices Y is an average of the c_i, which gives linear relations between the V_i, so only differences of mu occur.
static const int OI[10][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{1,2},{1,3},{2,2},{2,3},{3,3}};
static thread_local H NN_,PM_;
static void rowsN(int chart,const vector<int>&ord,const vector<pair<int,int>>&st,const Rate&qq,const D*c4,const D&x3,const D&x4,const D&A,const D&B,const D&C,vector<array<vector<TM>,3>>&out,const D*gx=0,double tc=0,int sg_=0){
 CC=c4;for(auto&v:PWT)v.assign(1,D(1.));D o(1.);
 // P,p2,R in the chart; Q=1-P
 H P,Qh,s_,r_;auto X3=mk(0,0,0,1,0,o),X4=mk(0,0,0,0,1,o),X34=mk(0,0,0,1,1,o);H c3=mk(0,0,0,0,0,o-x3),c4_=mk(0,0,0,0,0,o-x4),c34=mk(0,0,0,0,0,o-x3*x4);
 switch(chart){case 0:r_=X3;s_=c3;P=X34;Qh=c34;break;case 1:P=X3;Qh=c3;r_=X34;s_=c34;break;case 2:s_=X3;r_=c3;P=X34;Qh=c34;break;case 3:P=X3;Qh=c3;s_=X34;r_=c34;break;case 4:Qh=X3;P=c3;r_=X4;s_=c4_;break;default:Qh=X3;P=c3;s_=X4;r_=c4_;}
 H p2=Qh*s_,R=Qh*r_,cR=P+p2;
 H LA=mk(0,0,0,0,0,A),LB=mk(EL[1][0],EL[1][1],EL[1][2],0,0,B),LC=mk(EL[2][0],EL[2][1],EL[2][2],0,0,C);
 H p6=num(6),m5=num(-5),V[3][4][2];V[0][1][0]=Qh;V[0][1][1]=R;V[0][2][0]=neg(P);V[0][2][1]=R;V[0][3][0]=neg(P);V[0][3][1]=neg(cR);
 V[1][1][0]=Qh;V[1][1][1]=R;V[1][2][0]=neg(p6*P);V[1][2][1]=R;V[1][3][0]=neg(p6*P);V[1][3][1]=neg(p6*P+p2);
 V[2][1][0]=p6*p2+R;V[2][1][1]=R;V[2][2][0]=neg(p6*P);V[2][2][1]=R;V[2][3][0]=neg(p6*P);V[2][3][1]=neg(p6*cR);
 H IP[3][4][4];for(int c=0;c<3;c++)for(int i=1;i<4;i++)for(int j=i;j<4;j++){auto&a=V[c][i];auto&b=V[c][j];IP[c][i][j]=(LA*a[0]*b[0]+LB*(a[0]*b[1]+a[1]*b[0]))+LC*a[1]*b[1];}
 // omega_a (a=1/5, multiplied by 25), and the coefficient of <V_i,V_j> (i,j>=1) in each column
 H pj[4]={num(1),P,p2,R};H om[10];for(int a=0;a<10;a++){int i=OI[a][0],j=OI[a][1];double k=(i==j?1:2)*(i?5:1)*(j?5:1);om[a]=num(k)*pj[i]*pj[j];}
 static thread_local H sd[10][10];for(int a=0;a<10;a++)for(int b=0;b<10;b++)if(a!=b)sd[a][b]=ofG(Sd(qq,a,b));else sd[a][b]=HZ();
 // sg_=+-1: other coordinates of the cone (s0>=0,s1>=0,s2>=0): s0=NN*z0, s1=z1, s2=PM_*z0-sg_*z2.  On s2=(PM_/NN)*s0 the rows with the exponents
 // {0,1,2,u,1+u} vanish in the limit g=0; this part is cancelled exactly in the column of z0.
 H PE,PF1,PF2,PF3,ka,kb,kc,kd,k0_,k2_,mst;if(sg_){PF1=num(5)*P;PF2=num(5)*p2;PF3=num(5)*R;PE=num(1)+PF1;ka=IP[0][1][1];kb=IP[0][1][2];kc=IP[2][2][2];kd=IP[2][1][2];H ie=PE;ie.v=inv(PE.v);for(int m=0;m<5;m++)ie.e[m]=-PE.e[m];
  NN_=PF2*kc*(PE+PF2);PM_=PF1*(kb*PE+neg(PF1*ka));k0_=PF1*PF1*ka*ie*ie;k2_=PF2*PF2*kc*ie*ie;
  mst=num(2)*PF1*PF1*PF2*((num(6)*PF2*kb*kc+num(6)*kb*kd*PE)+neg(ka*((kc*(PE+PF3)*(PE+PF2)*ie+num(6)*PF1*kd)+PF2*kc*(num(6)+neg(PF3*ie)))));}
 H one_=ofG(form(qq,1,0,0)),u_=ofG(form(qq,0,1,0));
 // splitting time: the weights get E(s)=exp(-tc*gx*(s-s0)), and E(s+h)-E(s)=-h*KP*E(s), KP=tc*gx*psi(tc*gx*h); all differences of mu below are for the step 1
 H KP=HZ();if(gx)KP=mk(0,0,0,0,0,sc((*gx)*psiT(sc(ypow(qq,form(qq,1,0,0))*(*gx),tc)),tc)); // the steps 1 and u
 for(size_t s=0;s<st.size();s++){auto[i,j]=st[s];H en[3];
  if(j==i+1){ // {11,02}: sign of Q11-Q02
   if(ord[i]!=4||ord[j]!=2)throw 2;
   en[0]=IP[0][1][1];en[1]=IP[1][1][1]+num(5)*P*IP[1][1][2];en[2]=(IP[2][1][1]+num(5)*P*IP[2][1][2])+num(5)*p2*IP[2][2][2];if(sg_)en[0]=NN_*en[0]+PM_*en[2];
  }else{
   vector<int>rm;vector<int>sg;for(int t=0;t<10;t++)if(t<i||t>j){rm.push_back(ord[t]);sg.push_back(t>j?1:-1);}
   int n=rm.size();auto ph=[&](int q,int a){return sg[q]>0?sd[rm[q]][a]:sd[a][rm[q]];}; // factor q of pi at the exponent a
   // W_b, S0, M at the exponents that occur
   H ET[10];if(gx)for(int a=0;a<10;a++)ET[a]=a==ord[i]?num(1):mk(0,0,0,0,0,expT(sc(ypow(qq,Sd(qq,a,ord[i]))*(*gx),-tc)));
   H W[10],S0=HZ();for(int k=i;k<=j;k++){int a=ord[k];H w=om[a];for(int q=0;q<n;q++)w=w*ph(q,a);if(gx)w=w*ET[a];W[a]=w;S0=S0+w;}
   auto M=[&](int a){H r=HZ();for(int k=i;k<=j;k++)if(ord[k]!=a)r=r+W[ord[k]]*sd[a][ord[k]];return r;};
   auto pi=[&](int a){H r=num(1);for(int q=0;q<n;q++)r=r*ph(q,a);if(gx)r=r*ET[a];return r;};
   
   // first difference of pi: from exponent a to b=a+h
   auto dpi=[&](int a,int b,const H&h){H d=HZ(),p=num(1);for(int q=n-1;q>=0;q--){H f=sg[q]>0?neg(h):h;d=ph(q,b)*d+f*p;p=ph(q,a)*p;}if(gx)d=ET[b]*d+neg(h*KP*ET[a])*p;return d;};
   // second difference at a: exponents a, b=a+h, c=a+k, e=a+h+k
   auto ddpi=[&](int a,int b,int c,int e,const H&h,const H&k){H dd=HZ(),dh=HZ(),dk=HZ(),p=num(1);for(int q=n-1;q>=0;q--){H fh=sg[q]>0?neg(h):h,fk=sg[q]>0?neg(k):k;dd=(ph(q,e)*dd+fh*dk)+fk*dh;dh=ph(q,b)*dh+fh*p;dk=ph(q,c)*dk+fk*p;p=ph(q,a)*p;}if(gx)dd=(ET[e]*dd+neg(k*KP*ET[b])*dh)+(neg(h*KP*ET[c])*dk+(h*k*KP*KP*ET[a])*p);return dd;};
   auto D1=[&](int a,int b,const H&h){return dpi(a,b,h)*M(b)+h*S0*pi(a);};
   auto mu=[&](int a){for(int t:rm)if(t==a)return HZ();return pi(a)*M(a);};
   bool gone[10]={};for(int t:rm)gone[t]=true;
   // mu(b)-mu(a) for the step 1; exact when one of the two vanishes
   auto df=[&](int a,int b){if(gone[a]&&gone[b])return HZ();if(gone[a])return mu(b);if(gone[b])return neg(mu(a));return D1(a,b,one_);};
   H u4=mu(4),u5=mu(5),u7=mu(7),u6=mu(6),u8=mu(8),u9=mu(9),u2=mu(2);
   H m11=gone[0]&&gone[1]?u4:ddpi(0,1,1,4,one_,one_)*M(4)+num(2)*one_*S0*dpi(0,1,one_);
   H m512=df(2,5),m12=m512+neg(df(0,1)),m22=(mu(0)+num(-2)*u2)+u7,m13=df(3,6),m23=u8+neg(mu(3));
   // column 1 relation: V0=-5P V1; column 2 relation: V0=-5(P V1+p2 V2); column 0: V0=0
   en[0]=((om[4]*IP[0][1][1]*u4+om[5]*IP[0][1][2]*u5)+(om[7]*IP[0][2][2]*u7+om[6]*IP[0][1][3]*u6))+(om[8]*IP[0][2][3]*u8+om[9]*IP[0][3][3]*u9);
   
   {en[1]=((om[4]*IP[1][1][1]*m11+om[5]*IP[1][1][2]*m512)+(om[7]*IP[1][2][2]*u7+om[6]*IP[1][1][3]*m13))+(om[8]*IP[1][2][3]*u8+om[9]*IP[1][3][3]*u9);}
   en[2]=((om[4]*IP[2][1][1]*m11+om[5]*IP[2][1][2]*m12)+(om[7]*IP[2][2][2]*m22+om[6]*IP[2][1][3]*m13))+(om[8]*IP[2][2][3]*m23+om[9]*IP[2][3][3]*u9);
   if(sg_){H d1=df(0,1),d4=d1+df(1,4),d5=m512,d6=m13,u3=mu(3);auto w_=[&](int a,const H&q0,const H&q2,const H&dl){if(dl.z)return HZ();return om[a]*(NN_*(q0+neg(k0_))+PM_*(q2+neg(k2_)))*dl;};
   en[0]=((((mst*u3+w_(1,HZ(),neg(PF1*IP[2][1][1]+PF2*IP[2][1][2]),d1))+w_(4,IP[0][1][1],IP[2][1][1],d4))+(w_(5,IP[0][1][2],IP[2][1][2],d5)+w_(6,IP[0][1][3],IP[2][1][3],d6)))+(w_(7,IP[0][2][2],IP[2][2][2],u7)+w_(8,IP[0][2][3],IP[2][2][3],u8)))+w_(9,IP[0][3][3],IP[2][3][3],u9);}
  for(auto&e:en)e=neg(e);
  }
  if(sg_>0)en[2]=neg(en[2]);
  for(int c=0;c<3;c++){out[s][c].clear();if(!en[c].z){F4 f;for(int m=0;m<5;m++)f.e[m]=en[c].e[m];out[s][c].push_back({f,en[c].v});}}}}
static D mono(int v,const D*c){D r(1.);for(int m=0;m<5;m++)for(int e=0;e<MM[v][m];e++)r=r*c[m];return r;}
struct Box{double l[5],h[5];int dep;int M[5][5];double w0[5];int nb;bool pend=false;int pr=-1,rl=0,na=0;unsigned char ok=0,bad=0;double im[5]={0,0,0,0,0};};
// best multipliers for a pattern: rows g[r][0..2] (signed, scaled), minimise max column; support at most 3
double game(int n,double g[][3],int id[3],double lam[3]){double best=1e300;auto chk=[&](int k,int*r,double*L){double m=-1e300;for(int j=0;j<3;j++){double t=0;for(int i=0;i<k;i++)t+=L[i]*g[r[i]][j];m=max(m,t);}if(m<best){best=m;for(int i=0;i<3;i++){id[i]=i<k?r[i]:0;lam[i]=i<k?L[i]:0;}}};
 for(int a=0;a<n;a++){int r[1]={a};double L[1]={1};chk(1,r,L);}
 for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)for(int j=0;j<3;j++)for(int k=j+1;k<3;k++){double p=g[a][j]-g[a][k],q=g[b][j]-g[b][k];if(p*q>=0)continue;double t=-q/(p-q);int r[2]={a,b};double L[2]={t,1-t};chk(2,r,L);}
 for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)for(int c=b+1;c<n;c++){double M[2][3];int I_[3]={a,b,c};for(int i=0;i<3;i++){M[0][i]=g[I_[i]][0]-g[I_[i]][1];M[1][i]=g[I_[i]][0]-g[I_[i]][2];}double L[3]={M[0][1]*M[1][2]-M[0][2]*M[1][1],M[0][2]*M[1][0]-M[0][0]*M[1][2],M[0][0]*M[1][1]-M[0][1]*M[1][0]};double S=L[0]+L[1]+L[2];if(S==0)continue;bool ok=true;for(double&y:L){y/=S;if(!(y>=0))ok=false;}if(ok)chk(3,I_,L);}
 return best;}
static vector<int> order(char r){switch(r){case 'a':return {0,1,4,2,3,5,6,7,8,9};case 'b':case 'B':case 'h':return {0,1,4,2,5,3,6,7,8,9};case 'c':return {0,1,4,2,5,3,7,6,8,9};default:return {0,1,4,2,5,7,3,6,8,9};}}
// The formulas of rowsN once more for plain numbers.  Only the choice of the splitting times uses them, so the proof does not depend on this copy.
namespace fl{typedef long double LD;struct D{LD c[1];D(){}explicit D(LD x){c[0]=x;}I rng()const{return I(c[0]);}};
static D operator*(const D&a,const D&b){return D(a.c[0]*b.c[0]);}static D operator+(const D&a,const D&b){return D(a.c[0]+b.c[0]);}static D operator-(const D&a,const D&b){return D(a.c[0]-b.c[0]);}static D operator-(const D&a){return D(-a.c[0]);}
static D sc(const D&a,double k){return D(a.c[0]*k);}static D inv(const D&a){return D(1/a.c[0]);}static D log(const D&a){return D(logl(a.c[0]));}static D phi(const D&t){return D(t.c[0]>1e-300?log1pl(t.c[0])/t.c[0]:1.);}
static D expT(const D&a){return D(expl(a.c[0]));}static D psiT(const D&z){return D(z.c[0]>1e-300?-expm1l(-z.c[0])/z.c[0]:1.);}
struct TM{F4 f;D v;};
struct G{int e0,e1;D v;};
static G operator*(const G&a,const G&b){return {a.e0+b.e0,a.e1+b.e1,a.v*b.v};}
struct Rate{char r;D y0,y1,g,x,xu;};
static const int XC[10]={0,0,0,1,0,0,1,0,1,2},UC[10]={0,0,1,0,0,1,0,2,1,0},OC[10]={0,1,0,0,2,1,1,0,0,0};
// finite u (FIN): x = k0+k1 u+m, forms o+u*U+x*X without division
static G form(const Rate&q,int o,int u,int x){ // o*g+u+x*(x/u)
 if(FIN){int k0=q.r=='b'?1:q.r=='c'?-1:0,k1=(q.r=='c'||q.r=='2')?2:1,cu=u+x*k1,c0=o+x*k0;if(cu==0&&c0==0&&x&&(q.r=='a'||q.r=='c'))return {0,1,D(double(x))};D r(double(c0)+0.);if(cu)r=r+D(double(cu))*q.y0;if(x)r=r+D(double(x))*q.g;return {0,0,r};}
 if(q.r=='h'){int c=u+x;if(c==0&&x==0)return {1,1,D(double(o))};if(c==0)return {1,0,D(double(x))+D(double(o))*q.y1};D r=D(double(c));if(x)r=r+D(double(x))*q.y0;if(o)r=r+D(double(o))*q.g;return {0,0,r};}
 int c=q.r=='c'?u+2*x:u+x,k=q.r=='c'?o-x:o;if(c==0){if(k==0)return {1,1,D(double(x))};D r=D(double(k));if(x)r=r+D(double(x))*q.y1;return {1,0,r};}D r=D(double(c));if(k)r=r+D(double(k))*q.g;if(x)r=r+D(double(x))*q.y0*q.y1;return {0,0,r};}
static G Sd(const Rate&q,int a,int b){return form(q,OC[a]-(b<0?0:OC[b]),UC[a]-(b<0?0:UC[b]),XC[a]-(b<0?0:XC[b]));}
static Rate mapux(char r,const D&a,const D&b){Rate q;q.r=r;q.y0=a;q.y1=b;D o(1.);
 if(FIN){switch(r){case 'a':q.g=b;q.xu=b;break;case 'b':q.g=b*(a-D(2.));q.xu=q.g+o;break;case 'c':q.g=b;q.xu=(a-o)+b;break;default:q.g=a*(b-D(2.));q.xu=q.g+a;}q.x=q.xu+a;return q;} // g holds m
 if(r=='h'){q.g=a*b;q.x=o+a;q.xu=a;}else{q.g=a;if(r=='c'){q.xu=o-a+a*b;q.x=q.xu+o;}else{q.xu=a*b;q.x=o+q.xu;}}return q;}
// the inner products are divided by A; rho=1/A is the fifth variable
static void logs(const Rate&q,const D&rho,D&A,D&B,D&C){D o(1.);memset(EL,0,sizeof EL);
 // B=EB*log(1+EB' t): t has the factor f = x-u (y1 in region a, y0 in region h, y0*y1 in regions a,B for large u), which is taken out
 if(FIN){const D&u=q.y0,&x=q.x;D um=u-o;A=log(o+um*um*inv(u*D(4.)));D tc=inv(u*x*D(4.)),tb=um*inv((o+u)*(u+x));if(q.r=='a'){C=tc*phi(q.xu*q.xu*tc);B=tb*phi(q.xu*tb);EL[1][1]=1;EL[2][1]=2;}else{C=log(o+q.xu*q.xu*tc);B=log(o+q.xu*tb);}return;}
 A=o;D tc=inv(q.x*D(4.)),tb=(o-q.g)*inv((o+q.g)*(o+q.x));if(q.r=='c'){EL[1][2]=EL[2][2]=1;C=log(o+q.xu*q.xu*tc);B=log(o+q.xu*tb);return;}
 EL[1][2]=EL[2][2]=1;C=tc*phi(q.xu*q.xu*tc);B=tb*phi(q.xu*tb);EL[1][0]=1;EL[2][0]=2;if(q.r!='h'){EL[1][1]=1;EL[2][1]=2;}}
static D ypow(const Rate&q,const G&g){D r=g.v;for(int i=0;i<g.e0;i++)r=r*q.y0;for(int i=0;i<g.e1;i++)r=r*q.y1;return r;}
// (t-a)/(t-f) for a removed exponent t above (up) or (a-t)/(f-t) below
// H = c^e * v: a quantity with a power of the chart coordinates c0..c4 taken out; z marks an exact zero
struct H{static constexpr int e[5]={0,0,0,0,0};D v;bool z;};
static thread_local vector<D>PWT[5];static thread_local const D*CC;
static const D& pwr(int m,int e){while((int)PWT[m].size()<=e)PWT[m].push_back(PWT[m].back()*CC[m]);return PWT[m][e];}
static inline D mulv(const D&a,const D&b){return a*b;}
static inline D addv(const D&a,const D&b){return a+b;}
static H HZ(){H r;r.v=D(0.);r.z=true;return r;}
static H mk(int a,int b,int r,int g,int h,const D&v){H q;q.v=v;q.z=false;for(int m=0;m<5;m++){int e=a*MM[0][m]+b*MM[1][m]+g*MM[2][m]+h*MM[3][m]+r*MM[4][m];if(e)q.v=q.v*pwr(m,e);}return q;}
static inline H operator*(const H&a,const H&b){if(a.z||b.z)return HZ();H r;r.v=a.v*b.v;r.z=false;return r;}
static inline H operator+(const H&a,const H&b){if(a.z)return b;if(b.z)return a;H r;r.v=a.v+b.v;r.z=false;return r;}
static H neg(const H&a){H r=a;r.v=-a.v;return r;}
static H num(double k){if(k==0)return HZ();return mk(0,0,0,0,0,D(k));}
static H ofG(const G&g){return mk(g.e0,g.e1,0,0,0,g.v);}
// Row of a state [i,j]: sign of r'(0) for the kept terms with weights omega_a*pi(sigma_a), pi(s)=prod over removed t of |t-s|.
// With mu(s)=pi(s)*M(s), M(s)=sum_b W_b (s-s_b), the row is -sum_a omega_a mu(s_a) Q_a, and mu vanishes at the removed exponents.
// At the three vertices Y is an average of the c_i, which gives linear relations between the V_i, so only differences of mu occur.
static const int OI[10][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{1,2},{1,3},{2,2},{2,3},{3,3}};
static thread_local H NN_,PM_;
static void rowsN(int chart,const vector<int>&ord,const vector<pair<int,int>>&st,const Rate&qq,const D*c4,const D&x3,const D&x4,const D&A,const D&B,const D&C,vector<array<vector<TM>,3>>&out,const D*gx=0,double tc=0,int sg_=0){
 CC=c4;for(auto&v:PWT)v.assign(1,D(1.));D o(1.);
 // P,p2,R in the chart; Q=1-P
 H P,Qh,s_,r_;auto X3=mk(0,0,0,1,0,o),X4=mk(0,0,0,0,1,o),X34=mk(0,0,0,1,1,o);H c3=mk(0,0,0,0,0,o-x3),c4_=mk(0,0,0,0,0,o-x4),c34=mk(0,0,0,0,0,o-x3*x4);
 switch(chart){case 0:r_=X3;s_=c3;P=X34;Qh=c34;break;case 1:P=X3;Qh=c3;r_=X34;s_=c34;break;case 2:s_=X3;r_=c3;P=X34;Qh=c34;break;case 3:P=X3;Qh=c3;s_=X34;r_=c34;break;case 4:Qh=X3;P=c3;r_=X4;s_=c4_;break;default:Qh=X3;P=c3;s_=X4;r_=c4_;}
 H p2=Qh*s_,R=Qh*r_,cR=P+p2;
 H LA=mk(0,0,0,0,0,A),LB=mk(EL[1][0],EL[1][1],EL[1][2],0,0,B),LC=mk(EL[2][0],EL[2][1],EL[2][2],0,0,C);
 H p6=num(6),m5=num(-5),V[3][4][2];V[0][1][0]=Qh;V[0][1][1]=R;V[0][2][0]=neg(P);V[0][2][1]=R;V[0][3][0]=neg(P);V[0][3][1]=neg(cR);
 V[1][1][0]=Qh;V[1][1][1]=R;V[1][2][0]=neg(p6*P);V[1][2][1]=R;V[1][3][0]=neg(p6*P);V[1][3][1]=neg(p6*P+p2);
 V[2][1][0]=p6*p2+R;V[2][1][1]=R;V[2][2][0]=neg(p6*P);V[2][2][1]=R;V[2][3][0]=neg(p6*P);V[2][3][1]=neg(p6*cR);
 H IP[3][4][4];for(int c=0;c<3;c++)for(int i=1;i<4;i++)for(int j=i;j<4;j++){auto&a=V[c][i];auto&b=V[c][j];IP[c][i][j]=(LA*a[0]*b[0]+LB*(a[0]*b[1]+a[1]*b[0]))+LC*a[1]*b[1];}
 // omega_a (a=1/5, multiplied by 25), and the coefficient of <V_i,V_j> (i,j>=1) in each column
 H pj[4]={num(1),P,p2,R};H om[10];for(int a=0;a<10;a++){int i=OI[a][0],j=OI[a][1];double k=(i==j?1:2)*(i?5:1)*(j?5:1);om[a]=num(k)*pj[i]*pj[j];}
 static thread_local H sd[10][10];for(int a=0;a<10;a++)for(int b=0;b<10;b++)if(a!=b)sd[a][b]=ofG(Sd(qq,a,b));else sd[a][b]=HZ();
 // sg_=+-1: other coordinates of the cone (s0>=0,s1>=0,s2>=0): s0=NN*z0, s1=z1, s2=PM_*z0-sg_*z2.  On s2=(PM_/NN)*s0 the rows with the exponents
 // {0,1,2,u,1+u} vanish in the limit g=0; this part is cancelled exactly in the column of z0.
 H PE,PF1,PF2,PF3,ka,kb,kc,kd,k0_,k2_,mst;if(sg_){PF1=num(5)*P;PF2=num(5)*p2;PF3=num(5)*R;PE=num(1)+PF1;ka=IP[0][1][1];kb=IP[0][1][2];kc=IP[2][2][2];kd=IP[2][1][2];H ie=PE;ie.v=inv(PE.v);
  NN_=PF2*kc*(PE+PF2);PM_=PF1*(kb*PE+neg(PF1*ka));k0_=PF1*PF1*ka*ie*ie;k2_=PF2*PF2*kc*ie*ie;
  mst=num(2)*PF1*PF1*PF2*((num(6)*PF2*kb*kc+num(6)*kb*kd*PE)+neg(ka*((kc*(PE+PF3)*(PE+PF2)*ie+num(6)*PF1*kd)+PF2*kc*(num(6)+neg(PF3*ie)))));}
 H one_=ofG(form(qq,1,0,0)),u_=ofG(form(qq,0,1,0));
 // splitting time: the weights get E(s)=exp(-tc*gx*(s-s0)), and E(s+h)-E(s)=-h*KP*E(s), KP=tc*gx*psi(tc*gx*h); all differences of mu below are for the step 1
 H KP=HZ();if(gx)KP=mk(0,0,0,0,0,sc((*gx)*psiT(sc(ypow(qq,form(qq,1,0,0))*(*gx),tc)),tc)); // the steps 1 and u
 for(size_t s=0;s<st.size();s++){auto[i,j]=st[s];H en[3];
  if(j==i+1){ // {11,02}: sign of Q11-Q02
   if(ord[i]!=4||ord[j]!=2)throw 2;
   en[0]=IP[0][1][1];en[1]=IP[1][1][1]+num(5)*P*IP[1][1][2];en[2]=(IP[2][1][1]+num(5)*P*IP[2][1][2])+num(5)*p2*IP[2][2][2];if(sg_)en[0]=NN_*en[0]+PM_*en[2];
  }else{
   vector<int>rm;vector<int>sg;for(int t=0;t<10;t++)if(t<i||t>j){rm.push_back(ord[t]);sg.push_back(t>j?1:-1);}
   int n=rm.size();auto ph=[&](int q,int a){return sg[q]>0?sd[rm[q]][a]:sd[a][rm[q]];}; // factor q of pi at the exponent a
   // W_b, S0, M at the exponents that occur
   H ET[10];if(gx)for(int a=0;a<10;a++)ET[a]=a==ord[i]?num(1):mk(0,0,0,0,0,expT(sc(ypow(qq,Sd(qq,a,ord[i]))*(*gx),-tc)));
   H W[10],S0=HZ();for(int k=i;k<=j;k++){int a=ord[k];H w=om[a];for(int q=0;q<n;q++)w=w*ph(q,a);if(gx)w=w*ET[a];W[a]=w;S0=S0+w;}
   auto M=[&](int a){H r=HZ();for(int k=i;k<=j;k++)if(ord[k]!=a)r=r+W[ord[k]]*sd[a][ord[k]];return r;};
   auto pi=[&](int a){H r=num(1);for(int q=0;q<n;q++)r=r*ph(q,a);if(gx)r=r*ET[a];return r;};
   
   // first difference of pi: from exponent a to b=a+h
   auto dpi=[&](int a,int b,const H&h){H d=HZ(),p=num(1);for(int q=n-1;q>=0;q--){H f=sg[q]>0?neg(h):h;d=ph(q,b)*d+f*p;p=ph(q,a)*p;}if(gx)d=ET[b]*d+neg(h*KP*ET[a])*p;return d;};
   // second difference at a: exponents a, b=a+h, c=a+k, e=a+h+k
   auto ddpi=[&](int a,int b,int c,int e,const H&h,const H&k){H dd=HZ(),dh=HZ(),dk=HZ(),p=num(1);for(int q=n-1;q>=0;q--){H fh=sg[q]>0?neg(h):h,fk=sg[q]>0?neg(k):k;dd=(ph(q,e)*dd+fh*dk)+fk*dh;dh=ph(q,b)*dh+fh*p;dk=ph(q,c)*dk+fk*p;p=ph(q,a)*p;}if(gx)dd=(ET[e]*dd+neg(k*KP*ET[b])*dh)+(neg(h*KP*ET[c])*dk+(h*k*KP*KP*ET[a])*p);return dd;};
   auto D1=[&](int a,int b,const H&h){return dpi(a,b,h)*M(b)+h*S0*pi(a);};
   auto mu=[&](int a){for(int t:rm)if(t==a)return HZ();return pi(a)*M(a);};
   bool gone[10]={};for(int t:rm)gone[t]=true;
   // mu(b)-mu(a) for the step 1; exact when one of the two vanishes
   auto df=[&](int a,int b){if(gone[a]&&gone[b])return HZ();if(gone[a])return mu(b);if(gone[b])return neg(mu(a));return D1(a,b,one_);};
   H u4=mu(4),u5=mu(5),u7=mu(7),u6=mu(6),u8=mu(8),u9=mu(9),u2=mu(2);
   H m11=gone[0]&&gone[1]?u4:ddpi(0,1,1,4,one_,one_)*M(4)+num(2)*one_*S0*dpi(0,1,one_);
   H m512=df(2,5),m12=m512+neg(df(0,1)),m22=(mu(0)+num(-2)*u2)+u7,m13=df(3,6),m23=u8+neg(mu(3));
   // column 1 relation: V0=-5P V1; column 2 relation: V0=-5(P V1+p2 V2); column 0: V0=0
   en[0]=((om[4]*IP[0][1][1]*u4+om[5]*IP[0][1][2]*u5)+(om[7]*IP[0][2][2]*u7+om[6]*IP[0][1][3]*u6))+(om[8]*IP[0][2][3]*u8+om[9]*IP[0][3][3]*u9);
   
   {en[1]=((om[4]*IP[1][1][1]*m11+om[5]*IP[1][1][2]*m512)+(om[7]*IP[1][2][2]*u7+om[6]*IP[1][1][3]*m13))+(om[8]*IP[1][2][3]*u8+om[9]*IP[1][3][3]*u9);}
   en[2]=((om[4]*IP[2][1][1]*m11+om[5]*IP[2][1][2]*m12)+(om[7]*IP[2][2][2]*m22+om[6]*IP[2][1][3]*m13))+(om[8]*IP[2][2][3]*m23+om[9]*IP[2][3][3]*u9);
   if(sg_){H d1=df(0,1),d4=d1+df(1,4),d5=m512,d6=m13,u3=mu(3);auto w_=[&](int a,const H&q0,const H&q2,const H&dl){if(dl.z)return HZ();return om[a]*(NN_*(q0+neg(k0_))+PM_*(q2+neg(k2_)))*dl;};
   en[0]=((((mst*u3+w_(1,HZ(),neg(PF1*IP[2][1][1]+PF2*IP[2][1][2]),d1))+w_(4,IP[0][1][1],IP[2][1][1],d4))+(w_(5,IP[0][1][2],IP[2][1][2],d5)+w_(6,IP[0][1][3],IP[2][1][3],d6)))+(w_(7,IP[0][2][2],IP[2][2][2],u7)+w_(8,IP[0][2][3],IP[2][2][3],u8)))+w_(9,IP[0][3][3],IP[2][3][3],u9);}
  for(auto&e:en)e=neg(e);
  }
  if(sg_>0)en[2]=neg(en[2]);
  for(int c=0;c<3;c++){out[s][c].clear();if(!en[c].z){F4 f;for(int m=0;m<5;m++)f.e[m]=en[c].e[m];out[s][c].push_back({f,en[c].v});}}}}
}
#include <immintrin.h>
#ifndef NOMAIN
// Polygon in the triangle {t>=0}: vertices with the two constraints that meet there.  Constraint ids: 2*row+(sign<0); -1-j is the edge t_j=0.
struct Poly{int n;double t[64][3];int a[64],b[64];};
static void polyinit(Poly&P){P.n=3;double I0[3][3]={{1,0,0},{0,1,0},{0,0,1}};memcpy(P.t,I0,sizeof I0);P.a[0]=-2;P.b[0]=-3;P.a[1]=-3;P.b[1]=-1;P.a[2]=-1;P.b[2]=-2;}
// intersect with h.t>=0.  1: done; 0: empty, ids of at most two further constraints that give emptiness; -1: too many vertices
static int polyclip(Poly&P,const double*h,int id,int*ids,int&k){double v[64];int neg=0,mx=0;for(int i=0;i<P.n;i++){v[i]=h[0]*P.t[i][0]+h[1]*P.t[i][1]+h[2]*P.t[i][2];if(v[i]<0)neg++;if(v[i]>v[mx])mx=i;}
 if(!neg)return 1;if(neg==P.n){k=0;if(P.a[mx]>=0)ids[k++]=P.a[mx];if(P.b[mx]>=0&&P.b[mx]!=P.a[mx])ids[k++]=P.b[mx];return 0;}
 Poly Q;Q.n=0;for(int i=0;i<P.n;i++){int j=(i+1)%P.n;if(Q.n>61)return -1;if(v[i]>=0){memcpy(Q.t[Q.n],P.t[i],24);Q.a[Q.n]=P.a[i];Q.b[Q.n]=P.b[i];Q.n++;}
  if((v[i]>=0)!=(v[j]>=0)){double wi=fabs(v[j]),wj=fabs(v[i]),u=0;for(int c=0;c<3;c++){double z=(wi*P.t[i][c]+wj*P.t[j][c])/(wi+wj);Q.t[Q.n][c]=z;u+=z;}for(int c=0;c<3;c++)Q.t[Q.n][c]/=u;if(v[i]>=0){Q.a[Q.n]=P.b[i];Q.b[Q.n]=id;}else{Q.a[Q.n]=id;Q.b[Q.n]=P.b[i];}Q.n++;}}
 P=Q;return 1;}
// Counting.  m0,m1: allowed signs (1:+, 2:-) of s(i,j) at the two ends of an interval.  F[i][j][x][y]: bound for the number of sign changes of r'_{ij} when
// its signs at the two ends are x,y (0:+, 1:-), minimum over the next step, maximum over the allowed signs after it.
typedef int FT[3][10][2][2];
// plain version of the count (used in the tests)
static void cntF0(const unsigned char m0[3][10],const unsigned char m1[3][10],FT&F){for(int d=1;d<10;d++)for(int i=2;i>=0;i--){int j=i+d;if(j>9)continue;for(int x=0;x<2;x++)for(int y=0;y<2;y++){if(d==1){F[i][j][x][y]=0;continue;}
   int b=0;for(int p=0;p<2;p++)if(m0[i][j-1]>>p&1)for(int q=0;q<2;q++)if(m1[i][j-1]>>q&1)b=max(b,max(0,F[i][j-1][p][q]+1-(x==p)-(y!=q)));
   if(i<2){int b2=0;for(int p=0;p<2;p++)if(m0[i+1][j]>>p&1)for(int q=0;q<2;q++)if(m1[i+1][j]>>q&1)b2=max(b2,max(0,F[i+1][j][p][q]+1-(x!=p)-(y==q)));b=min(b,b2);}F[i][j][x][y]=b;}}}
// the same with the four values (x,y) in one vector
static void cntF(const unsigned char m0[3][10],const unsigned char m1[3][10],FT&F){static const __m128i KT[4]={_mm_setr_epi32(0,-1,1,0),_mm_setr_epi32(-1,0,0,1),_mm_setr_epi32(1,0,0,-1),_mm_setr_epi32(0,1,-1,0)},KB[4]={_mm_setr_epi32(0,1,-1,0),_mm_setr_epi32(1,0,0,-1),_mm_setr_epi32(-1,0,0,1),_mm_setr_epi32(0,-1,1,0)};
 const __m128i Z=_mm_setzero_si128();auto step=[&](int i,int j,const __m128i*K){int a=m0[i][j],b=m1[i][j];const int*f=&F[i][j][0][0];__m128i r=Z;for(int p=0;p<2;p++)if(a>>p&1)for(int q=0;q<2;q++)if(b>>q&1)r=_mm_max_epi32(r,_mm_add_epi32(_mm_set1_epi32(f[2*p+q]),K[2*p+q]));return r;};
 for(int i=2;i>=0;i--){_mm_storeu_si128((__m128i*)&F[i][i+1][0][0],Z);for(int j=i+2;j<10;j++){__m128i r=step(i,j-1,KT);if(i<2)r=_mm_min_epi32(r,step(i+1,j,KB));_mm_storeu_si128((__m128i*)&F[i][j][0][0],r);}}}
static const int NB=8,INFT=NB+2,NEWT=NB+1;
// Sign tables at the times 0 (index 0), c_1.. (indices 1..NB), a trial time (NEWT) and infinity (INFT); P[a][b][2x+y]: count on the interval between the times a,b for the full set.
struct CH{unsigned char M[NB+3][3][10];int P[NB+3][NB+3][4];};
static inline void pairF(CH&H,int a,int b){static thread_local FT F;cntF(H.M[a],H.M[b],F);memcpy(H.P[a][b],&F[0][9][0][0],16);}
// bound for the number of sign changes of E' on (0,infinity): V[t][y] bounds the number before the time t if E' has the sign y there; minimum over the previous
// splitting time used, maximum over the allowed signs of E' at that time.  od: indices in increasing order of time, od[0]=0, od[n]=INFT.
static int chain(const CH&H,int n,const int*od){int V[NB+4][2];V[0][0]=V[0][1]=0;for(int t=1;t<=n;t++)for(int y=0;y<2;y++){int v=99;for(int u=0;u<t;u++){int al=u?H.M[od[u]][0][9]:2,w=0;for(int x=0;x<2;x++)if(al>>x&1)w=max(w,V[u][x]+H.P[od[u]][od[t]][2*x+y]);v=min(v,w);}V[t][y]=v;}return V[n][0];}
static const int DMIN=getenv("DMIN")?atoi(getenv("DMIN")):0;static const bool SHOWC=getenv("SHOWC"),HASBOX=getenv("BOX");static const double DUMP=getenv("DUMP")?atof(getenv("DUMP")):0;
static int env(const char*s,int d){return getenv(s)?atoi(getenv(s)):d;}
static const int C1=env("C1",8),C2=env("C2",9);static const int FASTR=env("FASTR",1),PIV=env("PIV",1),ARV=env("ARV",0);static const double CSF=getenv("CSF")?atof(getenv("CSF")):.7,TNY=getenv("TNY")?atof(getenv("TNY")):1e-3;static const int ARC=env("ARC",2),ARL=env("ARL",4),CSC=env("CSC",0),ARD=env("ARD",0);static const double ARCM=getenv("ARCM")?atof(getenv("ARCM")):36;static const int XS=env("XS",1);static const int SDM=env("SDM",0);static const int FIM=env("FIM",1);static const int PM=env("PM",3),RSK=env("RSK",1);static const int LAMP=getenv("LAMP")?atoi(getenv("LAMP")):2;static const double LEPS=getenv("LEPS")?atof(getenv("LEPS")):.2;static const int CFL=getenv("CFL")?atoi(getenv("CFL")):0;static const double KAP=getenv("KAP")?atof(getenv("KAP")):1.5;static const double FC=getenv("FC")?atof(getenv("FC")):.6;static const double RX=getenv("RX")?atof(getenv("RX")):20,CX=getenv("CX")?atof(getenv("CX")):1e-3,RW_=getenv("RWW")?atof(getenv("RWW")):.1;static const int RD=env("RD",20),PRB=env("PRB",99);static const double GRD=getenv("GRD")?atof(getenv("GRD")):.02;static const int EMD=env("EMD",5);static const int UU=env("UU",1);static const int SGP=env("SGP",0);static const int RLN=env("RLN",3);static const double PRL=getenv("PRL")?atof(getenv("PRL")):.4;static const double PRS=getenv("PRS")?atof(getenv("PRS")):.1;
static double WHY[12][4],EST_T[100],TSA[32][3];
// shares of the coordinates in the monomials
static double EW[NV][NC];static void ewinit(){for(int m=0;m<NV;m++)for(int z=1;z<NC;z++)EW[m][z]=double(EX[z][m])/(z<O2?1:z<O3?2:3);}
int main(int c,char**v){string reg=v[1];int chart=atoi(v[2]),nt=atoi(v[3]);double est=c>4?atof(v[4]):0;tabs();ewinit();
 const double UMAX=8,PW=.15,PZ=.03;const int CD=env("CD",9),CMAX=env("CMAX",300),CADD=env("CADD",5),TI=env("TI",3),TD=env("TD",0),DN_=env("DN",0),NORM=env("NORM",1);int DM=env("DM",200);bool TR=false;double TP[4];if(getenv("TRACE")){TR=true;sscanf(getenv("TRACE"),"%lf %lf %lf %lf",TP,TP+1,TP+2,TP+3);}
 vector<int>ord=order(reg[0]);vector<Path>PP;for(string s:{"TTTTBTTT","TTTTTTTB","TTTBBTTT","TTBBTTTT","TTTTBBTT","TTTBTBTT","TTTTTBTT","BBTTTTTT","TTTTTTTT","TTTBTTTT","BTTTTTTT"})PP.push_back(mkpath(ord,s));
 vector<pair<int,int>>ST;for(auto&P:PP)for(int k=1;k<9;k++)if(P.st[k]!=make_pair(1,2)&&P.st[k]!=make_pair(0,1)&&find(ST.begin(),ST.end(),P.st[k])==ST.end())ST.push_back(P.st[k]);
 for(auto&P:PP)for(auto&pt:P.pat)for(auto&e:pt)e[0]=find(ST.begin(),ST.end(),P.st[e[0]])-ST.begin();Tab TT;vector<pair<int,int>>ST2=ST;ST2.push_back({0,9});const int s23i=find(ST.begin(),ST.end(),make_pair(2,3))-ST.begin();const int nr=ST.size(),np=PP.size();
 Box b0;b0.nb=0;for(int i=0;i<5;i++)for(int j=0;j<5;j++)b0.M[i][j]=i==j;char rg=reg[0];FIN=reg.size()==1;SEP=!FIN||rg=='a';if((NV==5)==FIN){puts("wrong NV");return 2;}TT.init(chart);bool r2=reg=="2";
 double lo[5]={FIN?2.:0.,r2?2.:rg=='B'?1.:0.,0,0,0},hi[5]={FIN?(r2?40.:UMAX):rg=='h'?1.:.125,r2?40.:rg=='B'?4.:rg=='h'?.25:1.,.5,chart>=4?.5:1.,FIN?0.:1.};
 copy(lo,lo+5,b0.l);copy(hi,hi+5,b0.h);b0.dep=0;for(int i=0;i<4;i++)b0.w0[i]=hi[i]-lo[i];b0.w0[4]=.3;
 mkofs();if(HASBOX){double z[8];sscanf(getenv("BOX"),"%lf %lf %lf %lf %lf %lf %lf %lf",z,z+1,z+2,z+3,z+4,z+5,z+6,z+7);for(int i=0;i<4;i++)b0.l[i]=z[2*i],b0.h[i]=z[2*i+1];b0.dep=env("BDEP",30);DM=env("DMX",0)?b0.dep+1:env("BDEP",0)?200:31;}
 deque<Box>q{b0};atomic<long>done{0},skip{0},proc{0},nblow{0},ncase{0},nsplit{0},nalt{0};atomic<int>act{0},maxd{0};mutex mu;atomic<bool>fail{false};atomic<double>vol{0};double s1=0,s2=0,mxl=0;long n_=1;auto T0=clock();double wl[5],wh[5];
 auto work=[&](int id0){fesetround(FE_UPWARD);mt19937 g(id0+env("SEED",5));vector<Box>st;while(!fail){if(st.empty()){lock_guard<mutex>gg(mu);if(!q.empty()){st.push_back(q.front());q.pop_front();act++;}}if(st.empty()){if(act==0)return;this_thread::yield();continue;}
   auto prdone=[&](bool good,int pr){Box&P=st.back();if(good)P.ok|=1<<pr;else P.bad|=1<<pr;};
   while(!fail){if(st.empty()){if(!est)break;st.push_back(b0);n_++;if((clock()-T0)/1e6>est){fail=true;break;}}
    static const double TMX=getenv("TMX")?atof(getenv("TMX")):0;if(TMX>0&&(clock()-T0)/1e6>TMX){lock_guard<mutex>gg(mu);if(!fail)printf("stopped: part done %.5f leaves %ld boxes %ld\n",(double)vol*(HASBOX?ldexp(1.,b0.dep):1.),(long)done,(long)proc);fail=true;break;}Box B=st.back();st.pop_back();memcpy(MM,B.M,sizeof MM);proc++;
    // (choice of the coordinate to split, no part of the proof) a box that failed: smaller boxes, full in one coordinate only, are tried
    if(B.pend){int m=-1;double mb=0;{double wm=0,rw_[4];for(int z=0;z<4;z++){rw_[z]=B.h[z]>0?(B.h[z]-B.l[z])/(B.h[z]+B.l[z]):0;wm=max(wm,rw_[z]);}for(int z=0;z<4;z++)if(rw_[z]<GRD*wm){B.ok|=1<<z;B.bad&=~(1<<z);B.bad|=16<<z;B.ok&=~(16<<z);B.im[z]=0;}}for(int z=0;z<4;z++)if(B.bad>>z&1){m=z;break;}
     if(m<0){auto probe=[&](int p,bool only){Box q=B;q.pend=false;q.rl=0;q.pr=p+(only?0:4);const double PS=only?PRS:PRL;for(int z=0;z<4;z++)if((z!=p)==only){double c_=.5*(B.l[z]+B.h[z]),w=.5*PS*(B.h[z]-B.l[z]);q.l[z]=c_-w;q.h[z]=c_+w;}st.push_back(B);st.push_back(q);};
      int p=-1;for(int z=0;z<4;z++)if(!(B.ok>>z&1)&&(p<0||B.im[z]>B.im[p]))p=z;if(p>=0){probe(p,true);continue;}
      if(!B.rl&&B.na>=RLN){Box q=B;q.pend=false;q.rl=1;st.push_back(q);continue;}
      // full in all coordinates but one
      if(PRL>0){for(int z=0;z<4;z++)if(B.ok>>(4+z)&1)m=z;if(m<0){for(int z=0;z<4;z++)if(!(B.bad>>(4+z)&1)&&(p<0||B.im[z]>B.im[p]))p=z;if(p>=0){probe(p,false);continue;}}}
      if(m<0){for(int z=0;z<4;z++){double s=B.im[z];if(m<0||s>mb){m=z;mb=s;}}B.ok=0;B.na++;}}
     Box a=B,d=B;a.pend=d.pend=false;a.rl=d.rl=0;a.bad=d.bad=0;a.ok&=15&~(1<<m);d.ok=a.ok;a.h[m]=d.l[m]=B.l[m]>0&&B.h[m]>4*B.l[m]?sqrt(B.l[m]*B.h[m]):.5*(B.l[m]+B.h[m]);a.dep=d.dep=B.dep+1;if(est)st.push_back(g()&1?a:d);else{st.push_back(a);st.push_back(d);}continue;}
    const int prb=B.pr;
    // (estimate mode) time spent, weighted with the number of boxes of this depth
    struct TT_{bool on;int d;double t;static double now(){timespec q;clock_gettime(CLOCK_THREAD_CPUTIME_ID,&q);return q.tv_sec+1e-9*q.tv_nsec;}TT_(bool o,int d_):on(o),d(min(d_,99)),t(o?now():0){}~TT_(){if(on)EST_T[d]+=ldexp(now()-t,d);}}tt_(est>0,B.dep);
    if(est&&B.dep>=55){printf("deep s%ld",n_);for(int z=0;z<5;z++)printf(" %.6g %.6g |",B.l[z],B.h[z]);for(int z=0;z<5;z++)printf(" %d%d%d%d%d",MM[z][0],MM[z][1],MM[z][2],MM[z][3],MM[z][4]);puts("");continue;}
    if(TR){bool in=true;for(int i=0;i<4;i++)if(TP[i]<B.l[i]||TP[i]>B.h[i])in=false;if(!in)continue;}
    if(!est&&proc%4000==0){fprintf(stderr,"%ld 1-vol %.3e dep %d ",(long)proc,1-(double)vol,B.dep);for(int i=0;i<5;i++)fprintf(stderr,"[%.4g %.4g]",B.l[i],B.h[i]);for(int i=0;i<5;i++)fprintf(stderr," %d%d%d%d%d",MM[i][0],MM[i][1],MM[i][2],MM[i][3],MM[i][4]);fputs("\n",stderr);}
    if(B.dep>maxd)maxd=B.dep;
    if(B.dep>=DM){lock_guard<mutex>gg(mu);for(int i=0;i<5;i++)fprintf(stderr,"[%.10g %.10g] ",B.l[i],B.h[i]);for(int i=0;i<5;i++)fprintf(stderr,"(%d%d%d%d%d)",MM[i][0],MM[i][1],MM[i][2],MM[i][3],MM[i][4]);fprintf(stderr,"\n");fail=true;break;}
    auto leaf=[&](atomic<long>&ct){ct++;double e=ldexp(1.,B.dep);if(est){static const int LD=env("LEAFD",0);if(LD&&B.dep>=LD){lock_guard<mutex>gg(mu);printf("leaf %d s%ld",B.dep,(long)n_);for(int z=0;z<5;z++)printf(" %.4g %.4g |",B.l[z],B.h[z]);for(int z=0;z<5;z++)printf(" %d%d%d%d%d",MM[z][0],MM[z][1],MM[z][2],MM[z][3],MM[z][4]);puts("");}s1+=e;s2+=e*e;if(e>mxl){mxl=e;copy(B.l,B.l+5,wl);copy(B.h,B.h+5,wh);}}else vol=vol+1/e;};
    // contraction (large u): rho=1/log((1+g)^2/(4g)), 0<g<=1/8, gives exp(-1/rho)/4<=g<=(81/64)exp(-1/rho)/4; both g and rho are monomials in the chart
    if(!FIN){bool em=false;const double UP=1+1e-10,DN=1-1e-10;int kg[5];for(int m=0;m<5;m++)kg[m]=MM[0][m]+(rg=='h'?MM[1][m]:0);
     auto rng=[&](const int*k,int skip,double&lo_,double&hi_){lo_=hi_=1;for(int m=0;m<5;m++)if(m!=skip&&k[m]){lo_*=pow(B.l[m],k[m]);hi_*=pow(B.h[m],k[m]);}lo_*=DN;hi_*=UP;};
     for(int ps=0;ps<3&&!em;ps++){double gl,gh,rl,rh;rng(kg,-1,gl,gh);rng(MM[4],-1,rl,rh);gh=min(gh,.125);if(gl>gh){em=true;break;}rl=max(rl,rhoof(gl,false));rh=min(rh,rhoof(gh,true));if(rl>rh){em=true;break;}
       gl=max(gl,rl>0?.25*exp(-1/rl)*(1-1e-9)*(rl<.0015?0:1):0);gh=min(gh,.3165*exp(-1/rh)*(1+1e-9)+1e-300);if(gl>gh){em=true;break;}
       for(int i=0;i<5&&!em;i++)for(int w=0;w<2;w++){const int*k=w?MM[4]:kg;if(!k[i])continue;double a,b,L=w?rl:gl,H=w?rh:gh;rng(k,i,a,b);if(b>1e-280&&L>1e-280&&L/b<1e280){double z=pow(L/b,1./k[i])*DN;if(z>B.l[i])B.l[i]=z;}if(a>1e-280&&H>1e-280){double z=pow(H/a,1./k[i])*UP;if(z<B.h[i])B.h[i]=z;}if(B.l[i]>B.h[i])em=true;}}
     if(em){{if(prb>=0)prdone(true,prb);else leaf(skip);}continue;}}
    double cen[5],W[5];D X[5];auto mkX=[&](int i){double a=B.l[i],b=B.h[i];cen[i]=.5*(a+b);double w=max(b-cen[i],-(a-cen[i]));w=max(w,cen[i]-a);X[i]=D(cen[i]);if(i<NV)X[i].c[1+i]=w;W[i]=b-a;};for(int i=0;i<5;i++)mkX(i);
    double imp[5]={},rhob=1e300;bool all=false;static thread_local vector<PV>pv;D A,B_,C_;
    D Y[5];for(int m=0;m<5;m++)Y[m]=mono(m,X);Rate q1=mapux(rg,Y[0],Y[1]);double rl=0,rh=0;
if(!FIN){double gl=max(0.,q1.g.rng().lo()),gh=q1.g.rng().h;if(rg=='h'){I t=(I(1.)+Y[1].rng())*Y[0].rng();if(gl>.125||t.lo()>1){{if(prb>=0)prdone(true,prb);else leaf(skip);}continue;}}gh=min(gh,.125);rl=rhoof(gl,false);rh=rhoof(gh,true);rl=max(rl,Y[4].rng().lo());rh=min(rh,Y[4].rng().h);if(rl>rh){{if(prb>=0)prdone(true,prb);else leaf(skip);}continue;}
     int sm=0;for(int m=0;m<5;m++)sm+=MM[4][m];if(sm==1&&MM[4][4]){B.l[4]=rl;B.h[4]=rh;mkX(4);Y[4]=X[4];}
     { // rho=c_i^p*S against g>=c_i^k*R, rho(g)>=1/log(1/g)
      bool sk=false;for(int i=0;i<5&&!sk;i++)if(MM[4][i]&&B.l[i]==0&&B.h[i]>0&&B.h[i]<.36){I S(1.),R(1.);for(int m=0;m<5;m++)if(m!=i){int kg=MM[0][m]+(rg=='h'?MM[1][m]:0);for(int e=0;e<MM[4][m];e++)S=S*I(B.l[m],B.h[m]);for(int e=0;e<kg;e++)R=R*I(B.l[m],B.h[m]);}
        if(rg!='h'||true){double Rl=R.lo();if(Rl<=0)continue;int k=MM[0][i]+(rg=='h'?MM[1][i]:0);I d(B.h[i]),L=-lg(I(min(1.,Rl)));if(L.lo()<0)L=I(0.,L.h);I T=-lg(d)*I(k)+L;for(int e=0;e<MM[4][i];e++)T=T*d;if((T*I(S.h)).h<1)sk=true;}}
      // g<=exp(-1/rho), so g/rho^k<=rho^(-k)exp(-1/rho), increasing for rho<1/k
      for(int k=0;k<=12&&!sk;k++){double lw=0;bool z=false;for(int m=0;m<5&&!z;m++){int e=MM[0][m]+(rg=='h'?MM[1][m]:0)-k*MM[4][m];if(e>0){if(B.l[m]<=0)z=true;else lw+=e*log(B.l[m]);}else if(e<0){if(B.h[m]<=0)z=true;else lw+=e*log(B.h[m]);}}if(z)continue;double r=rh;if(k&&r>1./k)r=1./k;double up=r<=0?-1e300:-k*log(r)-1/r;if(lw-1e-6-1e-9*fabs(lw)>up+1e-9*fabs(up))sk=true;}
      if(sk){{if(prb>=0)prdone(true,prb);else leaf(skip);}continue;}}
    }
    logs(q1,Y[4],A,B_,C_);
    if(r2){D kp=A*C_*D(10.)-D(33.)*B_*B_;if(kp.rng().lo()>0){{if(prb>=0)prdone(true,prb);else leaf(skip);}continue;}}
    polys(TT,Y[2],Y[3],pv);
    double omc[10];I Pbox,Rbox;{auto cl=[](I t){return I(max(0.,t.lo()),min(1.,t.h));};I a=cl(Y[2].rng()),b=cl(Y[3].rng()),o(1.);I P,r;switch(chart){case 0:r=a;P=a*b;break;case 1:P=a;r=a*b;break;case 2:r=o-a;P=a*b;break;case 3:P=a;r=o-a*b;break;case 4:P=o-a;r=b;break;default:P=o-a;r=o-b;}Pbox=cl(P);Rbox=cl((o-P)*r);
     double pc=.5*(Pbox.lo()+Pbox.h),rc=.5*(Rbox.lo()+Rbox.h),pj[4]={1,5*pc,5*max(0.,1-pc-rc),5*rc},om[10];for(int a_=0;a_<10;a_++)om[a_]=(OI[a_][0]==OI[a_][1]?1:2)*pj[OI[a_][0]]*pj[OI[a_][1]];for(int a_=0;a_<10;a_++)omc[a_]=om[a_];pickref(ord,ST,q1,om);}
    bool ztouch=false;for(int m=0;m<NV;m++)if(B.l[m]<=1e-3*B.h[m])ztouch=true;for(int i=0;i<5;i++)for(int j=0;j<5;j++)if(MM[i][j]!=(i==j))ztouch=true;
    static thread_local vector<D>PWX[5];for(auto&z:PWX)z.assign(1,D(1.));auto pwx=[&](int m,int e)->const D&{while((int)PWX[m].size()<=e)PWX[m].push_back(PWX[m].back()*X[m]);return PWX[m][e];};
    static thread_local vector<array<vector<TM>,3>>TMs;TMs.resize(nr);static thread_local D RW[560][3];static thread_local double S1[560],G0[560][3],E0[560][3],sen[560][5];
    static thread_local vector<array<D,3>>CV;CV.clear();
    D gg=FIN?inv(q1.y0):q1.g,vv=FIN?q1.x*gg:q1.x;const double g0_=gg.c[0],v0_=vv.c[0];
    // 1-exp(-y sigma) and exp(-y)-exp(-y v) without cancellation; vm=v-1
    const D vm_=FIN?q1.xu*gg:q1.xu;auto one_s1=[&](double y){return sc(gg*psiT(sc(gg,y)),y);};auto s2_s3=[&](double y,const D&s2){return sc(s2*vm_*psiT(sc(vm_,y)),y);};
    auto addcv=[&](double y)->bool{D s1=expT(sc(gg,-y)),s2=D(0.),s3=expT(sc(vv,-y));s2.c[0]=exp(-y);s2.r=1e-15*s2.c[0]+1e-300;D o1(1.);
         D a=one_s1(y)+sc(s3,6),b=s1-s2,c_=s2_s3(y,s2),ap=gg*s1-sc(vv*s3,6),bp=s2-gg*s1,cp=vv*s3-s2;D w0=b*cp-c_*bp,w1=c_*ap-a*cp,w2=a*bp-b*ap;I g0=w0.rng();if(!(g0.lo()>0||g0.h<0))return false;if(g0.h<0){w0=-w0;w1=-w1;w2=-w2;}CV.push_back({w0,w1,w2});return true;};
    // the tangent that cuts off the point t (floating point)
    auto besty=[&](const double*t,double&val){double by=0;val=0;const double ymx=280;for(int k=0;k<=120;k++){double y=.01*pow(1.09,k);if(y>ymx)break;double s1=exp(-y*g0_),s2=exp(-y),s3=exp(-y*v0_),a=-expm1(-y*g0_)+6*s3,b=s1-s2,c_=-s2*expm1(-y*(v0_-1)),ap=g0_*s1-6*v0_*s3,bp=s2-g0_*s1,cp=v0_*s3-s2,w0=b*cp-c_*bp,w1=c_*ap-a*cp,w2=a*bp-b*ap,sg=w0>0?1:-1,z=sg*(w0*t[0]+w1*t[1]+w2*t[2])/(fabs(w0*t[0])+fabs(w1*t[1])+fabs(w2*t[2])+1e-300);if(z<val){val=z;by=y;}}return by;};
    D PT_,RT_;{const D&a=Y[2],&b=Y[3];D o(1.),r;switch(chart){case 0:r=a;PT_=a*b;break;case 1:PT_=a;r=a*b;break;case 2:r=o-a;PT_=a*b;break;case 3:PT_=a;r=o-a*b;break;case 4:PT_=o-a;r=b;break;default:PT_=o-a;r=o-b;}RT_=(o-PT_)*r;}
    auto compose=[&](const array<vector<TM>,3>&w,const OF&of,D*o,int dfac){int mn[5]={1<<20,1<<20,1<<20,1<<20,1<<20};for(int c=0;c<3;c++)for(auto&t:w[c])for(int m=0;m<5;m++)mn[m]=min(mn[m],t.f.e[m]+THC[of.t][c]*MM[3][m]+of.o[c][m]);
      for(int c=0;c<3;c++){D r(0.);for(auto&t:w[c]){D y=t.v;for(int m=0;m<5;m++){int e=t.f.e[m]+THC[of.t][c]*MM[3][m]+of.o[c][m]-mn[m];if(e)y=y*pwx(m,e);}r=r+y;}if(dfac&&c==1)r=r*(D(1.)+sc(PT_,5));if(dfac&&c==2)r=r*(D(6.)-sc(RT_,5));o[c]=r;}};
    // divide a row by the absolute value of one of its entries (a positive function on the box)
    auto normal=[&](D*w){double mx=1e-300,e0=0;for(int c=0;c<3;c++){mx=max(mx,fabs(w[c].c[0]));e0=max(e0,w[c].dev());}int bc=-1;double best=e0/mx;D nw[3];for(int p=0;p<3;p++){double cp=w[p].c[0];if(!(w[p].dev()<.9*fabs(cp))||fabs(cp)<.03*mx)continue;D iv_=inv(cp>0?w[p]:-w[p]);D z[3];double e=0,m1=1;for(int c=0;c<3;c++){z[c]=c==p?D(cp>0?1.:-1.):w[c]*iv_;e=max(e,z[c].dev());m1=max(m1,fabs(z[c].c[0]));}if(e/m1<best){best=e/m1;bc=p;for(int c=0;c<3;c++)nw[c]=z[c];}}if(bc>=0)for(int c=0;c<3;c++)w[c]=nw[c];};
    // Boxes away from the zero sets of the coordinates: the same rows, summed directly.  Positions in the order of the exponents; GA[p][q]=sigma_p-sigma_q (p>q);
    // PQ[k][t][c]: GA[t][k] times the value difference of the pair at the vertex c; WS[s][k]: product of the differences to the removed exponents.
    const bool direct=!ztouch&&FASTR;static thread_local D GA[10][10],PQ[10][10][3],PV1[10][10][3],WS[24][10];static thread_local bool hp[10][10];const int ns2=ST2.size();
    if(direct){static const int o0[5]={0,0,0,0,0};auto mon=[&](const F4&f)->D{D y(1.);bool one_=true;for(int m=0;m<5;m++)if(f.e[m]){if(one_)y=pwx(m,f.e[m]);else y=y*pwx(m,f.e[m]);one_=false;}return y;};
      for(int p=0;p<10;p++)for(int q=0;q<p;q++){G z=Sd(q1,ord[p],ord[q]);GA[p][q]=z.e0||z.e1?z.v*mon(conv(z.e0,z.e1,0,0,0,o0)):z.v;}
      const D*LL[3]={&A,&B_,&C_};D SU[10][10][3];bool hs[10][10][3]={};for(size_t z=0;z<TT.t.size();){const PT&t=TT.t[z];D s_=pv[z];size_t y=z+1;while(y<TT.t.size()&&TT.t[y].a==t.a&&TT.t[y].b==t.b&&TT.t[y].c==t.c&&TT.t[y].L==t.L)s_=s_+pv[y++];int l=SEP?t.L:0;s_=s_*(*LL[t.L]);F4 f=conv(SEP?EL[l][0]:0,SEP?EL[l][1]:0,SEP?EL[l][2]:0,TT.E3[t.a][t.b][t.c][l],TT.E4[t.a][t.b][t.c][l],o0);bool nz=false;for(int m=0;m<5;m++)if(f.e[m])nz=true;if(nz)s_=s_*mon(f);
        if(hs[t.a][t.b][t.c])SU[t.a][t.b][t.c]=SU[t.a][t.b][t.c]+s_;else{SU[t.a][t.b][t.c]=s_;hs[t.a][t.b][t.c]=true;}z=y;}
      for(int k=0;k<10;k++)for(int t=k+1;t<10;t++){int a=ord[k],b=ord[t];bool sw=a>b;if(sw)swap(a,b);hp[k][t]=TT.has[a][b];if(hp[k][t])for(int c=0;c<3;c++){D y=hs[a][b][c]?SU[a][b][c]:D(0.);PV1[k][t][c]=sw?y:-y;PQ[k][t][c]=GA[t][k]*PV1[k][t][c];}}
      for(int s=0;s<ns2;s++){auto[i,j]=ST2[s];for(int k=i;k<=j;k++){D w(1.);bool one_=true;for(int t=0;t<10;t++)if(t<i||t>j){const D&g_=t>j?GA[t][k]:GA[k][t];if(one_)w=g_;else w=w*g_;one_=false;}WS[s][k]=w;}}}
    auto drow=[&](int s,const D*ek,D*o){auto[i,j]=ST2[s];if(j==i+1){for(int c=0;c<3;c++)o[c]=hp[i][j]?PV1[i][j][c]:D(0.);return;}D w[10];for(int k=i;k<=j;k++)w[k]=ek&&k?WS[s][k]*ek[k]:WS[s][k];for(int c=0;c<3;c++){D r(0.);for(int k=i;k<j;k++){D q(0.);for(int t=k+1;t<=j;t++)if(hp[k][t])q=q+w[t]*PQ[k][t][c];r=r+q*w[k];}o[c]=r;}};
    struct Block{double c;vector<array<vector<TM>,3>>tm;vector<D>ek;};vector<Block>BL;vector<pair<double,int>>CVR;
    // rows at the time w1=c/u: the weights get the factors exp(-c sigma/u)
    const bool tiny=!FIN&&g0_<TNY;int curme=0,pv_=0;bool half=false;D ND,MD;map<pair<int,double>,array<double,90>>TBC;map<double,Block>BC;auto mkblock=[&](double c)->Block{Block b;b.c=c;if(direct&&!curme){D gx=FIN?gg:D(1.);b.ek.resize(10);for(int k=1;k<10;k++)b.ek[k]=expT(sc(GA[k][0]*gx,-c));return b;}b.tm.resize(nr+1);double om2[10];for(int a=0;a<10;a++)om2[a]=omc[a]*exp(-c*(OC[a]*g0_+UC[a]+XC[a]*v0_));pickref(ord,ST2,q1,om2);D gx=FIN?gg:D(1.);if(curme)rowsN(chart,ord,ST2,q1,X,Y[2],Y[3],A,B_,C_,b.tm,&gx,c,pv_);else rows(TT,pv,ord,ST2,q1,A,B_,C_,b.tm,&gx,c);return b;};
    for(int me=tiny&&B.dep>DN_?1:0;me<(B.dep>DN_+(ztouch||tiny?0:12)?(PIV&&!FIN&&B.dep>DN_+PIV?4:2):1)&&!all;me++){
     // me=2,3: the rows in the other coordinates of the cone (rowsN); both halves are needed
     if(me==3&&!half)break;
     if(me){BL.clear();BC.clear();curme=1;}pv_=me==2?1:me==3?-1:0;
     if(!me){if(!direct)rows(TT,pv,ord,ST,q1,A,B_,C_,TMs);}else rowsN(chart,ord,ST,q1,X,Y[2],Y[3],A,B_,C_,TMs,0,0,pv_);
     if(pv_){auto val=[&](const H&h){D r=h.v;for(int m=0;m<5;m++)if(h.e[m])r=r*pwx(m,h.e[m]);return r;};ND=val(NN_);MD=val(PM_);}
     int thl[64],nth=1;thl[0]=0;
     if(ztouch){nth=0;bool x4=chart==0||chart==2;for(int z=0;z<(int)OFS.size();z++)if(z==0||z>4||x4)if(B.dep>12||z<=1)thl[nth++]=z;double sc_[64];double lc[5];for(int m=0;m<5;m++)lc[m]=log(max(cen[m],1e-300));
      if(nth>1){for(int z=0;z<nth;z++){const OF&of=OFS[thl[z]];double ov[72][3];for(int s=0;s<nr;s++){int mn[5]={1<<20,1<<20,1<<20,1<<20,1<<20};for(int c=0;c<3;c++)for(auto&t:TMs[s][c])for(int m=0;m<5;m++)mn[m]=min(mn[m],t.f.e[m]+THC[of.t][c]*MM[3][m]+of.o[c][m]);
         double ms=1e-300;for(int c=0;c<3;c++){ov[s][c]=0;for(auto&t:TMs[s][c]){double lw=0;for(int m=0;m<5;m++){int e=t.f.e[m]+THC[of.t][c]*MM[3][m]+of.o[c][m]-mn[m];if(e)lw+=e*lc[m];}double y=lw?t.v.c[0]*exp(lw):t.v.c[0];ov[s][c]+=y;ms+=fabs(y);}}for(int c=0;c<3;c++)ov[s][c]/=ms;}
        double bs=1;for(auto&P:PP){double m=-1;for(auto&pt:P.pat){int id[3];double lam[3],g_[8][3];int n=pt.size();for(int i=0;i<n;i++)for(int j=0;j<3;j++)g_[i][j]=pt[i][1]*ov[pt[i][0]][j];m=max(m,game(n,g_,id,lam));if(m>bs)break;}bs=min(bs,m);}sc_[thl[z]]=bs;}
       stable_sort(thl,thl+nth,[&](int a,int b){return sc_[a]<sc_[b];});nth=min(nth,B.dep>=TD?nth:TI);}}
     for(int mm=PM>0;mm>=(PM==1||(PM==3&&!ztouch));mm--)for(int am=ARC==1||(ARC==2&&tiny&&B.dep>=ARV&&mm);am<=(ARC==1||(ARC==2&&mm==1&&(ztouch?B.dep>=ARD:B.dep>=ARD+6)))&&!all;am++)for(int uu=UU&&mm?0:1;uu<2&&!all;uu++)for(int ti=0;ti<nth&&!all;ti++){struct TS_{int k;bool&a;double t;TS_(int k_,bool&a_):k(k_),a(a_),t(TT_::now()){}~TS_(){TSA[k][0]+=TT_::now()-t;TSA[k][1]++;TSA[k][2]+=a;}}ts_(me*8+am*4+uu*2+mm,all);int th=thl[ti];const OF&of=OFS[th];
       D tau[3];bool tau1[3];for(int c=0;c<3;c++){D t(1.);for(int m=0;m<5;m++){int e=THC[of.t][c]*MM[3][m]+of.o[c][m];if(e)t=t*pwx(m,e);}if(me==1&&c==1)t=t*(D(1.)+sc(PT_,5));if(me==1&&c==2)t=t*(D(6.)-sc(RT_,5));tau[c]=t;tau1[c]=true;for(int z=0;z<NC;z++)if(t.c[z]!=(z==0))tau1[c]=false;if(t.r!=0)tau1[c]=false;}
      for(int s=0;s<nr;s++){if(direct&&!me){drow(s,0,RW[s]);for(int c=0;c<3;c++)if(!tau1[c])RW[s][c]=RW[s][c]*tau[c];}else compose(TMs[s],of,RW[s],0);}
      // the coordinates of the cone are multiplied by powers of the box coordinates (1 at the centre), such that the ratios of the entries of the rows vary little
      D ext[3];bool he[3]={false,false,false};if(CSC){for(int c=1;c<3;c++){D lg_(0.);for(int m=0;m<NV;m++){if(!(B.l[m]>.3*B.h[m]))continue;double q_[72];int n=0;for(int s=0;s<nr;s++){const D&a=RW[s][0],&b=RW[s][c];if(!(a.dev()<CSF*fabs(a.c[0]))||!(b.dev()<CSF*fabs(b.c[0])))continue;double w=X[m].c[1+m];if(w>0)q_[n++]=(a.c[1+m]/a.c[0]-b.c[1+m]/b.c[0])*cen[m]/w;}if(n<3)continue;nth_element(q_,q_+n/2,q_+n);double q=q_[n/2];if(getenv("PQ")){printf("q me%d c%d m%d:",me,c,m);for(int z=0;z<n;z++)printf(" %.2f",q_[z]);printf(" -> %.2f\n",q);}if(fabs(q)<.05)continue;q=max(-6.,min(6.,q));lg_=lg_+sc(log(sc(X[m],1/cen[m])),q);he[c]=true;}if(he[c]){ext[c]=expT(lg_);if(!(ext[c].r<INFINITY)||!(ext[c].rng().lo()>0)){he[c]=false;continue;}tau[c]=tau[c]*ext[c];tau1[c]=false;}}}
      auto exr=[&](D*w){for(int c=1;c<3;c++)if(he[c])w[c]=w[c]*ext[c];};
      for(int s=0;s<nr;s++){exr(RW[s]);double mx=1e-300;for(int c=0;c<3;c++)mx=max(mx,fabs(RW[s][c].c[0]));for(int m=0;m<5;m++){sen[s][m]=0;if(m<NV)for(int c=0;c<3;c++)sen[s][m]=max(sen[s][m],fabs(RW[s][c].c[1+m])/mx);}normal(RW[s]);}

      double tw0=TT_::now();double cs[3]={1e-300,1e-300,1e-300};int tot=nr,nodes=0;
      static const double EFL=getenv("EFL")?atof(getenv("EFL")):1e-15;static const double EFA=getenv("EFA")?atof(getenv("EFA")):1e-300;
      auto scal=[&](int r){S1[r]=1e-300;for(int j=0;j<3;j++)S1[r]=max(S1[r],fabs(RW[r][j].c[0])+(RW[r][j].r<INFINITY?RW[r][j].dev():0.));for(int j=0;j<3;j++){G0[r][j]=RW[r][j].c[0]/S1[r];E0[r][j]=min(1e30,RW[r][j].dev()/S1[r]*(1+1e-9)+EFL*fabs(G0[r][j])+EFA);if(r<nr)cs[j]=max(cs[j],fabs(G0[r][j]));}};
      for(int r=0;r<nr;r++)scal(r);
      auto addrow=[&](const array<D,3>&w0){int r=tot++;array<D,3>w=w0;if(pv_){D w2=w0[2]*(D(6.)-sc(RT_,5));w[0]=w0[0]*ND+w2*MD;w[1]=w0[1]*(D(1.)+sc(PT_,5));w[2]=pv_>0?-w2:w2;}for(int j=0;j<3;j++)RW[r][j]=w[j]*tau[j];for(int m=0;m<5;m++){sen[r][m]=0;if(m<NV)for(int j=0;j<3;j++)sen[r][m]=max(sen[r][m],fabs(RW[r][j].c[1+m]));}scal(r);return r;};
      auto ho=[&](int id,double*h){int r=id>>1;for(int j=0;j<3;j++)h[j]=((id&1?-1:1)*G0[r][j]+E0[r][j])/cs[j];};
      // rigorous: the constraints ids[0..k-1] (weak inequalities) have no common point in the triangle
      double fim[5]={},fiw=0; // shares of the coordinates in the errors of the checks that failed
      double lastE[5]={};struct SB{array<double,5>z,h;bool full;};const SB SB0{{0,0,0,0,0},{1,1,1,1,1},true};
      // the polynomial t on the part z+h*[-1,1] of the box, as a polynomial on [-1,1]^NV
      struct RE_{int a,b,m;unsigned char p[5];};static thread_local vector<RE_>REL;if(REL.empty())for(int a=0;a<NC;a++)for(int b=0;b<NC;b++){bool g_=true;int c_=1;RE_ q{a,b,0,{0,0,0,0,0}};for(int m=0;m<NV;m++){int n_=EX[a][m],k_=EX[b][m];if(k_>n_){g_=false;break;}q.p[m]=n_-k_;static const int BI[4][4]={{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};c_*=BI[n_][k_];}if(!g_)continue;q.m=c_;REL.push_back(q);}
      static thread_local vector<double>rf;static thread_local SB rfb;if(rf.empty()){rf.resize(REL.size());rfb.full=true;}
      auto setsb=[&](const SB&b){if(b.full||(!rfb.full&&rfb.z==b.z&&rfb.h==b.h))return;rfb=b;for(size_t i=0;i<REL.size();i++){double v=REL[i].m;for(int m=0;m<NV;m++){for(int w=0;w<REL[i].p[m];w++)v*=b.z[m];for(int w=0;w<EX[REL[i].b][m];w++)v*=b.h[m];}rf[i]=v;}};
      auto restr=[&](const D&t,const SB&b)->D{if(b.full||!(t.r<INFINITY))return t;D o(0.);double s=0;for(size_t i=0;i<REL.size();i++)o.c[REL[i].b]+=t.c[REL[i].a]*rf[i];for(int z=0;z<NC;z++)s+=fabs(t.c[z]);o.r=t.r+2e-14*s;return o;};
      double cw[3]={1,1,1}; // sizes of the barycentric coordinates in the polygon at hand (for the choice of the multipliers only)
      auto setcw=[&](const Poly&P){for(int j=0;j<3;j++){cw[j]=0;for(int i=0;i<P.n;i++)cw[j]=max(cw[j],P.t[i][j]);cw[j]=max(cw[j],1e-200);}};
      auto verify_=[&](const int*ids,int k,const SB*sb,double ef)->bool{const bool cen_=sb;if(sb)setsb(*sb);double g_[3][3];for(int i=0;i<k;i++)if(cen_){int r=ids[i]>>1;for(int j=0;j<3;j++){double e=ef>0?(sb->full?RW[r][j].dev():restr(RW[r][j],*sb).dev())/S1[r]:0;if(!(e<1e30))e=1e30;g_[i][j]=((ids[i]&1?-1:1)*(sb->full?G0[r][j]:restr(RW[r][j],*sb).c[0]/S1[r])+ef*e)/cs[j]*cw[j];}}else ho(ids[i],g_[i]);int i2[3];double lam[3];double nm[3]={1,1,1};if(sb)for(int i=0;i<k;i++){double m=0;for(int j=0;j<3;j++)m=max(m,fabs(g_[i][j]));if(m>0){nm[i]=m;for(int j=0;j<3;j++)g_[i][j]/=m;}}if(!(game(k,g_,i2,lam)<0))return false;if(sb)for(int i=0;i<3;i++)if(lam[i]>0)lam[i]/=nm[i2[i]];
        D t[3],F[3][3];int na=0;double l0[3];for(int i=0;i<3;i++)if(lam[i]>0){int r=ids[i2[i]]>>1;for(int j=0;j<3;j++)F[na][j]=sc(sb?restr(RW[r][j],*sb):RW[r][j],(ids[i2[i]]&1?-1:1)/S1[r]);l0[na++]=lam[i];}
        bool ok_=true,li=true;for(int j=0;j<3;j++){t[j]=D(0.);for(int i=0;i<na;i++)t[j]=t[j]+sc(F[i][j],l0[i]);if(!(t[j].rng().h<0))ok_=false;if(!(t[j].c[0]<0)||!(t[j].r<-2*t[j].c[0]))li=false;}if(ok_)return true;if(!li||na<2||LAMP<1){if(sb)for(int j=0;j<3;j++)if(t[j].c[0]<1e200)for(int m=0;m<NV;m++)for(int z=1;z<NC;z++)if(EX[z][m])lastE[m]+=fabs(t[j].c[z])+1e-30;return false;}
        // multipliers that are polynomials in the coordinates: degree by degree the terms of the combination are made small (weighted least squares, in floating
        // point); then the signs of the multipliers and of the combination are checked rigorously
        double M_[3][3]={},Iv[3][3];for(int a=0;a<na;a++)for(int b=0;b<na;b++){for(int j=0;j<3;j++)M_[a][b]+=F[a][j].c[0]*F[b][j].c[0]*l0[a]*l0[b]/(t[j].c[0]*t[j].c[0]);if(a==b)M_[a][b]+=LEPS;}for(int a=na;a<3;a++)M_[a][a]=1;
        {auto&m=M_;double d=m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]);for(int a=0;a<3;a++)for(int b=0;b<3;b++){int a1=(a+1)%3,a2=(a+2)%3,b1=(b+1)%3,b2=(b+2)%3;Iv[b][a]=(m[a1][b1]*m[a2][b2]-m[a1][b2]*m[a2][b1])/d;}}
        D L[3];for(int i=0;i<na;i++)L[i]=D(l0[i]);const int lim[4]={1,O2,O3,NC};
        for(int dg=0;dg<LAMP;dg++){for(int a=0;a<na;a++){double W_[3]={};for(int j=0;j<3;j++)for(int b=0;b<na;b++)W_[j]-=l0[a]*Iv[a][b]*F[b][j].c[0]*l0[b]/(t[j].c[0]*t[j].c[0]);for(int z=lim[dg];z<lim[dg+1];z++)L[a].c[z]=W_[0]*t[0].c[z]+W_[1]*t[1].c[z]+W_[2]*t[2].c[z];}
          {double f_=1;for(int i=0;i<na;i++){double q_=0;for(int z=1;z<NC;z++)q_+=fabs(L[i].c[z]);if(q_>.98*l0[i])f_=min(f_,.98*l0[i]/q_);}if(f_<1)for(int i=0;i<na;i++)for(int z=1;z<NC;z++)L[i].c[z]*=f_;}ok_=true;for(int i=0;i<na;i++)if(!(L[i].rng().lo()>=0))return false;for(int j=0;j<3;j++){t[j]=D(0.);for(int i=0;i<na;i++)t[j]=t[j]+L[i]*F[i][j];if(!(t[j].rng().h<0))ok_=false;}if(ok_)return true;}
        if(cen_){for(int j=0;j<3;j++){double e[5]={},q_=0,cv=-t[j].c[0];double ab[NC];for(int z=0;z<NC;z++)ab[z]=fabs(t[j].c[z]);for(int m=0;m<NV;m++){double v=0;for(int z=0;z<NC;z++)v+=ab[z]*EW[m][z];e[m]=v;q_+=v;}double T_=q_+t[j].r;if(!(T_>.9*cv)||!(q_>0))continue;double w=min(1.,20*cv/T_);for(int m=0;m<NV;m++)fim[m]+=w*e[m]/q_;fiw+=w;for(int m=0;m<NV;m++)lastE[m]+=w*e[m]/q_;}}
        return false;};
      // the multipliers are chosen for the largest values of the entries, for the centre values, and in between
      static const int VM=env("VM",3);auto verify=[&](const int*ids,int k,const SB*sb=0)->bool{if(!sb)return verify_(ids,k,sb,0);if((VM&1)&&verify_(ids,k,sb,1))return true;if(verify_(ids,k,sb,0))return true;return (VM&2)&&verify_(ids,k,sb,.5);};
      const int CDe=B.dep<18?C1:B.dep<26?C2:CD;const int MAXR=240,MAXA=300,LV=B.dep>=(tiny?ARV:36)?ARL:min(ARL,1);const bool cm=mm;
      // value of a Taylor polynomial at the point e of the box [-1,1]^NV (floating point)
      struct MV{array<double,5>e;double w[NC];};static thread_local MV mvc[4];static thread_local int mvn=0;static thread_local bool mvi=false;if(!mvi){for(auto&z:mvc)z.e={9,9,9,9,9};mvi=true;}
      auto monv=[&](const array<double,5>&e)->const double*{for(auto&z:mvc)if(z.e==e)return z.w;MV&q=mvc[mvn=(mvn+1)&3];q.e=e;q.w[0]=1;for(int m=0;m<NV;m++)q.w[1+m]=e[m];for(int a=0;a<NV;a++)for(int b=a;b<NV;b++)q.w[I2[a][b]]=e[a]*e[b];for(int a=0;a<NV;a++)for(int b=0;b<N2;b++)q.w[I3[a][b]]=e[a]*q.w[O2+b];return q.w;};
      auto dot_=[&](const D&t,const double*w){double s=0;for(int z=0;z<NC;z++)s+=t.c[z]*w[z];return s;};
      auto evp=[&](const D&t,const array<double,5>&e){return dot_(t,monv(e));};
      struct Node{Poly P,Pc;bool ce;array<double,5>xi;SB sb;int sd;unsigned char st[NB+1][24];unsigned char ok[NB+1][24];int dep;vector<int>cons;};
      int bk[NB];double fcv=0;bool usedsplit=false;Node lastn;bool hl=false;int whyf=0;vector<int>lasta;
      auto addblock=[&](int b){bk[b]=tot;for(int s=0;s<=nr;s++){if(direct&&!me){drow(s,BL[b].ek.data(),RW[tot]);for(int c=0;c<3;c++)if(!tau1[c])RW[tot][c]=RW[tot][c]*tau[c];}else{compose(BL[b].tm[s],of,RW[tot],0);exr(RW[tot]);}double mx=1e-300;for(int c=0;c<3;c++)mx=max(mx,fabs(RW[tot][c].c[0]));for(int m=0;m<5;m++){sen[tot][m]=0;if(m<NV)for(int c=0;c<3;c++)sen[tot][m]=max(sen[tot][m],fabs(RW[tot][c].c[1+m])/mx);}normal(RW[tot]);scal(tot);tot++;}};
      auto rowid=[&](int b,int s){return b?bk[b-1]+s:s;};
      // (Pc: the polygon of the centre values without errors.  When it is empty, the same three constraints are tried on the box: errors of the rows may cancel.)
      // (cm) the row r, scaled, at the reference point of the node
      // entries of a row whose sign is not known on the box: their error is always taken into account
      static const double UND=getenv("UND")?atof(getenv("UND")):2;auto und=[&](int r,int j)->double{double d=E0[r][j];return uu&&UND*d>fabs(G0[r][j])?d:0;};
      auto gat=[&](const Node&N,int r,double*h){bool z=true;for(int m=0;m<NV;m++)if(N.xi[m]!=0)z=false;for(int j=0;j<3;j++)h[j]=z?G0[r][j]:evp(RW[r][j],N.xi)/S1[r];};
      // (cm) the polygon is empty at the reference point but this could not be verified on the box: look for a point of the box where it is not empty
      auto moveref=[&](Node&N,const int*ids,int k,const double*ts)->bool{double g_[3][3];for(int i=0;i<k;i++){gat(N,ids[i]>>1,g_[i]);for(int j=0;j<3;j++)g_[i][j]*=(ids[i]&1?-1:1)/cs[j];}int i2[3];double lam[3];game(k,g_,i2,lam);double d[5]={};
         {double sm[NC]={};for(int i=0;i<3;i++)if(lam[i]>0){int id=ids[i2[i]],r=id>>1;for(int j=0;j<3;j++){double k_=lam[i]*(id&1?-1:1)*ts[j]/S1[r]/cs[j];for(int z=0;z<NC;z++)sm[z]+=k_*RW[r][j].c[z];}}for(int m=0;m<NV;m++){auto e=N.xi,f=N.xi;e[m]+=.1;f[m]-=.1;const double*we=monv(e);for(int z=0;z<NC;z++)d[m]+=sm[z]*we[z];const double*wf=monv(f);for(int z=0;z<NC;z++)d[m]-=sm[z]*wf[z];}}
         double mxd=0;for(int m=0;m<NV;m++)mxd=max(mxd,fabs(d[m]));if(!(mxd>0))return false;
         auto tryx=[&](double al,Poly&Q,array<double,5>&e){for(int m=0;m<5;m++)e[m]=m<NV?max(N.sb.z[m]-N.sb.h[m],min(N.sb.z[m]+N.sb.h[m],N.xi[m]+N.sb.h[m]*al*(d[m]>0?1:-1)*min(1.,3*fabs(d[m])/mxd))):0;Node T;T.xi=e;polyinit(Q);int i3[3],k3;for(int id:N.cons){double h[3];gat(T,id>>1,h);for(int j=0;j<3;j++)h[j]*=(id&1?-1:1)/cs[j];if(polyclip(Q,h,id,i3,k3)<=0)return false;}return true;};
         Poly Q;array<double,5>e;for(double al:{.05,.1,.2,.35,.5,.75,1.,1.5,2.})if(tryx(al,Q,e)){Poly Q2;array<double,5>e2;if(tryx(al*1.4,Q2,e2)){N.P=Q2;N.xi=e2;}else{N.P=Q;N.xi=e;}return true;}return false;};
      // (cm) the constraint id together with the two constraints at the vertex of P where it is violated least; in slivers several vertices nearly tie, so all of these are tried
      static const int VQ=env("VQ",1),VR=env("VR",1);
      auto vtry=[&](const Node&N,const Poly&P,const double*v,int id,double sc_)->bool{int o[64],n=0;double vm=-1e300;for(int i=0;i<P.n;i++)vm=max(vm,v[i]);for(int i=0;i<P.n;i++)if(vm-v[i]<=1e-6*sc_)o[n++]=i;sort(o,o+n,[&](int a,int b){return v[a]>v[b];});
        // first the cheap check at all of these vertices, then the multipliers that let errors cancel at the best of them
        for(int ps=0;ps<2;ps++)for(int w=0;w<n&&w<(ps?VQ:6);w++){int i=o[w],ids[3],k=0;ids[k++]=id;if(P.a[i]>=0)ids[k++]=P.a[i];if(P.b[i]>=0&&P.b[i]!=P.a[i])ids[k++]=P.b[i];auto vf=[&]()->bool{return ps?verify_(ids,k,&N.sb,0)||((VM&2)&&verify_(ids,k,&N.sb,.5)):verify_(ids,k,&N.sb,1);};
          cw[0]=cw[1]=cw[2]=1;if(vf())return true;if(am&&!(ps&&VR>1)){setcw(P);if(vf())return true;if(ps&&VR)continue;bool df=false;for(int j=0;j<3;j++)if(P.t[i][j]>0&&P.t[i][j]<.01*cw[j]){cw[j]=P.t[i][j];df=true;}if(df&&vf())return true;}}return false;};
      // size of the terms of a row at the vertex where it is largest
      auto szv=[&](const Poly&P,const double*h,const double*v)->double{int b=0;for(int i=1;i<P.n;i++)if(v[i]>v[b])b=i;return P.n?fabs(h[0]*P.t[b][0])+fabs(h[1]*P.t[b][1])+fabs(h[2]*P.t[b][2]):0;};
      auto cut=[&](Node&N,int id)->int{double h[3];int ids[3],k=0;if(cm){gat(N,id>>1,h);for(int j=0;j<3;j++)h[j]=(h[j]*(id&1?-1:1)+und(id>>1,j))/cs[j];Poly O=N.P;int q=polyclip(N.P,h,id,ids,k);if(q>=0)N.cons.push_back(id);if(q==0){ids[k++]=id;for(auto&z:lastE)z=0;{double vv_[64];for(int i=0;i<O.n;i++)vv_[i]=h[0]*O.t[i][0]+h[1]*O.t[i][1]+h[2]*O.t[i][2];if(vtry(N,O,vv_,id,szv(O,h,vv_)))return 0;}
          // the polygon of the rows enlarged by (a part of) their errors: when it is empty, it gives three constraints for the check
          static const int LSC=env("LSC",1);if(LSC)for(double ef:{1.,.6,.3}){Poly Q;polyinit(Q);int i3[3],k3=0;for(int i2:N.cons){double h3[3];int r=i2>>1;gat(N,r,h3);for(int j=0;j<3;j++)h3[j]=(h3[j]*(i2&1?-1:1)+ef*E0[r][j])/cs[j];int q3=polyclip(Q,h3,i2,i3,k3);if(q3<0)break;if(q3==0){i3[k3++]=i2;cw[0]=cw[1]=cw[2]=1;if(verify(i3,k3,&N.sb))return 0;setcw(O);if(verify(i3,k3,&N.sb))return 0;break;}}}
          int mx=0;double vm=-1e300;for(int i=0;i<O.n;i++){double v=h[0]*O.t[i][0]+h[1]*O.t[i][1]+h[2]*O.t[i][2];if(v>vm)vm=v,mx=i;}if(N.xi!=N.sb.z){Node T;T.xi=N.sb.z;Poly Q;polyinit(Q);int i3[3],k3=0;bool em=false,bad=false;for(int i2:N.cons){double h3[3];gat(T,i2>>1,h3);for(int j=0;j<3;j++)h3[j]*=(i2&1?-1:1)/cs[j];int q3=polyclip(Q,h3,i2,i3,k3);if(q3<0){bad=true;break;}if(q3==0){i3[k3++]=i2;em=true;break;}}if(em&&!bad&&verify(i3,k3,&N.sb))return 0;if(!em&&!bad){N.P=Q;N.xi=N.sb.z;return 1;}}
          if(moveref(N,ids,k,O.t[mx]))return 1;
          // the polygon is empty at the reference point, but not by one combination on the whole box: the box is halved for this check only
          if(EMD>0){function<int(const SB&,int)> er=[&](const SB&b,int d)->int{for(auto&z:lastE)z=0;Node T;T.xi=b.z;int i3[3],k3=0;bool em=false;for(double ef:{0.,1.,.5}){Poly Q;polyinit(Q);k3=0;em=false;for(int i2:N.cons){double h3[3];int r=i2>>1;gat(T,r,h3);for(int j=0;j<3;j++)h3[j]=(h3[j]*(i2&1?-1:1)+(ef>0?ef*E0[r][j]*pow(.7,EMD-d):und(r,j)))/cs[j];int q3=polyclip(Q,h3,i2,i3,k3);if(q3<0)return -1;if(q3==0){i3[k3++]=i2;em=true;break;}}
              if(!em){if(ef==0){N.P=Q;N.xi=b.z;return 1;}continue;}cw[0]=cw[1]=cw[2]=1;if(verify(i3,k3,&b))return 0;setcw(O);if(verify(i3,k3,&b))return 0;}
              if(d<=0)return -1;int m_=0;for(int z=1;z<NV;z++)if(lastE[z]>lastE[m_])m_=z;if(!(lastE[m_]>0))return -1;for(int sg:{-1,1}){SB c=b;c.full=false;c.h[m_]*=.5;c.z[m_]+=sg*c.h[m_];int q=er(c,d-1);if(q)return q;}return 0;};
            SB b0_=N.sb;for(auto&z:lastE)z=0;int q=er(b0_,EMD);if(q>=0)return q;}
if(SDM>0){N.P=O;return 2;}
          // nearly empty everywhere: go on with a small polygon near the vertex where the new constraint is violated least
          static const int NRX=env("NRX",0);static const double NRT=getenv("NRT")?atof(getenv("NRT")):.1;if((NRX&&!B.rl)||-vm>NRT*(fabs(h[0]*O.t[mx][0])+fabs(h[1]*O.t[mx][1])+fabs(h[2]*O.t[mx][2]))){if(getenv("WY")){printf("w5 me%d vm %.3g nh-rel %.2g",me,vm,-vm/(fabs(h[0]*O.t[mx][0])+fabs(h[1]*O.t[mx][1])+fabs(h[2]*O.t[mx][2])));for(int z=0;z<k;z++){int r=ids[z]>>1;printf(" | ");if(r<nr)printf("(%d,%d)",ST[r].first,ST[r].second);else{bool f_=false;for(int b=0;b<(int)BL.size();b++)if(r>=bk[b]&&r<=bk[b]+nr){printf("(%d,%d)@%.3g",ST2[r-bk[b]].first,ST2[r-bk[b]].second,BL[b].c);f_=true;}if(!f_)for(auto&q:CVR)if(q.second==r)printf("T%.4g",q.first);}printf("%c ",ids[z]&1?'-':'+');for(int j=0;j<3;j++)printf(" %.3g~%.2g",G0[r][j]*O.t[mx][j]/cs[j],RW[r][j].dev()/S1[r]*O.t[mx][j]/cs[j]);}puts("");}N.P=O;return -1;}double nh=fabs(h[0]*O.t[mx][0])+fabs(h[1]*O.t[mx][1])+fabs(h[2]*O.t[mx][2]),sh=1.5*max(0.,-vm)+1e-7*nh;for(int j=0;j<3;j++)h[j]+=sh;N.P=O;int k2=0,id2[3];return polyclip(N.P,h,id,id2,k2)>0?1:-1;}return q;}if(!N.ce){for(int j=0;j<3;j++)h[j]=(id&1?-1:1)*G0[id>>1][j]/cs[j];int q=polyclip(N.Pc,h,id,ids,k);if(q==0){N.ce=true;ids[k++]=id;if(verify(ids,k,&N.sb))return 0;}else if(q<0)N.ce=true;}k=0;ho(id,h);int q=polyclip(N.P,h,id,ids,k);if(q==0){ids[k++]=id;return verify(ids,k)?0:-1;}if(q>0)N.cons.push_back(id);return q;};
      // tangents of the curve through or near the vertices; 0 empty, 1 fine, -1 failure
      auto tang=[&](Node&N,int mxn)->int{for(int ad=0;ad<mxn&&tot<MAXR;ad++){double wv=0,wy=0;for(int i=0;i<N.P.n;i++){double t[3],val;for(int j=0;j<3;j++)t[j]=N.P.t[i][j]*tau[j].c[0]/cs[j];if(pv_){double z2=max(0.,MD.c[0]*t[0]-pv_*t[2]);t[0]*=ND.c[0];t[1]*=1+5*PT_.c[0];t[2]=z2*(6-5*RT_.c[0]);}double y=besty(t,val);if(val<wv){wv=val;wy=y;}}if(wv>-.01)return 1;int nc=-1;for(auto&z:CVR)if(z.first==wy)nc=z.second;if(nc>=0)return 1;if(!addcv(wy))return 1;int r=addrow(CV.back());CVR.push_back({wy,r});int q=cut(N,2*r);if(q!=1)return q;}return 1;};
      auto stat=[&](Node&N,int b){for(int s=0;s<nr+(b>0);s++){if(b&&ST2[s]==make_pair(2,3)){continue;}if(N.st[b][s]!=3)continue;int r=rowid(b,s);double lo=1e300,hi=-1e300;if(cm){if(N.ok[b][s]==3)continue;int il=0,ih=0;double gr[3],va[64];gat(N,r,gr);for(int i=0;i<N.P.n;i++){double g=0,e_=0;for(int j=0;j<3;j++){g+=gr[j]*N.P.t[i][j]/cs[j];e_+=und(r,j)*N.P.t[i][j]/cs[j];}va[i]=g;if(g-e_<lo)lo=g-e_,il=i;if(g+e_>hi)hi=g+e_,ih=i;}if(lo<=0&&hi>=0)continue;if(lo>0)for(int i=0;i<N.P.n;i++)va[i]=-va[i];double gh_[3]={gr[0]/cs[0],gr[1]/cs[1],gr[2]/cs[2]};const double sc_=szv(N.P,gh_,va);if(vtry(N,N.P,va,2*r+(lo>0?1:0),sc_)){N.st[b][s]=lo>0?1:2;N.ok[b][s]=1;}else{N.ok[b][s]=3;static const bool VY=getenv("VY");if(VY&&min(fabs(lo),fabs(hi))>1e-3){printf("vy me%d b%d (%d,%d) lo %.3g hi %.3g row",me,b,ST2[s].first,ST2[s].second,lo,hi);auto pr=[&](int r,int sg){for(int j=0;j<3;j++)printf(" %.4g~%.2g",sg*G0[r][j]/cs[j],RW[r][j].dev()/S1[r]/cs[j]);};pr(r,1);for(int i=0;i<N.P.n;i++){printf(" | v(%.3g %.3g %.3g) %d %d:",N.P.t[i][0],N.P.t[i][1],N.P.t[i][2],N.P.a[i],N.P.b[i]);if(N.P.b[i]>=0)pr(N.P.b[i]>>1,N.P.b[i]&1?-1:1);}puts("");}}continue;}for(int i=0;i<N.P.n;i++){double g=0,e=0;for(int j=0;j<3;j++){g+=G0[r][j]*N.P.t[i][j]/cs[j];e+=E0[r][j]*N.P.t[i][j]/cs[j];}lo=min(lo,g-e);hi=max(hi,g+e);}if(lo>0)N.st[b][s]=1;else if(hi<0)N.st[b][s]=2;}};
      // rigorous check of the signs that were read off from the polygon
      auto confirm=[&](Node&N,int b)->bool{bool good=true;for(int s=0;s<nr+(b>0);s++){if(N.st[b][s]==3||N.ok[b][s]||(b&&ST2[s]==make_pair(2,3)))continue;int id=2*rowid(b,s)+(N.st[b][s]==1?1:0);double h[3];ho(id,h);int mx=0;double vm=-1e300;for(int i=0;i<N.P.n;i++){double v=h[0]*N.P.t[i][0]+h[1]*N.P.t[i][1]+h[2]*N.P.t[i][2];if(v>vm){vm=v;mx=i;}}int ids[3],k=0;ids[k++]=id;if(N.P.a[mx]>=0)ids[k++]=N.P.a[mx];if(N.P.b[mx]>=0&&N.P.b[mx]!=N.P.a[mx])ids[k++]=N.P.b[mx];if(verify(ids,k)||verify(ids,k,&N.sb))N.ok[b][s]=1;else{N.st[b][s]=3;N.ok[b][s]=2;good=false;}}return good;};
      // the row (i,j) is a combination with positive coefficients of the rows (i,j-1) and (i+1,j): signs that follow from others; false: impossible signs
      auto prop=[&](unsigned char m[3][10])->bool{if(!SGP)return true;for(bool ch=true;ch;){ch=false;for(int i=0;i<2;i++)for(int j=i+2;j<10;j++){unsigned char&L=m[i][j-1],&R=m[i+1][j],&X=m[i][j];
        if(L!=3&&L==R){if(X==3){X=L;ch=true;}else if(X!=L)return false;}if(X!=3){if(L!=3&&L!=X&&R==3){R=X;ch=true;}if(R!=3&&R!=X&&L==3){L=X;ch=true;}}}}return true;};
      auto tab=[&](const Node&N,int b,int s23,unsigned char m[3][10])->bool{memset(m,3,30);for(int s=0;s<nr+(b>0);s++)if(!(b&&ST2[s]==make_pair(2,3)))m[ST2[s].first][ST2[s].second]=N.st[b][s];if(!b)m[0][9]=2;m[1][2]=2;m[0][1]=1;m[2][3]=s23;return prop(m);};
      int nbl=0,od[NB+4];auto order_=[&](){od[0]=0;for(int b=1;b<=nbl;b++)od[b]=b;sort(od+1,od+nbl+1,[&](int a,int b){return BL[a-1].c<BL[b-1].c;});od[nbl+1]=INFT;};order_();
      auto impossible=[&](const Node&N)->bool{unsigned char m[3][10];for(int z=1;z<=2;z++)if(N.st[0][s23i]&z){bool g_=true;for(int b=0;b<=nbl&&g_;b++)g_=tab(N,b,z,m);if(g_)return false;}return true;};
      auto minf=[&](int z,unsigned char m[3][10]){for(int j=0;j<10;j++){m[0][j]=1;m[1][j]=2;m[2][j]=z;}};
      auto mkch=[&](const Node&N,int z,CH&H)->bool{bool g_=true;for(int b=0;b<=nbl;b++)g_=tab(N,b,z,H.M[b])&&g_;minf(z,H.M[INFT]);for(int t=1;t<=nbl+1;t++)for(int u=0;u<t;u++)pairF(H,od[u],od[t]);return g_;};
      auto bound=[&](const Node&N)->int{int B_=0;static thread_local CH H;for(int z=1;z<=2;z++)if(N.st[0][s23i]&z){if(!mkch(N,z,H))continue;B_=max(B_,chain(H,nbl+1,od));if(B_>6)break;}return B_;};
      static thread_local array<double,5> SX[6];
      int SI=0,GP=-1;vector<char>*GM=0;auto choose1=[&](const Node&N)->double{array<double,5>xi=N.xi;if(SI)xi=SX[SI-1];auto E=[&](const D&d){return evp(d,xi);};const double YY[5]={E(Y[0]),E(Y[1]),E(Y[2]),E(Y[3]),E(Y[4])},ta[3]={E(tau[0]),E(tau[1]),E(tau[2])};const double g0_=E(gg),v0_=E(vv);long double t[3]={},S=0;for(int j=0;j<3;j++){for(int i=0;i<N.P.n;i++)t[j]+=N.P.t[i][j];t[j]*=ta[j]/cs[j];S+=t[j];}for(auto&z:t)z/=S;
          long double P_=E(PT_),R_=E(RT_),p2_=1-P_-R_;if(chart>=4){P_=1-YY[2];R_=YY[2]*(chart==4?YY[3]:1-YY[3]);p2_=YY[2]*(chart==4?1-YY[3]:YY[3]);}else if(chart>=2){long double s_=chart==2?YY[2]:(long double)YY[2]*YY[3];R_=(1-P_)*(1-s_);p2_=(1-P_)*s_;}
          long double k=1+5*(t[1]+t[2]),b=1+5*t[2],DD_=P_*k+p2_*b+R_,yy[2]={P_*k/DD_,1-R_/DD_},vv_[4][2]={{P_-yy[0],-R_+R_/DD_},{1-yy[0],R_/DD_},{-yy[0],R_/DD_},{-yy[0],-yy[1]}};long double pj[4]={.2L,P_,p2_,R_},sg[10],om[10],q[10];double AA=E(A),BB=E(B_),CC_=E(C_);
          if(!FIN){double a_=1;for(int l=1;l<3;l++){double f=pow(YY[0],EL[l][0])*pow(YY[1],EL[l][1])*pow(YY[4],EL[l][2]);(l==1?BB:CC_)*=f;}}else{BB*=pow(YY[1],EL[1][1]);CC_*=pow(YY[1],EL[2][1]);}
          for(int a=0;a<10;a++){int i=OI[a][0],j=OI[a][1];om[a]=pj[i]*pj[j]*(i==j?1:2);q[a]=AA*vv_[i][0]*vv_[j][0]+BB*(vv_[i][0]*vv_[j][1]+vv_[i][1]*vv_[j][0])+CC_*vv_[i][1]*vv_[j][1];sg[a]=OC[a]*g0_+UC[a]+XC[a]*v0_;}
          // rows at the three corners of the triangle, in floating point; then signs over the polygon shrunk by fc towards its centroid
          long double qv[3][10];for(int h=0;h<3;h++){long double k=h?6:1,b=h==2?6:1,D_=P_*k+p2_*b+R_,y0=P_*k/D_,y1=1-R_/D_,V[4][2]={{P_-y0,-R_+R_/D_},{1-y0,R_/D_},{-y0,R_/D_},{-y0,-y1}};for(int a=0;a<10;a++){int i=OI[a][0],j=OI[a][1];qv[h][a]=D_*(AA*V[i][0]*V[j][0]+BB*(V[i][0]*V[j][1]+V[i][1]*V[j][0])+CC_*V[i][1]*V[j][1]);}}
          double pt[64][3];int np_=N.P.n;for(int i=0;i<np_;i++){double S_=0;for(int j=0;j<3;j++)S_+=pt[i][j]=N.P.t[i][j]*ta[j]/cs[j];for(int j=0;j<3;j++)pt[i][j]/=S_;}
          double pr_[3][10][10];for(int i=0;i<3;i++)for(int j=i+1;j<10;j++)for(int k=i;k<=j;k++){double p=1;for(int z=0;z<10;z++)if(z<i||z>j)p*=fabsl(sg[ord[z]]-sg[ord[k]]);pr_[i][j][k]=p;}
          // for large ratios the terms of these sums cancel: then the formulas without cancellation are used
          const bool qd=!FIN&&(pv_||g0_<1e-3);static thread_local vector<array<vector<fl::TM>,3>>flo;fl::D fx[5],fA,fB,fC;for(int z=0;z<5;z++)fx[z]=fl::D(E(X[z]));fl::Rate fq=fl::mapux(rg,fl::D(YY[0]),fl::D(YY[1]));if(qd){fl::logs(fq,fl::D(YY[4]),fA,fB,fC);flo.resize(ST2.size());}
          bool xi0=true;if(!SI)for(double z:N.xi)if(z!=0)xi0=false;auto tablef=[&](double c,double rw[3][10][3]){if(xi0){auto it=TBC.find({pv_+4*SI,c});if(it!=TBC.end()){memcpy(rw,&it->second,sizeof(double)*90);return;}}const fl::D o1(1.);fl::rowsN(chart,ord,ST2,fq,fx,fl::D(YY[2]),fl::D(YY[3]),fA,fB,fC,flo,c>0?&o1:0,c,pv_);for(int s=0;s<ns2;s++){long double w[3],mx=0;for(int h=0;h<3;h++){w[h]=0;for(auto&t:flo[s][h]){long double y=t.v.c[0];for(int z=0;z<5;z++)for(int e=0;e<t.f.e[z];e++)y*=fx[z].c[0];w[h]+=y;}if(h&&!pv_)w[h]/=h==1?(double)(1+5*P_):(double)(6-5*R_);mx=max(mx,fabsl(w[h]));}for(int h=0;h<3;h++)rw[ST2[s].first][ST2[s].second][h]=mx>0?w[h]/mx:0;}if(xi0)memcpy(&TBC[{pv_+4*SI,c}],rw,sizeof(double)*90);};
          auto table=[&](double c,double rw[3][10][3]){if(qd){tablef(c,rw);return;}double w0[10];for(int a=0;a<10;a++)w0[a]=om[a]*exp(-c*(double)sg[a]);for(int i=0;i<3;i++)for(int j=i+1;j<10;j++){double W_[10],s0=0,s1_=0;for(int k=i;k<=j;k++){W_[k]=w0[ord[k]]*pr_[i][j][k];s0+=W_[k];s1_+=W_[k]*(double)sg[ord[k]];}for(int h=0;h<3;h++){double r=0;for(int k=i;k<=j;k++)r-=W_[k]*((double)sg[ord[k]]-s1_/s0)*(double)(qv[h][ord[k]]-qv[h][ord[i]]);rw[i][j][h]=r;}}};
          double eta[3][10]={};for(int s=0;s<nr;s++){double e=0,a=1e-300;for(int i=0;i<np_;i++)for(int j=0;j<3;j++){e+=E0[s][j]*N.P.t[i][j]/cs[j];a+=fabs(G0[s][j])*N.P.t[i][j]/cs[j];}eta[ST[s].first][ST[s].second]=e/a;}double kap=0;
          auto mask=[&](double rw[3][10][3],double fc,unsigned char m[3][10]){for(int i=0;i<3;i++)for(int j=i+1;j<10;j++){double*w=rw[i][j],ce=w[0]*(double)t[0]+w[1]*(double)t[1]+w[2]*(double)t[2],ac=(fabs(w[0])*(double)t[0]+fabs(w[1])*(double)t[1]+fabs(w[2])*(double)t[2])*(kap>0?max(1e-12,kap*eta[i][j]):0.);int b=ce>ac?1:ce<-ac?2:kap>0?3:ce>0?1:2;if(fc>0)for(int z=0;z<np_&&b<3;z++){double v=(1-fc)*ce+fc*(w[0]*pt[z][0]+w[1]*pt[z][1]+w[2]*pt[z][2]);b|=v>0?1:2;}m[i][j]=b;}m[0][1]=1;m[1][2]=2;};
          const double CMX=max(59.,1.25*log(1/max(1e-300,g0_)));const int NKM=48,NK=!FIN&&g0_<1e-3?min(NKM,int(log(CMX/.1)/log(1.2))+2):28;static thread_local double RWc[NKM][3][10][3],RW0[3][10][3];table(0,RW0);for(int k=0;k<NK;k++)table(.1*pow(1.2,k),RWc[k]);
          double best=0;static thread_local double RWb[NB+1][3][10][3];for(int b=1;b<=nbl;b++)table(BL[b-1].c,RWb[b]);static thread_local CH H[3];
          if(SHOWC&&getenv("DBG"))for(int b=0;b<=nbl;b++){printf("dbg %d:",b);for(int s=0;s<nr+(b>0);s++){int i=ST2[s].first,j=ST2[s].second;double*w=b?RWb[b][i][j]:RW0[i][j],lo=9,hi=-9;for(int z=0;z<np_;z++){double v=(w[0]*pt[z][0]+w[1]*pt[z][1]+w[2]*pt[z][2])/(fabs(w[0])*pt[z][0]+fabs(w[1])*pt[z][1]+fabs(w[2])*pt[z][2]);lo=min(lo,v);hi=max(hi,v);}int st=N.st[b][s];if((st==1&&hi<=0)||(st==2&&lo>=0))printf(" (%d,%d)%c[%.2g %.2g]!",i,j,"?+-*"[st],lo,hi);}puts("");}
          // rows whose centre values contradict the sign of the case (possible within the errors): a nearby time is given the sign of the case
          unsigned char cf[NB+1][24]={};if(CFL)for(int b=0;b<=nbl;b++)for(int s=0;s<nr+(b>0);s++)if(N.st[b][s]!=3&&!(b&&ST2[s]==make_pair(2,3))){double*w=b?RWb[b][ST2[s].first][ST2[s].second]:RW0[ST2[s].first][ST2[s].second],ce=w[0]*(double)t[0]+w[1]*(double)t[1]+w[2]*(double)t[2];if((ce>0)!=(N.st[b][s]==1))cf[b][s]=N.st[b][s];}
          static const int FG=env("FG",1);static const double FR=getenv("FR")?atof(getenv("FR")):1.04;static thread_local vector<array<double,90>>RWf;RWf.clear();static const vector<pair<double,bool>>PS=FG==1?vector<pair<double,bool>>{{1.1,0},{.61,0},{1.,0},{.6,0},{1.1,1},{.61,1},{1.,1},{.6,1},{.31,0},{.3,0},{.31,1},{.3,1},{.1,0},{.1,1},{0.,0},{0.,1}}:FG==2?vector<pair<double,bool>>{{1.1,0},{.61,0},{1.,0},{.6,0},{.31,0},{.3,0},{1.1,1},{.61,1},{.31,1},{.3,1},{.1,0},{.1,1},{0.,0},{0.,1}}:vector<pair<double,bool>>{{1.1,0},{.61,0},{1.,0},{.6,0},{.31,0},{.3,0},{.1,0},{0.,0}};
          for(int ip=0;ip<(int)PS.size();ip++){if(GM&&ip!=GP)continue;auto[fk,fg]=PS[ip];if(fg&&!(qd))continue;const double GR=fg?FR:1.2,G1=fg?1.:.1;const int NKf=fg?int(log(CMX/G1)/log(FR))+1:NK;if(fg&&RWf.empty()){RWf.resize(NKf);for(int k=0;k<NKf;k++)table(G1*pow(GR,k),(double(*)[10][3])RWf[k].data());}double fc=fk>1?1:fk==.61?.6:fk==.31?.3:fk;kap=fk!=fc?KAP:0;unsigned char ms[NB+1][3][10];for(int b=0;b<=nbl;b++){mask(b?RWb[b]:RW0,fc,ms[b]);for(int s=0;s<nr+(b>0);s++)if(N.st[b][s]!=3)ms[b][ST2[s].first][ST2[s].second]=N.st[b][s];}ms[0][0][9]=2;int m23=ms[0][2][3];
            for(int z=1;z<=2;z++)if(m23&z){for(int b=0;b<=nbl;b++){memcpy(H[z].M[b],ms[b],30);H[z].M[b][2][3]=z;prop(H[z].M[b]);}minf(z,H[z].M[INFT]);for(int t=1;t<=nbl+1;t++)for(int u=0;u<t;u++)pairF(H[z],od[u],od[t]);}
            // count with the additional time ck
            static thread_local double RWx[3][10][3];auto Tof=[&](double ck,double(*rw)[10][3])->int{int T=0,p=1;while(p<=nbl&&BL[od[p]-1].c<ck)p++;int o2[NB+5];for(int q=0;q<p;q++)o2[q]=od[q];o2[p]=NEWT;for(int q=p;q<=nbl+1;q++)o2[q+1]=od[q];
              if(!rw){table(ck,RWx);rw=RWx;}mask(rw,fc,ms[0]);for(int z=1;z<=2;z++)if((m23&z)&&T<7){memcpy(H[z].M[NEWT],ms[0],30);H[z].M[NEWT][2][3]=z;prop(H[z].M[NEWT]);for(int q=0;q<p;q++)pairF(H[z],o2[q],NEWT);for(int q=p+1;q<=nbl+2;q++)pairF(H[z],NEWT,o2[q]);T=max(T,chain(H[z],nbl+2,o2));}return T;};
            if(GM){GM->resize(NKf);for(int k=0;k<NKf;k++)if((*GM)[k])(*GM)[k]=Tof(G1*pow(GR,k),fg?(double(*)[10][3])RWf[k].data():RWc[k])<7;return 0;}static const int RU1=env("RU1",1);int run=0,br=0,be=0;char gk[260];for(int k=0;k<NKf;k++)gk[k]=Tof(G1*pow(GR,k),fg?(double(*)[10][3])RWf[k].data():RWc[k])<7;
            if(!RU1)for(int b=0;b<nbl;b++){int k=int(floor(log(BL[b].c/G1)/log(GR)+.5));k=max(0,min(k,NKf-1));if(!gk[k]&&k+1<NKf&&gk[k+1])k++;if(!gk[k]&&k>0&&gk[k-1])k--;for(int z=k;z>=0&&gk[z];z--)gk[z]=0;for(int z=k+1;z<NKf&&gk[z];z++)gk[z]=0;}
            for(int k=0;k<NKf;k++){if(gk[k]){run++;if(run>br){br=run;be=k;}}else run=0;}
            if(br){ // the ends of the longest run of good times; then the middle, or if that is near a time in use the point of the run farthest from these
              double la=log(G1)+(be-br+1)*log(GR),lb=log(G1)+be*log(GR);const double st_=log(GR);if(be-br+1>0){double x=la-st_;for(int w=0;w<4;w++){double m_=.5*(x+la);if(Tof(exp(m_),0)<7)la=m_;else x=m_;}}if(be<NKf-1){double x=lb+st_;for(int w=0;w<4;w++){double m_=.5*(x+lb);if(Tof(exp(m_),0)<7)lb=m_;else x=m_;}}
              auto far=[&](double l){double d=9;for(int b=0;b<nbl;b++)d=min(d,fabs(log(BL[b].c)-l));return d;};double lc=.5*(la+lb),wd=lb-la;if(far(lc)<.2*wd)for(int w=0;w<=8;w++){double l=la+wd*(.04+.115*w);if(far(l)>far(lc))lc=l;}best=exp(lc);if(far(lc)<max(.002,.03*wd))best=0;
              fcv=fc;if(SHOWC){printf("c=%.4g fc %.2g run %d width %.3f [%.3f %.3f] xi %.2f %.2f %.2f %.2f poly",best,fk,br,wd,exp(la),exp(lb),xi[0],xi[1],xi[2],xi[3]);for(int i=0;i<np_;i++)printf(" (%.5g,%.4g)",pt[i][0]/pt[i][1],pt[i][2]/pt[i][1]);printf(" t %.5g %.4g\n",(double)(t[0]/t[1]),(double)(t[2]/t[1]));}break;}}
          return best;};
      // times that are good at the centre and at sample points of the box
      static const array<double,5> SX_[6]={{1,-1,1,-1,1},{-1,1,1,-1,-1},{1,1,-1,1,-1},{-1,-1,-1,1,1},{1,-1,-1,-1,-1},{-1,1,-1,-1,1}};
      static const int NSX_=env("NSX",6),NSD=env("NSD",30);const int NSX=B.dep>=NSD?NSX_:0;static const double SXF=getenv("SXF")?atof(getenv("SXF")):.9;for(int z=0;z<6;z++)for(int m=0;m<5;m++)SX[z][m]=SXF*SX_[z][m];
      auto choosec=[&](const Node&N)->double{if(NSX&&!FIN&&(pv_||gg.c[0]<1e-3)){bool z0=true;for(double z:N.xi)if(z!=0)z0=false;static const vector<int>GL=[]{vector<int>v;string sy(getenv("GL")?getenv("GL"):"2 6 3 7 12 13");stringstream ss(sy);int z;while(ss>>z)v.push_back(z);return v;}();
          static const int NWN=env("NWN",1),RUW=env("RUW",0),ZAL=env("ZAL",1);if(z0||ZAL)for(int nw=NWN;nw>=RUW;nw--)for(int gp:GL){vector<char>g_(260,1);bool any=true;GP=gp;GM=&g_;for(SI=0;SI<=NSX&&any;SI++){choose1(N);any=false;for(char x:g_)any=any||x;}SI=0;GM=0;if(!any)continue;
            const bool fg=gp==6||gp==7||gp==13;const double GR=fg?1.04:1.2,G1=fg?1.:.1;int run=0,br=0,be=0;if(nw)for(int b=0;b<nbl;b++){int k=int(floor(log(BL[b].c/G1)/log(GR)+.5));k=max(0,min(k,(int)g_.size()-1));if(!g_[k]&&k+1<(int)g_.size()&&g_[k+1])k++;if(!g_[k]&&k>0&&g_[k-1])k--;for(int z=k;z>=0&&g_[z];z--)g_[z]=0;for(int z=k+1;z<(int)g_.size()&&g_[z];z++)g_[z]=0;}for(int k=0;k<(int)g_.size();k++){if(g_[k]){run++;if(run>br){br=run;be=k;}}else run=0;}if(!br)continue;
            const double la=log(G1)+(be-br+1)*log(GR),lb=log(G1)+be*log(GR);double bl=0,bd=-1;auto far=[&](double l){double d=9;for(int b=0;b<nbl;b++)d=min(d,fabs(log(BL[b].c)-l));return d;};double lc=.5*(la+lb);if(far(lc)>=.2*(lb-la)&&far(lc)>.02)return exp(lc);for(int w=0;w<=8;w++){double l=la+(lb-la)*w/8;if(far(l)>bd)bd=far(l),bl=l;}if(bd>.02){if(SHOWC)printf("common c %.4g run %d pass %d\n",exp(bl),br,gp);return exp(bl);}}}
        return choose1(N);};
      function<bool(Node&)> solve;
      // the case is empty at the reference point, which was not verified: halve the box for this case only
      function<bool(Node&)> xsplit=[&](Node&N)->bool{if(N.sd>=SDM||++nodes>CMAX){if(!hl){hl=true;whyf=7;lastn=N;}return false;}int m=0;for(int z=1;z<NV;z++)if(lastE[z]>lastE[m])m=z;if(!(lastE[m]>0)){if(getenv("DBG")){printf("w9 sd %d z %g %g %g %g h %g %g %g %g xi %g %g %g %g ncons %d\n",N.sd,N.sb.z[0],N.sb.z[1],N.sb.z[2],N.sb.z[3],N.sb.h[0],N.sb.h[1],N.sb.h[2],N.sb.h[3],N.xi[0],N.xi[1],N.xi[2],N.xi[3],(int)N.cons.size());Poly Q;polyinit(Q);for(int id:N.cons){double h3[3];gat(N,id>>1,h3);for(int j=0;j<3;j++)h3[j]*=(id&1?-1:1)/cs[j];int i3[3],k3=0;int q=polyclip(Q,h3,id,i3,k3);printf("id %d (%.3g %.3g %.3g) q %d n %d a %.2g",id,h3[0],h3[1],h3[2],q,Q.n,Q.n?Q.t[0][0]:0);if(q==0){printf(" trio");for(int z=0;z<k3;z++)printf(" %d",i3[z]);i3[k3++]=id;printf(" -> %d",(int)verify(i3,k3,&N.sb));}puts("");if(q<=0)break;}}if(!hl){hl=true;whyf=9;lastn=N;}return false;}
        for(int sg:{-1,1}){Node K=N;K.sd++;K.sb.full=false;K.sb.h[m]*=.5;K.sb.z[m]+=sg*K.sb.h[m];K.xi=K.sb.z;polyinit(K.P);vector<int>cc;cc.swap(K.cons);int q=1;for(int id:cc){q=cut(K,id);if(q==0)break;if(q==2){for(int i2:cc)if(find(K.cons.begin(),K.cons.end(),i2)==K.cons.end())K.cons.push_back(i2);break;}if(q<0)break;}
          if(q==0)continue;if(q<0){if(!hl){hl=true;whyf=8;lastn=K;}return false;}if(q==2){if(!xsplit(K))return false;continue;}for(int b=0;b<=nbl;b++)for(int s=0;s<24;s++)if(K.st[b][s]==3)K.ok[b][s]=0;if(!solve(K))return false;}
        return true;};
      solve=[&](Node&N)->bool{if(++nodes>CMAX){if(!hl){hl=true;whyf=1;lastn=N;}return false;}
        for(int it=0;it<=NB+1;it++){stat(N,0);for(int b=1;b<=nbl;b++)stat(N,b);
          // signs that are definite for the centre values: tried with the errors of the rows allowed to cancel (once per row and node)
          if(!cm&&!N.ce)for(int b=0;b<=nbl;b++)for(int s=0;s<nr+(b>0);s++)if(N.st[b][s]==3&&N.ok[b][s]!=3&&!(b&&ST2[s]==make_pair(2,3))){int r=rowid(b,s);double v[64],lo=1e300,hi=-1e300;int il=0,ih=0;for(int i=0;i<N.Pc.n;i++){v[i]=0;for(int j=0;j<3;j++)v[i]+=G0[r][j]*N.Pc.t[i][j]/cs[j];if(v[i]<lo)lo=v[i],il=i;if(v[i]>hi)hi=v[i],ih=i;}if(lo<=0&&hi>=0)continue;int vx=lo>0?il:ih,ids[3],k=0;ids[k++]=2*r+(lo>0?1:0);if(N.Pc.a[vx]>=0)ids[k++]=N.Pc.a[vx];if(N.Pc.b[vx]>=0&&N.Pc.b[vx]!=N.Pc.a[vx])ids[k++]=N.Pc.b[vx];if(verify(ids,k,&N.sb)){N.st[b][s]=lo>0?1:2;N.ok[b][s]=1;}else N.ok[b][s]=3;}

          if(bound(N)<7){bool g_=true;for(int b=0;b<=nbl;b++)g_=confirm(N,b)&&g_;if(g_||bound(N)<7){if(nbl)usedsplit=true;return true;}}
          // signs at the centroid of the polygon; bb,bs: a row whose sign is needed there, found by giving up the others one after the other
          int bb=-1,bs=-1;static thread_local CH H[3];int m23=N.st[0][s23i],mz=m23;for(int z=1;z<=2;z++)if(m23&z)mkch(N,z,H[z]);
          unsigned char ded[NB+1][3][10];for(int b=0;b<=nbl;b++)tab(N,b,m23,ded[b]);
          struct AR{int b,s,sg;double mg,bal;bool need=false;};bool tot_ok=false;vector<AR>AL;for(int b=0;b<=nbl;b++)for(int s=0;s<nr+(b>0);s++)if(N.st[b][s]==3&&!(b&&ST2[s]==make_pair(2,3))&&(ded[b][ST2[s].first][ST2[s].second]==3||(!b&&s==s23i))){int r=rowid(b,s);double lo=0,hi=0,ce=0,gr[3];if(cm)gat(N,r,gr);else for(int j=0;j<3;j++)gr[j]=G0[r][j];for(int i=0;i<N.P.n;i++){double g=0;for(int j=0;j<3;j++)g+=gr[j]*N.P.t[i][j]/cs[j];lo=min(lo,g);hi=max(hi,g);ce+=g;}ce/=N.P.n;AL.push_back({b,s,ce>0?1:2,fabs(ce)/max(1e-300,max(hi,-lo)),min(hi,-lo)/max(1e-300,max(hi,-lo))});}
          auto setr=[&](int b,int s,int v){if(!b&&s==s23i){mz=v;return;}int p=0;while(od[p]!=b)p++;for(int z=1;z<=2;z++)if(m23&z){CH&G=H[z];G.M[b][ST2[s].first][ST2[s].second]=v;for(int q=0;q<=nbl+1;q++)if(q<p)pairF(G,od[q],b);else if(q>p)pairF(G,b,od[q]);}};
          auto tot_=[&](){int T=0;for(int z=1;z<=2;z++)if(mz&z)T=max(T,chain(H[z],nbl+1,od));return T;};
          for(auto&a:AL){if(!a.b&&a.s==s23i)mz=a.sg;else for(int z=1;z<=2;z++)if(m23&z)H[z].M[a.b][ST2[a.s].first][ST2[a.s].second]=a.sg;}
          for(int z=1;z<=2;z++)if(m23&z)for(int t=1;t<=nbl+1;t++)for(int u=0;u<t;u++)pairF(H[z],od[u],od[t]);
          if(tot_()>6){ // a further splitting time
            double c=nbl<NB&&tot+nr+1<=560?choosec(N):0;if(c>0){bool dup=false;for(int b=0;b<nbl;b++)if(fabs(BL[b].c/c-1)<.0015)dup=true;if(!dup){if((int)BL.size()<=nbl||BL[nbl].c!=c){BL.resize(nbl);auto it=BC.find(c);if(it==BC.end())it=BC.emplace(c,mkblock(c)).first;BL.push_back(it->second);}addblock(nbl);nbl++;order_();for(int s=0;s<24;s++)N.st[nbl][s]=3,N.ok[nbl][s]=0;continue;}}
            double bv=-1;for(auto&a:AL)if(a.bal>bv){bv=a.bal;bb=a.b;bs=a.s;}
            if(bb<0){if(!hl){hl=true;whyf=2;lastn=N;}return false;}}
          else{tot_ok=true;sort(AL.begin(),AL.end(),[](const AR&a,const AR&b){return a.mg<b.mg;});double bv=-1;for(auto&a:AL){setr(a.b,a.s,a.b||a.s!=s23i?3:m23);if(tot_()>6){setr(a.b,a.s,a.sg);a.need=true;if(a.bal>bv){bv=a.bal;bb=a.b;bs=a.s;}}}
            if(bb<0){if(!hl){hl=true;whyf=3;lastn=N;}return false;}}
          if(cm&&SDM>0&&N.sd<SDM&&XS>0){ // a needed row whose sign is known at the reference point only
            int ub=-1,us=-1;if(tot_ok){for(auto&a:AL)if(a.need&&N.ok[a.b][a.s]==3){ub=a.b;us=a.s;break;}}if(XS>1&&bb>=0&&N.ok[bb][bs]!=3)ub=-1;if(N.dep>=CDe&&ub<0&&XS<4){ub=bb;us=bs;}
            if(ub>=0){for(auto&z:lastE)z=0;for(int m=0;m<NV;m++){double e=0;int r=rowid(ub,us);double ct[3]={};for(int i=0;i<N.P.n;i++)for(int j=0;j<3;j++)ct[j]+=N.P.t[i][j]/N.P.n;for(int j=0;j<3;j++)e+=RW[r][j].c[1+m]*ct[j]/cs[j];lastE[m]=fabs(e)*N.sb.h[m];}return xsplit(N);}}
          if(N.dep>=CDe){if(!hl){hl=true;whyf=4;lastn=N;}return false;}
          for(int z=0;z<2;z++){Node M=N;M.dep++;if(cm||RSK)for(int b=0;b<=nbl;b++)for(int s=0;s<24;s++)if(M.st[b][s]==3)M.ok[b][s]=0;M.st[bb][bs]=z+1;M.ok[bb][bs]=1;for(int q=nbl+1;q<=NB;q++)for(int s=0;s<24;s++)M.st[q][s]=3,M.ok[q][s]=0;if(impossible(M)){for(int b=0;b<=nbl;b++)confirm(M,b);if(impossible(M))continue;}int q=cut(M,2*rowid(bb,bs)+z);if(q==0)continue;if(q==1)q=tang(M,CADD);if(q==0)continue;if(q==2){if(!xsplit(M))return false;continue;}if(q<0){if(!hl){hl=true;whyf=5;lastn=M;}return false;}if(!solve(M))return false;}
          return true;}
        if(!hl){hl=true;whyf=6;lastn=N;}return false;};
      Node N0;polyinit(N0.P);polyinit(N0.Pc);N0.ce=false;N0.xi={};N0.sb=SB0;N0.sd=0;memset(N0.st,3,sizeof N0.st);memset(N0.ok,0,sizeof N0.ok);N0.dep=0;CVR.clear();
      {int q=1;if(pv_){int r=tot++;RW[r][0]=MD*tau[0];RW[r][1]=D(0.);RW[r][2]=pv_>0?-tau[2]:tau[2];for(int m=0;m<5;m++)sen[r][m]=0;scal(r);q=cut(N0,2*r);}if(q==1)for(auto&w:CV){if(tot>=MAXR)break;int r=addrow(w);q=cut(N0,2*r);if(q!=1)break;}if(q==1)q=tang(N0,8);if(q==1&&am&&N0.P.n){ // the arcs of the curve between the parameters ya<yb: rays from the vertex (1,0,0) through the ends, and the chord
          static const vector<double>YA=[]{vector<double>v;string sy(getenv("YA")?getenv("YA"):".5,1.5,4,12,36,80,200,500");for(auto&q:sy)if(q==',')q=' ';stringstream ss(sy);double z;while(ss>>z)v.push_back(z);return v;}();int na_=0;while(na_<(int)YA.size()&&(YA[na_]<=ARCM||YA[na_-1]<3*log(1/max(1e-300,gg.c[0]))))na_++;
          // the arc [ya,yb] (yb<0: up to infinity); an arc that is not settled is cut into two (ARL times)
          auto gyf=[&](double y)->array<D,3>{D s1=expT(sc(gg,-y)),s2=expT(D(-y)),s3=expT(sc(vv,-y));return {one_s1(y)+sc(s3,6),s1-s2,s2_s3(y,s2)};};
          const int T0=tot;function<bool(double,double,int)> arc=[&](double ya,double yb,int lv)->bool{bool dpr=false;static const int AB=env("AB",0);if(nbl>AB){nbl=0;tot=T0;order_();size_t w=0;for(auto&z:CVR)if(z.second<T0)CVR[w++]=z;CVR.resize(w);}Node M=N0;int q2=1;array<D,3>a_,b_;if(tot+6>=MAXA){if(!hl){hl=true;whyf=11;lastn=N0;}return false;}
            if(yb>=0){b_=gyf(yb);array<D,3>w={D(0.),-b_[2],b_[1]};q2=cut(M,2*addrow(w));}
            if(q2==1){array<D,3>w={D(0.),vm_,gg-D(1.)};if(ya>0){a_=gyf(ya);w={D(0.),a_[2],-a_[1]};}q2=cut(M,2*addrow(w));}
            if(q2==1&&ya>0){array<D,3>w={expT(sc(gg,-ya)),-one_s1(ya),D(0.)};q2=cut(M,2*addrow(w));} // t0/t1>=exp(g*ya)-1 for y>=ya
            // t0<=1-s1(yb)+6*s3(ya) and t1>=s1(yb)-s2(ya) on the arc
            if(q2==1&&ya>0&&yb>=0){D sa=D(0.);sa.c[0]=exp(-ya);sa.r=1e-15*sa.c[0]+1e-300;array<D,3>w={sa-expT(sc(gg,-yb)),one_s1(yb)+sc(expT(sc(vv,-ya)),6),D(0.)};q2=cut(M,2*addrow(w));}
            if(q2==1&&ya>0&&yb>=0){array<D,3>h={a_[1]*b_[2]-a_[2]*b_[1],a_[2]*b_[0]-a_[0]*b_[2],a_[0]*b_[1]-a_[1]*b_[0]};q2=cut(M,2*addrow(h));}
            if(q2==1)q2=tang(M,CADD);if(q2==0)return true;if(q2==1){for(int q=nbl+1;q<=NB;q++)for(int s=0;s<24;s++)M.st[q][s]=3,M.ok[q][s]=0;const int n0=nodes;const bool h0=hl;if(solve(M))return true;static const int ARX=env("ARX",13);if(lv<LV||(whyf==2&&lv<ARX)){dpr=true;nodes=n0+(nodes-n0)/4;hl=h0;}}else if(!hl&&lv>=LV){hl=true;whyf=10;lastn=M;}
            if(!dpr&&lv>=LV)return false;double ym=ya<=0?(yb<0?1:yb*.3):yb<0?ya*3:sqrt(ya*yb);return arc(ya,ym,lv+1)&&arc(ym,yb,lv+1);};
          all=true;for(int k=na_;k>=0&&all;k--)all=arc(k>0?YA[k-1]:0,k<na_?YA[k]:-1,0);}
        else if(q==0)all=true;else if(q==2)all=xsplit(N0);else if(q>0)all=solve(N0);else{hl=true;lastn=N0;}}
      if(DUMP>0&&B.dep>=DMIN&&uniform_real_distribution<>(0,1)(g)<DUMP){lock_guard<mutex>gl(mu);double e[5]={},x[5];for(int m=0;m<5;m++){if(m<NV)e[m]=uniform_real_distribution<>(-1,1)(g);x[m]=cen[m]+(m<NV?e[m]*X[m].c[1+m]:0);}
        auto ev=[&](const D&t){double s=0;for(int z=NC-1;z>=0;z--){double y=t.c[z];for(int m=0;m<NV;m++)for(int w=0;w<EX[z][m];w++)y*=e[m];s+=y;}return s;};
        printf("P %s %d %d %d",reg.c_str(),chart,me,th);for(int m=0;m<5;m++){double y=1;for(int w=0;w<5;w++)for(int k=0;k<MM[m][w];k++)y*=x[w];printf(" %.17g",y);}for(int m=0;m<3;m++)printf(" %.17g %.3g",ev(tau[m]),tau[m].r);puts("");
        auto pr=[&](const char*k,int i,int j,double c,int r){printf("%s %d %d %.17g",k,i,j,c);for(int m=0;m<3;m++)printf(" %.17g %.3g",ev(RW[r][m]),RW[r][m].r);puts("");};for(int s=0;s<nr;s++)pr("R",ST[s].first,ST[s].second,0,s);for(int b=0;b<nbl;b++)for(int s=0;s<=nr;s++)pr("R",ST2[s].first,ST2[s].second,BL[b].c,bk[b]+s);for(auto&z:CVR)pr("T",0,0,z.first,z.second);}
      {int k=all?0:whyf;WHY[k][0]+=TT_::now()-tw0;WHY[k][1]++;WHY[k][2]+=nodes;WHY[k][3]+=nbl;}
      if(all){if(nodes>1)ncase++;if(me)nalt++;if(usedsplit)nsplit++;break;}
      // which coordinate to split
      {double im[5]={},rho=0;Poly P;polyinit(P);int ids[3],k=0;bool emp=false;for(int id:lastn.cons){double h[3];for(int j=0;j<3;j++)h[j]=(id&1?-1:1)*G0[id>>1][j]/cs[j];int q=polyclip(P,h,id,ids,k);if(q==0){ids[k++]=id;emp=true;break;}}
       auto part=[&](const D&t,const double*sn,double*e){double sh=0;for(int m=0;m<NV;m++)sh+=sn[m]*sn[m]*sn[m]+1e-12;for(int m=0;m<5;m++)e[m]=0;for(int m=0;m<NV;m++){for(int z=1;z<NC;z++)if(EX[z][m])e[m]+=fabs(t.c[z])*EX[z][m]/(z<O2?1:z<O3?2:3);e[m]+=min(1e200,t.r)*(sn[m]*sn[m]*sn[m]+1e-12)/sh;}};
       bool okk=false;if(emp){double g_[3][3];for(int i=0;i<k;i++)for(int j=0;j<3;j++)g_[i][j]=(ids[i]&1?-1:1)*G0[ids[i]>>1][j]/cs[j];int i2[3];double lam[3];if(game(k,g_,i2,lam)<0){okk=true;double cvm=1e300,sn[5]={};for(int i=0;i<3;i++)if(lam[i]>0)for(int m=0;m<NV;m++)sn[m]=max(sn[m],sen[ids[i2[i]]>>1][m]);
          for(int j=0;j<3;j++){D t(0.);for(int i=0;i<3;i++)if(lam[i]>0){int r=ids[i2[i]]>>1;t=t+sc(RW[r][j],lam[i]/S1[r]*(ids[i2[i]]&1?-1:1));}double cv=t.c[0]<0?-t.c[0]:1e-300,e[5],q_=0;cvm=min(cvm,cv);part(t,sn,e);for(int m=0;m<5;m++){e[m]/=cv;q_+=e[m];im[m]=max(im[m],e[m]);}rho=max(rho,q_);}if(!(rho<RX)||cvm<CX){okk=false;rho=0;for(int m=0;m<5;m++)im[m]=0;}}}
       if(!okk&&FIM&&fiw>0){rho=1e5;for(int m=0;m<5;m++)im[m]=fim[m]/fiw;}else if(!okk){rho=1e6;for(int r=0;r<nr;r++)if(lastn.st[0][r]==3||lastn.dep==0)for(int j=0;j<3;j++){double e[5];part(RW[r][j],sen[r],e);for(int m=0;m<5;m++)im[m]=max(im[m],e[m]/S1[r]);}}
       if(rho<rhob){rhob=rho;for(int m=0;m<5;m++)imp[m]=B.h[m]>0?im[m]*(B.l[m]<=.001*B.h[m]?pow(min(1.,W[m]/B.w0[m]),PZ):pow(W[m]/B.h[m],PW)):0;}}
      if(HASBOX&&!getenv("TMX")){printf("me%d th%d nodes %d solved %d blocks %d",me,th,nodes,(int)all,nbl);for(int b=0;b<nbl;b++)printf(" c=%.3g",BL[b].c);puts("");if(SHOWC)choosec(lastn);if(getenv("PR")){vector<int>v;for(int i=0;i<lastn.P.n;i++)for(int z:{lastn.P.a[i],lastn.P.b[i]})if(z>=0&&find(v.begin(),v.end(),z>>1)==v.end())v.push_back(z>>1);for(int s=0;s<nr;s++)if(lastn.st[0][s]==3)v.push_back(s);for(int r:v){printf("row %d",r);if(r<nr)printf("(%d,%d)",ST[r].first,ST[r].second);else for(int b=0;b<nbl;b++)if(r>=bk[b]&&r<=bk[b]+nr)printf("(%d,%d)@%.3g",ST2[r-bk[b]].first,ST2[r-bk[b]].second,BL[b].c);for(int j=0;j<3;j++)printf("  %.6g+-%.2g r%.2g",RW[r][j].c[0]/S1[r]/cs[j],(RW[r][j].dev())/S1[r]/cs[j],RW[r][j].r/S1[r]/cs[j]);puts("");}}if(getenv("PR"))for(int i=0;i<lastn.P.n;i++){double t[3];for(int j=0;j<3;j++)t[j]=lastn.P.t[i][j]*tau[j].c[0]/cs[j];double T2=t[2];if(pv_){double z2=max(0.,MD.c[0]*t[0]-pv_*t[2]);t[0]*=ND.c[0];t[1]*=1+5*PT_.c[0];t[2]=z2*(6-5*RT_.c[0]);}printf("true am%d t0/t1 %.4g t2/t1 %.4g T2/t1 %.3g\n",am,t[0]/t[1],t[2]/t[1],T2/t[1]);}printf("why %d xi %.2g %.2g %.2g %.2g last dep %d bound %d poly",whyf,lastn.xi[0],lastn.xi[1],lastn.xi[2],lastn.xi[3],lastn.dep,bound(lastn));for(int i=0;i<lastn.P.n;i++)printf(" (%.3g %.3g %.3g;%d %d)",lastn.P.t[i][0],lastn.P.t[i][1],lastn.P.t[i][2],lastn.P.a[i],lastn.P.b[i]);printf("\nst");for(int s=0;s<nr;s++)printf(" (%d,%d)%c",ST[s].first,ST[s].second,"?+-*"[lastn.st[0][s]]);puts("");for(int b=1;b<=nbl;b++){printf("block c=%.3g:",BL[b-1].c);for(int s=0;s<=nr;s++){int r=rowid(b,s);double lo=1e9,hi=-1e9,e=0;for(int i=0;i<lastn.P.n;i++){double v=0,w=0;for(int j=0;j<3;j++){v+=G0[r][j]*lastn.P.t[i][j]/cs[j];w+=E0[r][j]*lastn.P.t[i][j]/cs[j];}lo=min(lo,v);hi=max(hi,v);e=max(e,w);}printf(" (%d,%d)%c%d",ST2[s].first,ST2[s].second,"?+-*"[lastn.st[b][s]],lastn.ok[b][s]);if(lastn.st[b][s]==3)printf("[%.2g %.2g e%.2g]",lo,hi,e);}puts("");}}
     }
     if(me==2&&all){all=false;half=true;}
    }
    if(HASBOX&&!getenv("TMX"))printf("box %s\n",all?"certified":"open");
    if(getenv("LG")&&prb<0){printf("%s %d",all?"L":"F",B.dep);for(int z=0;z<4;z++)printf(" %.5g+-%.3f",cen[z],W[z]/2/cen[z]);puts("");}
    if(prb>=0){prdone(all,prb);continue;}if(all){leaf(done);continue;}
    {double mi=0;bool nf=false;for(double t:imp){if(!(t<1e190))nf=true;else mi=max(mi,t);}if(nf||!(mi>0))for(int z=0;z<5;z++)imp[z]=B.h[z]>0?W[z]/B.h[z]*(B.l[z]==0&&B.h[z]>1e-3*B.w0[z]?1.5:B.l[z]==0?.3:1):0;}
    {double wm=0;for(int z=0;z<5;z++)if(imp[z]>0&&B.h[z]>0)wm=max(wm,W[z]/B.h[z]);if(B.dep>RD)for(int z=0;z<5;z++)if(B.h[z]>0&&W[z]/B.h[z]<RW_*wm)imp[z]=0;}
    int m=max_element(imp,imp+5)-imp;
    if(B.dep>=PRB&&!ztouch){B.pend=true;for(int z=0;z<5;z++)B.im[z]=imp[z];st.push_back(B);continue;}
    B.ok=B.bad=0;Box a=B,d=B;
    if(TR){printf("d%d [%.4g %.4g][%.4g %.4g][%.4g %.4g][%.4g %.4g] rho %.3g imp",B.dep,B.l[0],B.h[0],B.l[1],B.h[1],B.l[2],B.h[2],B.l[3],B.h[3],rhob);for(int i=0;i<5;i++)printf(" %.2g",imp[i]);printf(" ->%d\n",m);}
    if(m==4&&MM[4][4]==1&&q1.g.rng().lo()>0){int k=-1;for(int z=0;z<4;z++)if((MM[0][z]||(rg=='h'&&MM[1][z]))&&(k<0||W[z]/B.h[z]>W[k]/B.h[k]))k=z;if(k>=0)m=k;}
    if(B.l[m]==0&&B.h[m]<=.0625*B.w0[m]){int m2=-1;for(int z=0;z<5;z++)if(z!=m&&B.l[z]==0&&B.h[z]>0&&B.h[z]<=.0625*B.w0[z]&&(imp[z]>.1*imp[m]||B.h[m]<=.001*B.w0[m])&&(m2<0||imp[z]>imp[m2]))m2=z;
     if(m2>=0){nblow++;auto bl=[&](Box&q,int i,int j){for(auto&r:q.M)r[i]+=r[j];double z=B.h[j]/B.h[i];q.h[j]=z;q.w0[j]=z;q.w0[i]=B.h[i];q.nb++;q.dep++;};bl(a,m,m2);bl(d,m2,m);if(est)st.push_back(g()&1?a:d);else{st.push_back(a);st.push_back(d);}continue;}}
    a.h[m]=d.l[m]=B.l[m]<=1e-3*B.h[m]&&B.dep>40?(B.h[m]>4096?max(sqrt(B.h[m]),B.l[m]>0?sqrt(B.l[m]*B.h[m]):0.):B.h[m]/64):B.l[m]>0&&B.h[m]>4*B.l[m]?sqrt(B.l[m]*B.h[m]):.5*(B.l[m]+B.h[m]);if(!(a.h[m]>a.l[m]))a.h[m]=d.l[m]=.5*(B.l[m]+B.h[m]);a.dep=d.dep=B.dep+1;if(est)st.push_back(g()&1?a:d);else{st.push_back(a);st.push_back(d);}
    if(!est&&st.size()>8&&q.size()<64){lock_guard<mutex>gg(mu);q.push_back(st.front());st.erase(st.begin());}}
   act--;}};
 vector<thread>th;for(int i=0;i<nt;i++)th.emplace_back(work,i);for(auto&t:th)t.join();
 if(est){double T_=0;for(double z:EST_T)T_+=z;if(getenv("EH")){for(int d=0;d<50;d++)if(EST_T[d]>0)printf("%d:%.0f ",d,EST_T[d]/n_);puts("");}printf("cpu %.3gh ",T_/n_/3600);printf("%s chart %d trials %ld leaves %.3e +- %.1e mx %.1e boxes %ld at",reg.c_str(),chart,n_,s1/n_,sqrt(s2/n_/n_),mxl,(long)proc);for(int i=0;i<4;i++)printf(" [%.4g %.4g]",wl[i],wh[i]);puts("");return 0;}
 if(getenv("TS"))for(int k=0;k<12;k++)if(WHY[k][1]>0)printf("why %d time %.2f runs %.0f nodes/run %.1f times/run %.1f\n",k,WHY[k][0],WHY[k][1],WHY[k][2]/WHY[k][1],WHY[k][3]/WHY[k][1]);if(getenv("TS"))for(int k=0;k<32;k++)if(TSA[k][1]>0)printf("me%d am%d uu%d cm%d time %.2f runs %.0f solved %.0f\n",k/8,k/4%2,k/2%2,k%2,TSA[k][0],TSA[k][1],TSA[k][2]);if(getenv("TMX")&&fail)return 1;if(fail){printf("%s chart %d NOT finished: certified %ld outside %ld depth %d vol %.5f\n",reg.c_str(),chart,(long)done,(long)skip,(int)maxd,(double)vol);return 1;}
 printf("%s chart %d CERTIFIED: boxes %ld, outside region %ld, depth %d, blow-ups %ld, with case distinction %ld, second formula %ld, split time %ld, box %a %a %a %a %a %a %a %a\n",reg.c_str(),chart,(long)done,(long)skip,(int)maxd,(long)nblow,(long)ncase,(long)nalt,(long)nsplit,b0.l[0],b0.h[0],b0.l[1],b0.h[1],b0.l[2],b0.h[2],b0.l[3],b0.h[3]);}
#endif
