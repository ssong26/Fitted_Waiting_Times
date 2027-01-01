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
 r.r=t+(A1*B3+A3*B1+A2*(B2+B3)+A3*(B2+B3)+1e-14*At*Bt)+(At>0&&Bt>0?UFL:0);
#ifdef CNT
 if(r.r<INFINITY){if(!(At*Bt<1e290))ND_++;double m_=MX_;while(At*Bt>m_&&!MX_.compare_exchange_weak(m_,At*Bt));}
#endif
 if(!(At*Bt<1e290)||a.r!=a.r||b.r!=b.r)r.r=INFINITY;return r;} // the products did not overflow
#define MTINIT MT_.init();
#else
static inline D operator*(const D&a,const D&b){D r;double a0=a.c[0],b0=b.c[0];r.c[0]=a0*b0;for(int i=1;i<NC;i++)r.c[i]=a0*b.c[i]+b0*a.c[i];
 for(int i=0;i<NV;i++){double x=a.c[1+i],y=b.c[1+i];if(x!=0)for(int j=0;j<NV;j++)r.c[I2[i][j]]+=x*b.c[1+j];if(x!=0||y!=0)for(int j=0;j<N2;j++)r.c[I3[i][j]]+=x*b.c[O2+j]+y*a.c[O2+j];}
 double A1=a.a1(),A2=a.a2(),A3=a.a3(),B1=b.a1(),B2=b.a2(),B3=b.a3(),At=fabs(a0)+A1+A2+A3,Bt=fabs(b0)+B1+B2+B3;
 double t=0;if(a.r>0&&Bt>0)t+=a.r*Bt;if(b.r>0&&At>0)t+=b.r*At;if(a.r>0&&b.r>0)t+=a.r*b.r;
 r.r=t+(A1*B3+A3*B1+A2*(B2+B3)+A3*(B2+B3)+1e-14*At*Bt)+(At>0&&Bt>0?UFL:0);
#ifdef CNT
 if(r.r<INFINITY){if(!(At*Bt<1e290))ND_++;double m_=MX_;while(At*Bt>m_&&!MX_.compare_exchange_weak(m_,At*Bt));}
#endif
 if(!(At*Bt<1e290)||a.r!=a.r||b.r!=b.r)r.r=INFINITY;return r;} // the products did not overflow
#define MTINIT
#endif
static void mtinit(){MTINIT}
static inline bool nz_(const D&a,double k){if(k==0)return false;if(a.c[0]!=0||a.r>0)return true;for(int i=1;i<NC;i++)if(a.c[i]!=0)return true;return false;}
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
