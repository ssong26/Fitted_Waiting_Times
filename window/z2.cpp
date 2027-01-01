// region II: at a zero of l, l'<0.   coordinates: eta, s (or remainder for s>=20), Z in [0,1], rho (or 1/rho), C
#define NV 5
#include "head.inc"
#include "ivl.inc"
#include "taylor.inc"
static D var(int i,double lo,double hi){D x;x.c[0]=.5*(lo+hi);x.c[1+i]=.5*(hi-lo)*(1+1e-15);x.r=1e-16*(fabs(lo)+fabs(hi));return x;}
struct Box{double lo[5],hi[5];};static double ERR=.01;
static int test(int mode,const Box&b,double*inf){ // mode bit0: s>=20, bit1: 1/rho
 D one(1.),eta=var(0,b.lo[0],b.hi[0]),Z=var(2,b.lo[2],b.hi[2]),R=var(3,b.lo[3],b.hi[3]),C=var(4,b.lo[4],b.hi[4]);D v=one+eta,n,p,y;
 if(mode&1){double el=b.lo[0],nh=el>0?el/(exp(19*el)*(1-1e-13)-1)*(1+1e-12):1/19.,ph_=el>0?el/(exp(18*el)*(1-1e-13)-1)*(1+1e-12):1/18.;nh=min(nh,1/18.9);ph_=min(ph_,1/17.9);n=ofI(I(0,nh));p=ofI(I(0,ph_));y=eta+ofI(I(0,ph_));}
 else{D s=var(1,b.lo[1],b.hi[1]);double S0=b.lo[1],S1=b.hi[1],el=b.lo[0],eh=b.hi[0];
  // n=eta/(e^{eta s}/v-1), p=eta/(e^{eta s}/v^2-1): decreasing in s and in eta; limits 1/(s-1), 1/(s-2)
  auto hi=[&](double k){return min(1/(S0-k)*(1+1e-14),el>1e-3?el/(exp(el*S0)*(1-1e-13)/pow(1+el,k)*(1-1e-13)-1)*(1+1e-10):1e9);};auto lo=[&](double k){return eh>1e-3?max(0.,eh/(exp(eh*S1)/pow(1+eh,k)*(1+1e-12)-1)*(1-1e-10)):.98/(S1-k);};
  D n0=ofI(I(lo(1),hi(1))),p0=ofI(I(lo(2),hi(2)));if(eh*S1<8&&S1-S0<6){D es=eta*s,g=expT(-es),ie=el>.2?inv(eta):one,ps=el>.2?(one-g)*ie:s*psiT(es);D u=v*ps-one,w=v*v*ps-v-one;n=v*g*inv(u);p=v*v*g*inv(w);if(!(n.dev()<n0.dev()))n=n0;if(!(p.dev()<p0.dev()))p=p0;}else{n=n0;p=p0;}y=eta+p;}
 D Q=sc(v*Z,6)*y;D ph=Q*inv(one+Q),oph=one-ph;D vp=v+p;D T=oph*vp-v-one;D b0=sc(v*Z,6)-one,r=one,t=one;if(mode&2){t=R;}else r=R;b0=b0*t;D bp=b0+t;D b1=-(v*bp),b2=v*v*bp;D n1=n-one,r1=n1*r,r2=(n1*n1-n*(n+eta))*r;
 D q=r*r-sc(C*r*b0,2)+b0*b0,q1=sc(r*r1-C*(r1*b0+r*b1)+b0*b1,2),q2=sc(r1*r1+r*r2-C*(r2*b0+sc(r1*b1,2)+r*b2)+b1*b1+b0*b2,2);
 D S=r*r+b0*b0+t*t;auto noise=[&](D&x,double k){x.r+=ERR*k*S.rng().h;};noise(q,1);noise(q1,2);noise(q2,4);T.r+=ERR;
 D F0=T*q-sc(q1,1.5);D F1=q*(ph*oph*vp*vp-oph*p*(p+eta)+ofI(I(-ERR,ERR)))-sc(q2,1.5)+sc(T*T*q,2/3.);F1.r+=1e-13;
 I f0=F0.rng(),f1=F1.rng();if(F0.r<INFINITY&&(f0.lo()>0||f0.h<0))return 1;if(F1.r<INFINITY&&f1.h<0)return 1;
 const D&W=F1.r<INFINITY?F1:F0;for(int i=0;i<5;i++){inf[i]=0;for(int k=1;k<NC;k++)if(EX[k][i])inf[i]+=fabs(W.c[k])*EX[k][i]+fabs(F0.c[k])*EX[k][i]*.5;inf[i]+=1e-6*(b.hi[i]-b.lo[i]);if(!(W.r<INFINITY))inf[i]=b.hi[i]-b.lo[i];}if(mode&1)inf[1]=0;return 0;}
#include <random>
int main(int ac,char**av){int rc=0;fesetround(FE_UPWARD);tabs();ERR=atof(av[1]);double e0=atof(av[2]),e1=atof(av[3]),s0=atof(av[4]),c1=atof(av[5]),Z0=atof(av[6]),Z1=atof(av[7]);double secs=atof(av[8]);int th=ac>9?atoi(av[9]):2;
 for(int m=0;m<4;m++){Box B={{e0,s0,Z0,0,-1},{e1,20,Z1,m&2?.125:8.,c1}};if(m&1)B.lo[1]=B.hi[1]=20;
  auto split=[&](Box&b,double*inf){int d=0;for(int i=1;i<5;i++)if(inf[i]>inf[d])d=i;return d;};
  if(secs>0){mt19937_64 g(1);double S=0,mx=0;long n=0;Box w=B;auto t0=chrono::steady_clock::now();while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){Box b=B;double W=1;for(int d=0;d<90;d++){double inf[5];if(test(m,b,inf))break;int k=split(b,inf);double mm=.5*(b.lo[k]+b.hi[k]);if(g()&1)b.lo[k]=mm;else b.hi[k]=mm;W*=2;}S+=W;n++;if(W>mx)mx=W,w=b;}
   printf("mode %d trials %ld leaves %.3g max %.3g at",m,n,S/n,mx);for(int i=0;i<5;i++)printf(" [%.4g %.4g]",w.lo[i],w.hi[i]);puts("");continue;}
  vector<pair<Box,int>>st;st.push_back({B,0});mutex mu;int busy=0;long nb=0,bad=0;vector<thread>T;for(int t=0;t<th;t++)T.emplace_back([&]{fesetround(FE_UPWARD);for(;;){pair<Box,int>x;{unique_lock<mutex>l(mu);if(bad>5)return;if(st.empty()){if(!busy)return;l.unlock();this_thread::sleep_for(chrono::milliseconds(1));continue;}x=st.back();st.pop_back();busy++;}
    vector<pair<Box,int>>lo;lo.push_back(x);long n=0,bd=0;while(!lo.empty()&&n<2000){auto y=lo.back();lo.pop_back();n++;double inf[5];if(test(m,y.first,inf))continue;if(y.second>80){bd++;continue;}int k=split(y.first,inf);double mm=.5*(y.first.lo[k]+y.first.hi[k]);y.second++;auto z=y;y.first.hi[k]=mm;z.first.lo[k]=mm;lo.push_back(z);lo.push_back(y);}
    lock_guard<mutex>l(mu);nb+=n;bad+=bd;busy--;for(auto&y:lo)st.push_back(y);}});for(auto&x:T)x.join();
  if(!st.empty()||bad)rc=1;printf("%s z2 err %g s0 %g C %g mode %d eta [%g %g] Z [%g %g] boxes %ld bad %ld\n",st.empty()&&!bad?"DONE":"NOT-DONE",ERR,s0,c1,m,e0,e1,Z0,Z1,nb,bad);fflush(stdout);}return rc;}
