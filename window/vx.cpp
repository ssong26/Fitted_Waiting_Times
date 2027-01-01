// Curvature certificate. usage: vx CHART THREADS SECS(0=full, else estimate) [lo hi]*4
#define NV 5
#include "head.inc"
#include "ivl.inc"
#include "taylor.inc"
static const double al=.2; // a=1/5: enclosed below by AL
static D AL,ALI;
static D sqrtT(const D&a){I g=a.rng();if(!(g.lo()>0)||!(a.r<INFINITY)){D x(1.);x.r=INFINITY;return x;}double a0=a.c[0],s0=sqrt(a0),i0=1/a0;D t=a;t.c[0]=0;t=sc(t,i0);t.r=t.r*(1+1e-14)+1e-15*t.dev();double q=t.dev();
 D f=ofI(I(sqrt(g.lo())*(1-1e-15),sqrt(g.h)*(1+1e-15)));if(q<.9){D r=sc(ser(t,1,.5,-.125,.0625,q*q*q*q*.0390625/((1-q)*(1-q)*(1-q)*(1-q))*(1+1e-13)),s0);r.r+=4e-15*s0;return better(r,f);}return f;}
static D var(int i,double lo,double hi){D x;x.c[0]=.5*(lo+hi);x.c[1+i]=.5*(hi-lo)*(1+1e-15);x.r=1e-16*(fabs(lo)+fabs(hi));return x;}
struct Box{double lo[4],hi[4];};
struct Par{D es,ep,et,v,rb,sb,P,q,be,Ch,c1,c2P,c2M,a10,a20;bool empty=false;double epl,eph,vh,iv=0;};
// charts: 0 : (A,eta,rb,nu) ; 1 : (A,eta,rb,ph) with mu=eta^2 sg/ph<=1 ; 2 : (A,eta,rb,mu), ph in [0,DEL]

static double epA(double A){double y=exp(-A);return y/((2-y)+2*sqrt(1-y));}
static Par&fin(Par&p){D ve=p.v-p.ep;p.a10=p.c1*((D(1.)-p.ep)*p.sb+ve*p.rb);p.a20=p.c2P*ve+p.c2M;return p;}
#include "build.inc"
struct Cof{D w[5],z[4],m2,d0,d1,d2,d3,Ps,Rs,Ss;};
static Cof cof(const Par&p){Cof c;D one(1.),ve=p.v-p.ep,oe=one-p.ep,ae=AL*p.ep,av=AL*p.v;c.w[0]=-(ae*p.c1);c.w[1]=AL*p.sb*p.c1;c.w[2]=oe*p.sb*p.c1;c.w[3]=av*p.rb*p.c1;c.w[4]=ve*p.rb*p.c1;
 c.z[0]=-(ae*p.c2P);c.z[1]=av*p.c2P;c.z[2]=ve*p.c2P;c.z[3]=p.c2M;c.m2=AL*p.c2M;c.d0=ae*p.v*ve;c.d1=-(ae*(p.v+oe));c.d2=av;c.d3=oe*ve;c.Ps=p.P;c.Ss=p.q*p.sb;c.Rs=p.q*p.rb;return c;}
struct Ev{D L[4],H[3];D M;};
static double SCE=getenv("SCE")?atof(getenv("SCE")):1;
#include "ev.inc"
static int sgn(const D&x){if(!(x.r<INFINITY))return 0;I g=x.rng();return g.lo()>0?1:g.h<0?-1:0;}
struct Bd{double s=0,k[4]={0,0,0,0};};
static Bd midB(const Bd&a,const Bd&b){Bd m;m.s=.5*(a.s+b.s);for(int i=0;i<4;i++)m.k[i]=.5*(a.k[i]+b.k[i]);return m;}

struct Cell{double rr=0;Bd A,B;double a,b;int s[4],t[3];bool useH;int m;double inf[4];double L0,Ld;};
static vector<Cell>*DBG=0;
#include "dp.inc"
static bool no_(const Cell&z){return !z.s[1]&&!z.s[2]&&!z.s[3]&&!z.useH;}
#ifdef EPS0
static double SEND=10;
static const double W0A=.3;static double sgT(const Box&b,int h){return h?b.hi[0]:b.lo[0];}
#else
static double SEND=9;
static const double W0A=4;static double sgT(const Box&b,int h){return 1/sqrt(h?b.lo[0]:b.hi[0]);} // h=0,1: lower, upper value of sg (guides subdivision only)
#endif
static double WP=.5,CF=1;static int MAXC=getenv("MAXC")?atoi(getenv("MAXC")):30;
// returns true if certified; else suggests split direction
static bool STRIP=getenv("STRIP");static double WMIN=.001,KV=.02,IVT=.4,IVM=1e-4;
static double PCOR=getenv("PCOR")?atof(getenv("PCOR")):0;static long NSTM=20;static atomic<long>NCIR(0),NCIB(0);
// strip 0.88<=eta<=1: true if L>0 for all s>=10 with Z>=0.6
// strip 0.88<=eta<=1, s>=10: behaviour of L before the last fall.  1: L>0;  2: a zero of L is a passage from - to +;  3: at most + - +;  0: not decided
static int tailMode(const Par&p,double&tau,double&Kb,double s1){Kb=1e300;auto ip=[&](const D&x,const D&y,const D&z,const D&w){return x*z+p.be*(x*w+y*z)+p.Ch*(y*w);};
 D my=p.c2M*inv(p.et),x0=sc(p.sb*p.c1,6),y0=sc(my,-1),x1=sc(p.v*p.rb*p.c1,6),y1=p.v*(sc(p.c2P,6)+my),z0(0.),y2=sc(p.c2M,5);D dd=inv(p.P+D(.2));
 auto R=[&](const D&x){return x.rng();};I n00=R(ip(x0,y0,x0,y0));double e0=p.et.rng().lo(),e1=min(1.,p.et.rng().h),g=exp(-s1*e0)*(1+1e-9);tau=1; // |U1|>=40|U0|
 {I m11=R(ip(x1,y1,x1,y1)),m01=R(ip(x0,y0,x1,y1));if(s1>=10&&m11.lo()>1601*max(0.,n00.h)){if(n00.lo()>0){double t=g*sqrt(m11.h/n00.lo())*(1+1e-9),c=m01.h>0?min(m01.h/sqrt(n00.lo()*m11.lo()),.145):max(m01.h/sqrt(n00.h*m11.h),-.35);if(t<.95&&(t+c)/(1+2*c*t+t*t)<.15*(1-1e-9))tau=0;}return 3;}}
 if(!(n00.lo()>0))return 0;I i0=inv(n00);
 I n01=R(ip(x0,y0,x1,y1))*i0,n11=R(ip(x1,y1,x1,y1))*i0,n02=R(ip(x0,y0,z0,y2))*i0,n22=R(ip(z0,y2,z0,y2))*i0,kt=R(p.q*p.sb*dd),kr=R(p.q*p.rb*dd);
 {D q=ip(x0,y0,x1,y1)*inv(ip(x0,y0,x0,y0));I w=R(q);n01=I(max(n01.lo(),w.lo()),min(n01.h,w.h));q=ip(x1,y1,x1,y1)*inv(ip(x0,y0,x0,y0));w=R(q);n11=I(max(n11.lo(),w.lo()),min(n11.h,w.h));}
 kt=I(max(0.,kt.lo()),min(5.,kt.h));kr=I(max(0.,kr.lo()),min(5.,kr.h));n11=I(max(0.,n11.lo()),n11.h);
 double r1h=sqrt(n11.h)*(1+1e-9);I et(e0,e1);
 double d1=(1-e0)*(1+1e-12)+1e-15;I w(exp(-d1*max(s1,log(150/d1)/(1-d1)))*(1-1e-9),1); // e^{-(1-eta)s} as long as (1-eta)e^{eta s}<=150
 tau=0;
 double m=r1h+sqrt(sqrt(max(0.,n22.h)))*1.0001,mD=kt.h+sqrt(kr.h)*1.0001;if(m*g>.05||mD*g>.09)return 0;double sl3=92*(m*m*m+mD*mD*mD)*g; // remainder without K2
 I K0=I(3)*et*n01-I(3)*w*kt,K1=I(3)*et*(n11-I(2)*n01*n01)+I(3)*(I(1)+et)*w*(n02-kr)+I(3)*kt*kt*w*w;double k1=max(fabs(K1.lo()),fabs(K1.h));
 I n12=R(ip(x1,y1,z0,y2)*inv(ip(x0,y0,x0,y0))),K2=I(9)*et*n01*(I(1.3333333333333332,1.3333333333333335)*n01*n01-n11)+I(3)*(I(2)*et+I(1))*w*(n12-I(2)*n01*n02)+I(3)*(I(2)+et)*w*w*kt*kr-I(3)*w*w*w*kt*kt*kt;
 double sl=min(sl3,4.01*max(fabs(K2.lo()),fabs(K2.h))*g+340*(m*m*m*m+mD*mD*mD*mD)*g*g);
 double sm=(2.2*k1+sl)*g;if(m*g<=.02)Kb=max(fabs(K0.lo()),fabs(K0.h))+sm;if(1-e1+min(0.,K0.lo())*g>sm*g*(1+1e-9)||K0.lo()>sm)return 1;if(K0.h<-sm||K1.h<-sl)return 2;if(K1.lo()>sl)return 3;
 // q and rb small: K0=l*rb-n*q, K1=a*rb^2+b*q*rb+c*q^2, and K1<k*K0^2
 {I qi=R(p.q),ri=R(p.rb),Pi=R(p.P);if(!(Pi.lo()>0))return 0;double q0=max(0.,qi.lo()),r0=max(0.,ri.lo()),t0=1e300;if(q0+r0>0)t0=sl3/(q0*q0+r0*r0)*(1+1e-9);if(qi.h<=.1&&ri.h<=.1&&92*27*(kt.h+m+mD)*g<.034)t0=min(t0,.05);if(t0>1e3)return 0;I T(0,t0);D ip_=inv(p.P);D w1=sc(p.c1,6),w2=p.es*p.c1*(D(6.)+p.q*p.sb*ip_),w3=sc(p.et*p.es*p.c1*ip_,5);I sb=R(p.sb),d=R(dd),vi=R(p.v);
  I u1=R(ip(x0,y0,w1,w2))*i0,u2=R(ip(w1,w2,w1,w2))*i0,u3=R(ip(x0,y0,z0,w3))*i0;I l=I(3)*et*vi*u1,nn=I(3)*w*sb*d,a=I(3)*et*vi*vi*(u2-I(2)*u1*u1)+I(t0),b=I(3)*(I(1)+et)*w*(sb*u3-d),c=I(3)*w*w*sb*sb*d*d+I(t0);
  I J=a*nn*nn+b*l*nn+c*l*l;if(!(J.h<0&&l.lo()>0&&nn.lo()>0))return 0;I b2=b*b-I(4)*a*c;double k=max(0.,b2.h/(-4*J.h));k=max(k,max(a.h/(l.lo()*l.lo()),c.h/(nn.lo()*nn.lo())))*1.01+.01;
  if(k*max(fabs(K0.lo()),fabs(K0.h))*2.5*g<1)return 2;}
 return 0;}
// nearly constant curvature on [0,s1] (eta near 1): at s1 the tangent has directions (+,-); value al>0: every point b(y), y>=s1, has distance >=al*rho from the
// centre of curvature c=b(s1)+rho*N at s1.  Coordinates (x1, eta*sg*x2), metric [[1,be],[be,Ch]].
static double circGeo(const Par&p,double s1,bool sign){ // sign: the directions (+,-) at s1 are required
 typedef array<D,2>V;auto ip=[&](const V&x,const V&y){return x[0]*y[0]+p.be*(x[0]*y[1]+x[1]*y[0])+p.Ch*(x[1]*y[1]);};auto R=[](const D&x){return x.rng();};
 if(!(p.sb.rng().lo()>0&&p.et.rng().lo()>0))return 0;
 // all vectors are divided by the common factor P/c1 (which may vanish with sg): P->c1, P*rb*es->c2P, q*rb*sb*es->c2M/et, q*rb*es->Rh
 D a=AL,R3=p.q*p.rb,p2=p.q*p.sb,Me=p.c2M*inv(p.et),Rh=Me*inv(p.sb),x=ofI(I(exp(-s1)*(1-1e-13),exp(-s1)*(1+1e-13))),g=expT(-sc(p.et,s1)),f=STRIP?ofI(I(1-1.1e-8*s1,1)):expT(-sc(p.ep,s1)),gx=g*x; 
 // b'D^2/(q x)=U: the terms with their rates (exact, eps included)
 D one(1.),ie=ofI(I(exp(s1)*(1-1e-13),exp(s1)*(1+1e-13))),t1=a*p.ep*f*ie,t3=a*p.v*g,t4=p.c1*p.sb*(one-p.ep)*f,t5=(p.v-p.ep)*f*g;
 V A[6]={{-(t1*p.c1),-(t1*p.c2P)},{a*p.sb*p.c1,-(a*Me)},{t3*p.rb*p.c1,t3*(p.c2P+Me)},{t4,D(0.)},{t5*p.rb*p.c1,t5*p.c2P},{D(0.),p.c2M*gx}},U={D(0.),D(0.)},dU=U,c0={p.c1,-Rh},b,e;
 D rt[6]={one-p.ep,D(0.),-p.et,-p.ep,-(p.ep+p.et),-p.v};for(int k=0;k<6;k++)for(int i=0;i<2;i++){U[i]=U[i]+A[k][i];dU[i]=dU[i]+rt[k]*A[k][i];}
 if(sign&&!(R(U[0]).lo()>0&&R(U[1]).h<0))return 0;
 auto det=[](const V&x,const V&y){return x[0]*y[1]-x[1]*y[0];};D gm=sqrtT(p.Ch-p.be*p.be),DD=a+p.P*f+p2*x+R3*gx,iD=inv(DD),n2=ip(U,U),n1=sqrtT(n2);
 D T=-det(U,dU);if(!(R(n2).lo()>0))return 0;double a1_=0;
 // simple bound 1-L/rho, L=|c0-e|+2ry>=|b(s1)-b(y)|, where the common factor 1-P of L and rho has been cancelled; for P away from 0
 if(R(p.P).lo()>.05){D cP=p.c1*inv(p.P);V w0={cP,p.rb*p.es*cP},e0={(a*c0[0]+p.c1)*inv(a+p.P),a*c0[1]*inv(a+p.P)};double M=max(sqrt(R(ip(c0,c0)).h),sqrt(R(ip(e0,e0)).h))*(1+1e-12);
  double ry=R(x).h*(R(p.sb).h*M+R(g).h*(R(p.rb*p.es*cP).h*sqrt(R(p.Ch).h)+R(p.rb).h*M))*5.001,L=sqrt(R(ip(w0,w0)).h)*R(p.P*inv(a+p.P)).h*(1+1e-12)+2*ry;
  double q_=L*max(0.,R(T).h)*R(DD*DD*gm*inv(x*n1*n2)).h*(1+1e-9);if(q_<1)a1_=1-q_;}
 if(!(R(T).lo()>0))return a1_;
 D rho=p.q*x*n1*n2*iD*iD*inv(T*gm);b={(a*c0[0]+p.c1*f)*iD,(a*c0[1]-Rh*gx)*iD};D k=inv(n1*gm);V N={(p.be*U[0]+p.Ch*U[1])*k,-((U[0]+p.be*U[1])*k)}; // right normal
 D i1=inv(a+p.P);e={(a*c0[0]+p.c1)*i1,a*c0[1]*i1};V w,z;for(int i=0;i<2;i++){w[i]=b[i]+rho*N[i]-e[i];z[i]=c0[i]-e[i];}
 I ww=R(ip(w,w)),wz=R(ip(w,z)),zz=R(ip(z,z)),rh=R(rho);if(!(zz.lo()>0&&rh.lo()>0))return a1_;double t=wz.h>0?min(1.,wz.h/zz.lo()):0;double d2=ww.lo()-(2*t*wz.h)*(1+1e-12)+t*t*zz.lo()*(1-1e-12);if(!(d2>0))return a1_;
 double M=max(sqrt(R(ip(c0,c0)).h),sqrt(R(ip(e,e)).h))*(1+1e-12),ry=R(x).h*(R(p2).h*M+R(g).h*(R(Rh).h*sqrt(R(p.Ch).h)+R(R3).h*M))*5.001;
 double al_=(sqrt(d2)*(1-1e-12)-ry)/rh.h*(1-1e-9);return al_>a1_?al_:a1_;} // lower bound of dist/rho

// positive multiple of b'(s1) (coordinates (x1, eta*sg*x2)); the same terms as in circGeo
static array<D,2> dirU(const Par&p,double s1){D a=AL,Me=p.c2M*inv(p.et),one(1.),ie=ofI(I(exp(s1)*(1-1e-13),exp(s1)*(1+1e-13))),x=ofI(I(exp(-s1)*(1-1e-13),exp(-s1)*(1+1e-13))),g=expT(-sc(p.et,s1)),f=expT(-sc(p.ep,s1)),t1=a*p.ep*f*ie,t3=a*p.v*g,t4=p.c1*p.sb*(one-p.ep)*f,t5=(p.v-p.ep)*f*g;
 return {a*p.sb*p.c1-t1*p.c1+t3*p.rb*p.c1+t4+t5*p.rb*p.c1,t3*(p.c2P+Me)-t1*p.c2P-a*Me+t5*p.c2P+p.c2M*g*x};}
static int ECH=getenv("ECH")?atoi(getenv("ECH")):1;static int XC=getenv("XC")?atoi(getenv("XC")):120;static double XR=getenv("XR")?atof(getenv("XR")):.3;static const int NOCB=getenv("NOCB")?atoi(getenv("NOCB")):0; // NOCB=1: without Lemma circb; 2: only l>=0 on [0,Sa]; 3: only one sign on [0,Sa]
static double CET=getenv("CET")?atof(getenv("CET")):.6;static int NT=getenv("NT")?atoi(getenv("NT")):5;static int SUB=getenv("SUB")?atoi(getenv("SUB")):2; // rule for the subdivision: 1 or 2
static double PRA=getenv("PRA")?atof(getenv("PRA")):.002;static double PRR=getenv("PRR")?atof(getenv("PRR")):.1;static double PDV=getenv("PDV")?atof(getenv("PDV")):.2;
static double NLH=getenv("NLH")?atof(getenv("NLH")):.1;static double NLF=getenv("NLF")?atof(getenv("NLF")):.8;static int NLN=getenv("NLN")?atoi(getenv("NLN")):1;
#ifdef TEST
static double*TS=0; // for tests/tstail.cpp
static double*CB=0; // for tests/tcircb.cpp
#endif
static bool doBox(int ch,const Box&b,int&dir,int&nc,double*dbg=0){Par p=build(ch,b);if(p.empty)return true;
 if(PCOR>0){I r_=p.rb.rng(),s_=p.sb.rng();if(p.P.rng().lo()>PCOR*(1+1e-9)*min(r_.h,s_.h))return true;} // only the part P<=PCOR*min(rb,1-rb) is wanted
Cof c=cof(p);
#ifdef EPS0
 double S1=SEND;
#else
 double S1=max(14.,log(1/p.epl)+SEND);
#endif
 double tau=1e9,Kb=1e300;int tmd=0;bool rise=false; // rise: L'>0 at s=S1
 // strip: the window ends at the first s1 with a good tail; for a tail of type 3 (+ - +) at some s1 where L falls at the centre of the box, else at SEND
 double Sc=0,Kc=1e300; // first s1 at which Kb<.6
 if(STRIP){double s3=0;for(double s1=SEND-5;s1<=SEND;s1++){int m_=tailMode(p,tau,Kb,s1);if(!Sc&&Kb<.6){Sc=s1;Kc=Kb;}if(m_==1||m_==2){tmd=m_;S1=s1;break;}if(m_==3&&!s3){Ev o;ev(p,c,D(s1),1,o,false);nc++;if(o.L[1].c[0]<0||s1==SEND)s3=s1;}}
  if(!tmd&&s3){S1=s3;tmd=tailMode(p,tau,Kb,s3);if(tmd==3&&tau==0){Ev o;ev(p,c,D(S1),1,o,false);nc++;rise=sgn(o.L[1])>0;}}}
#ifdef TEST
 if(TS){TS[0]=S1;TS[1]=tmd;TS[2]=tau;TS[3]=rise;return true;}
#endif
 vector<Cell>cs;deque<pair<double,double>>q;vector<pair<double,double>>st;
#include "mkc.inc"
 // adds an upper bound of the integral of |L| over [0,Sr] to V (1e300 if there is none below .5)
 auto addV=[&](double Sr,double&V,double Sl=0,double Lm=.5){vector<pair<double,double>>e_;for(double x=Sr;x>Sl+.3;x-=.25)e_.push_back({x-.25,x});e_.push_back({Sl,e_.empty()?Sr:e_.back().first});if(e_.back().second<=Sl)e_.pop_back();int n_=0;
  while(!e_.empty()&&V<=Lm){auto q_=e_.back();e_.pop_back();double w_=q_.second-q_.first;Bd a_,b_;a_.s=q_.first;b_.s=q_.second;Ev o;ev(p,c,tm(a_,b_),0,o,false);nc++;bool ok_=o.L[0].r<INFINITY;if((!ok_||o.L[0].dev()>.03)&&w_>.02&&n_<400){n_++;if(ok_){I g_=o.L[0].rng();if(g_.lo()*w_>.4||-g_.h*w_>.4){V=1e300;break;}}double m_=.5*(q_.first+q_.second);e_.push_back({m_,q_.second});e_.push_back({q_.first,m_});continue;}if(!ok_){V=1e300;break;}I g_=o.L[0].rng();V+=w_*max(fabs(g_.lo()),fabs(g_.h));}
  if(!e_.empty())V=1e300;};
 // nearly constant curvature: total variation of log(curvature radius) at most .3 up to the time s* where L/g stops being small
 if(STRIP&&(tmd==1||tmd==2||Sc>0)){const bool t12=tmd==1||tmd==2;const double Sr=t12?S1:Sc;double V=t12?0.:2.3*Kc*exp(-Sr*p.et.rng().lo())*1.01;addV(Sr,V);
  if(V<=.5){double al_=min(1.,circGeo(p,Sr,t12));if(al_>.3&&V<=log(1+.7*al_)*(1-1e-9)){NCIR++;return true;}}}
 // the same for the finite window with the tail of Lemma tail: s_* is the first end of a cell after which L has the signs + - only (or - + -, if T(s_*) has the signs (+,-))

 int vt_=0,vc_=0;auto circMain=[&]()->bool{if(STRIP||SEND==10||p.et.rng().lo()<CET||p.et.rng().h>2-CET)return false;const int n=cs.size();
  auto cnt=[&](int j,bool up){DP d;for(int i=0;i<16;i++)d.v[i]=up?0:(i&1);for(int k=j;k<n;k++){const Cell&z=cs[k];if(z.m>0)return 9;d.add(z);}return d.top();};
  for(int sg_=0;sg_<2;sg_++){int lo_=-1,j=n;while(j-lo_>1){int m_=(j+lo_)/2;if(cnt(m_,!sg_)<=(sg_?1:0))j=m_;else lo_=m_;}if(j==n||j==0)continue; /* the count does not increase with the first cell */double q_=0;for(int i=0;i<4;i++)q_+=fabs(cs[j].A.k[i]);const double Sr=(cs[j].A.s+q_)*(1+1e-12),S0=(cs[j].A.s-q_)*(1-1e-12);if(!(S0>.3))continue; /* S0<=s_*<=Sr on the box */
   double est=0;for(int k=0;k<j;k++)est+=fabs(cs[k].L0)*(cs[k].b-cs[k].a);if(!(est<.6)||vt_>=3)continue;vt_++;double al_=min(1.,circGeo(p,S0,sg_));if(!(al_>.3))continue;double V=0;addV(Sr,V);if(V<=log(1+.7*al_)*(1-1e-9)){NCIR++;return true;}}
  // the same with the sign + on [0,Sa] (Lemma circb): the variation is needed on [Sa,s_*] only
  if(NOCB!=1){int ja=0;const int s0_=NOCB==2?max(cs[0].s[0],0):cs[0].s[0];while(s0_&&ja<n&&cs[ja].s[0]==s0_&&cs[ja].m<=0)ja++;
   int jc=0;if(s0_<0&&(NOCB==0||NOCB>3)){int k=ja;while(k<n&&!cs[k].s[0]&&cs[k].s[1]>0&&cs[k].m<=0)k++;int e_=k;while(k<n&&cs[k].s[0]>0&&cs[k].m<=0)k++;if(k>e_){jc=e_;ja=k;}} // jc>0: signs -,+ on [0,Sa], one passage before the cell jc
if(ja>0&&ja<n){int lo_=ja-1,j=n;while(j-lo_>1){int m_=(j+lo_)/2;if(cnt(m_,true)<=0)j=m_;else lo_=m_;}
   if(j<n){double q_=0,r_=0;for(int i=0;i<4;i++){q_+=fabs(cs[j].A.k[i]);r_+=fabs(cs[ja].A.k[i]);}const double Sr=(cs[j].A.s+q_)*(1+1e-12),S0=(cs[j].A.s-q_)*(1-1e-12),Sa=(cs[ja].A.s-r_)*(1-1e-12);
    double est=0;for(int k=ja;k<j;k++)est+=fabs(cs[k].L0)*(cs[k].b-cs[k].a);
    if(Sa>0&&S0>.3&&S0>=Sa&&est<.5&&vc_<6){vc_++;double al_=min(1.,circGeo(p,S0,true));if(al_>.05&&s0_<0){double Sc=Sa;if(jc){double r1=0;for(int i=0;i<4;i++)r1+=fabs(cs[jc].A.k[i]);Sc=(cs[jc].A.s+r1)*(1+1e-12);}auto v0=dirU(p,0),va=dirU(p,Sc);const bool q90=(v0[0]*va[0]+p.be*(v0[0]*va[1]+v0[1]*va[0])+p.Ch*(v0[1]*va[1])).rng().lo()>0;double Va=0;addV(Sc,Va,0,q90?2:.69);al_=Va>2||(jc&&!q90)?0:min(al_,(q90?exp(-Va):2*exp(-Va)-1)*(1-1e-9)-1e-9);} /* l<=0 on [0,Sa]; q90: theta(Sa)<pi/2 */ if(al_>.01){auto u0=dirU(p,0),ua=dirU(p,Sa),ur=dirU(p,Sr);
     I c_=(u0[0]*ua[1]-u0[1]*ua[0]).rng(),d_=(ua[0]*ur[0]+p.be*(ua[0]*ur[1]+ua[1]*ur[0])+p.Ch*(ua[1]*ur[1])).rng();
     if(c_.h<0&&d_.lo()>0){double V=0;addV(Sr,V,Sa);if(V<=log(1+.7*al_)*(1-1e-9)){NCIR++;NCIB++;
#ifdef TEST
 if(CB){CB[0]=Sa;CB[1]=S0;CB[2]=Sr;CB[3]=V;CB[4]=al_;}
#endif
 return true;}}}}}}}
  return false;};
 int n0_=cs.size();{const double W0[4]={W0A,1,1,1};double lv=0;for(int i=0;i<4;i++)lv-=log2((b.hi[i]-b.lo[i])/W0[i]);n0_+=(int)max(0.,CF*lv);}
 double nl_=1e300;int ns_=0; // give up refining in s when the length without information does not shrink (guides subdivision only)
 for(;;){DP d;int bad=-1;double wd=0;for(auto&z:cs)d.step(z);int tp=d.top();if(STRIP){if(!tmd)tp=99;for(int i=0;i<16;i++)if(!(i&1)||(tmd==3&&!(tau==0&&(rise||(i&2)))))tp=max(tp,d.v[i]+1);}if(tp<=d.lim()&&(tp>=0||cs.back().m>0)){if(DBG)*DBG=cs;return true;}
  if(circMain())return true;
  if((int)cs.size()>=n0_+MAXC){ // go on if the remainders dominate: then smaller boxes would not help
   if(STRIP||(int)cs.size()>=n0_+MAXC+XC)break;double r_=0;int k_=0;for(auto&z:cs)if(z.m<=0&&!z.s[0]&&no_(z)){r_+=z.rr;k_++;}if(!k_||r_<XR*k_)break;}
  // refine all cells without any information or, if none, widest ambiguous
  vector<Cell>n;bool ch_=false;int cnt=0;auto no=[](const Cell&z){return z.m<=0&&!z.s[0]&&no_(z)&&z.b-z.a>WMIN*(1+.1*z.a);};for(auto&z:cs)if(no(z))cnt++;bool any=cnt>0;if(any&&SUB==2){double q_=0,h_=0;for(auto&z:cs)if(no(z)){q_+=z.b-z.a;double f_=0;for(int i=0;i<4;i++)f_+=z.inf[i];if(f_>NLH)h_+=z.b-z.a;}if(q_>NLF*nl_&&h_>.5*q_){if(++ns_>=NLN)break;}else ns_=0;nl_=q_;}for(auto&z:cs){bool amb=z.m<=0&&!z.s[0]&&(any?no(z):true);if(!any&&z.m==0)amb=true;if(amb&&z.b-z.a>WMIN*(1+.1*z.a)){Bd m=midB(z.A,z.B);n.push_back(mk(z.A,m));n.push_back(mk(m,z.B));ch_=true;}else n.push_back(z);}cs.swap(n);if(!ch_)break;}
 if(DBG)*DBG=cs;
 double t[4]={0};for(auto&z:cs)if(z.m<=0&&!z.s[0]){double w_=no_(z)?1:.1;double m=0;for(int i=0;i<4;i++)m+=z.inf[i];if(m>0)for(int i=0;i<4;i++)t[i]+=w_*z.inf[i]/m;}{const double W0[4]={W0A,ch==4?.1:1+.3*b.lo[1],ch==5||ch==6?.1:1.,ch==7?.1:1.};for(int i=0;i<4;i++)t[i]*=pow((b.hi[i]-b.lo[i])/W0[i],WP);}dir=0;for(int i=1;i<4;i++)if(t[i]>t[dir])dir=i;
 if(SUB==2&&(ch==0||ch==2||ch==7)){ // P is a function of the coordinates: when it is badly known, reduce the largest contribution to its width (guides subdivision only)
  double r0=b.lo[2],r1=b.hi[2],s0=sgT(b,0),s1=sgT(b,1),rl=min(r0*(1-r0),r1*(1-r1)),rh=r0<=.5&&r1>=.5?.25:max(r0*(1-r0),r1*(1-r1)),e1=b.hi[1]*b.hi[1],e0=b.lo[1]*b.lo[1],mh=e1*s1*rh,z1=ch==0?b.hi[3]:1/(b.lo[3]+1e-300),z0=ch==0?b.lo[3]:1/b.hi[3],T=PDV*(ch==0?2.5:ch==7?5*PS:1);
  double q[4]={z1*mh*(1-s0/s1),z1*mh*(1-e0/e1),z1*e1*s1*(rh-rl),mh*(z1-z0)};double w_[4]={1,1,1,1};int k=0;for(int i=1;i<4;i++)if(q[i]>q[k])k=i;if(q[k]>T&&(b.lo[3]>0||ch==0)){dir=k;return false;}}
 if((ch==7||ch==2)&&p.iv>IVM&&b.lo[3]>0){ // P=m0/mu is not a good Taylor model: reduce the relative widths of sg, mu, eta, rb first (guides subdivision only)
  double e0=max(b.lo[1],ch==2?1e-3*b.hi[1]:ET0),r0=max(b.lo[2],ch==2?1e-2:RB0),r1=min(b.hi[2],1-(ch==2?1e-2:RB0)),q[4]={1-sgT(b,0)/sgT(b,1),log(b.hi[3]/b.lo[3]),2*log(b.hi[1]/e0),max(log(r1/r0),log((1-r0)/(1-r1)))};const int dd_[4]={0,3,1,2};int k=0;for(int i=1;i<4;i++)if(q[i]>q[k])k=i;if(q[k]>.25){dir=dd_[k];return false;}}
 if((ch==7||ch==2)&&(p.iv>IVM||SUB==2&&p.P.r>max(PRA,PRR*p.P.rng().h))&&b.lo[3]>0){ // P=m0/mu is not a good Taylor model: reduce the relative widths of sg, mu, eta, rb first (guides subdivision only)
  double e0=max(b.lo[1],ch==2?1e-3*b.hi[1]:ET0),r0=max(b.lo[2],ch==2?1e-2:RB0),r1=min(b.hi[2],1-(ch==2?1e-2:RB0)),q[4]={1-sgT(b,0)/sgT(b,1),log(b.hi[3]/b.lo[3]),2*log(b.hi[1]/e0),max(log(r1/r0),log((1-r0)/(1-r1)))};const int dd_[4]={0,3,1,2};int k=0;for(int i=1;i<4;i++)if(q[i]>q[k])k=i;if(q[k]>.25){dir=dd_[k];return false;}}
 if((ch>3||ch==3&&RUNS)&&(ch==3||ch==7||sgT(b,0)>0)&&p.iv>IVM&&p.iv>KV*max(max((b.hi[0]-b.lo[0])/W0A,ch==5||ch==6?0.:b.hi[2]-b.lo[2]),max(b.hi[1]-b.lo[1],b.hi[3]-b.lo[3]))&&!(ch==4&&(b.lo[2]==0||b.hi[2]>=1)&&b.hi[2]-b.lo[2]<=RB1&&b.hi[1]*b.hi[3]<.5*ET1*ET1*sgT(b,0))){double R=0;int k=0;for(auto&z:cs)if(z.m<=0&&!z.s[0]){R+=z.rr;k++;}if(k&&R>IVT*k){if(ch==3){double e0=max(b.lo[1],ET0),e1=b.hi[1],r0=max(b.lo[2],RB0),r1=min(b.hi[2],1-RB0),qe=2*log(e1/e0),qr=max(log(r1/r0),log((1-r0)/(1-r1))),sgh=sgT(b,1);double mh=e1*e1*sgh*min(.25,min(r1,1-r0)),qp=b.lo[3]>0?log(b.hi[3]/b.lo[3]):b.hi[3]*(b.hi[3]<=PS?MU1:MU0)>mh?1e9:0;if(max(qp,max(qe,qr))>.25){dir=qp>=qe&&qp>=qr?3:qe>=qr?1:2;return false;}}if(ch==4&&b.hi[2]-b.lo[2]>.004&&(b.lo[2]<RB1&&b.hi[2]>RB1||b.hi[2]>1-RB1&&b.lo[2]<1-RB1||b.hi[2]-b.lo[2]>.3)&&b.hi[1]*b.hi[3]<.02*ET0*ET0*sgT(b,0)){dir=2;return false;}double be=1.3;int bd=-1;if(ch!=3)for(int i=1;i<4;i++){double a_=b.lo[i],h_=b.hi[i];double q=h_/(a_+1e-300);if(i==2&&ch==4)q=min(q,(1-a_)/(1-h_+1e-300)>q?q:1e300),q=max(h_/(a_+1e-300),(1-a_)/(1-h_+1e-300));if(a_==0&&!(i==2&&ch==4))q=1e200*h_;if(i==2&&ch==4&&(a_==0||h_>=1))q=a_==0&&h_>=1?10:min(a_==0?1e200:h_/a_,h_>=1?1e200:(1-a_)/(1-h_))<1e199?4:4;if(q>be){be=q;bd=i;}}if(bd>=0){dir=bd;return false;}}}if(t[dir]==0){for(int i=0;i<4;i++)if(b.hi[i]-b.lo[i]>b.hi[dir]-b.lo[dir])dir=i;}
 {double w_=dir==0?1-sgT(b,0)/sgT(b,1):dir==1?2*log(b.hi[1]/max(b.lo[1],1e-300)):dir==2?max(log(b.hi[2]/max(b.lo[2],RB0)),log((1-b.lo[2])/max(1-b.hi[2],RB0))):1e9; // no long thin boxes in the last coordinate (guides subdivision only)
  if(STRIP&&(ch==7||ch==2)&&b.hi[3]>1.3*b.lo[3]&&w_<.2*log(b.hi[3]/b.lo[3]))dir=3;
  if(NT&&ch==3&&b.hi[3]-b.lo[3]>.05&&w_<NT*.01)dir=3;}
 return false;}
int main(int ac,char**av){fesetround(FE_UPWARD);tabs();AL=ofI(I(.2*(1-1e-15),.2*(1+1e-15)));int ch=atoi(av[1]),th=atoi(av[2]);double secs=atof(av[3]);Box B;if(ac>11)for(int i=0;i<4;i++){B.lo[i]=atof(av[4+2*i]);B.hi[i]=atof(av[5+2*i]);}
 if(getenv("SEND"))SEND=atof(getenv("SEND"));RUNS=getenv("RUNS");if(SUB==1){CF=4;MAXC=60;}if(getenv("CF"))CF=atof(getenv("CF"));if(getenv("NSTM"))NSTM=atol(getenv("NSTM"));if(getenv("ET0"))ET0=atof(getenv("ET0"));if(getenv("RB0"))RB0=atof(getenv("RB0"));if(getenv("WMIN"))WMIN=atof(getenv("WMIN"));if(getenv("PW"))PW=atof(getenv("PW"));if(getenv("PS"))PS=atof(getenv("PS"));if(getenv("MU1"))MU1=atof(getenv("MU1"));
#ifdef EPS0
#endif
 if(getenv("KV"))KV=atof(getenv("KV"));if(getenv("IVM"))IVM=atof(getenv("IVM"));if(getenv("IVT"))IVT=atof(getenv("IVT"));if(getenv("WP"))WP=atof(getenv("WP"));int MD=getenv("MD")?atoi(getenv("MD")):120;
 if(secs<0){vector<Cell>keep;int dir=0,nc=0;DBG=&keep;bool ok=doBox(ch,B,dir,nc);printf("ok %d dir %d nc %d\n",ok,dir,nc);for(auto&z:keep)if(z.m<=0&&!z.s[0])printf("%.4g-%.4g m%d s %d %d %d %d H%d %d %d %d inf %.2g %.2g %.2g %.2g L %.3g +- %.2g\n",z.a,z.b,z.m,z.s[0],z.s[1],z.s[2],z.s[3],z.useH,z.t[0],z.t[1],z.t[2],z.inf[0],z.inf[1],z.inf[2],z.inf[3],z.L0,z.Ld);return 0;}
 if(secs>0){mutex mu;double sum=0,sq=0,mx=0,tm=0;long n=0,nb=0;Box worst=B;int wdp=0;auto t0=chrono::steady_clock::now();vector<thread>T;for(int t=0;t<th;t++)T.emplace_back([&,t]{fesetround(FE_UPWARD);mt19937_64 g(100*t+7+(getenv("SEED")?atoi(getenv("SEED")):0));
   while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){Box b=B;double w=1,bx=0,cells=0;int dep=0;for(;;){int dir=0,nc=0;bool ok=doBox(ch,b,dir,nc);bx+=w;cells+=w*nc;if(ok)break;if(++dep>MD){lock_guard<mutex>l(mu);printf("stuck %.6g %.6g %.6g %.6g dir %d w %g\n",b.lo[0],b.lo[1],b.lo[2],b.lo[3],dir,w);break;}double m=.5*(b.lo[dir]+b.hi[dir]);if(g()&1)b.lo[dir]=m;else b.hi[dir]=m;w*=2;}
    lock_guard<mutex>l(mu);sum+=w;sq+=w*w;tm+=cells;n++;if(w>mx){mx=w;worst=b;wdp=dep;}}});for(auto&x:T)x.join();
  double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();printf("chart %d trials %ld leaves %.3g +- %.2g cells %.3g mx %.3g depth %d at",ch,n,sum/n,sqrt(sq/n)/sqrt((double)n),tm/n,mx,wdp);for(int i=0;i<4;i++)printf(" [%.5g %.5g]",worst.lo[i],worst.hi[i]);puts("");return 0;}
 // full run: depth-first with a shared stack
 {mutex mu;vector<pair<Box,int>>st;st.push_back({B,0});int busy=0;atomic<long>nb(0),nl(0),nce(0),nst(0);double vol=0,lastp=0;auto t0=chrono::steady_clock::now();vector<thread>T;bool stop=false;double lim_=getenv("TLIM")?atof(getenv("TLIM")):1e18;
  for(int t=0;t<th;t++)T.emplace_back([&]{fesetround(FE_UPWARD);for(;;){pair<Box,int>x;{unique_lock<mutex>l(mu);if(stop)return;if(st.empty()){if(!busy){return;}l.unlock();this_thread::sleep_for(chrono::milliseconds(2));continue;}x=st.back();st.pop_back();busy++;}
    vector<pair<Box,int>>loc;loc.push_back(x);int n=0;double dv=0;Box lastb=x.first;while(!loc.empty()&&n<200){auto y=loc.back();loc.pop_back();n++;int dir=0,nc=0;nb++;bool ok=doBox(ch,y.first,dir,nc);nce+=nc;if(ok){nl++;dv+=ldexp(1.,-y.second);lastb=y.first;continue;}if(y.second>=MD){nst++;lock_guard<mutex>l(mu);printf("stuck %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",y.first.lo[0],y.first.hi[0],y.first.lo[1],y.first.hi[1],y.first.lo[2],y.first.hi[2],y.first.lo[3],y.first.hi[3]);fflush(stdout);if(nst>NSTM)stop=true;continue;}
     double m=.5*(y.first.lo[dir]+y.first.hi[dir]);auto z=y;z.second++;y.second++;z.first.lo[dir]=m;y.first.hi[dir]=m;loc.push_back(z);loc.push_back(y);}
    {lock_guard<mutex>l(mu);for(auto&y:loc)st.push_back(y);busy--;vol+=dv;{double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();if(el>lastp+10){lastp=el;fprintf(stderr,"%.0fs vol %.9f cells %.3g leaves %ld at [%.4g %.4g] [%.4g %.4g] [%.4g %.4g] [%.4g %.4g]\n",el,vol,(double)nce,(long)nl,lastb.lo[0],lastb.hi[0],lastb.lo[1],lastb.hi[1],lastb.lo[2],lastb.hi[2],lastb.lo[3],lastb.hi[3]);}}if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>lim_)stop=true;}}});for(auto&x:T)x.join();
  double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();bool done=st.empty()&&nst==0;printf("ET0 %g RB0 %g PS %g MU1 %g ET1 %g STRIP %d SEND %g PCOR %g ",ET0,RB0,PS,MU1,ET1,(int)STRIP,SEND,PCOR);printf("circb %ld ",(long)NCIB);
#ifdef CNT
 printf("CNT I %ld D %ld max %g ",(long)NI_,(long)ND_,(double)MX_);
#endif
printf("%s chart %d runs %d box [%.6g %.6g] [%.6g %.6g] [%.6g %.6g] [%.6g %.6g] boxes %ld leaves %ld cells %ld stuck %ld left %ld circ %ld sec %.0f\n",done?"DONE":"NOT-DONE",ch,(int)RUNS,B.lo[0],B.hi[0],B.lo[1],B.hi[1],B.lo[2],B.hi[2],B.lo[3],B.hi[3],(long)nb,(long)nl,(long)nce,(long)nst,(long)st.size(),(long)NCIR,el);return done?0:1;}
}
