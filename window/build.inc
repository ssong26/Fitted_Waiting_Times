#ifdef EPS0
// variant for u -> infinity: coordinate 0 is sg=A^(-1/2); ep=1/u is a small unknown number between its bounds on the box
#endif
// Charts.  A, eta=v-1, rb=p3/(1-P), P=p1 and mu=eta^2*sg*rb*(1-rb)/P, sg=A^(-1/2).   c1:c2P:c2M = P : eta*sg*rb*P : eta^2*sg*rb*(1-rb)*(1-P)
//  0: (A,eta,rb,1/mu), mu>=1        2: (A,eta,rb,mu), MU0<=mu<=1       3: (A,eta,rb,P), mu<=MU0, eta>=ET0 and RB0<=rb<=1-RB0
//  7: (A,eta,rb,mu), mu<=MU0, P<=PS, eta and rb as in chart 3; then chart 3 is needed for P>=PS only
//  4: (A,mu,rb,P), mu<=MU0, eta<=ET0 (eta<=ET1 where rb<=RB1 or rb>=1-RB1)    eta>=ET1: 5: (A,eta,mu,P), rb<=RB0    6: (A,eta,mu,P), 1-rb<=RB0
static double PW=2.5,ET0=.003,RB0=.003;static const double MU0=.1,RB1=.01;static double ET1=getenv("ET1")?atof(getenv("ET1")):.003;
static double PS=.1,MU1=.01; // chart 3 with P<=PS covers mu<=MU1 only, chart 7 covers MU1<=mu<=MU0
static Par build(int ch,const Box&b,bool nochk=false){Par p;D one(1.);D z=var(3,b.lo[3],b.hi[3]);double e0=b.lo[1],e1=b.hi[1],r0=b.lo[2],r1=b.hi[2];
 auto EM=[&]{p.empty=true;return !nochk;};if(ch==3||ch==7){if((e1<ET0||r1<RB0||r0>1-RB0)&&EM())return p;e0=max(e0,ET0);r0=max(r0,RB0);r1=min(r1,1-RB0);if((e1<=e0||r1<=r0)&&EM())return p;}else if(ch>4){if(e1<ET1&&EM())return p;e0=max(e0,ET1);if(e1<=e0&&EM())return p;}D unit=ofI(I(0,1)),INFD(1.);INFD.r=INFINITY;const double dn=1-2e-15,up=1+2e-15;
#ifdef EPS0
 double sgl=b.lo[0]*dn,sgh=b.hi[0]*up;D sg=var(0,b.lo[0],b.hi[0]);
#else
 D A=var(0,b.lo[0],b.hi[0]);double sgl=1/sqrt(b.hi[0])*dn,sgh=1/sqrt(b.lo[0])*up;D sg=sqrtT(inv(A));
#endif
 D mc=var(ch==4?1:2,ch==4?b.lo[1]:b.lo[2],ch==4?b.hi[1]:b.hi[2]);
 // charts 4,5,6: the third small quantity is a function of the coordinates, since mu*P=eta^2*sg*rb*(1-rb); it is replaced by an interval [0,bound] when that is narrower
 if(ch==4){const double EL=r1<=RB1||r0>=1-RB1?ET1:ET0;p.rb=var(2,r0,r1);p.sb=one-p.rb;double rl=min(r0*(1-r0),r1*(1-r1))*dn,rh=(r0<=.5&&r1>=.5?.25:max(r0*(1-r0),r1*(1-r1)))*up;
  if(sqrt(b.lo[1]*b.lo[3]/(sgh*rh))*dn*dn>EL&&EM())return p;e0=0;e1=EL;if(rl>0)e1=min(EL,sqrt(b.hi[1]*b.hi[3]/(sgl*rl))*up*up);p.et=ofI(I(0,e1));if(rl>0&&b.lo[1]*b.lo[3]>0){D w=sqrtT(mc*z*inv(sg*p.rb*p.sb));if(w.dev()<PW*p.et.dev())p.et=w;}p.iv=p.et.r;}
 else{p.et=var(1,e0,e1);if(ch==5||ch==6){double wl=b.lo[2]*b.lo[3]/(e1*e1*sgh)*dn*dn,h=RB0;if(wl>RB0&&EM())return p;if(e0>0){double wh=b.hi[2]*b.hi[3]/(e0*e0*sgl)*up*up;if(wh<.24)h=min(h,2*wh/(1+sqrt((1-4*wh)*(1-1e-14))*(1-1e-14))*(1+1e-14));}
   D t=ofI(I(0,h));if(e0>0&&b.hi[2]*b.hi[3]/(e0*e0*sgl)<.2){D w=mc*z*inv(p.et*p.et*sg);D q=sc(w*inv(one+sqrtT(one-sc(w,4))),2);if(q.dev()<PW*t.dev())t=q;}p.iv=t.r;
   if(ch==5){r0=0;r1=h;p.rb=t;p.sb=one-t;}else{r0=1-h;r1=1;p.sb=t;p.rb=one-t;}}
  else{p.rb=var(2,r0,r1);p.sb=one-p.rb;}}
 p.es=p.et*sg;p.vh=1+e1;p.v=one+p.et;
#ifndef EPS0
 if(e0>=1&&b.lo[0]>=.1178&&!nochk){ // A*C>=3.3*B^2 with u>=2, v>=2 is covered by the other theorem; C increases in v, B increases in u and in v
  double uh=1/(epA(b.hi[0])*(1-1e-13))*up,vh=1+e1,vl=1+e0,Cl=log((2+e0)*(2+e0)/(4*vl))*(1-1e-13)-1e-14,Bh=log(2*(1+uh*vh)/((1+uh)*(1+vh)))*(1+1e-13)+1e-14;if(b.lo[0]*Cl>=3.31*Bh*Bh){p.empty=true;return p;}}
{D y=expT(-A);p.ep=y*inv(D(2.)-y+sc(sqrtT(one-y),2));p.epl=epA(b.hi[0])*(1-1e-13);p.eph=epA(b.lo[0])*(1+1e-13);}
#else
 {double l=b.lo[0]>.1?epA(1/(b.lo[0]*b.lo[0])*up)*(1-1e-12):0.,h=epA(1/(max(b.hi[0],.1)*max(b.hi[0],.1))*dn)*(1+1e-12);p.ep=ofI(I(l,h));}
#endif
 p.be=sg*(one-p.ep)*inv((one+p.ep)*(one+p.v))*phi(p.et*(one-p.ep)*inv((one+p.ep)*(one+p.v)));p.Ch=sc(inv(p.v),.25)*phi(sc(p.et*p.et*inv(p.v),.25));
 D m0=p.et*p.et*sg*p.rb*p.sb,mu;double rl=min(r0*(1-r0),r1*(1-r1))*dn,rh=(r0<=.5&&r1>=.5?.25:max(r0*(1-r0),r1*(1-r1)))*up;double ml=e0*e0*sgl*rl*dn,mh=e1*e1*sgh*rh*up; // ml<=m0<=mh
 if(ch==0){if(b.lo[3]*ml>1&&EM())return p;p.P=z*m0;if(!(p.P.rng().h<=1))p.P=better(p.P,unit);p.q=one-p.P;p.c1=z;p.c2P=z*p.et*sg*p.rb;p.c2M=p.q;return fin(p);}
 if(ch==7){mu=z;if(ml>b.hi[3]*PS*up&&EM())return p;double h=PS;D w=INFD;if(b.lo[3]>0){w=m0*inv(mu);h=min(h,mh/b.lo[3]*up);}D f=ofI(I(0,h));if(w.dev()<PW*f.dev())p.P=w;else{p.P=f;p.iv=f.r;}}
 else if(ch==2){mu=z;if(ml>b.hi[3]&&EM())return p;D w=b.lo[3]>0?m0*inv(mu):INFD;if(w.dev()<PW*unit.dev())p.P=w;else{p.P=unit;p.iv=1;}}
 else{p.P=z;if(ch==3){const double MC=b.hi[3]<=PS?MU1:MU0;if(ml>MC*b.hi[3]*up&&EM())return p;double h=MC,pl=max(b.lo[3],min(ml/MC*dn*dn,b.hi[3]));if(pl>b.lo[3])p.P=var(3,pl,b.hi[3]); // P>=ml/MC, since mu<=MC
  D w=INFD;if(pl>0){w=m0*inv(p.P);h=min(h,mh/pl*up);}D f=ofI(I(min(ml/b.hi[3]*dn,h),h));if(w.dev()<PW*f.dev())mu=w;else{mu=f;p.iv=f.r;}}
  else mu=mc;}
 p.q=one-p.P;p.c1=one;p.c2P=p.et*sg*p.rb;p.c2M=mu*p.q;return fin(p);}
