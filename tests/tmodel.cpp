// random boxes and random points in them; prints the Taylor value and the remainder of the seven functions and of M for tst.py
#define main main_
#include "vx.cpp"
#undef main
static double pv(const D&x,const double*t){ // value of the polynomial part at t
 long double s=x.c[0];for(int k=1;k<NC;k++)if(x.c[k]!=0){long double q=x.c[k];for(int i=0;i<NV;i++)for(int j=0;j<EX[k][i];j++)q*=t[i];s+=q;}return s;}
int main(int ac,char**av){int N=atoi(av[1]);mt19937_64 g(atoi(av[2]));fesetround(FE_UPWARD);tabs();AL=ofI(I(.2*(1-1e-15),.2*(1+1e-15)));auto U=[&]{return g()/18446744073709551616.;};int chs[]={0,2,3,4,5,6,7};
 for(int n=0;n<N;){int ch=chs[g()%7];Box b;
#ifdef EPS0
 double Amax=.2427,Amin=0;
#else
 double Amax=g()%2?2:30,Amin=.1178;
#endif
double h[4]={ch==4?.1:U()<.4?1:39,1,1,1};
  double top[4]={Amax,ch==4?.1:(g()%2?1.:39.),ch==5||ch==6?.1:1.,ch==7?.1:1.},bot[4]={Amin,0,0,ch==2?.1:ch==7?MU1:0};
  for(int i=0;i<4;i++){double w=(top[i]-bot[i])*pow(2,-floor(U()*14));int m=(int)round((top[i]-bot[i])/w);int k=g()%5==0?0:g()%5==0?m-1:g()%m;b.lo[i]=bot[i]+k*w;b.hi[i]=b.lo[i]+w;}
  Par p=build(ch,b);if(p.empty){continue;}Box pb=b;if(ch==3||ch==7){pb.lo[1]=max(b.lo[1],ET0);pb.lo[2]=max(b.lo[2],RB0);pb.hi[2]=min(b.hi[2],1-RB0);}else if(ch>4)pb.lo[1]=max(b.lo[1],ET1);Cof c=cof(p);
#ifdef EPS0
 double S1=SEND;
#else
 double S1=max(14.,log(1/p.epl)+SEND);
#endif

  double s0=g()%8==0?0:S1*pow(U(),2),w=(g()%4==0?1.:.3)*U()/(1+(g()%2)*p.vh);D s=var(4,s0,s0+w);Ev o,om;ev(p,c,s,3,o,false);ev(p,c,s,0,om,true);
  if(!(o.L[0].r<INFINITY||o.H[0].r<INFINITY||om.M.r<INFINITY))continue;n++;
  double t[5];for(int i=0;i<5;i++)t[i]=g()%6==0?(g()%2?1:-1):2*U()-1;if(ch==3){fesetround(FE_TONEAREST);pb.lo[3]=p.P.c[0]-p.P.c[4];pb.hi[3]=p.P.c[0]+p.P.c[4];}printf("%d %d",ch,(b.hi[3]<=PS)+2*(SCE&&s.c[0]<log(1/max(p.eph,1e-300))-SCE));
  fesetround(FE_TONEAREST);
  for(int i=0;i<4;i++)printf(" %.17g %.17g %.17g",pb.lo[i],pb.hi[i],t[i]);printf(" %.17g %.17g %.17g",s0,s0+w,t[4]);
  for(int k=0;k<4;k++)printf(" %.17g %.17g",pv(o.L[k],t),o.L[k].r);for(int k=0;k<3;k++)printf(" %.17g %.17g",pv(o.H[k],t),o.H[k].r);printf(" %.17g %.17g\n",pv(om.M,t),om.M.r);fesetround(FE_UPWARD);}
}
