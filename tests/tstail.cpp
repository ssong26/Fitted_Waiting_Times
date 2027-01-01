// random nearly point-like boxes of the strip: the type of the tail found by vx.cpp; checked by tstail.py
#define TEST
#define main vx_main
#include "vx.cpp"
#undef main
int main(int ac,char**av){fesetround(FE_UPWARD);tabs();AL=ofI(I(.2*(1-1e-15),.2*(1+1e-15)));STRIP=true;RB0=1e-7;MU1=.001;int N=atoi(av[1]);mt19937_64 g(atoi(av[2]));auto U=[&]{return ldexp((double)(g()>>11),-53);};double ts[4];TS=ts;
 for(int n=0;n<N;){const int cs_[]={0,2,3,7};int ch=cs_[g()%4];Box b;double c[4];c[0]=.1+.1427*U();c[1]=g()&1?1-.12*U():1-.1*pow(10,-5*U());c[2]=U();if(g()%3==0)c[2]=pow(10,-6*U());if(g()&1)c[2]=1-c[2];c[3]=ch==0?U():ch==2?.1+.9*U():ch==7?.001*pow(100,U()):pow(U(),2);
  if(getenv("NEW")){ch=g()&1?3:7;c[2]=1-pow(10,-2-6*U());c[3]=ch==7?.001*pow(100,U()):pow(10,-7*U());}double w=pow(10,-3-3*U());for(int i=0;i<4;i++){double q=w*(i==2?min(c[2],1-c[2]):i==1?min(1.,1-c[1]+1e-6):c[3]*(i==3)+(i!=3)*.1);b.lo[i]=c[i]-q*U();b.hi[i]=min(c[i]+q*U(),i==3||i==2||i==1?1.:1e9);}
  int d=0,nc=0;ts[1]=-1;doBox(ch,b,d,nc);if(ts[1]<0)continue;n++;double e=c[1],m0=e*e*c[0]*c[2]*(1-c[2]),P=ch==0?c[3]*m0:ch==3?c[3]:m0/c[3];if(!(P<1))continue;if(ch==3&&m0/P>.1)continue;
  printf("%d %.17g %.17g %.17g %.17g %g %g %g %g\n",ch,c[0],e,c[2],P,ts[0],ts[1],ts[2],ts[3]);}}
