// random parameters: the lower bound of circGeo; checked by tcirc.py
#define TEST
#define main vx_main
#include "vx.cpp"
#undef main
int main(int ac,char**av){fesetround(FE_UPWARD);tabs();AL=ofI(I(.2*(1-1e-15),.2*(1+1e-15)));STRIP=false;RB0=1e-7;MU1=.001;mt19937_64 g(5);auto U=[&]{return ldexp((double)(g()>>11),-53);};
 // columns: sg eta rb P s1, the lower bound of |z_1-b(y)|/rho(s1) (used with and without the sign condition)
 for(int n=0;n<300;n++){double sg,et,rb,P,s1=.4+8*U();int k=n%4;
  sg=.25+1.9*U();et=.6+.8*U();rb=k==2?pow(10,-4*U()):.05+.9*U();P=k==0?min(.95,et*et*sg*rb*(1-rb)*(.1+.6*U())):pow(10,-3*U())*.98;
  Box b;double q=et*et*sg*rb*(1-rb)/P,c[4]={sg<=.2433?sg:1/(sg*sg),et,rb,P};int ch=3;if(q>=1){ch=0;c[3]=1/q;}else if(q>=.1||false){ch=2;c[3]=q;}
  for(int i=0;i<4;i++){b.lo[i]=c[i]*(1-1e-7);b.hi[i]=min(i>1?1.:1e9,c[i]*(1+1e-7));}
  Par p=build(ch,b,true);double a=circGeo(p,s1,true),a2=circGeo(p,s1,false);printf("%.17g %.17g %.17g %.17g %g %.15g %.15g\n",sg,et,rb,P,s1,a,a2);}}
