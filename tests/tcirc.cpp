// random parameters: the lower bound of circGeo; checked by tcirc.py
#define TEST
#define main vx_main
#include "vx.cpp"
#undef main
int main(int ac,char**av){fesetround(FE_UPWARD);tabs();AL=ofI(I(.2*(1-1e-15),.2*(1+1e-15)));STRIP=true;RB0=1e-7;MU1=.001;mt19937_64 g(5);auto U=[&]{return ldexp((double)(g()>>11),-53);};
 // columns: sg eta rb P s1, the lower bound of |z_1-b(y)|/rho(s1) (used with and without the sign condition)
 for(int n=0;n<160;n++){double sg,et,rb,P,s1=5+(g()%6);int k=n%4;
  if(k<2){sg=n%8==0?.001+.01*U():.02+.22*U();et=1-.1*U()*U();rb=.4+.4*U();P=(.002+.03*U())*sg*5;}   // near the circle
  else if(k==2){sg=.01+.23*U();et=1-.003*U();rb=pow(10,-7+4*U());P=1-pow(10,-5*U());}                // nearly straight, small rb
  else{sg=.01+.23*U();et=1-.1*U();rb=U();P=1-.9*U();}
  Box b;double q=et*et*sg*rb*(1-rb)/P,c[4]={sg,et,rb,P};int ch=3;if(q>=1){ch=0;c[3]=1/q;}else if(q>=.1||k<2){ch=2;c[3]=q;}
  for(int i=0;i<4;i++){b.lo[i]=c[i]*(1-1e-7);b.hi[i]=min(i>0?1.:1e9,c[i]*(1+1e-7));}
  Par p=build(ch,b,true);double a=circGeo(p,s1,true),a2=circGeo(p,s1,false);printf("%.17g %.17g %.17g %.17g %g %.15g %.15g\n",sg,et,rb,P,s1,a,a2);}}
