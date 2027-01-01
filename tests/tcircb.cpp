// random boxes finished by Lemma circb: the data used by the program; checked by tcircb.py
#define TEST
#define main vx_main
#include "vx.cpp"
#undef main
int main(int ac,char**av){fesetround(FE_UPWARD);tabs();AL=ofI(I(.2*(1-1e-15),.2*(1+1e-15)));RB0=.003;MU1=.01;WP=0;KV=.002;IVM=1e-6;RUNS=true;int N=atoi(av[1]),n=0;mt19937_64 g(atoi(av[2]));auto U=[&]{return ldexp((double)(g()>>11),-53);};double v[5];CB=v;
 for(long t=0;n<N&&t<400000;t++){int ch=g()%2?0:2;double A=8+9*U(),e=1+(g()%2?1:-1)*pow(10,-4+2.6*U()),r=g()%2?.05+.9*U():.7+.2*U(),m=.1+(ch?.9:.9)*U(),w=pow(10,-4+2.5*U()),c[4]={A,e,r,m},h[4]={w*8,w*.1,w*.5,w*.5};Box b;
  for(int i=0;i<4;i++){b.lo[i]=c[i]-h[i];b.hi[i]=c[i]+h[i];}if(b.hi[3]>1)b.hi[3]=1;v[0]=-1;int d=0,nc=0;if(!doBox(ch,b,d,nc)||v[0]<0)continue;n++;
  for(int i=0;i<4;i++)c[i]=b.lo[i]+U()*(b.hi[i]-b.lo[i]);printf("%d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",ch,c[0],c[1],c[2],c[3],v[0],v[1],v[2],v[3],v[4]);}}
