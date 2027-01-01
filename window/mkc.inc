 // cell ends are linear functions of the normalised parameters: s + sum k_i x_i
 auto tm=[&](const Bd&a,const Bd&z){D A_(a.s),B_(z.s);for(int i=0;i<4;i++){A_.c[1+i]=a.k[i];B_.c[1+i]=z.k[i];}D x5;x5.c[5]=1;return sc(A_+B_,.5)+x5*sc(B_-A_,.5);};
 auto fill=[&](Cell&z,int want){Ev o;ev(p,c,tm(z.A,z.B),want,o,false);nc++;for(int k=0;k<4;k++)z.s[k]=k<=want?sgn(o.L[k]):0;for(int k=0;k<3;k++)z.t[k]=k<=want?sgn(o.H[k]):0;if(!z.s[0])z.s[0]=z.t[0];z.useH=!z.s[0]&&!z.s[1]&&(z.t[1]||(z.t[2]&&!z.s[2]));
  // where the signs of L' and (G L)' are not known: the signs of the first two derivatives of e^(eta s) L, divided by e^(eta s), decide in the same way
  if(ECH&&!z.s[0]&&!z.s[1]&&!z.t[1]&&want>=1&&o.L[0].r<INFINITY&&o.L[1].r<INFINITY){D e1=o.L[1]+p.et*o.L[0];int a_=sgn(e1),b_=0;if(!a_&&want>=2&&o.L[2].r<INFINITY)b_=sgn(o.L[2]+p.et*(o.L[1]+e1));if(a_||(b_&&!z.useH&&!z.s[2])){z.useH=true;z.t[0]=0;z.t[1]=a_;z.t[2]=b_;}}
  z.L0=o.L[0].c[0];z.Ld=o.L[0].dev();const D&F=o.L[0].r<INFINITY?o.L[0]:o.H[0];double nn=F.dev()+1e-300;bool fin=nn<1e300;z.rr=fin?F.r/nn:1;for(int i=0;i<4;i++){double t=0;for(int k=1;k<NC;k++)if(EX[k][i])t+=fabs(F.c[k])*EX[k][i];z.inf[i]=fin?t/nn:(b.hi[i]-b.lo[i])/(i==0?1+b.lo[0]*.5:1);}};
 auto mk=[&](const Bd&a,const Bd&bb){Cell z;z.A=a;z.B=bb;z.a=a.s;z.b=bb.s;Ev o;ev(p,c,tm(a,bb),0,o,true);z.m=RUNS?-1:sgn(o.M);for(int k=0;k<4;k++)z.s[k]=0;for(int k=0;k<3;k++)z.t[k]=0;z.useH=false;z.L0=z.Ld=0;for(int i=0;i<4;i++)z.inf[i]=0;if(z.m<=0)fill(z,2);if(z.m<=0&&!z.s[0]&&!z.s[1]&&!z.useH&&!z.s[2])fill(z,3);return z;};
 // shifts: chosen in floating point from the derivatives of L at the centre of the box
 vector<Bd>nd;{Bd q0_;nd.push_back(q0_);double x=.3/p.vh;while(x<S1){Bd q_;q_.s=x;nd.push_back(q_);double y=min(S1,x*1.35);if(y-x>1.)y=x+1;if(S1-y<.1)y=S1;x=y;}Bd q_;q_.s=S1;nd.push_back(q_);}
 for(size_t j=0;j+1<nd.size();j++)cs.push_back(mk(nd[j],nd[j+1]));
