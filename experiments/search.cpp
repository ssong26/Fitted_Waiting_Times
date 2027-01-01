// Faster search: one target per evaluation. args: n seed T gapmax wmax a mode [stopOnFind]
// mode 3: arbitrary SPD metric and arbitrary target point (relaxation)
// mode 4: readout weight = 4 arbitrary positive point masses in time instead of dt/t, target X(y)
// mode 0 target X(y); 1 mixture of two targets; 2 arbitrary cumulative vector in cube
#include <bits/stdc++.h>
using namespace std; typedef double R; R a0=0.2;int MODE=0,n;const R STEP=0.08;
struct Res{R s;int cnt;R bon;};
R Mx[16][16],l[17],p[17],Q[17];
void curve(R w,R*x,R*xp){R e[17],D=a0,Db=0;for(int i=0;i<n;i++){e[i]=exp(-l[i]*w);D+=p[i]*e[i];Db+=p[i]*l[i]*e[i];}R Hb=Db/D;
 // pair sums, each term computed to full relative accuracy, so tiny weights are safe
 for(int j=0;j<n-1;j++)x[j]=xp[j]=0;
 for(int i=0;i<n;i++)for(int k=i+1;k<n;k++){R d=p[i]*p[k]/D,g=-e[i]*expm1((l[i]-l[k])*w),h=-l[i]*g+(l[k]-l[i])*e[k];R a=d*g,b=d*(h+Hb*g);for(int j=i;j<k;j++){x[j]+=a;xp[j]+=b;}}}
Res eval(const vector<R>&q,bool pr=false){l[0]=1;R s=0;for(int i=1;i<n;i++)l[i]=l[i-1]*exp(q[i-1]);for(int i=0;i<n;i++)s+=p[i]=exp(q[n-1+i]);R c=0;for(int i=0;i<n;i++){p[i]/=s;c+=p[i];Q[i]=c;}
 int m=n-1;for(int i=0;i<m;i++)for(int j=0;j<m;j++)Mx[i][j]=log((l[i]+l[j+1])/(l[i]+l[j])*((l[i+1]+l[j])/(l[i+1]+l[j+1])));
 R lo=log(1e-3/l[n-1]),hi=log(30.);int N=(hi-lo)/STEP+1;R Y[17],Y2[17],t[17];const R*e=&q[2*n-1];R ly=1e99;
 if(MODE==4){for(int i=0;i<m;i++)for(int j=0;j<m;j++)Mx[i][j]=0;for(int k=0;k<4;k++){R t=exp(-log(l[n-1])*(.5+.6*tanh(e[1+k]/4))),g=exp(e[5+k]),h[17];for(int i=0;i<m;i++)h[i]=-exp(-l[i]*t)*expm1((l[i]-l[i+1])*t);for(int i=0;i<m;i++)for(int j=0;j<m;j++)Mx[i][j]+=g*h[i]*h[j];}}
 if(MODE<2||MODE==4){ly=lo+(hi-lo)*(.5+.5*tanh(e[0]/4));curve(exp(ly),Y,t);if(MODE==1){curve(exp(lo+(hi-lo)*(.5+.5*tanh(e[1]/4))),Y2,t);R mu=1/(1+exp(-e[2]));for(int i=0;i<m;i++)Y[i]=(1-mu)*Y[i]+mu*Y2[i];}}
 else if(MODE==3){R Lc[16][16]={};int z=0;for(int i=0;i<m;i++)Y[i]=.1*sinh(e[z++]);for(int i=0;i<m;i++)for(int j=0;j<=i;j++){Lc[i][j]=i==j?exp(e[z]):sinh(e[z]);z++;}
  for(int i=0;i<m;i++)for(int j=0;j<m;j++){R q=0;for(int k=0;k<m;k++)q+=Lc[i][k]*Lc[j][k];Mx[i][j]=q;}}
 else {R r[17],S=0;for(int i=0;i<n;i++)S+=r[i]=i<m?exp(e[i]):1;R cc=0;for(int i=0;i<m;i++){cc+=r[i]/S;Y[i]=cc-Q[i];}}
 int cnt=0,sg=0;R bon=0,c1=0,c2=0;int have=0;
 for(int k=0;k<N;k++){R lw=lo+k*STEP;if(fabs(lw-ly)<.03){have=0;continue;}R x[17],xp[17];curve(exp(lw),x,xp);R z=0,A=0,B=0;for(int i=0;i<m;i++)x[i]-=Y[i];
  for(int i=0;i<m;i++){R u=0,v=0;for(int j=0;j<m;j++){u+=Mx[i][j]*xp[j];v+=Mx[i][j]*x[j];}z+=u*x[i];A+=u*xp[i];B+=v*x[i];}
  R c=z/sqrt(max(A*B,1e-300));if(c>1e-7&&sg<0){cnt++;sg=1;}else if(c<-1e-7)sg=-1;
  if(have>=2&&fabs(lw-ly)>.25&&((c1>0&&c1<c2&&c1<c)||(c1<0&&c1>c2&&c1>c)))bon=max(bon,1-fabs(c1));
  c2=c1;c1=c;have++;}
 return {cnt+.99*bon,cnt,bon};}
void show(const vector<R>&q,Res b){eval(q);printf("n=%d a=%g mode=%d score %.6f cnt %d\n l:",n,a0,MODE,b.s,b.cnt);for(int i=0;i<n;i++)printf(" %.12g",l[i]);printf("\n p:");for(int i=0;i<n;i++)printf(" %.12g",p[i]);printf("\n e:");for(size_t i=2*n-1;i<q.size();i++)printf(" %.12g",q[i]);puts("");fflush(stdout);}
int main(int c,char**v){n=atoi(v[1]);unsigned seed=atoi(v[2]);R T=atof(v[3]),gm=atof(v[4]),wm=atof(v[5]);a0=atof(v[6]);MODE=atoi(v[7]);int ex=MODE==0?1:MODE==1?3:MODE==2?n-1:MODE==4?9:(n-1)*(n+2)/2;
 mt19937_64 g(seed*1000+n);normal_distribution<R>N1;uniform_real_distribution<R>U;auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<R>(chrono::steady_clock::now()-t0).count();};
 map<int,int>h;vector<R> finals;R top=0;long ev=0;int d=2*n-1+ex;int runs=0;
 while(el()<T){vector<R>q(d),bq;Res b{-1,0,0};for(int k=0;k<60;k++){for(int i=0;i<n-1;i++)q[i]=.05+gm*pow(U(g),1.5);for(int i=0;i<n;i++)q[n-1+i]=wm*(U(g)-.5);for(int i=0;i<ex;i++)q[2*n-1+i]=10*(U(g)-.5);Res s=eval(q);ev++;if(s.s>b.s){b=s;bq=q;}}
  int bad=0;while(bad<6000&&el()<T){auto r=bq;R sig=pow(10,-3.5*U(g));R pr=U(g)<.3?1:2./d;for(int i=0;i<d;i++)if(U(g)<pr)r[i]+=sig*3*N1(g);bool ok=1;for(int i=0;i<n-1;i++)if(r[i]<.03||r[i]>gm+1)ok=0;if(!ok)continue;Res s=eval(r);ev++;
   if(s.s>=b.s){if(s.s>b.s+1e-7)bad=0;b=s;bq=r;}bad++;if(b.cnt>n)break;}
  h[b.cnt]++;runs++;finals.push_back(b.s);if(b.s>top){top=b.s;show(bq,b);}if(b.cnt>n&&c>8)break;}
 printf("END n=%d a=%g mode=%d evals %ld runs %d top %.6f hist",n,a0,MODE,ev,runs,top);for(auto&x:h)printf(" %d:%d",x.first,x.second);puts("");}
