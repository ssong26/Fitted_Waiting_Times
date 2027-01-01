// longest path; value = max number of upcrossings of L.  State bits: signs of L and its first three derivatives
static void relax(int*v,int n,const int*s){auto okst=[&](int i){for(int k=0;k<n;k++)if(s[k]&&((i>>k&1)?1:-1)!=s[k])return false;return true;};int S=1<<n;for(int i=0;i<S;i++)if(!okst(i))v[i]=-99;
 for(bool more=true;more;){more=false;for(int i=0;i<S;i++)if(v[i]>=0){for(int k=0;k<n;k++){int j=i^(1<<k);if(!okst(j))continue;bool up=!(i>>k&1);if(k<n-1){bool dpos=i>>(k+1)&1;if(up!=dpos)continue;}int nv=min(9,v[i]+(k==0&&up));if(nv>v[j]){v[j]=nv;more=true;}}}}}
static bool RUNS=false; // true: count the maximal intervals with L>0 on the whole curve
struct DP{int v[16];DP(){for(int i=0;i<16;i++)v[i]=RUNS?(i&1):-99;}int lim()const{return RUNS?2:1;}int top()const{int m=-99;for(int i=0;i<16;i++)m=max(m,v[i]);return m;}
 void step(const Cell&c){if(!RUNS&&c.m>0){for(int i=0;i<16;i++)v[i]=-99;return;}if(!RUNS)for(int i=0;i<16;i++)v[i]=max(v[i],0);
  add(c);}
 void add(const Cell&c){
  if(c.useH){int z[8];int b[2]={-99,-99};for(int i=0;i<16;i++)b[i&1]=max(b[i&1],v[i]);for(int i=0;i<8;i++)z[i]=b[i&1];relax(z,3,c.t);b[0]=b[1]=-99;for(int i=0;i<8;i++)b[i&1]=max(b[i&1],z[i]);for(int i=0;i<16;i++){v[i]=b[i&1];for(int k=0;k<4;k++)if(c.s[k]&&((i>>k&1)?1:-1)!=c.s[k])v[i]=-99;}}
  else relax(v,4,c.s);}};
