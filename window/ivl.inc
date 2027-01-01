struct I{double n,h;I(double x=0):n(-x),h(x){}I(double a,double b):n(-a),h(b){}double lo()const{return -n;}};   // rounding mode is upward throughout
static inline I operator+(I a,I b){I r;r.n=a.n+b.n;r.h=a.h+b.h;return r;}
static inline I operator-(I a){I r;r.n=a.h;r.h=a.n;return r;}
static inline I operator-(I a,I b){return a+(-b);}
static inline bool fin4(I a,I b){return fabs(a.n)+fabs(a.h)+fabs(b.n)+fabs(b.h)<INFINITY;}
#ifdef CNT
static atomic<long>NI_(0),ND_(0);static atomic<double>MX_(0);
#endif
static inline I operator*(I a,I b){I r;if(!fin4(a,b)){
#ifdef CNT
NI_++;
#endif
r.n=r.h=INFINITY;return r;} /* 0*inf */ double al=-a.n,bl=-b.n;r.h=max(max(al*bl,al*b.h),max(a.h*bl,a.h*b.h));r.n=max(max((a.n)*bl,(a.n)*b.h),max((-a.h)*bl,(-a.h)*b.h));return r;}
static I inv(I a){if(!(a.lo()>0))throw 1;I r;r.h=1/a.lo();r.n=(-1)/a.h;return r;}
static I lg(I a){I r;double l=log(a.lo()),h=log(a.h);r.h=h+fabs(h)*1e-15+1e-300;r.n=-l+fabs(l)*1e-15+1e-300;return r;}
