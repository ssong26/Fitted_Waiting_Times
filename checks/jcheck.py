# Interval check for the case |U1|>=40|U0| (Section "strip"), variables eta in[.88,1], c in[-.36,1], T in[0,1], z=zeta in[0,.08].
# (1) j(T)<=.155 => gH'' - .85 tau^2 - .5 z >= 0, H=ell/g (main part);  (2) z in[.08,.15]: main part of ell > .01
# (3) T in [.8,1.] or more: T j(T) >= .3 (then ell>0).    tau=T/(1-z)
E=1e-12
class I:
    __slots__=('a','b')
    def __init__(s,a,b=None): s.a=a;s.b=a if b is None else b
    def __add__(s,o):
        o=o if isinstance(o,I) else I(o);return I(s.a+o.a-E,s.b+o.b+E)
    __radd__=__add__
    def __neg__(s):return I(-s.b,-s.a)
    def __sub__(s,o):return s+(-(o if isinstance(o,I) else I(o)))
    def __rsub__(s,o):return (-s)+o
    def __mul__(s,o):
        o=o if isinstance(o,I) else I(o);p=(s.a*o.a,s.a*o.b,s.b*o.a,s.b*o.b);return I(min(p)-E,max(p)+E)
    __rmul__=__mul__
    def inv(s):
        assert s.a>0;return I(1/s.b-E,1/s.a+E)
    def sq(s):
        m=0 if s.a<=0<=s.b else min(s.a**2,s.b**2);return I(max(0,m-E),max(s.a**2,s.b**2)+E)
def J(c,T):
    N=T+c; Q=N.sq()+(1-c.sq())
    if Q.a<=0: Q=I(max(Q.a,1e-9),Q.b)
    # 1+2cT+T^2 >= 1-.1296 for c<=0, >=1 for c>=0
    Q=I(max(Q.a,.87),Q.b); return N,Q
def ok(b,mode):
    e,c,T,z=[I(*x) for x in b]; N,Q=J(c,T); iQ=Q.inv(); j=N*iQ
    # j is increasing in c for T<1 and in T while Q>2N^2: use corner bound only for the discard test
    y=z*(e+z).inv(); v=1+e
    if mode==2: return ((1-e)+v*y+3*(e+z)*(1-z).inv()*(T*j)).a>.01
    if mode==3: return (T*j).a>.3
    if N.a*iQ.a>.155: return True
    H=Q-2*N.sq(); j1=H*iQ*iQ; G=(H*Q-2*N*T*Q-4*N*T*H)*iQ*iQ*iQ
    r=e+v*z*(1-z).inv(); u=(1-z).inv(); tau=T*u
    A=v*(e+z).inv()*((e+v*(1-y)).sq()-v*v*y*(1-y))
    B1=3*(e+z)*r.sq()*(1-z)*G
    B2=3*(v*v*j-2*v*r*T*j1-(e+z)*v*v*u*u*T*j1)
    P=A-.5+tau*B2; R=B1-.85
    lo=(P.a*(z.a if P.a>=0 else z.b))+(R.a*(tau.a**2 if R.a>=0 else tau.b**2))
    return P.a>=0 and R.a>=0 or lo>1e-9
def run(b0,mode):
    st=[(b0,0)];n=0
    while st:
        b,d=st.pop();n+=1
        if ok(b,mode): continue
        if d>60: return "FAIL",b,n
        w=[(x[1]-x[0])/(y[1]-y[0]) for x,y in zip(b,b0)];i=w.index(max(w));m=(b[i][0]+b[i][1])/2
        for q in((b[i][0],m),(m,b[i][1])): c=list(b);c[i]=q;st.append((c,d+1))
    return "OK",n
R=[]
e=(.88,1.);c=(-.36,1.)
R.append(run([e,c,(0,1.),(0,.08)],1)); print(1,R[-1])
R.append(run([e,c,(0,1.),(.08,.15)],2)); print(2,R[-1])
R.append(run([e,c,(1.,6.),(0,.15)],3)); print(3,R[-1])
import sys; sys.exit(0 if all(r[0]=='OK' for r in R) else 1)
