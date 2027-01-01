import sys
from mpmath import mp,mpf,exp,log,sqrt
mp.dps=220
N=7
def mul(a,b): return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(min(len(a),len(b)))]
def div(a,b):
    q=[]
    for k in range(min(len(a),len(b))): q.append((a[k]-sum(q[i]*b[k-i] for i in range(k)))/b[0])
    return q
def der(a): return [k*a[k] for k in range(1,len(a))]
def es(l,s):
    r=[exp(-l*s)]
    for k in range(1,N): r.append(r[-1]*(-l)/k)
    return r
def scal(c,a): return [c*x for x in a]
def add(*L): return [sum(t) for t in zip(*L)]
import random
EPS0=len(sys.argv)>1 and sys.argv[1]=='eps0'
ET0=mpf(.003);RB0=mpf(.003);ET1=mpf(.003);RB1=mpf(.01);MU0=mpf(.1);MU1=mpf(.01);PS=mpf(.1);T=mpf(10)**-45
def curve(eps,v,P,rb,s):
    q=1-P;sb=1-rb;p=[P,q*sb,q*rb];lam=[eps,mpf(1),v];a=mpf(1)/5   # p1,p2,p3 ; rates 0,1/u,1,v ; pi_0 = 1/(1+a)... weights a,p1,p2,p3
    w=[a]+p;L=[mpf(0)]+lam;c=[(P,-p[2]),(1,0),(0,0),(0,-1)]
    E=[es(l,s) for l in L]
    D=add(*[scal(w[i],E[i]) for i in range(4)])
    return [div(add(*[scal(w[i]*c[i][j],E[i]) for i in range(4)]),D) for j in range(2)],D
bad=0;n=0;skip=0;worst=[0]*8;fin=[0]*8
for line in sys.stdin:
    f=line.split();ch=int(f[0]);smallP=int(f[1])&1;scl=int(f[1])&2;z=[mpf(x) for x in f[2:]]
    co=[]
    for i in range(5):
        lo,hi,t=z[3*i:3*i+3];co.append((lo+hi)/2+(hi-lo)/2*t)
    A,x1,x2,x3,s=co
    x1=max(x1,T);x2=max(x2,T);x3=max(x3,T)
    if ch not in(5,6): x2=min(x2,1-T)
    if ch in(3,4,5,6): x3=min(x3,1-T)
    if EPS0:
        sg=max(A,T);A=1/sg**2;eA=lambda A_:1/((2*exp(A_)-1)+2*sqrt(exp(A_)**2-exp(A_)))
        e1_=eA(1/z[1]**2);e0_=eA(1/z[0]**2) if z[0]>mpf('.06') else mpf(10)**-100
        eps=e0_+(e1_-e0_)*random.choice([mpf(10)**-12,1,random.random()]);eps=max(eps,mpf(10)**-110);u=1/eps
    else: sg=1/sqrt(A);w=exp(A);u=(2*w-1)+2*sqrt(w*w-w);eps=1/u
    if ch==4: rb=x2;mu=x1;P=x3;eta=sqrt(mu*P/(sg*rb*(1-rb)));ok=eta<=(ET1 if (rb<RB1 or rb>1-RB1) else ET0)
    elif ch in(5,6):
        eta=x1;mu=x2;P=x3;k=mu*P/(eta**2*sg);ok=k<RB0*(1-RB0) and eta>=ET1
        if ok:
            r=2*k/(1+sqrt(1-4*k));rb=r if ch==5 else 1-r
    else:
        eta=x1;rb=x2;m0=eta**2*sg*rb*(1-rb)
        if ch==0: P=x3*m0;ok=P<1
        elif ch==2: P=m0/x3;ok=P<1
        elif ch==7: P=m0/x3;ok=P<=PS and eta>=ET0 and RB0<=rb<=1-RB0
        else: P=x3;ok=m0/P<=(MU1 if smallP else MU0) and eta>=ET0 and RB0<=rb<=1-RB0
    if not ok: skip+=1;continue
    v=1+eta;xx=u*v
    B=log(2*(1+xx)/((1+u)*(1+v)));C=log((1+v)**2/(4*v))
    b,D=curve(eps,v,P,rb,s);b0,D0=curve(eps,v,P,rb,mpf(0))
    ip=lambda X,Y:add(scal(A,mul(X[0],Y[0])),scal(B,add(mul(X[0],Y[1]),mul(X[1],Y[0]))),scal(C,mul(X[1],Y[1])))
    d1=[der(t) for t in b];d2=[der(t) for t in d1]
    G=ip(d1,d1);G=G[:5];det=add(mul(d1[0],d2[1]),scal(-1,mul(d1[1],d2[0])))
    l=add(div(der(det),det)[:4],scal(mpf(-3)/2,div(der(G),G)[:4]))
    L=[l[0],l[1],2*l[2],6*l[3]]
    K=(1/m0 if ch==0 else 1/P)/(1-P)
    D4=mul(mul(D,D),mul(D,D));GG=mul(G,D4);GG=[t*K*K/A for t in GG]
    H=mul(GG,l);Hs=[H[0],H[1],2*H[2]]
    d10=[der(t) for t in b0]
    M=ip([t[:1] for t in d10],[t[:1] for t in d1])[0]*K*K/A*D[0]**2*D0[0]**2/mpf('1.2')
    if scl: Hs=[h_*exp(2*s) for h_ in Hs]
    tr=L+Hs+[M];o=z[15:]
    n+=1
    for i in range(8):
        r=o[2*i+1]
        if r==mp.inf: continue
        fin[i]+=1;e=abs(o[2*i]-tr[i])
        q=float(e/(r+mpf(10)**-40));worst[i]=max(worst[i],q)
        if e>r*(1+mpf(10)**-9)+mpf(10)**-38: bad+=1;(bad<6) and print('BAD',i,ch,float(tr[i]),float(o[2*i]),float(r),line[:200])
print('points',n,'skipped',skip,'bad',bad,'finite',fin,'worst ratio',['%.3g'%w for w in worst])
