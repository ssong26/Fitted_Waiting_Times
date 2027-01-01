# independent check of the data used for Lemma circb at a random point of each box: signs and integral of l, angles, distances, from the definitions
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from p import *
mp.dps=50;n=bad=neg=two=0
for z in map(str.split,sys.stdin):
    if len(z)<10: continue
    A,e,r,m,Sa,S0,Sr,V,al=map(mpf,z[1:]);s=A**-mpf(.5);P=e*e*s*r*(1-r)*(m if z[0]=='0' else 1/m);l,_=setup(s,e,r,P);n+=1
    w=exp(A);u=(2*w-1)+2*sqrt(w*w-w);v=1+e;x=u*v;B=log(2*(1+x)/((1+u)*(1+v)));C=log((1+v)**2/(4*v));q=1-P
    p=[mpf(1)/5,P,q*(1-r),q*r];la=[mpf(0),1/u,mpf(1),v];c=[(P,-q*r),(1,0),(0,0),(0,-1)]
    def b(t,k=0):   # N^(k), D^(k)
        E=[p[i]*(-la[i])**k*exp(-la[i]*t) for i in range(4)];return [sum(E[i]*c[i][j] for i in range(4)) for j in(0,1)],sum(E)
    def pos(t): N,D=b(t);return [N[0]/D,N[1]/D]
    def d1(t): N,D=b(t);M,F=b(t,1);return [(M[j]*D-N[j]*F)/D**2 for j in(0,1)]
    ip=lambda X,Y:A*X[0]*Y[0]+B*(X[0]*Y[1]+X[1]*Y[0])+C*X[1]*Y[1];de=lambda X,Y:X[0]*Y[1]-X[1]*Y[0]
    ok=S0<=Sr and Sa<=S0 and (lambda g:all(not(g[i] and not g[i+1]) for i in range(len(g)-1)))([l(Sa*i/40)>0 for i in range(41)])
    N=60;h=(Sr-Sa)/N;I=sum(abs(l(Sa+(i+mpf(.5))*h)) for i in range(N))*h;ok1=I<=V*(1+mpf(10)**-3)
    T=[l(Sr+(u_*i)) for u_ in(mpf(.25),) for i in range(1,int((A+20)*4))];g=[t>0 for t in T];ok2=all(not(not g[i] and g[i+1]) for i in range(len(g)-1))
    t0,ta,t1,tr=d1(mpf(0)),d1(Sa),d1(S0),d1(Sr);ok3=de(t0,ta)<0 and ip(ta,tr)>0 and t1[0]>0 and t1[1]<0
    gm=sqrt(A*C-B*B);n1=sqrt(ip(t1,t1));H=mpf(10)**-12;d2=[(x_-y_)/(2*H) for x_,y_ in zip(d1(S0+H),d1(S0-H))];rho=n1**3/abs(de(t1,d2)*gm)
    R=[(B*t1[0]+C*t1[1])/(gm*n1),-(A*t1[0]+B*t1[1])/(gm*n1)];b0=pos(S0);z1=[b0[j]+rho*R[j] for j in(0,1)]
    md=min(sqrt(ip(*[[z1[j]-y[j] for j in(0,1)]]*2)) for y in map(pos,[S0*mpf('1.08')**i for i in range(60)]+[max(S0,u*mpf('1.1')**i) for i in range(-60,40)]))/rho
    def cen(t):
        t1=d1(t);n1=sqrt(ip(t1,t1));d2=[(x_-y_)/(2*H) for x_,y_ in zip(d1(t+H),d1(t-H))];rh=n1**3/abs(de(t1,d2)*gm);R=[(B*t1[0]+C*t1[1])/(gm*n1),-(A*t1[0]+B*t1[1])/(gm*n1)];b0=pos(t);return [b0[j]+rh*R[j] for j in(0,1)],rh
    za,ra=cen(Sa);md=min(md,min(sqrt(ip(*[[za[j]-y[j] for j in(0,1)]]*2)) for y in [pos(Sa*i/40) for i in range(41)])/ra);neg+=l(mpf(0))<0;two+=l(mpf(0))<0 and l(Sa)>0
    ok4=al<=md*(1+mpf(10)**-20) and exp(V)-1<=mpf('.7')*min(1,al)
    if not(ok and ok1 and ok2 and ok3 and ok4): bad+=1;print('BAD',ok,ok1,ok2,ok3,ok4,z,float(I),float(md))
    elif n<4: print('Sa %.2f S0 %.2f Sr %.2f  integral %.4f <= %.4f  distance %.4f >= %.4f'%tuple(map(float,(Sa,S0,Sr,I,V,md,al))))
print('n',n,'with l<0 at 0:',neg,'of these with a change before Sa:',two,'bad',bad);sys.exit(1 if bad else 0)
