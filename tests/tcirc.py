# independent check of circGeo: the least distance |z_1-b(y)|/rho(s1) over y>=s1, from the definitions
from mpmath import *
mp.dps=80;bad=0;n=0;used=0
import sys
for l in sys.stdin:
    z=l.split()
    if len(z)<7: continue
    sg,eta,rb,P,s1=map(mpf,z[:5]);al,al2=map(mpf,z[5:7]);A=1/sg**2;w_=exp(A);u=(2*w_-1)+2*sqrt(w_*w_-w_);v=1+eta;x=u*v
    B=log(2*(1+x)/((1+u)*(1+v)));C=log((1+v)**2/(4*v));q=1-P;p=[mpf('.2'),P,q*(1-rb),q*rb];la=[0,1/u,mpf(1),v];c=[(P,-q*rb),(1,0),(0,0),(0,-1)]
    def b(s):
        e=[p[i]*exp(-la[i]*s) for i in range(4)];D=sum(e);return [sum(e[i]*c[i][j] for i in range(4))/D for j in(0,1)]
    d1=[diff(lambda s:b(s)[j],s1) for j in(0,1)];d2=[diff(lambda s:b(s)[j],s1,2) for j in(0,1)]
    ip=lambda X,Y:A*X[0]*Y[0]+B*(X[0]*Y[1]+X[1]*Y[0])+C*X[1]*Y[1];gm=sqrt(A*C-B*B)
    n1=sqrt(ip(d1,d1));rho=n1**3/abs((d1[0]*d2[1]-d1[1]*d2[0])*gm)
    T=[t/n1 for t in d1];L=[-(B*T[0]+C*T[1])/gm,(A*T[0]+B*T[1])/gm];b0=b(s1);k=ip(d2,L);sgn=1 if k>0 else -1
    cc=[b0[j]+rho*sgn*L[j] for j in(0,1)]
    m=min(sqrt(ip(*[[cc[j]-t[j] for j in(0,1)]]*2)) for t in[b(s1*mpf('1.12')**i) for i in range(40)]+[b(max(s1,u*mpf('1.1')**i)) for i in range(-100,60)])/rho
    n+=1;ok=max(al,al2)<=m;used+=al2>0.3;bad+=not ok
    if al>0 and not(d1[0]>0 and d1[1]<0): ok=False;bad+=1
    if n<5 or not ok:print('dist/rho',nstr(m,8),'claimed',nstr(al,8),nstr(al2,8),'' if ok else 'BAD')
print('n',n,'with a bound > 0.3:',used,'bad',bad); sys.exit(1 if bad else 0)
