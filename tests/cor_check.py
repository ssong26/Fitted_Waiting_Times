# Lemma corner (i),(ii): at zeros of ell in the tail, size of rho=w-R0/3, its derivative, relative to X; and ell'
from mpmath import *
import random
mp.dps=40;random.seed(3);a=mpf(1)/5
def setup(e,eta,rb,P):
    v=1+eta;sb=1-rb;q=1-P;u=1/e
    A=log((1+u)**2/(4*u));B=log(2*(1+u*v)/((1+u)*(1+v)));C=log((1+v)**2/(4*v))
    ip=lambda X,Y:A*X[0]*Y[0]+B*(X[0]*Y[1]+X[1]*Y[0])+C*X[1]*Y[1]
    def parts(s):
        f=exp(-e*s);x=exp(-s);g=exp(-eta*s);k=x/(e*f)
        Y=lambda t:(lambda f,x,g:(lambda k,y2:(k*(sb*(1+(1-e)*f/a)+rb*y2),rb*k*y2))(x/(e*f),g*(v+(v-e)*f/a)))(exp(-e*t),exp(-t),exp(-eta*t))
        y=Y(s);yp=(diff(lambda t:Y(t)[0],s),diff(lambda t:Y(t)[1],s))
        N1=lambda t:1-v*exp(-eta*t)-eta*exp(-(1+eta)*t)/a
        K=k*q*sb*rb/P*N1(s);V=(1-y[0],rb-y[1]+K);VV=ip(V,V)
        th=ip(V,(0,K))/VV;rt=1-e-diff(N1,s)/N1(s);D=a+P*f+q*sb*x+q*rb*x*g
        w=(q*sb*x+v*q*rb*x*g)/D;R0=3*ip(V,yp)/VV
        dh=lambda t:1-v*(v-e)/(1-e)*exp(-eta*t)+v*eta/(e*(1-e))*exp(-(1+eta-e)*t)+(v-e)*eta/(a*e)*exp(-(1+eta)*t)
        return diff(dh,s)/dh(s)/3,rt*th,w-R0/3,(1-2*e)/3,e*P*f/D
    return parts
m=[0,0];wl=-inf;n=0
for t in range(400):
    c=t%2;e=mpf(random.choice([.5-10**random.uniform(-6,-1),.4+.1*random.random()]));
    eta=mpf(random.uniform(.9,1.1) if c==0 else 10**random.uniform(-6,log10(.003)))
    m0=10**random.uniform(-6,-.31);rb=mpf(m0 if random.random()<.5 else 1-m0);P=min(rb,1-rb)*mpf(10)**random.uniform(-9,-3)
    p=setup(e,eta,rb,P);l=lambda s:(lambda z:z[0]+z[1]-z[2]-z[3]-z[4])(p(s))
    s0=log(1/e)+(12 if c==0 else 20);g=[s0+mpf(1.09)**i-1 for i in range(70)];L=[l(s) for s in g]
    for i in range(69):
        if L[i]*L[i+1]<0:
            z=findroot(l,(g[i],g[i+1]),solver='anderson',tol=1e-20);d=diff(l,z);q_=p(z);n+=1
            if c==0:m[0]=max(m[0],abs(q_[2])/q_[1],abs(diff(lambda s:p(s)[2],z))/q_[1])
            wl=max(wl,d);
            if d>=0:print('UP',c,e,eta,rb,P,z)
print('zeros',n,'max |rho|,|rho\'| over X in (i):',nstr(m[0],4),'max ell\'/3',nstr(wl,4))
