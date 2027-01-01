"""Exact checks for the case 2l1 < l3 < l1+l2 , l2 <= 2l1 (SymPy), plus the scalar inequality."""
import sympy as sp
P,r,u,x=sp.symbols('P r u x',positive=True);p0,p1,pu,p2,px=sp.symbols('p0 p1 pu p2 px',positive=True)
R=(1-P)*r;q2=(1-P)*(1-r);a=sp.Rational(1,5)
S=[0,1,u,2,x];om=[a*a,2*a*P,2*a*q2,P*P,2*a*R];w5=[o*z for o,z in zip(om,(p0,p1,pu,p2,px))];w6=[w*(x-s) for w,s in zip(w5,S)][:4]
val={'al':[1-P,0,1,0,1],'ga':[R,0,0,0,1],'ta':[0,0,0,1,0]}
def F(w,k):
    q=val[k];n=len(w);return sp.expand(-sum(w[i]*w[j]*(S[j]-S[i])*(q[j]-q[i]) for i in range(n) for j in range(i+1,n)))
a5,g5,h5=F(w5,'al'),F(w5,'ga'),-F(w5,'ta');a6,g6,h6=F(w6,'al'),F(w6,'ga'),-F(w6,'ta')
K=p0*x+10*P*p1*(x-1)+25*P**2*p2*(x-2)+10*pu*(x-u)*(1-P)*(1-r)
al=p0*pu*u*(2-u);be=p0*px*x*(x-2);g=5*pu*px*(x-u)*(x-2)*(2-u);h=5*p1*px*(x-1)*(x-2)
L1=p0*p1+r*px*(x-2)*(p0*x+5*p1*(x-1))-(1-r)*pu*(2-u)*(p0*u+5*p1*(u-1))
L2=(1-P)*(1-r)*(al+be+g)+P*(p0*p1+h+be)
Q=sp.Rational
def ok(name,c):
    assert c,name
    print('ok:',name)
ok('a6 h5-a5 h6',sp.expand(a6*h5-a5*h6-Q(4,3125)*(1-P)*P**3*p2*K*L1)==0)
ok('g6 h5-g5 h6',sp.expand(g6*h5-g5*h6-Q(4,3125)*(1-P)*r*P**2*p2*K*L2)==0)
ok('h6',sp.expand(h6-Q(2,25)*P**2*p2*(x-2)*(p0*x+5*P*p1*(x-1)+5*pu*(x-u)*(2-u)*(1-P)*(1-r)))==0)
ok('h5',sp.expand(h5-Q(2,25)*P**2*p2*(p0+5*P*p1+5*pu*(2-u)*(1-P)*(1-r)-5*px*(x-2)*r*(1-P)))==0)
e=sp.symbols('e');U=1+e
ok('scalar inequality',sp.simplify(1-(U*(2-U)/(2*U-1)+5*(U-1)*(2-U)/(2*(1+U)))-3*e*(4*e**2+e+1)/(2*(e+2)*(2*e+1)))==0)
print('ALL IDENTITIES HOLD')
