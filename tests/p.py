from mpmath import *
mp.dps=60
def setup(sg,eta,rb,P):
    A=1/mpf(sg)**2; w=exp(A);u=(2*w-1)+2*sqrt(w*w-w);v=1+mpf(eta);x=u*v
    B=log(2*(1+x)/((1+u)*(1+v)));C=log((1+v)**2/(4*v));q=1-P;sb=1-rb
    p=[mpf(1)/5,P,q*sb,q*rb];l=[mpf(0),1/u,mpf(1),v];c=[(P,-q*rb),(1,0),(0,0),(0,-1)]
    def L(s):
        W=[matrix([0,0]) for _ in range(3)];D=[mpf(0)]*4
        for i in range(4):
            for k in range(4):D[k]+=p[i]*(-l[i])**k*exp(-l[i]*s)
            for j in range(i+1,4):
                f=p[i]*p[j]*(l[j]-l[i]);r=l[i]+l[j]
                for k in range(3):
                    t=f*(-r)**k*exp(-r*s);W[k][0]+=t*(c[i][0]-c[j][0]);W[k][1]+=t*(c[i][1]-c[j][1])
        ip=lambda X,Y:A*X[0]*Y[0]+B*(X[0]*Y[1]+X[1]*Y[0])+C*X[1]*Y[1]
        de=lambda X,Y:X[0]*Y[1]-X[1]*Y[0]
        # l = det(W,W'')/det(W,W') +2D'/D -3/2*(2<W,W'>)/<W,W>
        return de(W[0],W[2])/de(W[0],W[1])+2*D[1]/D[0]-3*ip(W[0],W[1])/ip(W[0],W[0])
    def M(s):
        def bp(s):
            D=sum(p[i]*exp(-l[i]*s) for i in range(4));r=[0,0]
            for i in range(4):
                for j in range(i+1,4):
                    t=p[i]*p[j]*(l[j]-l[i])*exp(-(l[i]+l[j])*s)
                    for m in range(2): r[m]+=t*(c[i][m]-c[j][m])
            return [y/D**2 for y in r]
        X=bp(mpf(0));Y=bp(s);return A*X[0]*Y[0]+B*(X[0]*Y[1]+X[1]*Y[0])+C*X[1]*Y[1]
    return L,M
def runs(sg,eta,rb,P,S=None,n=400):
    L,M=setup(sg,eta,rb,P);S=S or 1/mpf(sg)**2+14
    prev=None;out=[]
    for i in range(n+1):
        s=mpf(S)*i/n;x=L(s)
        t=sign(x)
        if t!=prev: out.append((float(s),int(t),float(x),int(sign(M(s)))));prev=t
    return out
