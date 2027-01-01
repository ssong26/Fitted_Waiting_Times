"""Exact integer certificate of Lemma 5.1 of the paper. No floating point decides anything.
R=r, k=1+5t, D=1+h(1-R)(k-1), kappa=33/10, (r,t,h,q) in [0,1]^4. Bernstein tensors with integer entries, halved exactly by
de Casteljau (each halving multiplies the tensor by a positive power of 2, irrelevant for signs).
Accept a box iff all coefficients of G are >0, or all of H and all of 1+R-D are >0."""
import sympy as sp,numpy as np,itertools,sys
from math import comb
from fractions import Fraction as F
r,t,h,q=X=sp.symbols('r t h q'); k=1+5*t; D=1+h*(1-r)*(k-1); N=sp.Rational(6,5)-r; K=sp.Rational(int(sys.argv[1]) if len(sys.argv)>1 else 33,10)
G=6*(2*N*k-sp.Rational(6,5)*D)*q**2-2*(N*(6+k)-sp.Rational(6,5)*D)*q*k+(2*N-D/5)*K*k**2
H=K*k*(1+r-D)-q*(k*r+k-D+r)+r*q**2
def bern(f):
    p=sp.Poly(sp.expand(100*f),*X); deg=[max(1,p.degree(x)) for x in X]; T=np.zeros([d+1 for d in deg],dtype=object)
    mon=[(m,int(c)) for m,c in p.terms()]; assert all(sp.Integer(c)==p.coeff_monomial(m) for m,c in mon)
    for I in itertools.product(*[range(d+1) for d in deg]):
        s=F(0)
        for m,c in mon:
            if all(m[j]<=I[j] for j in range(4)):
                z=F(c)
                for j in range(4): z*=F(comb(I[j],m[j]),comb(deg[j],m[j]))
                s+=z
        T[I]=s
    L=sp.ilcm(*[x.denominator for x in T.flat]); return np.vectorize(lambda x:int(x*int(L)),otypes=[object])(T)
def split(T,ax): # T: batch,axes...; returns two integer tensors (scaled by 2^d)
    T=np.moveaxis(T,ax+1,1); d=T.shape[1]-1; cur=[T[:,i]*2**d for i in range(d+1)]; L=[cur[0]];Rr=[cur[d]]
    for s in range(d):
        nxt=[]
        for i in range(len(cur)-1):
            z=cur[i]+cur[i+1]; nxt.append(z//2)      # exact: scale 2^d allows d halvings
        cur=nxt; L.append(cur[0]); Rr.append(cur[-1])
    return [np.moveaxis(np.stack(z,1),1,ax+1) for z in(L,Rr[::-1])]
Ts=[bern(f)[None] for f in(G,H,1+r-D)]; print('degrees',[tuple(x-1 for x in T.shape[1:]) for T in Ts])
pos=lambda T:(T.reshape(len(T),-1)>0).all(1)
tot=0
for depth in range(60):
    g,hh,e=map(pos,Ts); ok=g|(hh&e); tot+=int(ok.sum()); Ts=[T[~ok] for T in Ts]
    if not len(Ts[0]): print('CERTIFIED exactly; boxes',tot,'depth',depth); break
    if len(Ts[0])>2e5: sys.exit('FAILED')
    ax=depth%4
    Ts=[np.concatenate(split(T,ax)) for T in Ts]
