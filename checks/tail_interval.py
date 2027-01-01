# Interval check of the numerical claims in the proof of the tail lemma (all functions of eps in (0,0.4] alone).
# S = max(14, log(1/eps)+9).  Outward rounding by mpmath.iv.
from mpmath import iv
iv.dps=20
I=iv.mpf
def hull(a,b): return I([a.a,b.b])
def quantities(a,b):                       # eps in [a,b], 0<=a<b<=0.4, not straddling exp(-5)
    e=I([a,b]); one=I(1)
    if a>=EM:                              # S=14
        S=I(14); f=iv.exp(-e*S); k=hull(iv.exp(-(1-I(a))*S)/I(b), iv.exp(-(1-I(b))*S)/I(a)); kf=iv.exp(-(1-e)*S)/e
        kk=kf*(1+5*f); iS=one/S; Slo=S; 
    else:                                  # S=log(1/eps)+9 >= 14, e^{-S}=eps*e^{-9}, eps*S increasing on (0,e^{-5}]
        lo=I(a)*(iv.log(1/I(a))+9) if a>0 else I(0); hi=I(b)*(iv.log(1/I(b))+9); eS=hull(lo,hi)
        f=iv.exp(-eS); kk=iv.exp(I(-9))*(iv.exp(eS)+5); Smin=iv.log(1/I(b))+9; iS=I([0,(1/Smin).b])
    # 1/(S-c) = iS/(1-c*iS)
    r=lambda c: iS/(1-c*iS)
    t0=(2-e)/(1-e); n=r(I(1)); d=r(t0)+I('1e-4')
    # series1: t0(S-t0)+1/(1-e)-S^2/2 <0, divided by S^2 ; series2: (S-t0)/(1-e)-S^3/6<0, divided by S^3
    s1=t0*(iS-t0*iS*iS)+iS*iS/(1-e)-I('0.5'); s2=(iS*iS-t0*iS**3)/(1-e)-one/6
    k0=I('9e-4'); k1=k0/(1-k0); w=6*iv.exp(I(-14))*I([0,1])
    low=d/3+k1; M=e*5*f/(1+5*f); rho=1-e-n; out=[]
    for i in range(8):
        m=M*I([i,i+1])/8
        Xl=(1-2*e)/3+m-low; Xh=(1-2*e)/3+m+k1+w
        br=rho-Xh-3*k1-I('1.001')*n*n/rho
        out.append((Xl,br,-br*Xl+e*m+I(13)/3*k0+I('3e-4')))
    return kk,t0,d/3,s1,s2,low,M,out
def ok(a,b):
    kk,t0,d3,s1,s2,low,M,out=quantities(a,b)
    return kk.b<C[0] and t0.b<=C[1] and d3.b<C[2] and s1.b<0 and s2.b<0 and low.b<C[3] and M.b<C[4] and all(x.a>0 and br.a>=0.38 and F.b<=C[5] for x,br,F in out)
EM=float(iv.exp(I(-5)).a); EP=float(iv.exp(I(-5)).b)
C=(7.7e-4,2.66667,.0296,.0304,.0583,-.008)
n=0; st=[(0.,EM),(EP,.4)]; fail=0        # the gap [EM,EP] has the width of one rounding; both formulas agree there by continuity
while st:
    a,b=st.pop(); n+=1
    if ok(a,b): continue
    if b-a<1e-7: fail+=1; print('FAIL',a,b,[str(x) for x in quantities(a,b)[:7]]); 
    else: m=.5*(a+b); st+=[(a,m),(m,b)]
    if fail>3: break
print('k(1+5f)<%g t0<%g dd/3<%g defect<%g eps*m1<%g bracket>=.38 final<=%g :'%C,'OK' if not fail else 'FAILED','intervals',n)
import sys; sys.exit(1 if fail else 0)
