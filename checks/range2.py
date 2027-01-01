# alpha(u)/beta(u)^2 > 1.4032 for u>=2, and 1.4032*alpha(40) > 3.3
from mpmath import iv, mpf
iv.dps=25
al=lambda u: iv.log((1+u)**2/(4*u))
be=lambda u: iv.log(2*u/(1+u))   # beta increasing, alpha increasing for u>1
c=iv.mpf('1.4032')
assert (c*al(iv.mpf(40))-iv.mpf('3.3')).a>0
assert (al(iv.mpf('5.7'))-c*iv.log(2)**2).a>0
st=[(mpf(2),mpf('5.7'))];n=0
while st:
    a,b=st.pop();n+=1
    if (al(iv.mpf(a))-c*be(iv.mpf(b))**2).a>0: continue
    assert b-a>1e-9,(a,b)
    m=(a+b)/2; st+=[(a,m),(m,b)]
print("CERTIFIED",n)
