# reads lines of tstail; checks the predicted sign pattern of L on [S1, end of the last fall] at 260 digits
import sys
from p import *
mp.dps=330
from collections import Counter
bad=0;C=Counter()
for l in sys.stdin:
    ch,sg,eta,rb,P,S1,md,tau,rise=[float(x) for x in l.split()];md=int(md)
    if md==0: C[0]+=1;continue
    L,M=setup(mpf(sg),mpf(eta),mpf(rb),mpf(P));A=1/sg**2
    end=A+1.4+8;N=90;pat='';s0=mpf(S1)
    for i in range(N+1):
        x='+' if L(s0+(end-S1)*(mpf(i)/N)**mpf(1.3))>0 else '-'
        if not pat or pat[-1]!=x: pat+=x
    ok={1:('+-',),2:('+-','-+-','-'),3:('+-','-+-','+-+-','-')}[md]
    good=pat in ok
    if md==3 and rise and tau==0 and pat=='+-+-': good=False
    C[(md,pat)]+=1
    if not good: bad+=1;print('BAD',l.strip(),pat)
print('bad',bad,dict(C))
