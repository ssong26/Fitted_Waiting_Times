# cover.py main|win|strip LOG    the runs of go.py
# cover.py corner LOG            the two corners (corner.sh, corner2.sh)
# cover.py u25 LOG               the runs of runb.py (2<=u<=2.5)
# Checks that the finished boxes cover the stated range, without gaps (end points are compared exactly, as decimal numbers in the keys; the
# bounds printed by the program, 6 digits rounded upward, must be exactly the rounded keys), and that the constants of the charts are consistent.  Exit code 0 only if all is covered.
import sys,re,math
from decimal import Decimal,Context,ROUND_CEILING
CT=Context(prec=6,rounding=ROUND_CEILING)
def out(t):         # what printf("%g") prints, rounding upward, for the number that the program read (also upward) from the string t
    f=float(t)
    if Decimal(f)<Decimal(t):f=math.nextafter(f,math.inf)
    return float(CT.create_decimal(Decimal(f)))
kind=sys.argv[1];BAD=[0]
def warn(*a):
    BAD[0]+=1;print('   PROBLEM',*a)
def covered(box,L):
    L=[x for x in L if all(x[2*i]<box[2*i+1] and x[2*i+1]>box[2*i] for i in range(4))]
    st=[box];bad=[]
    while st:
        b=st.pop();cut=None
        for x in L:
            if all(x[2*i]<=b[2*i] and x[2*i+1]>=b[2*i+1] for i in range(4)):break
        else:
            for x in L:
                if any(x[2*i]>=b[2*i+1] or x[2*i+1]<=b[2*i] for i in range(4)):continue
                cut=next((i,e) for i in range(4) for e in (x[2*i],x[2*i+1]) if b[2*i]<e<b[2*i+1]);break
            if not cut:bad.append(b);continue
            i,e=cut;p=list(b);q=list(b);p[2*i+1]=e;q[2*i]=e;st+=[p,q]
    return bad
def show(name,n,bad):
    print('  %-28s pieces %4d uncovered %d'%(name,n,len(bad)));BAD[0]+=len(bad)
    for y in bad[:20]:print('     ',y)
def end():
    print('ALL COVERED' if not BAD[0] else 'NOT COMPLETE');sys.exit(1 if BAD[0] else 0)
if kind=='u25':
    L={}
    for l in open(sys.argv[2]):
        t=l.rstrip('\n').split('|')
        if t[0]!='OK' or not t[3].startswith('boxes'):continue
        k=t[1].split();y=[float.fromhex(z) for z in t[3].split('box ')[1].split()] if 'box ' in t[3] else []
        if len(y)!=8 or any(not 0<=b-float(a)<=math.ulp(b) for a,b in zip(k[2:],y)):warn('key and output differ',t[1]);continue
        L.setdefault((k[0],int(k[1])),[]).append([float(x) for x in k[2:]])
    for r in 'abc2':
        v0,v1=(2.,40.) if r=='2' else (0.,1.);cut=2.05 if r=='2' else .006
        for c in range(6):
            zz=1. if c<4 else .5;B=[[2.,2.5,v0,v1,0.,.5,0.,zz]]
            if r in 'a2' and c in(0,2):B=[[2.,2.5,cut,v1,0.,.5,0.,zz],[2.,2.5,v0,cut,0.,.5,.001,zz]] # the rest is a corner
            X=L.get((r,c),[]);show('range %s chart %d'%(r,c),len(X),[y for b in B for y in covered(b,X)])
    end()
D={};n=0
for l in open(sys.argv[2]):
    k,s=l.split('|')[:2]
    if ' DONE' not in ' '+s or 'NOT-DONE' in s:continue
    m=re.search(r'DONE chart (\d) runs (\d) box (.*?) boxes .* stuck 0 left 0 ',s)
    if not m:warn('unreadable line',k);continue
    kk=re.fullmatch(r'R(\d) C(\d) (.*)',k);xs=kk[3].split();x=[float(t) for t in xs];y=[float(t) for t in re.findall(r'[-\d.e+]+',m[3])]
    if (kk[1],kk[2])!=(m[2],m[1]) or len(x)!=8 or len(y)!=8 or any(out(a)!=b for a,b in zip(xs,y)):warn('key and output differ',k);continue
    E={a:float(b) for a,b in re.findall(r'(ET0|RB0|PS|MU1|ET1|SEND|PCOR|STRIP) (\S+)',s)};E.setdefault('ET1',E['ET0']);E.setdefault('SEND',-1);E.setdefault('PCOR',0);E.setdefault('STRIP',0)
    # wanted: E0<=E1, R*<=.01, M_1<=.1; a run for a corner (PCOR>0) is used only there
    if E['ET0']>E['ET1'] or E['RB0']>.01 or not 0<E['MU1']<=.1:warn('constants',k)
    if (E['PCOR']>0)!=(kind=='corner'):warn('PCOR',k);continue
    if (E['STRIP']>0)!=(kind=='strip'):warn('STRIP',k);continue
    D.setdefault((int(m[1]),int(m[2])),[]).append((x,E,k));n+=1
ALL=[(x,E,c,r) for (c,r),v in D.items() for x,E,k in v]
SE={'main':{9.},'win':{10.},'strip':{10.},'corner':{12.,20.}}[kind] # 9 and 10 are the values of vx and of vx0
if not {E['SEND'] for x,E,c,r in ALL}<=SE:warn('SEND',{E['SEND'] for x,E,c,r in ALL})
def const(P):       # charts 3,7 end where charts 4,5,6 begin: the constants must agree on overlapping ranges of the first coordinate
    for nm in('RB0','ET0','ET1','PS'):
        V=[(x[0],x[1],E[nm]) for x,E,c,r in P if c in(3,4,5,6,7)]
        for v in {(a[2],b[2]) for a in V for b in V if a[2]<b[2] and a[0]<b[1] and b[0]<a[1]}:warn(nm,'differs on overlapping pieces',v)
def mu7(L3,L7):     # chart 7 must begin at the M_1 of the chart 3 run with the same first three coordinates
    return [y for x,E,k in L3 for y in covered(x[:6]+[E['MU1'],.1],L7)]
if kind=='corner':
    if any(E['PCOR']<.001 for x,E,c,r in ALL):warn('PCOR')
    for r in(0,1):
        print('assertion',('C1','C2')[r])
        A=[.1177,.2031];X=[x for x,E,k in D.get((0,r),[]) if E['SEND']==12.]
        show('corner (i) chart 0',len(X),covered(A+[.9,1.1,0.,1.,0.,.003],X))
        P=[q for q in ALL if q[3]==r and q[1]['SEND']==20.];const(P);G=lambda c:[x for x,E,c_,r_ in P if c_==c]
        for c,b in((0,[0,.003,0,1,0,1]),(2,[0,.003,0,1,.1,1]),(3,[0,.003,0,1,0,.001]),(5,[0,.003,0,.1,0,.001]),(6,[0,.003,0,.1,0,.001])):
            show('corner (ii) chart %d'%c,len(G(c)),covered(A+[float(t) for t in b],G(c)))
        show('corner (ii) chart 7',len(G(7)),mu7([(x,E,0) for x,E,c,r_ in P if c==3],G(7)))
        e0={E['ET0'] for x,E,c,r_ in P};e1={E['ET1'] for x,E,c,r_ in P};X=G(4);out=[y for a,b in((0.,.009),(.009,.991),(.991,1.)) for y in covered(A+[0.,.1,a,b,0.,.001],X)]
        # eta<=E_1 where rb<=.01 or >=.99 is checked only on boxes inside these ranges; it is needed for rb<=R* and rb>=1-R*
        if e0!=e1:
            R=max(E['RB0'] for x,E,c,r_ in P)
            out+=[y for a,b in((0.,R),(1-R,1.)) for y in covered(A+[0.,.1,a,b,0.,.001],[x for x in X if x[5]<=.01 or x[4]>=.99])]
        show('corner (ii) chart 4',len(X),out)
    end()
A={'main':[.2027,17.01],'win':[0.,.2427],'strip':[0.,.2427]}[kind];ET={'main':[0.,39.],'win':[0.,.88],'strip':[.88,1.]}[kind]
for r in(0,1):
    print('assertion',('C1','C2')[r]);const([q for q in ALL if q[3]==r])
    if any(E['ET0']!=E['ET1'] for x,E,c,r_ in ALL):warn('ET0!=ET1')
    for c in(0,2,3,7,4,5,6):
        L=[x for x,E,k in D.get((c,r),[])]
        if c==4 and kind=='strip':print('  chart 4 is not needed');continue   # eta>=.88
        if c==7:bad=mu7(D.get((3,r),[]),L)
        else:bad=covered(A+(ET if c!=4 else [0.,.1])+([0.,1.] if c<5 else [0.,.1])+[.1 if c==2 else 0.,1.],L)
        show('chart %d'%c,len(L),bad)
print(n,'finished pieces')
end()
