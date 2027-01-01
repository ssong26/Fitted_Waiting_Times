# resumable driver.  usage: go.py main|win|strip LOG 1 TLIM [C1|C2]
import subprocess,sys,os,time,math
kind,logf,th,tl=sys.argv[1:5];part=sys.argv[5] if len(sys.argv)>5 else ''
CH={0:('0 1',0,1),2:('0 1',.1,1),3:('0 1',0,1),7:('0 1',.01,.1),4:None,5:None,6:None}
def rng(c,e):
    E='%g %g'%e
    if c==4: return '0 .1 0 1 0 1' if e[0]==0 else None
    if c in(5,6): return E+' 0 .1 0 1'
    r,a,b=CH[c]; return '%s %s %g %g'%(E,r,a,b)
if kind=='main':
    A=[.2027,.35,.6,.9287,1.5,2.352,3.5,5,6.5,8,9.5,11,12.5,14,15.5,17.01];pre='vx';eta=lambda a:[(0,1),(1,3),(3,39)]
else:
    CH[7]=('0 1',.001 if kind=='strip' else .01,.1)
    A=[0,.0125,.025,.0375,.05,.075,.1,.125,.15,.175,.2,.22,.2427] if kind=='strip' else [0,.05,.1,.15,.2,.2427];pre='vx0';eta=lambda a:[(.88,1)] if kind=='strip' else [(0,.5),(.5,.88)]
if os.environ.get('ALIST'): A=[float(t) for t in os.environ['ALIST'].split()] # finer pieces in the first coordinate
J=[]
for r in('','1'):
    for i in range(len(A)-1):
        for e in eta(A[i]):
            for c in(4,5,6,3,7,2,0):
                b=rng(c,e)
                if b: J.append((r,'%d'%c,'%g %g %s'%(A[i],A[i+1],b)))
done={}
if os.path.exists(logf):
    for l in open(logf):
        k,s,t=l.rstrip('\n').split('|');done[k]=(s,int(t))
if kind=='strip':   # split into smaller pieces: eta, and rb in charts 0,2
    J2=[]
    for r,c,b in J:
        w=b.split()
        for e in ((.88,.97),(.97,.997),(.997,1)):
            for q in ([(0,.45),(.45,.6),(.6,.7),(.7,.8),(.8,.9),(.9,1)] if c in '02' else [None]):
                y=w[:];y[2:4]=['%g'%e[0],'%g'%e[1]]
                if q: y[4:6]=['%g'%q[0],'%g'%q[1]]
                J2.append((r,c,' '.join(y)))
    J=J2
J.sort(key=lambda j:0)
if os.environ.get('CHARTS'): J=[j for j in J if j[1] in os.environ['CHARTS']]
if part: J=[j for j in J if (j[0]=='1')==(part=='C2')]
if kind=='win':   # C2, charts 3 and 7: MU1=.001 for rb>=.99, .01 below
    J=[z for r,c,b in J for z in ([(r,c,' '.join(b.split()[:4]+q.split())) for q in (('0 .99 0 1','.99 1 0 1') if c=='3' else ('0 .99 .01 .1','.99 1 .001 .1'))] if r and c in '37' else [(r,c,b)])]
LO,HI=float(os.environ.get('ALO','-1')),float(os.environ.get('AHI','99')) # to run several ranges at the same time
J=[(0,j) for j in J if LO<=float(j[2].split()[0])<HI]
def halve(c,b):           # split the piece: A geometrically, eta (geometrically if it starts above 0), then the others
    x=[float(t) for t in b.split()];W=[]
    lA=math.log(x[1]/x[0])/.45 if kind=='main' else (x[1]-x[0])/.04
    W=[lA,(math.log(x[3]/x[2])/1. if x[2]>0 else (2. if x[3]>.3 else .5)*1.),(x[5]-x[4])/.45,(2.5 if x[6]==0 and x[7]>.05 else math.log(x[7]/x[6])/1.5 if x[6]>0 else .5)]
    if c in '456':W[2]=0
    i=W.index(max(W));l,h=x[2*i],x[2*i+1]
    m=[(l*h)**.5 if l>0 else 0,(l*h)**.5 if l>0 else h*.3,.5*(l+h),(l*h)**.5 if l>0 else h*.05][i]
    if i==0 and kind!='main':m=.5*(l+h)
    y=x[:];z=x[:];y[2*i+1]=m;z[2*i]=m;f=lambda q:' '.join('%g'%t for t in q);return f(y),f(z)
if os.environ.get('REV'): J=J[::-1]
half=set(k for k,(s,t) in done.items() if s.startswith('HALF'))
while J:
    d,(r,c,b)=J.pop(0)
    k='R%s C%s %s'%(r or '0',c,b)
    done={l.split('|')[0]:(l.split('|')[1],int(l.split('|')[2])) for l in open(logf) if l.count('|')==2} if os.path.exists(logf) else {} # several processes may write the same log
    if k in done and ' DONE' in ' '+done[k][0]: continue
    if k in half or (k in done and done[k][1]>=int(tl)):
        J=[(d+1,(r,c,z)) for z in halve(c,b)]+J;continue
    env=dict(os.environ,TLIM=tl,**{'win':dict(RB0='.00001',MU1='.01'),'strip':dict(SUB='1',RB0='1e-7' if float(b.split()[0])<.05 else '3e-5',MU1='.001',STRIP='1'),'main':dict(RB0='.003',MU1='.01')}[kind])
    if r:
        env['RUNS']='1'
        if kind=='win' and c in '37' and float(b.split()[4])>=.99:env['MU1']='.001'
    q=('.0002','1e-6') if kind=='strip' else ('.002','1e-6') if kind!='main' or float(b.split()[0])>=(1.5 if c in '456' else 5) or d%2 else ('.02','1e-4')
    env.update(KV=q[0],IVM=q[1],WP='0' if kind=='main' else '.5')
    o=subprocess.run(['./'+pre,c,th,'0']+b.split(),env=env,stdout=subprocess.PIPE,stderr=open('prog_'+kind+part+os.environ.get('TAG','')+'.txt','w'),text=True).stdout.strip().split('\n')[-1]
    ok=' DONE' in o
    open(logf,'a').write('%s|%s%s KV %s|%s\n'%(k,'' if ok else 'HALF ',o,q[0],tl))
    if not ok: J=[(d+1,(r,c,z)) for z in halve(c,b)]+J
