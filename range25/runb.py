# (u in [2,2.5]) runb.py LOG WORKERS: the boxes below, each one run of cert4 (REGION CHART, BOX=...); a box not finished in time is halved.
# OK lines carry the exact box.  Not covered here: the two corners P<=1e-3*min(p3,p2)/(1-P) with v in [2,2.05] or v<=1.003 (done with vx, corner.sh).
import subprocess,sys,os,threading,time,heapq
P=[]
for ch in range(6):
    zz=1. if ch<4 else .5
    for r in 'abc2':
        v0,v1=(2.,40.) if r=='2' else (0.,1.)
        cut=2.05 if r=='2' else .006
        if ch in(0,2) and r in 'a2':
            P+=[(r,ch,(2.,2.5,cut,v1,0.,.5,0.,zz)),(r,ch,(2.,2.5,v0,cut,0.,.5,.001,zz))]
        else:P.append((r,ch,(2.,2.5,v0,v1,0.,.5,0.,zz)))
def kids(r,b):
    # halve in turn; coordinates 2 (v in region 2) and 4 geometrically where they start above 0
    W=(.5,38. if r=='2' else 1.,.5,1.);b=list(b);q=[]
    for i in range(4):
        l,h=b[2*i],b[2*i+1];q.append((h-l)/W[i] if not(l>0 and h>4*l) else 1.+h/l)
    if r=='2':q[1]=max(q[1],(b[3]/b[2]-1)/4)
    i=max(range(4),key=lambda i:(q[i],-i));l,h=b[2*i],b[2*i+1];m=(l*h)**.5 if l>0 and h>4*l or (r=='2' and i==1) else .5*(l+h)
    x=b[:];y=b[:];x[2*i+1]=m;y[2*i]=m;return tuple(x),tuple(y)
key=lambda r,c,b:'%s %d %s'%(r,c,' '.join('%r'%t for t in b))
if __name__=='__main__':
    log,nw=sys.argv[1],int(sys.argv[2]);ok=set();half=set()
    if os.path.exists(log):
        for l in open(log):
            t,k=l.split('|')[:2];(ok if t=='OK' else half).add(k)
    q=[];n=0;mu=threading.Lock();act=[0]
    def add(r,c,b,d):
        global n
        k=key(r,c,b)
        if k in ok:return
        if k in half:
            for z in kids(r,b):add(r,c,z,d+1)
            return
        n+=1;heapq.heappush(q,(d,n,r,c,b))
    for r,c,b in P:add(r,c,b,0)
    def work():
        while 1:
            with mu:
                j=heapq.heappop(q) if q else None
                if j:act[0]+=1
                elif act[0]==0:return
            if not j:time.sleep(.2);continue
            d,_,r,c,b=j;t=time.time();k=key(r,c,b)
            try:o=subprocess.run(['./cert4',r,str(c),'1'],env={'PATH':os.environ['PATH'],'BOX':' '.join('%r'%x for x in b),'BDEP':str(d+1),'TMX':'1e9'},capture_output=True,text=True,timeout=40*1.4**d).stdout
            except subprocess.TimeoutExpired:o=''
            g=[l for l in o.split('\n') if 'CERTIFIED' in l];t=time.time()-t
            with mu:
                act[0]-=1;open(log,'a').write('%s|%s|%.1fs|%s\n'%('OK' if g else 'HALF',k,t,g[0].split('CERTIFIED: ')[1] if g else ''))
                if not g:half.add(k);add(r,c,b,d)
    T=[threading.Thread(target=work) for _ in range(nw)];[x.start() for x in T];[x.join() for x in T]
