# recheck.py main|win|strip|corner N SEED [MAXSEC]: repeats N random pieces of a log that took at most MAXSEC seconds and compares the numbers of boxes
import sys,re,random,subprocess,os
kind,N,seed=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
os.chdir(os.path.dirname(os.path.abspath(__file__)))
L=[]
for l in open('../logs/%s.log'%kind):
    if ' DONE' not in l: continue
    k,s=l.split('|')[:2];m=re.search(r'sec ([\d.]+)',s);L.append((k,s,float(m[1])))
mx=float(sys.argv[4]) if len(sys.argv)>4 else 12
S=[x for x in L if x[2]<=mx];random.seed(seed);random.shuffle(S);ok=bad=diff=0;I=D=0;M=0
for k,s,t in S[:N]:
    kk=k.split();E=dict(re.findall(r'(ET0|RB0|PS|MU1|ET1|SEND|PCOR) (\S+)',s))
    env={a:b for a,b in os.environ.items()}
    R=lambda v:'%.5g'%float(v)
    for a in E:
        if a in('PCOR',) and float(E[a])==0: continue
        env[a]=R(E[a])
    if kk[0]=='R1':env['RUNS']='1'
    if kind=='strip':env['STRIP']='1';env['SUB']='1'
    if kind=='corner' and float(E['SEND'])==20:env['SUB']='1'
    q=re.search(r'KV (\S+)',s);kv=q[1].split('|')[0] if q else ('.002' if float(E['SEND'])==12 else ('.2' if kk[1] in('C5','C6') else '.02'))
    env['KV']=kv
    if kind!='corner':env['IVM']='1e-4' if kv=='.02' else '1e-6';env['WP']='0' if kind=='main' else '.5'
    env['TLIM']='200'
    o=subprocess.run(['./vx'+('0' if kind in('win','strip') else ''),kk[1][1],'1','0']+kk[2:],env=env,capture_output=True,text=True).stdout.strip().split('\n')[-1]
    b0=re.search(r'boxes (\d+)',s)[1];b1=re.search(r'boxes (\d+)',o)
    done=' DONE' in o and 'NOT' not in o
    c=re.search(r'CNT I (\d+) D (\d+) max (\S+)',o)
    if c:I+=int(c[1]);D+=int(c[2]);M=max(M,float(c[3]))
    if not done:bad+=1;print('BAD',k,o[:200])
    elif b1[1]!=b0:diff+=1
    ok+=done
print(kind,'run',ok+bad,'of',len(L),'not done',bad,'other box count',diff)
sys.exit(bad>0)
