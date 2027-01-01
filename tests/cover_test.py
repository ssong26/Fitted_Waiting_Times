# Damaged copies of the logs must be refused by cover.py.   usage: cover_test.py COVER.PY LOGDIR
import sys,re,subprocess,tempfile,os
C,D=sys.argv[1:3];bad=0
def run(k,L):
    with tempfile.NamedTemporaryFile('w',suffix='.log',delete=False) as f:f.writelines(L)
    r=subprocess.run([sys.executable,C,k,f.name],capture_output=True,text=True).returncode;os.unlink(f.name);return r
def shrink(l):      # the box printed by the program is a little smaller than the key
    m=re.search(r'box \[(\S+) ',l);return l.replace('box [%s '%m[1],'box [%.6g '%(float(m[1])*(1+1.5e-5)+1.5e-9),1) if m else l
for k in('main','win','strip','corner','u25'):
    L=open('%s/%s.log'%(D,k)).readlines();T={'unchanged':(L,0)}
    if k!='u25':
        T['boxes smaller than the keys']=([shrink(l) for l in L],1)
        T['program of the other kind']=([re.sub('SEND (9|10|12|20) ',lambda m:'SEND %s '%{'9':'10','10':'9','12':'9','20':'9'}[m[1]],l) for l in L],1)
        T['RB0 too large']=([re.sub(r'RB0 \S+','RB0 0.0100001',l) for l in L],1)
        T['M_1 too large']=([re.sub(r'MU1 \S+','MU1 0.2',l) for l in L],1)
        T['not done']=([re.sub(' DONE',' NOT-DONE',l,count=1) if i==len(L)-1 else l for i,l in enumerate(L)],1) if k=='corner' else (L[:-len(L)//3],1)
    else:
        T['key changed']=([re.sub(r'^OK\|(\w) (\d) 2\.0 ',r'OK|\1 \2 1.9 ',l) for l in L],1);T['lines missing']=(L[:-len(L)//3],1)
    if k=='corner':
        for s in('12','20'):T['PCOR too small, SEND %s'%s]=([re.sub(r'PCOR \S+','PCOR 1e-09',l) if 'SEND %s '%s in l else l for l in L],1)
    for n,(X,w) in T.items():
        r=run(k,X);ok=(r!=0)==(w!=0);bad+=not ok;print(k,n,'refused' if r else 'accepted','' if ok else 'WRONG')
print('COVER TEST OK' if not bad else 'COVER TEST FAILED');sys.exit(bad>0)
