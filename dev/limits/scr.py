# scr.py OUT SEC THREADS metrics... -- tasks : ladder per (task, metric), records nodes per limit and every restored, completed reaction's trajectory
import os,re,subprocess,sys,json,time,base64
from concurrent.futures import ThreadPoolExecutor
S=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,S)
import wide
M={ # windows, cumulative, start, step
'A':([[1,1,1]],0,3,1),'F':([[2,2,1]],0,8,2),'E':([[1,2,1],[2,1,1]],0,8,2),'AF':([[1,1,1],[2,2,1]],0,11,3),'F3':([[3,3,1]],0,15,3),
'F23':([[2,3,1],[3,2,1]],0,24,4),'cA':([[1,1,1]],100,6,4),'cF':([[2,2,1]],100,16,12),
'L50':([[2,3,1],[3,2,1]],50,36,10),'L75':([[2,3,1],[3,2,1]],75,40,16),'L90':([[2,3,1],[3,2,1]],90,44,26),'cF23':([[2,3,1],[3,2,1]],100,44,32),
'f50':([[2,2,1]],50,14,4),'f75':([[2,2,1]],75,16,7),'f90':([[2,2,1]],90,16,10),
'F4':([[4,4,1]],0,24,4),'F2F3':([[2,2,1],[3,3,1]],0,23,5),'A2F':([[1,1,2],[2,2,1]],0,14,4)}
MAPR=re.search(r'rule = "(MAP[^"]+)"',open(S+'/in/map.toml').read()).group(1)
def base(task):
    o,r,w=task
    if r=='file': t=open(f'{S}/in/{o}.toml').read()
    else: t=wide.toml(o,MAPR if r=='MAP' else r,w,'A',0)
    return re.sub(r'(?m)^(max-active-cells|max-active-footprint|minimise-results|investigator-output|threads).*\n','',t)
def run(a):
    task,m,D,cap=a; W,cum,L,st=M[m]; t=base(task); out=[]; last=0; sols={}
    while last*2<cap and L<900:
        f=f"{D}/{'_'.join(task).replace('/','')}_{m}{L}.toml"
        open(f,'w').write(f"x-windows = {W}\nx-limit = {L}\nx-cum = {'true' if cum else 'false'}\nx-leak = {cum or 100}\n"+t); t0=time.time()
        q=subprocess.run([S+'/my/barint',f,'--threads','1','--max-time',str(cap)],capture_output=True,text=True); last=time.time()-t0
        done='search complete' in q.stderr
        n=re.findall(r'(\d+) nodes',q.stderr); n=int(n[-1]) if n else 0; hs=set()
        for v,l in re.findall(r'restored-at-gen-\d+=(\w+)\n(SOL .*)',q.stdout):
            p=l.split(' ')
            if v=='yes' and p[4]=='1': hs.add(p[1]); sols[p[1]]=' '.join(p[7:])
        for e in ('.out',): pass
        if not done: break
        out.append((L,n,round(last,2),sorted(hs))); L+=st
    return task,m,out,sols
if __name__=='__main__':
    O,cap,th=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]); i=sys.argv.index('--')
    T=[tuple(x.split(':')) for x in sys.argv[i+1:]]; ms=sys.argv[4:i]; D=f'{S}/scr_{O}'; os.makedirs(D,exist_ok=True); t=time.time()
    with ThreadPoolExecutor(th) as p: r=list(p.map(run,[(a,m,D,int(cap)) for a in T for m in ms]))
    json.dump(r,open(f'{S}/scr_{O}.json','w')); print('wall',round(time.time()-t))
