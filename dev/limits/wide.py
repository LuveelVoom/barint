# wide.py : objects x 2 window placements; A ladder and F ladder, 1 thread each, 3 at once, stop when a step would exceed CAP s
import os,re,subprocess,time,json,sys
from concurrent.futures import ThreadPoolExecutor
S=os.path.dirname(os.path.abspath(__file__)); CAP=9
O={'pi':['***','*.*','*.*'],'rpent':['.**','**.','.*.'],'bhept':['*.**','***.','.*..'],'hersch':['*..','***','*.*','..*'],'glider':['.*.','..*','***'],'cent':['..**','*.*.','***.']}
R=['B3/S23','B3/S23-a5','B2n3/S23-q']
W={'E':(5,-3,9,10),'S':(-3,6,11,8)}
def toml(o,r,w,m,L):
    x0,y0,ww,hh=W[w]; g=[['.']*24 for _ in range(24)]
    for y,l in enumerate(O[o]):
        for x,c in enumerate(l):
            if c=='*': g[y+5][x+5]='A'
    for y in range(hh):
        for x in range(ww): g[y0+5+y][x0+5+x]='B'
    return f"""{'max-active-cells' if m=='A' else 'max-active-footprint'} = {L}
first-active-range = [0, 25]
active-window-range = [0, 50]
min-stable-interval = 8
rule = "{r}"
stabilise-results = true
stabilise-results-timeout = 1
pattern = '''
x = 24, y = 24, rule = LifeHistory
{'$'.join(''.join(q) for q in g)}!
'''
"""
def lad(a):
    o,r,w,m=a; out=[]; last=0
    for L in (range(3,30) if m=='A' else range(8,80,2)):
        if last*2.5>CAP: break
        f=f"{S}/wide/{o}_{r.replace('/','')}_{w}_{m}{L}.toml"; open(f,'w').write(toml(o,r,w,m,L)); t=time.time()
        q=subprocess.run([S+'/fp/barint',f,'--threads','1','--max-time',str(CAP)],capture_output=True,text=True); last=time.time()-t
        n=re.findall(r'(\d+) nodes',q.stderr)
        sol={}
        for h,p,c,ok in re.findall(r'(?m)^SOL (\w+) (\d+) (\d+) (\d)',q.stdout):
            if ok!='1': continue
            v=sol.get(h,(99,999)); sol[h]=min(v,(int(p),int(c)))
        done='search complete' in q.stderr
        out.append((L,int(n[-1]) if n else 0,done,round(last,2),sol))
        if not done: break
    return a,out
if __name__=='__main__':
    os.makedirs(S+'/wide',exist_ok=True); t=time.time()
    T=[(o,r,w,m) for r in R for o in O for w in W for m in 'AF']
    with ThreadPoolExecutor(3) as p: res=list(p.map(lad,T))
    json.dump(res,open(S+'/wide.json','w')); print('wall',round(time.time()-t))
