# ana.py OUT ref : per reaction, cost (nodes, log-interpolated) at its threshold for each metric; geomean ratio ref/metric
import json,sys,math
from collections import defaultdict
sys.path.insert(0,'.'); from scr import M
R=[r for f in sys.argv[1].split(',') for r in json.load(open(f'scr_{f}.json'))]
def val(m,traj):
    W,cum,_,_=M[m]; v=[]
    for g in traj.split('/')[:-1]:
        c=[tuple(map(int,q.split(','))) for q in g.strip().split(';') if q]; s=0
        for w,h,k in W: s+=k*len({((x-i)%64,(y-j)%64) for x,y in c for i in range(w) for j in range(h)})
        v.append(s)
    if not cum: return max(v)
    c=best=0
    for x in v: best=max(best,c+x); c=(c+x)*cum//100
    return best
cur=defaultdict(dict); sol=defaultdict(dict); ms=[]
for t,m,o,s in R:
    t=tuple(t); cur[t][m]=[(x[0],max(x[1],1)) for x in o]; sol[t].update(s)
    if m not in ms: ms.append(m)
found={(tuple(t),m):{h:min(x[0] for x in o if h in x[3]) for h in {h for x in o for h in x[3]}} for t,m,o,s in R}
def cost(c,v):
    if not c or v>c[-1][0]: return None
    if v<=c[0][0]: return c[0][1]
    for (a,n),(b,k) in zip(c,c[1:]):
        if a<=v<=b: return math.exp(math.log(n)+(math.log(k)-math.log(n))*(v-a)/(b-a))
rows=[];bad=0;chk=0
for t in sol:
    if max((c[-1][1] for c in cur[t].values() if c),default=0)<1000: continue
    seen=set()
    for h,tr in sol[t].items():
        v={m:val(m,tr) for m in ms}
        for m in ms:
            for (L,n) in cur[t].get(m,[]):
                f=found[(t,m)].get(h)
                if L>=v[m]: chk+=1; bad+= not(f is not None and f<=L)
        k=tuple(v.values())
        if k in seen: continue
        seen.add(k); rows.append((t,h,v,{m:cost(cur[t].get(m),v[m]) for m in ms},{m:(cur[t][m][-1][1] if cur[t].get(m) else 1) for m in ms}))
if __name__=='__main__':
    ref=sys.argv[2]; print('distinct (search, profile) rows',len(rows),'searches',len({r[0] for r in rows}),'| thresholds admitted but not found:',bad,'of',chk)
    def gm(x): return math.exp(sum(map(math.log,x))/len(x)) if x else float('nan')
    for m in ms:
        per=defaultdict(list); cens=0; big=[]
        for t,h,v,c,last in rows:
            if c[ref] is None and c[m] is None: continue
            a=c[ref] or last[ref]; b=c[m] or last[m]; cens+=c[m] is None
            per[t].append(a/b)
            if (min(x for x in c.values() if x) if any(c.values()) else 0)>=20000: big.append(a/b)
        sm=[gm(x) for x in per.values()]
        print(f'{m:5s} {ref}/{m}: geomean over searches {gm(sm):.2f}  worst {min(sm):.2f} best {max(sm):.2f}  better in {sum(x>1 for x in sm)}/{len(sm)}  rows needing >=20k nodes: {gm(big):.2f} (n {len(big)})  beyond ladder {cens}')
