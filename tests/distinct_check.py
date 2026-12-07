# Checks barint's distinct-results merges by simulation.
#   DISTINCTDBG=1 ./barint search.toml 2> dbg.txt; python3 tests/distinct_check.py dbg.txt
# For every result merged into a class, its world (needed cells + starting active cells)
# must evolve like the class representative's up to one of the 8 symmetries, a time
# shift and a translation, from the first generation both exist to generation G.
# Reaction classes (DREACT, distinct-by-reaction) are compared the same way on
# world XOR catalyst, up to the larger recovery + min-stable-interval of the pair.
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../tools/lib"))
import casim as C

G = int(sys.argv[2]) if len(sys.argv) > 2 else 150
rule, active, cls, rcls = None, [], {}, {}
for line in open(sys.argv[1]):
    w = line.split()
    if not w: continue
    if w[0] == 'DRULE': rule = w[1]
    elif w[0] == 'DACTIVE': active = [tuple(map(int, c.split(','))) for c in w[1:]]
    elif w[0] == 'DCLASS':
        cls.setdefault(int(w[2]), []).append((int(w[1]), [tuple(map(int, c.split(','))) for c in w[3:]]))
    elif w[0] == 'DREACT':
        rcls.setdefault(int(w[1]), []).append((int(w[-1][1:]), [tuple(map(int, c.split(','))) for c in w[2:-1]]))
TR = [lambda x, y: (x, y), lambda x, y: (-x, y), lambda x, y: (x, -y), lambda x, y: (-x, -y),
      lambda x, y: (y, x), lambda x, y: (-y, x), lambda x, y: (y, -x), lambda x, y: (-y, -x)]

def evo(cells):
    p = C.Pattern.from_coords(list(cells), rule=rule); out = [frozenset(p.coords())]
    for _ in range(G + 64): p.step(1); out.append(frozenset(p.coords()))
    return out

def norm(c):
    mx = min(x for x, y in c); my = min(y for x, y in c)
    return frozenset((x - mx, y - my) for x, y in c), (mx, my)

def same(a, b, reaction=False, G=G):
    ea, eb = evo(set(a) | set(active)), evo(set(b) | set(active))
    if reaction:
        ea = [g ^ frozenset(a) for g in ea]; eb = [g ^ frozenset(b) for g in eb]
    for T in TR:
        for dt in range(-64, 65):
            vec, ok = None, True
            for g in range(max(0, -dt), G):
                A = [T(x, y) for x, y in ea[g]]; B = eb[g + dt]
                if len(A) != len(B) or not A: ok = len(A) == len(B); 
                if not ok: break
                if not A: continue
                sa, oa = norm(A); sb, ob = norm(B)
                v = (ob[0] - oa[0], ob[1] - oa[1])
                if sa != sb or (vec is not None and v != vec): ok = False; break
                vec = v
            if ok: return True
    return False

pairs = bad = 0
for c, members in cls.items():
    for i, cells in members[1:]:
        pairs += 1
        if not same(members[0][1], cells):
            bad += 1; print('not the same reaction: results', members[0][0], 'and', i)
rpairs = 0
for c, members in rcls.items():
    for T, cells in members[1:]:
        rpairs += 1
        if not same(members[0][1], cells, True, max(T, members[0][0]) + 1):
            bad += 1; print('not the same reaction: reaction class', c)
print(f'{rule}: {len(cls)} classes, {pairs} merged pairs, {len(rcls)} reaction classes, {rpairs} reaction pairs, {bad} wrong')
sys.exit(1 if bad else 0)
