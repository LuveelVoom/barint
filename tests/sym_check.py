#!/usr/bin/env python3
"""sym_check.py BARINT BRUTE SEEDS [OUT_DIR] [JOBS]: random symmetric starts next to small free regions, barint with `symmetry`
against tests/sym_brute.cpp. Every brute-force catalyst must be covered by a barint result (its known cells agree), every
completed barint result must be symmetric and, if inside the region, in the brute-force list. Coordinates: y down."""
import base64, os, random, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
MAPS = {'I': lambda x, y: (x, y), '|': lambda x, y: (-x, y), '-': lambda x, y: (x, -y), 'r': lambda x, y: (-x, -y),
        '\\': lambda x, y: (y, x), '/': lambda x, y: (-y, -x), 'q': lambda x, y: (-y, x), 'p': lambda x, y: (y, -x)}
GROUPS = {'D2|': 'I|', 'D2-': 'I-', 'D2\\': 'I\\', 'D2/': 'I/', 'C2': 'Ir', 'C4': 'Irqp', 'D4+': 'I|-r', 'D4x': 'I\\/r', 'D8': 'I|-r\\/qp'}
POS = [(x, y) for y in (-1, 0, 1) for x in (-1, 0, 1)]       # MAP order: row-major from NW, weights 256..1

def maprule(rnd, sym):
    """B3/S23 with a few transitions changed, invariant under sym only."""
    t = {}
    for i in range(512):
        on = {POS[b] for b in range(9) if i >> (8 - b) & 1}; n = len(on - {(0, 0)})
        t[frozenset(on)] = n == 3 or (n == 2 and (0, 0) in on)
    for _ in range(6):
        on = rnd.choice([k for k in t if len(k) > 2]); v = not t[on]
        for g in GROUPS[sym]: t[frozenset(MAPS[g](*c) for c in on)] = v
    bits = [t[frozenset(POS[b] for b in range(9) if i >> (8 - b) & 1)] for i in range(512)]
    return 'MAP' + base64.b64encode(bytes(sum(bits[i + j] << (7 - j) for j in range(8)) for i in range(0, 512, 8))).decode().rstrip('=')

def parse(rle):
    out = {}; x = y = 0
    for n, c in re.findall(r'(\d*)([^\d\s])', rle):
        n = int(n or 1)
        if c == '$': y += n; x = 0
        elif c == '!': break
        else:
            if c not in 'b.':
                for k in range(n): out[x + k - 32, y - 32] = c
            x += n
    return out

def case(seed, barint, brute, D):
    rnd = random.Random(seed); sym = list(GROUPS)[seed % 9]
    rule = ['B3/S23', 'B2n3/S23-q', maprule(rnd, sym)][seed // 9 % 3]
    while True:
        cx2, cy2 = 60 + rnd.randrange(2), 60 + rnd.randrange(2)
        if sym in ('D2\\', 'D2/', 'C4', 'D4x', 'D8'): cy2 = cx2
        def orbit(p):
            return frozenset((( cx2 + X) // 2, (cy2 + Y) // 2) for X, Y in (MAPS[g](2 * p[0] - cx2, 2 * p[1] - cy2) for g in GROUPS[sym]))
        def box(w, h, r):
            x, y = 30 + rnd.randint(-r, r) - w // 2, 30 + rnd.randint(-r, r) - h // 2
            return {orbit((i, j)) for i in range(x, x + w) for j in range(y, y + h)}
        free = box(rnd.randint(3, 6), rnd.randint(3, 6), 8)
        if not 9 <= len(free) <= 17: continue
        fc = set().union(*free)
        act = {o for o in box(4, 4, 9) if rnd.random() < .5}; ac = set().union(*act) if act else set()
        if len(ac) < 3 or any(max(abs(a - c), abs(b - d)) < 2 for a, b in ac for c, d in fc): continue
        break
    limit = rnd.choice([-1, -1, 3, 5, 6, 8, 11])
    half = rnd.random() < .5          # draw part of every orbit and give the centre
    show = lambda orbits: {c for o in orbits for c in (rnd.sample(sorted(o), rnd.randint(1, len(o))) if half else o)}
    g = {c: 'A' for c in show(act)}; g.update({c: 'B' for c in show(free)})
    x0, y0 = (0, 0) if half else (min(x for x, y in g), min(y for x, y in g))
    rows = [''.join(g.get((x, y), '.') for x in range(x0, 64)) for y in range(y0, 64)]
    f = f'{D}/s{seed}'
    open(f + '.toml', 'w').write(f"symmetry = '{sym}'\n" + (f'symmetry-center = [{cx2 / 2}, {cy2 / 2}]\n' if half else '') +
        f"first-active-range = [0, 20]\nactive-window-range = [0, 40]\nmin-stable-interval = 6\nmax-active-cells = {limit}\n"
        f"rule = \"{rule}\"\npattern = '''\nx = 64, y = 64, rule = LifeHistory\n{'$'.join(rows)}!\n'''\n")
    q = subprocess.run([barint, f + '.toml', '--threads', '1', '--max-time', '15'], capture_output=True, text=True)
    open(f + '.err', 'w').write(q.stderr)
    if 'search complete' not in q.stderr: return seed, sym, 'unfinished' if 'max-time' in q.stderr else 'FAIL no run: ' + q.stderr[-200:], 0, 0, 0, 0
    s = lambda cells: f'{len(cells)} ' + ' '.join(f'{x} {y}' for x, y in cells)
    run = lambda first, lim: subprocess.run([brute], input=f'{rule} {first} 40 6 {lim}\n{s(ac)}\n{len(free)}\n' + '\n'.join(map(s, free)),
                                            capture_output=True, text=True).stdout
    if not half: cx2, cy2 = (min(v) + max(v) for v in zip(*g))      # along a D2 axis the centre is the drawing's middle
    ox, oy = cx2 >> 1, cy2 >> 1       # barint puts this cell at (0, 0)
    read = lambda b: {frozenset((int(a) - ox, int(c) - oy) for a, c in (p.split(',') for p in l.split()[1:])): l[0] == '1' for l in b.splitlines()}
    sols, loose = read(run(20, limit)), read(run(21, -1))     # barint can overstep limits after its last branch (HANDOFF, 2027-01-01)
    act0 = {(x - ox, y - oy) for x, y in ac}; fc0 = {(x - ox, y - oy) for x, y in fc}
    won = [parse(m) for m in re.findall(r'Winner:\n.*\n((?:.*\n)+?)(?:Completed|Completion)', q.stdout)]
    known = [({c for c, v in w.items() if v == 'C'}, {c for c, v in w.items() if v in 'CE'}) for w in won]
    missed = [v for S, v in sols.items() if not any(on <= S <= may for on, may in known)]
    bad = over = 0
    for line, m in re.findall(r'(INT check.*)\n(?:Winner:\n.*\n(?:.*\n)+?)Completed:\n((?:.*\n)+?)(?=INT|Winner|Distinct|All|Unique)', q.stdout):
        cat = frozenset(parse(m)) - act0
        image = {(x - ox, y - oy) for p in cat for x, y in orbit((p[0] + ox, p[1] + oy))}
        if image != cat or 'still-life=yes' not in line: bad += 1
        elif cat <= fc0 and '=NO' not in line and cat not in sols:
            if cat in loose: over += 1
            else: bad += 1
    msg = 'ok' if not bad and not any(missed) else f'FAIL missed {sum(missed)} invalid {bad}'
    return seed, sym, msg, len(sols), len(won), len(missed) - sum(missed), over

if __name__ == '__main__':
    barint, brute, n = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), int(sys.argv[3])
    D = sys.argv[4] if len(sys.argv) > 4 else tempfile.mkdtemp()
    os.makedirs(D, exist_ok=True)
    with ThreadPoolExecutor(int(sys.argv[5]) if len(sys.argv) > 5 else 4) as p:
        R = list(p.map(lambda s: case(s, barint, brute, D), range(n)))
    for r in R:
        if r[2] != 'ok': print(*r)
    for sym in GROUPS:
        r = [x for x in R if x[1] == sym]; h = [x for x in r if x[3]]
        print(f'{sym:4} {len(r)} cases, {len(h)} with catalysts, {sum(x[3] for x in r)} catalysts, {sum(x[4] for x in r)} results, '
              f'{sum(x[5] for x in r)} missed with a second hit within 7 gens, {sum(x[6] for x in r)} over a limit')
    fails = sum(r[2].startswith('FAIL') for r in R)
    print('all match' if not fails else f'{fails} FAILED'); sys.exit(fails > 0)
