#!/usr/bin/env python3
"""catgen: generate CatForce catlists for a rule by running barint on spark sites of common objects.

Stages (each writes into OUTDIR; a stage whose output exists is skipped, so an interrupted run resumes):
  census   transcensus-int soup census -> census.txt (count, precursor RLE)
  seeds    top census precursors + --object seeds; drops still lifes, merges seeds that share an
           early generation (same reaction) -> seeds.json
  regions  per seed, small unknown windows next to its spark-like edge cells (oscillators,
           transients) or across the lanes ahead of it (spaceships) -> regions.json
  search   barint on every window, max-active stepped up a ladder while each step is fast
           -> search/<seed>_<n>.json
  merge    re-verify every catalyst by simulation on the plane, minimise, group into distinct
           reactions -> catalysts.json
  lists    rank catalysts, write one CatForce catlist per tier (catlist-<tier>.in) and
           catalysts.rle (one row per catalyst with example reactions)

usage: catgen.py OUTDIR --rule RULE [options]       (catgen.py --help for options)
"""
import argparse, json, math, os, re, shutil, subprocess, sys, time, itertools
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
BARINT_DIR = os.path.dirname(HERE)
TOOLS = os.path.dirname(BARINT_DIR)
sys.path.insert(0, os.path.join(TOOLS, 'casim'))
try:
    import casim
except ImportError:
    sys.exit('catgen needs casim (expected at %s)' % os.path.join(TOOLS, 'casim'))

# ------------------------------------------------------------------ cells
# Cells are sets of (x, y), x right, y down. Neighbourhood index = MAP order: NW 256 ... SE 1.
W8 = {(-1, -1): 256, (0, -1): 128, (1, -1): 64, (-1, 0): 32, (0, 0): 16, (1, 0): 8,
      (-1, 1): 4, (0, 1): 2, (1, 1): 1}
TABLE = None
SYMS = None          # square symmetries of the rule, as (x, y) -> (x', y') functions
ALL8 = [lambda x, y: (x, y), lambda x, y: (-y, x), lambda x, y: (-x, -y), lambda x, y: (y, -x),
        lambda x, y: (-x, y), lambda x, y: (x, -y), lambda x, y: (y, x), lambda x, y: (-y, -x)]
ALL8_NAMES = ['id', 'rot90', 'rot180', 'rot270', 'flip_x', 'flip_y', 'transpose', 'antitranspose']


def set_rule(rule):
    """Load the rule's table; refuse B0; find the rule's own square symmetries."""
    global TABLE, SYMS
    r = casim.Rule(rule)
    t = [int(v) for v in r.table]
    if t[0]:
        sys.exit('B0 rules are not supported (barint and transcensus reject them)')
    TABLE = t
    SYMS = []
    for f in ALL8:
        ok = True
        for i in range(512):
            j = 0
            for (dx, dy), w in W8.items():
                if i & w:
                    j |= W8[f(dx, dy)]
            if t[i] != t[j]:
                ok = False
                break
        if ok:
            SYMS.append(f)
    return r


def step(live):
    acc = {}
    for (x, y) in live:
        for (dx, dy), w in W8.items():
            k = (x - dx, y - dy)
            acc[k] = acc.get(k, 0) | w
    T = TABLE
    return {c for c, i in acc.items() if T[i]}


def parse(rle, ox=0, oy=0):
    """Two-state RLE body (header lines skipped) -> cells; any state letter other than b/. counts as live."""
    lines = [l for l in rle.strip().split('\n') if not l.startswith('#') and not l.lstrip().startswith('x')]
    body = ''.join(lines).split('!')[0]
    cells = set(); x = y = 0; n = ''
    for ch in body:
        if ch.isdigit():
            n += ch; continue
        if ch.isspace():
            continue
        k = int(n) if n else 1; n = ''
        if ch == '$':
            y += k; x = 0
        elif ch in 'b.':
            x += k
        else:
            for i in range(k):
                cells.add((x + i + ox, y + oy))
            x += k
    return cells


def norm(S):
    mx = min(x for x, y in S); my = min(y for x, y in S)
    return frozenset((x - mx, y - my) for x, y in S)


def canon(S, syms=None):
    best = None; bt = None
    for f in (syms or SYMS):
        k = tuple(sorted(norm({f(x, y) for x, y in S})))
        if best is None or k < best:
            best, bt = k, f
    return best, bt


def period(S, maxg=300, popcap=3000):
    """(p, dx, dy, g0) | 'dies' | None."""
    seen = {}; C = set(S)
    for g in range(maxg):
        if not C:
            return 'dies'
        if len(C) > popcap:
            return None
        mx = min(x for x, y in C); my = min(y for x, y in C)
        k = frozenset((x - mx, y - my) for x, y in C)
        if k in seen:
            g0, x0, y0 = seen[k]
            return (g - g0, mx - x0, my - y0, g0)
        seen[k] = (g, mx, my); C = step(C)
    return None


def comps(S, d=1):
    S = set(S); res = []
    while S:
        p = S.pop(); c = {p}; st = [p]
        while st:
            x, y = st.pop()
            for dx in range(-d, d + 1):
                for dy in range(-d, d + 1):
                    q = (x + dx, y + dy)
                    if q in S:
                        S.remove(q); c.add(q); st.append(q)
        res.append(c)
    return res


def dil(S, r):
    return {(x + i, y + j) for x, y in S for i in range(-r, r + 1) for j in range(-r, r + 1)}


def _runs(row):
    s = ''; i = 0
    while i < len(row):
        j = i
        while j < len(row) and row[j] == row[i]:
            j += 1
        s += (str(j - i) if j - i > 1 else '') + row[i]; i = j
    return s


def _join(rows):
    return re.sub(r'(\$+)', lambda m: (str(len(m.group(1))) if len(m.group(1)) > 1 else '') + '$',
                  '$'.join(rows)).rstrip('$')


def rle_body(c):
    """One-line two-state RLE body, no whitespace."""
    xs = [a for a, b in c]; ys = [b for a, b in c]; x0, y0 = min(xs), min(ys)
    rows = [_runs(''.join('o' if (x, y) in c else 'b' for x in range(x0, max(xs) + 1)).rstrip('b'))
            for y in range(y0, max(ys) + 1)]
    return _join(rows) + '!'


def history_rle(cl, rule):
    """{cell: 'A'|'B'|'C'...} -> History RLE, no whitespace in the pattern data."""
    xs = [x for x, y in cl]; ys = [y for x, y in cl]; mx, my = min(xs), min(ys)
    rows = [_runs(''.join(cl.get((x, y), '.') for x in range(mx, max(xs) + 1)).rstrip('.'))
            for y in range(my, max(ys) + 1)]
    return 'x = %d, y = %d, rule = %s\n%s!' % (max(xs) - mx + 1, max(ys) - my + 1, rule, _join(rows))


def history_rule(rule):
    return 'LifeHistory' if rule.replace(' ', '') in ('B3/S23', 'b3s23', '23/3') else rule + 'History'


# ------------------------------------------------------------------ files
def jload(p):
    with open(p) as f:
        return json.load(f)


def jsave(p, obj):
    tmp = p + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(obj, f)
    os.replace(tmp, p)


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ census
def find_transcensus(rule, given):
    if given:
        return given
    if os.environ.get('TRANSCENSUS'):
        return os.environ['TRANSCENSUS']
    d = os.path.join(TOOLS, 'life-misc', 'transcensus')
    fixed = os.path.join(d, 'transcensus-int-' + rule.replace('/', '_'))
    if os.access(fixed, os.X_OK):
        return fixed
    return os.path.join(d, 'transcensus-int')


def stage_census(a, out):
    p = os.path.join(out, 'census.txt')
    if os.path.exists(p):
        return
    tc = find_transcensus(a.rule, a.transcensus)
    log('census: %s -r %s -n %d -t %d -j %d' % (tc, a.rule, a.census_soups, a.census_min, a.jobs))
    t0 = time.time()
    r = subprocess.run([tc, '-r', a.rule, '-n', str(a.census_soups), '-t', str(a.census_min),
                        '-j', str(a.jobs), '-l', p + '.tmp'],
                       stdout=open(os.path.join(out, 'census.rle'), 'w'), stderr=subprocess.PIPE, text=True)
    if r.returncode:
        sys.exit('transcensus failed:\n' + r.stderr[-2000:])
    os.replace(p + '.tmp', p)
    n = sum(1 for l in open(p) if l.strip())
    tail = [l for l in r.stderr.strip().split('\n') if l][-1:] or ['']
    log('census: %d key patterns in %.0f s (%s)' % (n, time.time() - t0, tail[0][:120]))


# ------------------------------------------------------------------ seeds
def classify(S, maxg):
    p = period(S, maxg)
    if p == 'dies':     # an active reaction that burns out: still worth catalysing, unless it never starts
        T = set(S); g = 0
        while T:
            T = step(T); g += 1
        return dict(kind='transient', dies=g) if g > 2 else dict(kind='dies')
    if p is None:
        return dict(kind='transient')
    per, dx, dy, g0 = p
    if g0 > 0:
        return dict(kind='transient', settles=g0)
    if dx or dy:
        return dict(kind='ship', period=per, dx=dx, dy=dy)
    return dict(kind='still' if per == 1 else 'osc', period=per)


def early_orbit(S, gens):
    ks = set(); T = set(S)
    for g in range(gens):
        if not T or len(T) > 3000:
            break
        ks.add(canon(T)[0]); T = step(T)
    return ks


def stage_seeds(a, out):
    p = os.path.join(out, 'seeds.json')
    if os.path.exists(p):
        return
    cand = []
    if not a.no_census:
        for l in open(os.path.join(out, 'census.txt')):
            if not l.strip():
                continue
            cnt, r = l.split()[:2]
            cand.append(dict(name='c%d' % (len(cand) + 1), rle=r, count=int(cnt), source='census'))
    for o in a.object:
        name, _, r = o.partition('=')
        if not r:
            name, r = 'obj%d' % (len(cand) + 1), name
        cand.append(dict(name=name, rle=r, count=0, source='user'))
    seeds = []; orbits = []; skipped = []
    excl = set().union(*[early_orbit(parse(r), a.early) for r in a.exclude]) if a.exclude else set()
    ncensus = 0
    for c in cand:
        if c['source'] == 'census' and ncensus >= a.seeds:
            continue
        S = parse(c['rle'])
        if not S:
            sys.exit('empty object %s' % c['rle'])
        c.update(classify(S, a.period_gens))
        if c['kind'] in ('dies', 'still'):
            skipped.append('%s %s (%s)' % (c['name'], c['rle'], c['kind'])); continue
        ob = early_orbit(S, a.early)
        if ob & excl:
            skipped.append('%s %s (excluded)' % (c['name'], c['rle'])); continue
        dup = next((s for s, o in zip(seeds, orbits) if o & ob), None)
        if dup is not None:
            dup['count'] += c['count']; dup.setdefault('merged', []).append(c['rle'])
            skipped.append('%s %s (same reaction as %s)' % (c['name'], c['rle'], dup['name'])); continue
        c['rle'] = rle_body(S)
        seeds.append(c); orbits.append(ob)
        if c['source'] == 'census':
            ncensus += 1
    if not a.no_ash:   # the oscillators and spaceships the census transients settle into
        ash = {}
        for s in [s for s in seeds if 'settles' in s]:
            T = parse(s['rle'])
            for g in range(s['settles']):
                T = step(T)
            for c in comps(T, 2):
                k = canon(c)[0]
                if k in ash:
                    ash[k]['count'] += s['count']; continue
                info = classify(c, a.period_gens)
                if info['kind'] in ('osc', 'ship'):
                    ash[k] = dict(name='a%d' % (len(ash) + 1), rle=rle_body(c), count=s['count'], source='ash',
                                  ash_of=s['name'], **info)
        for c in sorted(ash.values(), key=lambda c: -c['count']):
            ob = early_orbit(parse(c['rle']), a.early)
            if ob & excl:
                skipped.append('%s %s (ash of %s; excluded)' % (c['name'], c['rle'], c['ash_of'])); continue
            dup = next((s for s, o in zip(seeds, orbits) if o & ob), None)
            if dup is not None:
                if dup['source'] != 'census':
                    dup['count'] += c['count']
                skipped.append('%s %s (ash of %s; already seed %s)' % (c['name'], c['rle'], c['ash_of'], dup['name']))
                continue
            seeds.append(c); orbits.append(ob)
    tot = sum(s['count'] for s in seeds if s['source'] != 'user') or 1
    for s in seeds:
        s['weight'] = s['count'] / tot if s['count'] else a.object_weight
    jsave(p, seeds)
    for s in seeds:
        log('seed %-8s %-28s %-9s count %-7d %s' % (s['name'], s['rle'], s['kind'], s['count'],
            {k: s[k] for k in ('period', 'dx', 'dy', 'settles', 'dies') if k in s}))
    for s in skipped:
        log('  skipped', s)


# ------------------------------------------------------------------ regions
def envelope(S, gens):
    hist = [set(S)]; T = set(S)
    for g in range(gens):
        T = step(T); hist.append(T)
    return hist


def stage_regions(a, out):
    p = os.path.join(out, 'regions.json')
    if os.path.exists(p):
        return
    W = a.window
    seeds = jload(os.path.join(out, 'seeds.json'))
    regs = {}
    for s in seeds:
        S = parse(s['rle'])
        wins = []
        if s['kind'] == 'ship':
            span = a.ship_gens
            forbid = dil(S, 2)
            per, dx, dy = s['period'], s['dx'], s['dy']
            L = math.hypot(dx, dy); ux, uy = dx / L, dy / L; px, py = -uy, ux
            cx = sum(x for x, y in S) / len(S); cy = sum(y for x, y in S) / len(S)
            for j in range(-a.ship_lanes, a.ship_lanes + 1, 2):
                wx = round(cx + ux * a.ship_distance + px * j - W / 2)
                wy = round(cy + uy * a.ship_distance + py * j - W / 2)
                if (wx, wy) not in wins:
                    wins.append((wx, wy))
        else:
            span = s['period'] + 2 if s['kind'] == 'osc' else a.early
            hist = envelope(S, span)
            E = set().union(*hist)
            cnt = {c: sum(c in h for h in hist) for c in E}
            cx = sum(x for x, y in E) / len(E); cy = sum(y for x, y in E) / len(E)
            edge = [c for c in E if any((c[0] + i, c[1] + j) not in E for i in (-1, 0, 1) for j in (-1, 0, 1))]

            def score(c):  # rarely alive edge cells that stick out
                nb = sum((c[0] + i, c[1] + j) in E for i in (-1, 0, 1) for j in (-1, 0, 1)) - 1
                return (cnt[c] / len(hist) + 0.05 * nb, c)
            edge.sort(key=score)
            # cells the object reaches before a catalyst may sit there: by default the whole envelope
            forbid = dil(E, 1) if a.clear_gens is None else dil(set().union(*hist[:a.clear_gens + 1]), 1)
            for c in edge:
                dx, dy = c[0] - cx, c[1] - cy; L = math.hypot(dx, dy) or 1
                off = W / 2 + 1.5 - a.window_inset
                wx = round(c[0] + dx / L * off - W / 2); wy = round(c[1] + dy / L * off - W / 2)
                if any(abs(wx - u) < a.spacing and abs(wy - v) < a.spacing for u, v in wins):
                    continue
                reg = {(wx + i, wy + j) for i in range(W) for j in range(W)} - forbid
                if len(reg) < a.min_region:
                    continue
                wins.append((wx, wy))
                if len(wins) >= a.max_windows:
                    break
        out_w = []
        for wx, wy in wins:
            reg = {(wx + i, wy + j) for i in range(W) for j in range(W)} - forbid
            if s['kind'] == 'ship' or a.clear_gens is None:
                reg -= dil(S, 2)
            allc = reg | S
            bw = max(x for x, y in allc) - min(x for x, y in allc) + 1
            bh = max(y for x, y in allc) - min(y for x, y in allc) + 1
            if len(reg) < a.min_region or max(bw, bh) > 60:
                continue
            out_w.append(dict(pos=[wx, wy], region=sorted(reg)))
        regs[s['name']] = dict(first_active=[0, span], wins=out_w)
        log('regions %-8s %-9s span %3d windows %d' % (s['name'], s['kind'], span, len(out_w)))
    jsave(p, regs)


# ------------------------------------------------------------------ search
def parse_tiles(path, rule_hdr=True):
    """barint results/distinct file -> list of cell sets in tile coordinates (tiles 70 apart, 8 per row)."""
    if not os.path.exists(path):
        return []
    txt = open(path).read()
    lines = [l for l in txt.split('\n') if l and not l.startswith('#') and not l.startswith('x ')]
    cells = parse('\n'.join(lines))
    tiles = {}
    for (x, y) in cells:
        tiles.setdefault((y // 70, x // 70), set()).add((x % 70, y % 70))
    return [tiles[k] for k in sorted(tiles)]


def run_window(a, out, seed, n, win, first_active):
    rp = os.path.join(out, 'search', '%s_%d.json' % (seed['name'], n))
    if os.path.exists(rp):
        return jload(rp), True
    S = parse(seed['rle'])
    reg = {tuple(c) for c in win['region']}
    allc = reg | S
    x0 = min(x for x, y in allc); y0 = min(y for x, y in allc)
    cells = {c: 'B' for c in reg}; cells.update({c: 'A' for c in S})
    pat = history_rle(cells, 'LifeHistory')
    bw = max(x for x, y in allc) - x0 + 1; bh = max(y for x, y in allc) - y0 + 1
    pcx, pcy = bw // 2, bh // 2          # pattern-center, relative to the RLE's top-left
    # tile cell = (input cell - pattern-center + 32) mod 64; input cell = seed cell - (x0, y0)
    offx, offy = x0 + pcx - 32, y0 + pcy - 32   # seed coords = tile coords + off
    wdir = os.path.join(out, 'search', 'runs')
    found = []; logl = []
    for m, cap in zip(a.ladder, a.caps):
        base = os.path.join(wdir, '%s_%d_m%d' % (seed['name'], n, m))
        with open(base + '.toml', 'w') as f:
            f.write('first-active-range = [%d, %d]\nactive-window-range = [0, %d]\nmin-stable-interval = %d\n'
                    'max-active-cells = %d\nexempt-existing = false\nrule = "%s"\nstabilise-results = true\n'
                    'max-time = %d\npattern-center = [%d, %d]\noutput-file = "%s"\npattern = \'\'\'\n%s\n\'\'\'\n'
                    % (first_active[0], first_active[1], a.active_window, a.min_stable, m, a.rule, cap,
                       pcx, pcy, base + '-results.rle', pat))
        t0 = time.time()
        r = subprocess.run([a.barint, base + '.toml'], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        dt = time.time() - t0
        if r.returncode not in (0, 130):
            logl.append('m%d barint error %d: %s' % (m, r.returncode, r.stderr.strip()[-200:]))
            break
        capped = r.returncode == 130
        new = 0
        for T in parse_tiles(base + '-distinct.rle'):
            U = {(x + offx, y + offy) for x, y in T}
            if not S <= U:
                logl.append('m%d: object missing from a tile (offset bug?)' % m); continue
            C = sorted(U - S)
            if C and C not in found:
                found.append(C); new += 1
        logl.append('m%d %.1fs %s +%d' % (m, dt, 'CAPPED' if capped else 'done', new))
        if capped or dt > a.step_time:
            break
    res = dict(seed=seed['name'], win=n, pos=win['pos'], log=logl, cats=found)
    jsave(rp, res)
    return res, False


def stage_search(a, out):
    seeds = {s['name']: s for s in jload(os.path.join(out, 'seeds.json'))}
    regs = jload(os.path.join(out, 'regions.json'))
    os.makedirs(os.path.join(out, 'search', 'runs'), exist_ok=True)
    jobs = [(seeds[k], i, w, v['first_active']) for k, v in regs.items() for i, w in enumerate(v['wins'])]
    t0 = time.time(); done = 0
    log('search: %d windows, %d at a time, ladder %s, caps %s s, next step if under %g s'
        % (len(jobs), a.jobs, a.ladder, a.caps, a.step_time))
    with ThreadPoolExecutor(a.jobs) as ex:
        futs = [ex.submit(run_window, a, out, *j) for j in jobs]
        for f in as_completed(futs):
            res, cached = f.result(); done += 1
            if not cached:
                el = time.time() - t0
                log('[%d/%d %.0fs] %s#%d %s | %d catalysts' % (done, len(jobs), el, res['seed'], res['win'],
                    '; '.join(res['log']), len(res['cats'])))
    if not a.keep_runs:
        shutil.rmtree(os.path.join(out, 'search', 'runs'), ignore_errors=True)


# ------------------------------------------------------------------ merge
class Seed:
    def __init__(self, s, gens):
        self.s = s
        self.S = parse(s['rle'])
        self.B = envelope(self.S, gens)


def test(seed, C, gens):
    """Object + catalyst C on the plane: C must be touched and be intact at gens and gens+1.
    Returns first-contact gen, state before it, longest run of gens with C cells missing, touched cells, effect."""
    B = seed.B; T = seed.S | C; first = None; miss = 0; mmax = 0; touched = set(); pre = None
    for g in range(1, gens + 1):
        prev = T; T = step(T)
        if first is None and T != B[g] | C:
            first = g; pre = prev
        gone = C - T
        if gone:
            miss += 1; mmax = max(mmax, miss); touched |= gone
        else:
            miss = 0
        if first is not None:
            ref = B[g] | C
            touched |= {c for c in C if any(((c[0] + i, c[1] + j) in T) != ((c[0] + i, c[1] + j) in ref)
                                             for i in (-1, 0, 1) for j in (-1, 0, 1))}
        if len(T) > 5000:
            return None
    if first is None or not C <= T or not C <= step(T):
        return None
    rest = T - C; base = B[gens]
    if not rest:
        eff = 'eater'
    elif rest == base:
        eff = 'object unchanged'
    else:
        eff = 'transformer -> %d cells' % len(rest)
    return dict(first=first, pre=pre, mmax=mmax, touched=touched, eff=eff, end=T)


def stage_merge(a, out):
    p = os.path.join(out, 'catalysts.json')
    if os.path.exists(p):
        return
    G = a.verify_gens
    seeds = {s['name']: Seed(s, G + 1) for s in jload(os.path.join(out, 'seeds.json'))}
    res = [jload(os.path.join(out, 'search', f)) for f in sorted(os.listdir(os.path.join(out, 'search')))
           if f.endswith('.json')]
    stats = dict(raw=0, settled=0, stable=0, verified=0, minimised=0)
    cats = {}; reactions = {}
    t0 = time.time()
    for r in res:
        sd = seeds[r['seed']]
        for q in r['cats']:
            stats['raw'] += 1
            C = {tuple(c) for c in q}
            if step(C) != C:        # barint keeps results whose completion failed: let them settle
                T = C
                for g in range(60):
                    T = step(T)
                if not T or step(T) != T or len(T) > 4 * len(C) + 8:
                    continue
                C = T; stats['settled'] += 1
            stats['stable'] += 1
            full = test(sd, C, G)
            if not full:
                continue
            stats['verified'] += 1
            # smallest subset of components that is stable alone and still works
            cs = comps(C, 1); best = (C, full)
            if 1 < len(cs) <= 8:
                done = False
                for k in range(1, len(cs)):
                    for sub in itertools.combinations(cs, k):
                        Cs = set().union(*sub)
                        if step(Cs) != Cs:
                            continue
                        t = test(sd, Cs, G)
                        if t:
                            best = (Cs, t); done = True; break
                    if done:
                        break
                if best[0] != C:
                    stats['minimised'] += 1
            C, t = best
            # reaction = object state just before contact + catalyst's working end + end result (minus catalyst)
            near = dil(t['touched'], 1)
            anchor = (t['pre'] - C) | (C & near)
            mx = min(x for x, y in anchor); my = min(y for x, y in anchor)
            rk = None
            for f in SYMS:
                k = (tuple(sorted(norm({f(x, y) for x, y in anchor}))),
                     tuple(sorted({f(x - mx, y - my) for x, y in t['end'] - C})))
                if rk is None or k < rk:
                    rk = k
            key, tr = canon(C)
            if rk in reactions:
                old = reactions[rk]
                if len(key) >= len(old[0]):
                    old[1].add(key); continue
                ocat = cats[old[0]]; ocat['reacts'] = [x for x in ocat['reacts'] if x['rk'] != rk]
                if not ocat['reacts']:
                    del cats[old[0]]
                variants = old[1] | {old[0]}
            else:
                variants = set()
            reactions[rk] = (key, variants)
            cx0 = min(tr(x, y)[0] for x, y in C); cy0 = min(tr(x, y)[1] for x, y in C)
            loc = {(tr(x, y)[0] - cx0, tr(x, y)[1] - cy0) for x, y in t['touched']}
            e = cats.setdefault(key, dict(reacts=[], locus=set(), maxact=0))
            e['reacts'].append(dict(seed=r['seed'], cat=sorted(C), eff=t['eff'], rk=rk, mmax=t['mmax'],
                                    first=t['first']))
            e['locus'] |= loc; e['maxact'] = max(e['maxact'], t['mmax'])
        log('merge: %s#%d done (%s, %.0f s)' % (r['seed'], r['win'], stats, time.time() - t0)) if a.verbose else None
    log('merge: %s, %d reactions, %d catalysts before tail-swap/orbit passes (%.0f s)'
        % (stats, len(reactions), len(cats), time.time() - t0))
    # tail-swap: re-credit a reaction to a smaller catalyst whose placed copy contains the working end
    swapped = 0
    for Bk in sorted(cats, key=len, reverse=True):
        if Bk not in cats:
            continue
        for re_ in list(cats[Bk]['reacts']):
            sd = seeds[re_['seed']]; Cb = {tuple(c) for c in re_['cat']}
            t = test(sd, Cb, G)
            if not t:
                continue
            work = Cb & dil(t['touched'], 1)
            if not work:
                continue
            wx, wy = min(work); done = False
            for Ak in sorted(cats, key=len):
                if len(Ak) >= len(Bk) or Ak not in cats:
                    continue
                for f in SYMS:
                    At = norm({f(x, y) for x, y in Ak})
                    for ax, ay in At:
                        dx, dy = wx - ax, wy - ay; Ap = {(x + dx, y + dy) for x, y in At}
                        if not work <= Ap or Ap & sd.S:
                            continue
                        t2 = test(sd, Ap, G)
                        if t2 and t2['eff'] == re_['eff']:
                            cats[Bk]['reacts'].remove(re_)
                            cats[Ak]['reacts'].append(dict(re_, cat=sorted(Ap), mmax=t2['mmax'], first=t2['first']))
                            cats[Ak]['maxact'] = max(cats[Ak]['maxact'], t2['mmax'])
                            reactions[re_['rk']] = (Ak, reactions[re_['rk']][1] | {Bk})
                            swapped += 1; done = True; break
                    if done:
                        break
                if done:
                    break
        if not cats[Bk]['reacts']:
            del cats[Bk]
    # orbit pass: same reaction if any generation of one is a symmetric image of any generation of the other
    allr = sorted(((len(Bk), Bk, i) for Bk in cats for i in range(len(cats[Bk]['reacts']))), key=lambda x: x[:1])
    seen = []; drop = set()
    for n, Bk, i in allr:
        re_ = cats[Bk]['reacts'][i]
        T = seeds[re_['seed']].S | {tuple(c) for c in re_['cat']}; ob = set()
        for g in range(a.orbit_gens):
            ob.add(canon(T)[0]); T = step(T)
        if any(ob & o for o in seen):
            drop.add((Bk, i))
        else:
            seen.append(ob)
    for Bk in list(cats):
        cats[Bk]['reacts'] = [r for i, r in enumerate(cats[Bk]['reacts']) if (Bk, i) not in drop]
        if not cats[Bk]['reacts']:
            del cats[Bk]
    nre = sum(len(e['reacts']) for e in cats.values())
    log('merge: tail-swap moved %d, orbit pass dropped %d; %d distinct reactions, %d catalysts'
        % (swapped, len(drop), nre, len(cats)))
    outl = []
    for key, e in cats.items():
        nv = len(set().union(*[reactions[x['rk']][1] for x in e['reacts']]) - {key})
        outl.append(dict(cells=[list(c) for c in key], locus=sorted(e['locus']), maxact=e['maxact'], variants=nv,
                         reacts=[{k: v for k, v in x.items() if k != 'rk'} for x in e['reacts']]))
    jsave(p, dict(stats=stats, swapped=swapped, orbit_dropped=len(drop), catalysts=outl))


# ------------------------------------------------------------------ lists
def sym_char(cells, locus):
    """Smallest CatForce symmetry character whose orientations cover every distinct
    D8 image of (catalyst, locus); only used for fully isotropic rules."""
    P = [(x, y, 0) for x, y in cells] + [(x, y, 1) for x, y in locus]

    def img(f):
        Q = [(f(x, y), k) for x, y, k in P]
        mx = min(c[0] for c, k in Q if k == 0); my = min(c[1] for c, k in Q if k == 0)
        return frozenset(((c[0] - mx, c[1] - my), k) for c, k in Q)
    imgs = [img(f) for f in ALL8]
    orbit = set(imgs)
    r180 = imgs[2] == imgs[0]
    if len(orbit) == 1:
        return '.'
    if len(orbit) == 2 and r180:
        if imgs[6] != imgs[0]:      # a diagonal reflection gives the other image
            return '\\'
        return '|'                  # an orthogonal reflection does
    if set(imgs[:4]) == orbit:      # rotations cover all images
        return '+'
    return '*'


def cat_lines(a, e):
    """CatForce cat line(s) for a merged catalyst, and its max-active value."""
    key = {tuple(c) for c in e['cells']}; loc = {tuple(c) for c in e['locus']} or key
    lx0 = min(x for x, y in loc); ly0 = min(y for x, y in loc)
    ma = max(e['maxact'] + 2, a.min_maxact)
    if len(SYMS) == 8:
        locus = '%s %d %d' % (rle_body({(x - lx0, y - ly0) for x, y in loc}), lx0, ly0)
        return ['cat %s %d auto %s locus %s' % (rle_body(key), ma, sym_char(key, loc), locus)], ma
    ims = []    # rule lacks some symmetries: each orientation the rule distinguishes on its own line
    for f in ALL8:
        k = norm({f(x, y) for x, y in key})
        if k in [m[0] for m in ims] or step(set(k)) != set(k):
            continue
        kx = min(f(x, y)[0] for x, y in key); ky = min(f(x, y)[1] for x, y in key)
        ims.append((k, {(f(x, y)[0] - kx, f(x, y)[1] - ky) for x, y in loc}))
    return ['cat %s %d auto . locus %s %d %d' % (rle_body(k), ma, rle_body(norm(L)), min(x for x, y in L),
            min(y for x, y in L)) for k, L in ims], ma


def contact_site(seed, C, t):
    """What the catalyst handles: the seed, the first-contact gen and the object cells within 2 of the catalyst
    just before contact (seed coordinates, so symmetric sides of the object count separately)."""
    near = dil(C, 2)
    return (seed, t['first'], tuple(sorted((t['pre'] - C) & near)))


_W = {}


def _verify(job):
    rule, seed_d, gens, lines_of, rows = job
    if _W.get('rule') != rule:
        set_rule(rule); _W.clear(); _W['rule'] = rule
    key = seed_d['name']
    if key not in _W:
        _W[key] = Seed(seed_d, gens + 1)
    sd = _W[key]; out = []
    for li, rle, x, y in rows:
        C = parse(rle, x, y)
        if C & sd.S:
            continue
        t = test(sd, C, gens)
        if t:
            out.append((lines_of[li], t['first'], t['eff'], t['mmax'], contact_site(seed_d['name'], C, t)))
    return seed_d['name'], out


def stage_score(a, out):
    """Run the merged catalysts through CatForce on every seed (one catalyst at a time), re-verify each
    solution on the plane, and record the distinct contact sites per catalyst."""
    p = os.path.join(out, 'catforce.json')
    if os.path.exists(p):
        return
    cats = jload(os.path.join(out, 'catalysts.json'))['catalysts']
    seeds = jload(os.path.join(out, 'seeds.json'))
    regs = jload(os.path.join(out, 'regions.json'))
    allines = []; owner = []
    for i, e in enumerate(cats):
        ls, _ = cat_lines(a, e)
        allines += ls; owner += [i] * len(ls)
    d = os.path.join(out, 'catforce'); os.makedirs(d, exist_ok=True)
    t0 = time.time(); jobs = []
    for s in seeds:
        S = parse(s['rle'])
        span = regs.get(s['name'], {}).get('first_active', [0, a.early])[1]
        hist = envelope(S, span); E = set().union(*hist)
        x0 = min(x for x, y in E) - a.cf_margin; y0 = min(y for x, y in E) - a.cf_margin
        w = max(x for x, y in E) + a.cf_margin - x0 + 1; h = max(y for x, y in E) + a.cf_margin - y0 + 1
        base = os.path.join(d, s['name'])
        with open(base + '.in', 'w') as f:
            f.write('rule %s\nmax-gen %d\nlast-gen %d\nnum-catalyst 1\nstable-interval %d\nsearch-area %d %d %d %d\n'
                    'torus-edge drop\nkeep-duplicates yes\npat %s 0 0\noutput %s.rle\n' % (a.rule, a.verify_gens, span, a.min_stable,
                                                                       x0, y0, w, h, s['rle'], base))
            f.write('\n'.join(allines) + '\n')
        r = subprocess.run([a.catforce, base + '.in'], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if r.returncode or not os.path.exists(base + '.cfdata'):
            sys.exit('CatForce failed on %s:\n%s' % (base + '.in', r.stdout[-1500:]))
        rows = []
        for l in open(base + '.cfdata'):
            if l.startswith('#') or not l.strip():
                continue
            c = l.rstrip('\n').split('\t')
            m = re.search(r'as (\S+) top-left \((-?\d+),(-?\d+)\)', c[-1])
            li = [int(v) for v in c[3].split(',') if v.strip()]
            if m and len(li) == 1:
                rows.append((li[0], m.group(1), int(m.group(2)), int(m.group(3))))
        for k in range(0, len(rows), 200):
            jobs.append((a.rule, s, a.verify_gens, owner, rows[k:k + 200]))
        log('score: CatForce on %-8s %5d solutions (%.0f s)' % (s['name'], len(rows), time.time() - t0))
    from multiprocessing import Pool
    found = [dict() for _ in cats]
    with Pool(a.jobs) as pool:
        for name, res in pool.imap_unordered(_verify, jobs):
            for ci, first, eff, mmax, site in res:
                k = json.dumps(site)
                if k not in found[ci]:
                    found[ci][k] = dict(seed=name, first=first, eff=eff, mmax=mmax, site=k)
    nsol = sum(len(f) for f in found)
    log('score: %d distinct verified contact sites over %d catalysts (%.0f s)' % (nsol, len(cats), time.time() - t0))
    jsave(p, [list(f.values()) for f in found])
    if not a.keep_runs:
        shutil.rmtree(d, ignore_errors=True)


TIER_KEYS = {'top': float, 'min-score': float, 'max-cells': int, 'max-act': int, 'effect': str, 'cover': None}


def parse_tier(t):
    name, _, spec = t.partition(':')
    if not name or not spec:
        sys.exit('--tier NAME:top=F[,min-score=N][,max-cells=N][,max-act=N][,effect=eater+unchanged+transformer][,cover]')
    d = {}
    for kv in spec.split(','):
        k, _, v = kv.partition('=')
        if k not in TIER_KEYS:
            sys.exit('--tier %s: unknown key %s (%s)' % (name, k, ', '.join(TIER_KEYS)))
        d[k] = True if TIER_KEYS[k] is None else TIER_KEYS[k](v)
    d.setdefault('top', 1.0)
    return name, d


EFF = lambda s: 'eater' if s == 'eater' else 'unchanged' if s == 'object unchanged' else 'transformer'


def stage_lists(a, out):
    cats = jload(os.path.join(out, 'catalysts.json'))['catalysts']
    seeds = {s['name']: s for s in jload(os.path.join(out, 'seeds.json'))}
    cfp = os.path.join(out, 'catforce.json')
    cf = jload(cfp) if os.path.exists(cfp) else None
    if a.score.startswith('catforce') and cf is None:
        sys.exit('--score %s needs the score stage (catforce.json)' % a.score)
    for i, e in enumerate(cats):
        e['cf'] = cf[i] if cf else []
        # reactions used for score, effects and coverage
        e['uses'] = e['cf'] if a.score.startswith('catforce') else e['reacts']
        e['sites'] = ({r['site'] for r in e['cf']} if cf else
                      {(r['seed'], r['first'], r['eff']) for r in e['reacts']})
        if a.score in ('weighted', 'catforce-weighted'):
            e['score'] = sum(seeds[r['seed']]['weight'] for r in e['uses'])
        else:
            e['score'] = len(e['uses'])
        e['lines'], e['ma'] = cat_lines(a, e)
    fmt = (lambda v: '%.4f' % v) if 'weighted' in a.score else (lambda v: str(v))
    rank = sorted(cats, key=lambda e: (-e['score'], -len({r['seed'] for r in e['uses']}), len(e['cells']), e['cells']))
    n = len(rank)
    written = []
    for name, t in a.tier:
        k = n if t['top'] >= 1 else max(1, math.ceil(t['top'] * n)) if n else 0
        pool = [e for e in rank if e['score'] >= t.get('min-score', -1)
                and len(e['cells']) <= t.get('max-cells', 10 ** 9) and e['ma'] <= t.get('max-act', 10 ** 9)
                and (('effect' not in t) or any(EFF(r['eff']) in t['effect'].split('+') for r in e['uses']))]
        if t.get('cover'):
            # greedy: each pick adds the most contact sites not yet handled (ties: ranking order)
            chosen = []; got = set(); left = list(pool)
            while left and len(chosen) < k:
                best = max(left, key=lambda e: (len(e['sites'] - got), -rank.index(e)))
                if not best['sites'] - got:
                    break
                chosen.append(best); got |= best['sites']; left.remove(best)
        else:
            chosen = pool[:k]
        f = os.path.join(out, 'catlist-%s.in' % name)
        with open(f, 'w') as fh:
            fh.write('# catgen %s list: %d of %d catalysts (%s), rule %s, score = %s\n'
                     % (name, len(chosen), n, ','.join('%s=%s' % kv for kv in t.items()), a.rule, a.score))
            for e in chosen:
                fh.write('# score %s\n' % fmt(e['score']))
                fh.write('\n'.join(e['lines']) + '\n')
        written.append('%s %d' % (os.path.basename(f), len(chosen)))
    com = []; sheet = {}; oy = 0
    for i, e in enumerate(rank):
        key = {tuple(c) for c in e['cells']}
        objs = sorted({r['seed'] for r in e['reacts']})
        cfo = sorted({r['seed'] for r in e['cf']})
        com.append('#C %d (row y=%d): %d cells, score %s; barint: %d reaction(s) on %s; CatForce: %d contact site(s) '
                   'on %s; max-active %d; %d larger variant(s) merged' % (
                       i + 1, oy, len(key), fmt(e['score']), len(e['reacts']), ','.join(objs), len(e['cf']),
                       ','.join(cfo) or '-', e['ma'], e['variants']))
        reacts = e['reacts'][:a.sheet_examples] if a.sheet_examples else e['reacts']
        for j, r in enumerate(reacts):
            com.append('#C   %d.%d (x=%d): %s, first contact gen %d, %s' % (i + 1, j + 1, j * a.sheet_gap, r['seed'],
                       r['first'], r['eff']))
            Cs = {tuple(c) for c in r['cat']}; full = parse(seeds[r['seed']]['rle']) | Cs
            x0 = min(x for x, y in full); y0 = min(y for x, y in full)
            for c in full:
                sheet[(c[0] - x0 + j * a.sheet_gap, c[1] - y0 + oy)] = 'C' if c in Cs else 'A'
        oy += a.sheet_gap
    if sheet:
        with open(os.path.join(out, 'catalysts.rle'), 'w') as fh:
            fh.write('#C catgen, rule %s: all %d catalysts, one row per catalyst (ranked as in the catlists), %s found by '
                     'barint; object state 1, catalyst state 3, %d apart.\n'
                     % (a.rule, n, 'up to %d reactions per row' % a.sheet_examples if a.sheet_examples
                        else 'every distinct reaction', a.sheet_gap))
            fh.write('\n'.join(com) + '\n' + history_rle(sheet, history_rule(a.rule)) + '\n')
    log('lists: %d catalysts, score %s -> %s%s' % (n, a.score, ', '.join(written), '' if len(SYMS) == 8 else
        ' (rule not isotropic: orientations listed separately)'))


# ------------------------------------------------------------------ main
STAGES = ['census', 'seeds', 'regions', 'search', 'merge', 'score', 'lists']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('outdir')
    ap.add_argument('--rule', help='rule (Golly syntax). Stored in OUTDIR/config.json on the first run')
    ap.add_argument('--redo', choices=STAGES, help='delete the output of this stage and every later one, then run')
    ap.add_argument('--only', choices=STAGES, help='run only up to this stage')
    g = ap.add_argument_group('census and seeds')
    g.add_argument('--census-soups', type=int, default=200000, help='transcensus -n (settled soups) [200000]')
    g.add_argument('--census-min', type=int, default=5, help='transcensus -t (report threshold) [5]')
    g.add_argument('--transcensus', help='transcensus-int binary [$TRANSCENSUS, the fixed build for the rule, or the generic one]')
    g.add_argument('--seeds', type=int, default=12, help='census precursors to use, most common first [12]')
    g.add_argument('--no-census', action='store_true', help='only --object seeds')
    g.add_argument('--no-ash', action='store_true', help='don\'t add the oscillators/spaceships the census seeds settle into')
    g.add_argument('--exclude', action='append', default=[], metavar='RLE',
                   help='drop any seed (census, ash or --object) that reaches this object within --early gens (repeatable)')
    g.add_argument('--object', action='append', default=[], metavar='NAME=RLE', help='extra seed object (repeatable)')
    g.add_argument('--object-weight', type=float, default=0.1, help='weight of --object seeds for --score weighted [0.1]')
    g.add_argument('--period-gens', type=int, default=300, help='gens to look for a seed\'s period [300]')
    g = ap.add_argument_group('regions')
    g.add_argument('--window', type=int, default=8, help='window size W (W x W, minus cells near the object) [8]')
    g.add_argument('--max-windows', type=int, default=14, help='windows per oscillator/transient seed [14]')
    g.add_argument('--spacing', type=int, default=4, help='min distance between window corners [4]')
    g.add_argument('--min-region', type=int, default=20, help='min unknown cells in a window [20]')
    g.add_argument('--clear-gens', type=int, default=None,
                   help='oscillators/transients: keep only cells within 1 of the object\'s first N gens out of the windows '
                        '(default: the whole envelope, as the prototype)')
    g.add_argument('--window-inset', type=float, default=0,
                   help='move windows this many cells in towards the object [0]')
    g.add_argument('--early', type=int, default=30, help='transients: gens of the envelope and first-active range [30]')
    g.add_argument('--ship-gens', type=int, default=40, help='spaceships: first-active range [40]')
    g.add_argument('--ship-distance', type=float, default=8, help='spaceships: window centre distance ahead [8]')
    g.add_argument('--ship-lanes', type=int, default=8, help='spaceships: lateral offsets -N..N step 2 [8]')
    g = ap.add_argument_group('search')
    g.add_argument('--barint', default=os.path.join(BARINT_DIR, 'barint'))
    g.add_argument('--jobs', type=int, default=10, help='barint runs at once (and transcensus -j) [10]')
    g.add_argument('--ladder', default='3,5,7,9', help='max-active-cells steps [3,5,7,9]')
    g.add_argument('--caps', default='20,40,60,120', help='max-time per step, s [20,40,60,120]')
    g.add_argument('--step-time', type=float, default=5, help='go to the next step only if this one took under S s [5]')
    g.add_argument('--active-window', type=int, default=150, help='active-window-range upper end [150]')
    g.add_argument('--min-stable', type=int, default=20, help='min-stable-interval [20]')
    g.add_argument('--keep-runs', action='store_true', help='keep the barint inputs/outputs in search/runs')
    g = ap.add_argument_group('merge and lists')
    g.add_argument('--verify-gens', type=int, default=300, help='catalyst must be intact at this gen [300]')
    g.add_argument('--orbit-gens', type=int, default=150, help='gens compared by the orbit pass [150]')
    g.add_argument('--tier', action='append', default=[], metavar='NAME:SPEC',
                   help='catlist-NAME.in; SPEC = top=F (top fraction of the ranking), min-score=N, max-cells=N, max-act=N, '
                        'effect=eater+unchanged+transformer (has such a reaction), cover (greedy: each pick handles the most '
                        'contact sites not yet handled). Repeatable; replaces the default tiers '
                        '[large:top=1  medium:top=0.5  small:top=0.2,min-score=2]')
    g.add_argument('--catforce', default=os.path.join(TOOLS, 'catforce', 'ntCatForce-plus', 'CatForce', 'CatForce'))
    g.add_argument('--cf-margin', type=int, default=8, help='score: CatForce search area = seed envelope + this [8]')
    g.add_argument('--score', choices=['catforce', 'catforce-weighted', 'reactions', 'weighted'], default='catforce',
                   help='catforce: distinct contact sites CatForce finds for the catalyst over all seeds (verified on the '
                        'plane); reactions: distinct reactions barint found; *-weighted: each counted by the census share '
                        'of its seed [catforce]')
    g.add_argument('--min-maxact', type=int, default=5, help='CatForce max-active = max(longest disruption + 2, this) [5]')
    g.add_argument('--sheet-examples', type=int, default=0, help='reactions per catalyst in catalysts.rle (0 = all) [0]')
    g.add_argument('--sheet-gap', type=int, default=40)
    g.add_argument('--verbose', action='store_true')
    a = ap.parse_args()

    out = a.outdir
    os.makedirs(out, exist_ok=True)
    cfgp = os.path.join(out, 'config.json')
    # options not given on this command line come from OUTDIR/config.json (the earlier runs)
    for act in ap._actions:          # which options were typed on this command line
        if act.dest != 'outdir':
            act.default = argparse.SUPPRESS
    given = set(vars(ap.parse_args()))
    if os.path.exists(cfgp):
        cfg = jload(cfgp).get('options', {})
        if a.rule and cfg.get('rule') and a.rule != cfg['rule']:
            sys.exit('%s was made for rule %s' % (out, cfg['rule']))
        for k, v in cfg.items():
            if hasattr(a, k) and k not in ('outdir', 'redo', 'only') and k not in given:
                setattr(a, k, v)
    if not a.rule:
        sys.exit('--rule is required for a new OUTDIR')
    set_rule(a.rule)
    jsave(cfgp, dict(options={k: v for k, v in vars(a).items() if k not in ('outdir', 'redo', 'only')}))
    a.ladder = [int(x) for x in a.ladder.split(',')]
    a.caps = [int(x) for x in a.caps.split(',')]
    if len(a.caps) < len(a.ladder):
        a.caps += [a.caps[-1]] * (len(a.ladder) - len(a.caps))
    a.tier = [parse_tier(t) for t in (a.tier or ['large:top=1', 'medium:top=0.5', 'small:top=0.2,min-score=2'])]
    if a.no_census and not a.object:
        sys.exit('--no-census needs at least one --object')
    if len(SYMS) < 8:
        log('note: rule has %d of 8 square symmetries (%s); duplicates are merged only under those'
            % (len(SYMS), ', '.join(n for n, f in zip(ALL8_NAMES, ALL8) if f in SYMS)))

    outputs = {'census': ['census.txt', 'census.rle'], 'seeds': ['seeds.json'], 'regions': ['regions.json'],
               'search': ['search'], 'merge': ['catalysts.json'], 'score': ['catforce.json'], 'lists': []}
    if a.redo:
        for st in STAGES[STAGES.index(a.redo):]:
            for f in outputs[st]:
                pth = os.path.join(out, f)
                if os.path.isdir(pth):
                    shutil.rmtree(pth)
                elif os.path.exists(pth):
                    os.remove(pth)
    last = STAGES.index(a.only) if a.only else len(STAGES) - 1
    fns = dict(census=stage_census, seeds=stage_seeds, regions=stage_regions, search=stage_search,
               merge=stage_merge, score=stage_score, lists=stage_lists)
    for st in STAGES[:last + 1]:
        if st == 'census' and a.no_census:
            continue
        fns[st](a, out)


if __name__ == '__main__':
    main()
