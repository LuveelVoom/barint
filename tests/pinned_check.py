# Checks a -distinct-investigator.rle: python3 tests/pinned_check.py search.toml FILE [gens] [--quiet]
# Steps every 70x70 tile on the plane with casim, resetting the pinned cells (state 4 ON, 5 OFF)
# after each generation, and requires the catalyst to be touched, then to be intact with nothing
# next to it for min-stable-interval generations. Coordinates: x = column, y = row, down.
import sys, os, re
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../tools/lib"))
import casim as C

args = [a for a in sys.argv[1:] if a != '--quiet']
gens = int(args[2]) if len(args) > 2 else 150

def cells(body):
    out, x, y, n = {}, 0, 0, ''
    for c in re.sub(r'\s', '', body):
        if c.isdigit(): n += c; continue
        k = int(n or 1); n = ''
        if c == '!': break
        if c == '$': y += k; x = 0; continue
        for i in range(k): out[x + i, y] = '.ABCDE'.find(c)
        x += k
    return out

toml = open(args[0]).read()
pat = cells(toml.split("'''")[1].strip().split('\n', 1)[1])
used = [p for p, s in pat.items() if s > 0]
w, h = max(x for x, y in used) + 1, max(y for x, y in used) + 1   # barint centres by the size of the input
start = {(x + 32 - w, y + 32 - h) for (x, y), s in pat.items() if s == 1}
quiet = int((re.search(r'min-stable-interval\s*=\s*(\d+)', toml) or [0, 4])[1])

lines = [l for l in open(args[1]) if not l.startswith('#')]
rule = lines[0].split('rule = ')[1].strip()
assert rule.endswith('Investigator')
rule = rule[:-len('Investigator')]
tiles = {}
for (x, y), s in cells(''.join(lines[1:])).items():
    if s: tiles.setdefault((y // 70, x // 70), {})[x % 70, y % 70] = s
bad = pinned = 0
for t, cs in sorted(tiles.items()):
    on, off = {p for p in cs if cs[p] == 4}, {p for p in cs if cs[p] == 5}
    world = {p for p in cs if cs[p] in (1, 4)}
    cat = world - start
    zone = {(x + i, y + j) for x, y in cat for i in (-1, 0, 1) for j in (-1, 0, 1)}
    pinned += bool(on or off)
    touched, streak, ok = False, 0, start <= world
    for g in range(gens):
        p = C.Pattern.from_coords(sorted(world), rule=rule); p.step(1)
        world = (set(p.coords()) | on) - off
        if world & zone == cat: streak += 1
        else: touched, streak = True, 0
        if touched and streak >= quiet: break
    if not (ok and touched and streak >= quiet):
        bad += 1; print('tile', t, 'does not recover')
print(f'{len(tiles)} results, {pinned} pinned, {bad} wrong')
sys.exit(1 if bad else 0)
