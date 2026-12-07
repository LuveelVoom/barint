#!/usr/bin/env python3
"""Search region for barint from the envelope of the active pattern.

    python3 tools/envelope.py IN.rle --last-gen N --buffer N [--first-gen N] [--min-dist N] [--rule R]
                              [-o OUT.rle] [--toml TEMPLATE OUT.toml]

IN is a file, - for stdin, or an RLE body in single quotes. It is a two-state RLE (live cells =
active pattern, state 1) or a LifeHistory RLE in barint's states. The pattern is run from gen 0 to last-gen. The envelope is every cell that differs from
the stable background (states 3 and 5) in some generation first-gen..last-gen. Unknown cells
(state 2) are the cells at Chebyshev distance min-dist..buffer from the envelope (min-dist 0 by
default: the envelope itself included).
Cells already in states 1, 3, 4, 5, 6 keep their state; existing state-2 cells stay.
"""
import argparse
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'lib'))
import casim

TORUS = 64  # barint's grid


def read_history(text):
    """Multi-state RLE -> ({(x, y): state}, rule from header or None). x right, y down."""
    rule, cells, x, y, n = None, {}, 0, 0, 0
    in_data = False
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith('#'):
            continue
        if not in_data and s[0] in 'xX' and (len(s) == 1 or s[1] in ' =\t'):
            m = re.search(r'rule\s*=\s*([^\s,]+)', s)
            rule = m.group(1) if m else None
            in_data = True
            continue
        in_data = True
        for c in s:
            if c.isdigit():
                n = n * 10 + int(c)
                continue
            k, n = n or 1, 0
            if c in 'b.':
                x += k
            elif c == '$':
                x, y = 0, y + k
            elif c == '!':
                return cells, rule
            elif c == 'o' or 'A' <= c <= 'F':
                st = 1 if c == 'o' else ord(c) - ord('A') + 1
                for i in range(k):
                    cells[(x + i, y)] = st
                x += k
            elif c in ' \t':
                continue
            else:
                sys.exit(f'unexpected character {c!r} in RLE (LifeHistory states are A-F)')
    return cells, rule


def plain_rule(r):
    if r is None:
        return None
    if r.lower().endswith('history'):
        r = r[:-len('history')]
        return 'B3/S23' if r.lower() in ('life', '') else r
    return r


def history_rule(rule):
    return 'LifeHistory' if casim.Rule(rule) == casim.Rule('B3/S23') else rule + 'History'


def write_history(cells, rule):
    xs = [p[0] for p in cells]; ys = [p[1] for p in cells]
    x0, y0, x1, y1 = min(xs), min(ys), max(xs), max(ys)
    rows = []
    for y in range(y0, y1 + 1):
        row = ''.join('.ABCDEF'[cells.get((x, y), 0)] for x in range(x0, x1 + 1)).rstrip('.')
        rows.append(re.sub(r'(.)\1*', lambda m: (str(len(m.group(0))) if len(m.group(0)) > 1 else '') + m.group(1), row))
    body = re.sub(r'\$+$', '', '$'.join(rows))
    body = re.sub(r'(\$\$+)', lambda m: f'{len(m.group(1))}$', body) + '!'
    lines = [body[i:i + 70] for i in range(0, len(body), 70)]
    return f'x = {x1 - x0 + 1}, y = {y1 - y0 + 1}, rule = {history_rule(rule)}\n' + '\n'.join(lines) + '\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('input', help="RLE file, - for stdin, or an RLE body (quote it: 'o$obo$3o!')")
    ap.add_argument('--first-gen', type=int, default=0, help='first generation of the envelope (default 0)')
    ap.add_argument('--last-gen', type=int, required=True, help='last generation of the envelope')
    ap.add_argument('--buffer', type=int, required=True,
                    help='unknown cells reach this many cells beyond the envelope')
    ap.add_argument('--rule', help='rule (default: from the RLE header, History suffix removed; else B3/S23)')
    ap.add_argument('--min-dist', type=int, default=0,
                    help='unknown cells start at this distance from the envelope (1 = envelope itself stays OFF)')
    ap.add_argument('-o', '--output', help='output RLE (default: stdout)')
    ap.add_argument('--toml', nargs=2, metavar=('TEMPLATE', 'OUT'),
                    help="copy TEMPLATE to OUT with its pattern and rule replaced")
    a = ap.parse_args()
    if not 0 <= a.first_gen <= a.last_gen or not 0 <= a.min_dist <= a.buffer:
        sys.exit('need 0 <= first-gen <= last-gen and 0 <= min-dist <= buffer')

    if a.input == '-':
        text = sys.stdin.read()
    elif os.path.isfile(a.input):
        text = open(a.input).read()
    elif re.fullmatch(r'[0-9bo.A-F$!\s]+', a.input):
        text = a.input
        print(f'inline pattern: {a.input}', file=sys.stderr)
    else:
        sys.exit(f'{a.input!r} is neither a file nor an RLE body')
    cells, hdr = read_history(text)
    rule = a.rule or plain_rule(hdr) or 'B3/S23'
    try:
        r = casim.Rule(rule)
    except Exception as e:
        sys.exit(f'bad rule {rule!r}: {e}')
    if r.b0:
        sys.exit('B0 rules are not supported (barint rejects them)')

    on = [p for p, s in cells.items() if s in (1, 3, 5)]
    stable = {p for p, s in cells.items() if s in (3, 5)}
    if not any(s == 1 for s in cells.values()):
        sys.exit('no active cells (state 1 / live cells) in the input')
    if any(s == 4 for s in cells.values()):
        print('note: state-4 cells are simulated as OFF', file=sys.stderr)
    if stable and set(casim.Pattern.from_coords(stable, r).step(1).coords()) != stable:
        print('warning: the state 3/5 cells are not a still life on their own; '
              '"active" = differs from them, as in barint', file=sys.stderr)

    pat = casim.Pattern.from_coords(on, r)
    env = set()
    for t in range(a.last_gen + 1):
        if t >= a.first_gen:
            env |= set(pat.coords()) ^ stable
        pat.step(1)
    if not env:
        sys.exit(f'nothing active in gens {a.first_gen}..{a.last_gen}')

    # Chebyshev distance from the envelope, up to buffer (BFS over 8-neighbours = Chebyshev rings).
    dist = {p: 0 for p in env}
    frontier = list(env)
    for d in range(1, a.buffer + 1):
        nxt = []
        for (x, y) in frontier:
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    q = (x + dx, y + dy)
                    if q not in dist:
                        dist[q] = d
                        nxt.append(q)
        frontier = nxt

    out = dict(cells)
    added = 0
    for p, d in dist.items():
        if d >= a.min_dist and out.get(p, 0) == 0:
            out[p] = 2
            added += 1

    rle = write_history(out, rule)
    xs = [p[0] for p in out]; ys = [p[1] for p in out]
    w, h = max(xs) - min(xs) + 1, max(ys) - min(ys) + 1
    print(f'rule {rule}; envelope gens {a.first_gen}..{a.last_gen}: {len(env)} cells; '
          f'{added} unknown cells at distance {a.min_dist}..{a.buffer}; box {w}x{h}', file=sys.stderr)
    if w > TORUS or h > TORUS:
        print(f'warning: {w}x{h} does not fit barint\'s {TORUS}x{TORUS} torus', file=sys.stderr)

    if a.output:
        open(a.output, 'w').write(rle)
    elif not a.toml:
        sys.stdout.write(rle)
    if a.toml:
        tpl = open(a.toml[0]).read()
        block = f"pattern = '''\n{rle}'''"
        tpl, k = re.subn(r"pattern\s*=\s*'''.*?'''", lambda m: block, tpl, flags=re.S)
        if not k:
            tpl = tpl.rstrip('\n') + '\n' + block + '\n'
        rule_line = f'rule = "{rule}"'
        tpl, k = re.subn(r'(?m)^rule\s*=.*$', lambda m: rule_line, tpl)
        if not k:
            tpl = rule_line + '\n' + tpl
        open(a.toml[1], 'w').write(tpl)


if __name__ == '__main__':
    main()
