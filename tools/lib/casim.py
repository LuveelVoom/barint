"""casim - reference simulator for 2-state range-1 Moore cellular automata.

The library part of casim (a Golly-compatible simulator, tested against Golly's
liferules.cpp and readpattern.cpp), without its command line. Bundled so the
scripts next to it run without a separate install. Needs only NumPy.

Covers Life-like (B/S), isotropic non-totalistic (Hensel) and MAP rules,
including B0 rules, on an unbounded plane.  It is meant as a trusted fallback
and a starting point; search programs will usually have their own engines.

Conventions (checked against Golly's source and help):
  * x grows rightward, y grows downward (RLE row order).  Arrays are cells[y, x].
  * Neighbourhood index, same as Golly's MAP bit order:
        NW N NE      256 128 64
        W  C  E  ->   32  16  8
        SW S SE        4   2  1
  * Patterns are stored relative to a background bit b: the true state of a
    cell is cells ^ b, and b itself evolves as b' = rule(511 if b else 0).
    With background="golly" (default) b starts at 1 for B0 rules with S8 and
    at 0 otherwise; that reproduces how Golly reads and displays B0 patterns.
    background="literal" always starts from an all-dead background.
"""

import re

import numpy as np

__all__ = [
    "RuleError", "Rule", "Pattern", "parse_rule", "rule_name", "map_string",
    "parse_rle", "parse_rle_all", "parse_apgcode", "step_array", "TRANSFORMS",
]

B64 = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"

# Hensel letters, in the order Golly indexes them (liferules.cpp rule_letters[3]).
LETTERS = "ceaiknjqrytwz"

# One representative neighbourhood per letter for counts 1..4, copied from Golly
# liferules.cpp (rule_neighborhoods).  Golly's rule3x3 index is the MAP index
# (createRuleMapFromMAP copies bit i to rule3x3[i]).  Counts 5..7 are the
# complements (^ 0x1ef) of counts 3..1, as in Golly's setSymmetrical.
_GOLLY_NBHD = {
    1: (1, 2),
    2: (5, 10, 3, 40, 33, 68),
    3: (69, 42, 11, 7, 98, 13, 14, 70, 41, 97),
    4: (325, 170, 15, 45, 99, 71, 106, 102, 43, 101, 105, 78, 108),
}


class RuleError(ValueError):
    pass


# ---------------------------------------------------------------- symmetries

def _idx_to_grid(x):
    return np.array([(x >> (8 - k)) & 1 for k in range(9)], np.uint8).reshape(3, 3)


def _grid_to_idx(g):
    f = np.asarray(g).reshape(9)
    return sum(int(f[k]) << (8 - k) for k in range(9))


# The 8 symmetries of the square, as operations on arrays indexed [y, x].
TRANSFORMS = {
    "id": lambda a: a,
    "rot90": lambda a: np.rot90(a, 1),
    "rot180": lambda a: np.rot90(a, 2),
    "rot270": lambda a: np.rot90(a, 3),
    "flip_x": lambda a: a[:, ::-1],          # mirror left-right
    "flip_y": lambda a: a[::-1, :],          # mirror top-bottom
    "transpose": lambda a: a.T,              # swap x and y
    "antitranspose": lambda a: np.rot90(a, 2).T,
}

# _PERM[name][x] = neighbourhood index of TRANSFORMS[name] applied to x.
_PERM = {name: np.array([_grid_to_idx(f(_idx_to_grid(x))) for x in range(512)])
         for name, f in TRANSFORMS.items()}
_POP8 = np.array([bin(x & 0x1ef).count("1") for x in range(512)])
_CENTER = (np.arange(512) >> 4) & 1


def _orbit(x):
    return frozenset(int(p[x]) for p in _PERM.values())


def _hensel_orbits():
    """HENSEL[n] = [(letter, orbit), ...] for n = 1..7, orbits without centre."""
    out = {}
    for n in range(1, 8):
        m = n if n <= 4 else 8 - n
        flip = 0 if n <= 4 else 0x1ef
        out[n] = [(LETTERS[i], _orbit(rep ^ flip))
                  for i, rep in enumerate(_GOLLY_NBHD[m])]
    return out


HENSEL = _hensel_orbits()


# ---------------------------------------------------------------- rule parsing

def _set_totalistic(table, k, survival, rulebits):
    # Golly skips a count already touched (liferules.cpp setTotalistic).
    if k in rulebits:
        return
    rulebits.add(k)
    table[(_POP8 == k) & (_CENTER == survival)] = 1


def _apply_part(table, part, survival):
    """Golly's setRuleFromString + lettersValid for one B or S part."""
    rulebits, sign = set(), {}
    i, n = 0, len(part)
    while i < n:
        c = part[i]
        i += 1
        if not c.isdigit() or int(c) > 8:
            raise RuleError(f"unexpected {c!r} in {part!r}")
        k = int(c)
        nxt = part[i] if i < n else ""
        if not nxt or nxt not in LETTERS:  # ('' in str is True)
            _set_totalistic(table, k, survival, rulebits)
        neg = False
        if nxt == "-":
            neg = True
            i += 1
        valid = dict(HENSEL.get(k, []))
        while i < n and part[i] in LETTERS:
            letter = part[i]
            i += 1
            if letter not in valid:
                raise RuleError(f"letter {letter!r} not valid after {k}")
            if sign.setdefault(k, neg) != neg:
                raise RuleError(f"count {k} mixes normal and negated letters")
            rulebits.add(k)
            for x in valid[letter]:
                table[x | (16 if survival else 0)] = 0 if neg else 1


def _split_bs(t):
    """Split a tidied lowercase rule into (birth, survival) like Golly's setrule."""
    for ch in "bs/":
        if t.count(ch) > 1:
            raise RuleError(f"only one {ch!r} allowed")
    b, s, sl = t.find("b"), t.find("s"), t.find("/")
    if sl < 0 and b < 0 and s < 0:
        raise RuleError("rule must contain a slash or B or S")
    if sl >= 0:
        if b >= 0 and s >= 0 and (b < sl) == (s < sl):
            raise RuleError("B and S must be either side of slash")
        for p in (b, s):
            if p >= 0 and (b < 0 or s < 0) and p not in (0, sl + 1):
                raise RuleError("B or S must be at the start of a part")
        left, right = t[:sl], t[sl + 1:]
        birth_first = (0 <= b < sl) or (s > sl)
        birth, surv = (left, right) if birth_first else (right, left)
    elif b >= 0 and s >= 0:
        if min(b, s) != 0:
            raise RuleError("unexpected text before B/S")
        birth, surv = (t[b:s], t[s:]) if b < s else (t[b:], t[s:b])
    elif b >= 0:
        birth, surv = t[b:], t[:b]
    else:
        birth, surv = t[:s], t[s:]
    return birth.replace("b", ""), surv.replace("s", "")


def _parse_map(body):
    if body.endswith("=="):
        body = body[:-2]
    if len(body) != 86:
        raise RuleError("MAP needs 86 base64 characters (range-1 Moore only)")
    bits = []
    for ch in body:
        v = B64.find(ch)
        if v < 0:
            raise RuleError(f"bad base64 character {ch!r}")
        bits.extend((v >> (5 - k)) & 1 for k in range(6))
    return np.array(bits[:512], np.uint8)


def parse_rule(s):
    """Return the 512-entry uint8 table for a Golly-syntax rule string."""
    s = s.strip()
    if ":" in s:
        raise RuleError("bounded-grid suffixes (':T...') are not supported")
    if s[:3].lower() == "map":
        return _parse_map(s[3:].strip())
    t = s.lower().replace(" ", "")
    if not t:
        raise RuleError("empty rule")
    if t[0] == "w" or t[-1] in "hv":
        raise RuleError("only the Moore neighbourhood is supported")
    for ch in t:
        if ch not in "bs/_-012345678" + LETTERS:
            raise RuleError(f"bad character {ch!r}")
    for i, ch in enumerate(t):
        if ch == "-" and (i == 0 or not t[i - 1].isdigit()):
            raise RuleError("minus can only follow a digit")
    totalistic = not any(ch in LETTERS or ch == "-" for ch in t)
    if "_" in t:
        if "/" in t or totalistic:
            raise RuleError("underscore only replaces the slash in non-totalistic rules")
        t = t.replace("_", "/")
    birth, surv = _split_bs(t)
    if not totalistic:
        for part in (birth, surv):
            if part and not part[0].isdigit():
                raise RuleError("non-totalistic part must start with a digit")
    table = np.zeros(512, np.uint8)
    _apply_part(table, birth, 0)
    _apply_part(table, surv, 1)
    return table


# ---------------------------------------------------------------- rule naming

def map_string(table):
    bits = list(np.asarray(table, np.uint8)) + [0, 0, 0, 0]
    return "MAP" + "".join(
        B64[sum(int(bits[i + k]) << (5 - k) for k in range(6))]
        for i in range(0, 516, 6))


def is_isotropic(table):
    return all(np.array_equal(table[p], table) for p in _PERM.values())


def is_totalistic(table):
    for c in (0, 1):
        for k in range(9):
            if len(set(table[(_POP8 == k) & (_CENTER == c)])) > 1:
                return False
    return True


def _hensel_part(table, c):
    out = ""
    for k in range(9):
        if k in (0, 8):
            if table[(0x1ef if k == 8 else 0) | c << 4]:
                out += str(k)
            continue
        on = [L for L, orb in HENSEL[k] if table[next(iter(orb)) | c << 4]]
        m = len(HENSEL[k])
        if not on:
            continue
        if len(on) == m:
            out += str(k)
        elif len(on) > m // 2 and not (len(on) == 7 and m == 13):
            # Golly's addLetters: more than half -> write the negation
            out += str(k) + "-" + "".join(sorted(L for L, _ in HENSEL[k] if L not in on))
        else:
            out += str(k) + "".join(sorted(on))
    return out


def rule_name(table):
    """Canonical name: B/S if totalistic, Hensel if isotropic, else MAP."""
    table = np.asarray(table, np.uint8)
    if is_isotropic(table):
        return "B" + _hensel_part(table, 0) + "/S" + _hensel_part(table, 1)
    return map_string(table)


class Rule:
    """A rule as a 512-entry table, plus the per-background step tables."""

    def __init__(self, rule="B3/S23"):
        if isinstance(rule, Rule):
            table, self.given = rule.table, rule.given
        elif isinstance(rule, str):
            table, self.given = parse_rule(rule), rule.strip()
        else:
            table, self.given = np.asarray(rule, np.uint8), None
        if table.shape != (512,) or table.max(initial=0) > 1:
            raise RuleError("table must be 512 entries of 0/1")
        self.table = table.copy()
        self.table.flags.writeable = False
        self.b0 = bool(self.table[0])
        self.smax = bool(self.table[511])
        # step[b] maps background-relative neighbourhoods to background-relative
        # next states when the current background is b.
        self.next_bg = (int(self.table[0]), int(self.table[511]))
        self.step = tuple(
            (self.table[np.arange(512) ^ (511 * b)] ^ self.next_bg[b]).astype(np.uint8)
            for b in (0, 1))

    @property
    def kind(self):
        if is_totalistic(self.table):
            return "totalistic"
        return "isotropic" if is_isotropic(self.table) else "map"

    @property
    def name(self):
        return rule_name(self.table)

    @property
    def map(self):
        return map_string(self.table)

    def symmetries(self):
        """Names of the square symmetries that map this rule to itself."""
        return [n for n, p in _PERM.items() if np.array_equal(self.table[p], self.table)]

    def start_background(self, background="golly"):
        if background == "golly":
            return 1 if (self.b0 and self.smax) else 0
        if background == "literal":
            return 0
        raise ValueError("background must be 'golly' or 'literal'")

    def __eq__(self, other):
        return isinstance(other, Rule) and np.array_equal(self.table, other.table)

    def __hash__(self):
        return hash(self.table.tobytes())

    def __repr__(self):
        return f"Rule({self.name!r})"


# ---------------------------------------------------------------- stepping

def step_array(cells, step_table):
    """One generation of a background-relative 0/1 array with a dead border.

    Returns an array grown by one cell on every side: output[i, j] is the new
    state of input cell (i - 1, j - 1).  step_table[0] must be 0.
    """
    h, w = cells.shape
    p = np.zeros((h + 4, w + 4), np.uint8)
    p[2:-2, 2:-2] = cells
    # Row triplets W,C,E -> 3 bits, then stack rows N,C,S -> 9 bits.
    r = (p[:, :-2] << 2) | (p[:, 1:-1] << 1) | p[:, 2:]
    idx = (r[:-2].astype(np.uint16) << 6) | (r[1:-1].astype(np.uint16) << 3) | r[2:]
    return step_table[idx]


_EMPTY = np.zeros((0, 0), np.uint8)


def _crop(cells):
    rows = np.flatnonzero(cells.any(axis=1))
    if rows.size == 0:
        return _EMPTY, 0, 0
    cols = np.flatnonzero(cells.any(axis=0))
    return cells[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1], int(cols[0]), int(rows[0])


def _trim(a, x, y):
    """Crop by peeling empty edge rows/columns (cheap right after a step)."""
    while a.shape[0] and not a[0].any():
        a, y = a[1:], y + 1
    if not a.shape[0]:
        return _EMPTY, 0, 0
    while not a[-1].any():
        a = a[:-1]
    while not a[:, 0].any():
        a, x = a[:, 1:], x + 1
    while not a[:, -1].any():
        a = a[:, :-1]
    return a, x, y


def _runs(live, gap):
    """Split a 1-D liveness profile at empty runs of at least `gap` cells."""
    idx = np.flatnonzero(live)
    cut = np.flatnonzero(np.diff(idx) > gap)
    starts = np.concatenate(([idx[0]], idx[cut + 1]))
    ends = np.concatenate((idx[cut], [idx[-1]])) + 1
    return list(zip(starts.tolist(), ends.tolist()))


def _xy_cut(a, x, y, gap):
    """Split a cropped array into pieces whose bounding boxes are separated by
    at least `gap` empty rows or columns (recursive XY-cut)."""
    out, todo = [], [(a, x, y)]
    while todo:
        a, x, y = todo.pop()
        rows = _runs(a.any(axis=1), gap)
        if len(rows) > 1:
            for s, e in rows:
                p, dx, dy = _crop(a[s:e])
                todo.append((p, x + dx, y + s + dy))
            continue
        cols = _runs(a.any(axis=0), gap)
        if len(cols) > 1:
            for s, e in cols:
                p, dx, dy = _crop(a[:, s:e])
                todo.append((p, x + s + dx, y + dy))
            continue
        out.append((a, x, y))
    return out


def _regroup(parts, gap):
    """Re-split parts so that any two groups are at least `gap` empty cells
    apart (in x or y), merging pieces that are closer."""
    pieces = [pc for a, x, y in parts for pc in _xy_cut(a, x, y, gap)]
    n = len(pieces)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    box = [(x, y, x + a.shape[1], y + a.shape[0]) for a, x, y in pieces]
    order = sorted(range(n), key=lambda i: box[i][0])
    for oi, i in enumerate(order):
        xi0, yi0, xi1, yi1 = box[i]
        for j in order[oi + 1:]:
            xj0, yj0, xj1, yj1 = box[j]
            if xj0 - xi1 >= gap:
                break                      # later pieces start even further right
            if yj0 - yi1 < gap and yi0 - yj1 < gap:
                parent[find(i)] = find(j)
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(pieces[i])
    return [g[0] if len(g) == 1 else _assemble(g) for g in groups.values()]


def _assemble(parts):
    """OR background-relative pieces (array, x0, y0) into one cropped array."""
    parts = [p for p in parts if p[0].size]
    if not parts:
        return _EMPTY, 0, 0
    x0 = min(x for _, x, _ in parts)
    y0 = min(y for _, _, y in parts)
    x1 = max(x + a.shape[1] for a, x, _ in parts)
    y1 = max(y + a.shape[0] for a, _, y in parts)
    out = np.zeros((y1 - y0, x1 - x0), np.uint8)
    for a, x, y in parts:
        out[y - y0:y - y0 + a.shape[0], x - x0:x - x0 + a.shape[1]] |= a
    return out, x0, y0


# Generations between re-splitting a pattern into independent pieces.
_CHUNK = 32


class Pattern:
    """A finite pattern on an unbounded plane.

    cells[y - y0, x - x0] is the background-relative state of cell (x, y);
    the true state is that value ^ self.bg.  The array is always cropped to
    the live bounding box (shape (0, 0) when empty).
    """

    def __init__(self, rule="B3/S23", cells=None, x0=0, y0=0, gen=0, bg=None,
                 background="golly"):
        self.rule = rule if isinstance(rule, Rule) else Rule(rule)
        a = np.zeros((0, 0), np.uint8) if cells is None else np.asarray(cells, np.uint8)
        if a.ndim != 2:
            raise ValueError("cells must be a 2-D array")
        a, dx, dy = _crop((a != 0).astype(np.uint8))
        self.cells, self.x0, self.y0 = a, x0 + dx, y0 + dy
        self.gen = gen
        self.bg = self.rule.start_background(background) if bg is None else bg

    # -- construction and export
    @classmethod
    def from_coords(cls, coords, rule="B3/S23", **kw):
        coords = list(coords)
        if not coords:
            return cls(rule, **kw)
        xs, ys = zip(*coords)
        a = np.zeros((max(ys) - min(ys) + 1, max(xs) - min(xs) + 1), np.uint8)
        a[np.array(ys) - min(ys), np.array(xs) - min(xs)] = 1
        return cls(rule, a, min(xs), min(ys), **kw)

    @classmethod
    def from_rle(cls, text, rule=None, **kw):
        return parse_rle(text, rule, **kw)

    def coords(self):
        ys, xs = np.nonzero(self.cells)
        return sorted(zip((xs + self.x0).tolist(), (ys + self.y0).tolist()), key=lambda c: (c[1], c[0]))

    def to_rle(self, rule_text=None, pos=False):
        return to_rle(self.cells, rule_text or self.rule.given or self.rule.name,
                      (self.x0, self.y0, self.gen) if pos else None)

    def copy(self):
        p = Pattern.__new__(Pattern)
        p.__dict__.update(self.__dict__)
        p.cells = self.cells.copy()
        return p

    # -- properties
    @property
    def population(self):
        """Background-relative population (true population when bg == 0)."""
        return int(self.cells.sum())

    @property
    def bbox(self):
        h, w = self.cells.shape
        return self.x0, self.y0, w, h

    def __bool__(self):
        return self.cells.size > 0

    def key(self):
        """Translation-invariant state key (background, shape, cells)."""
        return (self.bg, self.cells.shape, self.cells.tobytes())

    def __eq__(self, other):
        return (isinstance(other, Pattern) and self.rule == other.rule
                and self.key() == other.key()
                and (self.x0, self.y0) == (other.x0, other.y0))

    def __repr__(self):
        return f"<Pattern gen={self.gen} pop={self.population} bbox={self.bbox} bg={self.bg}>"

    # -- evolution
    def step(self, n=1):
        """Advance n generations in place; returns self.

        For n >= _CHUNK the pattern is split every _CHUNK generations into
        pieces more than 2*_CHUNK cells apart, which cannot interact within
        that time (range-1 light cone), and each piece is evolved on its own.
        This keeps escaping spaceships from inflating the bounding box.
        """
        rule = self.rule
        parts = [(self.cells, self.x0, self.y0)] if self.cells.size else []
        done = 0
        while done < n:
            k = min(_CHUNK, n - done)
            if k == _CHUNK and parts:
                parts = _regroup(parts, 2 * k + 2)
            new = []
            for a, x, y in parts:
                b = self.bg
                for _ in range(k):
                    a, x, y = _trim(step_array(a, rule.step[b]), x - 1, y - 1)
                    if not a.size:
                        break
                    b = rule.next_bg[b]
                else:
                    new.append((a, x, y))
            for _ in range(k):
                self.bg = rule.next_bg[self.bg]
            parts, done = new, done + k
        if len(parts) == 1:
            self.cells, self.x0, self.y0 = parts[0]
        else:
            self.cells, self.x0, self.y0 = _assemble(parts)
        self.gen += n
        return self

    def advanced(self, n=1):
        return self.copy().step(n)

    def transformed(self, name):
        """Apply a square symmetry to the cell array (position is reset to 0,0)."""
        p = self.copy()
        p.cells = np.ascontiguousarray(TRANSFORMS[name](self.cells))
        p.x0 = p.y0 = 0
        return p

    def period(self, max_gen=10000, from_start=False):
        """Find the first repeated state (up to translation).

        Returns None if nothing repeats within max_gen generations, else a dict:
          period, dx, dy   cycle length and displacement per cycle
          start            first generation of the cycle (0 for a clean object)
          kind             'dies', 'still life', 'oscillator' or 'spaceship'
        With from_start=True only returns to the starting state count, which
        uses much less memory.
        """
        p = self.copy()
        seen = {p.key(): (p.gen, p.x0, p.y0)}
        g0 = p.gen
        for _ in range(max_gen):
            if not p.cells.size:
                # Uniform background: report the generation it became empty.
                return {"period": 1, "dx": 0, "dy": 0, "start": p.gen - g0, "kind": "dies"}
            p.step()
            k = p.key()
            hit = seen.get(k)
            if hit is not None:
                start, x, y = hit
                per, dx, dy = p.gen - start, p.x0 - x, p.y0 - y
                if dx or dy:
                    kind = "spaceship"
                else:
                    kind = "still life" if per == 1 else "oscillator"
                return {"period": per, "dx": dx, "dy": dy, "start": start - g0, "kind": kind}
            if not from_start:
                seen[k] = (p.gen, p.x0, p.y0)
        return None

    def canonical(self, max_gen=10000, symmetries=None):
        """Canonical phase and orientation of a periodic pattern.

        Over every phase of the cycle and every square symmetry of the rule
        (or the given list of TRANSFORMS names), picks the smallest
        (background, height, width, cells) and returns it as a Pattern at
        (0, 0), gen 0.  Raises ValueError if no cycle is found.
        """
        info = self.period(max_gen)
        if info is None:
            raise ValueError("no period found within max_gen")
        syms = self.rule.symmetries() if symmetries is None else symmetries
        p = self.advanced(info["start"])
        best = None
        for _ in range(info["period"]):
            for name in syms:
                a = np.ascontiguousarray(TRANSFORMS[name](p.cells))
                k = (p.bg, a.shape, a.tobytes())
                if best is None or k < best[0]:
                    best = (k, a, p.bg)
            p.step()
        _, a, bg = best
        return Pattern(self.rule, a, bg=bg)


# ---------------------------------------------------------------- RLE / apgcode

_HEADER = re.compile(r"\s*x\s*=\s*(\d+)\s*,\s*y\s*=\s*(\d+)\s*(?:,\s*rule\s*=\s*([^\s,]+))?", re.I)


def parse_rle_all(text, rule=None, **kw):
    """Parse every RLE pattern in text (each ends with '!').

    Follows Golly's readrle: 'b' and '.' are dead, 'o' and 'A' are live,
    '#r <rule>' and '#CXRLE Pos=x,y Gen=g' are honoured, other characters in
    the cell data are ignored.  A rule argument overrides the file's rule.
    Returns a list of (Pattern, comment_lines).
    """
    out = []
    state = {"rule": None, "pos": (0, 0), "gen": 0, "comments": [], "coords": [], "in_data": False}

    def finish():
        r = rule or state["rule"] or "B3/S23"
        p = Pattern.from_coords(state["coords"], r, **kw)
        if not state["coords"]:
            p.x0, p.y0 = state["pos"]
        p.gen = state["gen"]
        out.append((p, state["comments"]))
        state.update(rule=None, pos=(0, 0), gen=0, comments=[], coords=[], in_data=False)

    x = y = 0
    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            state["comments"].append(s)
            if s.startswith("#CXRLE"):
                m = re.search(r"Pos\s*=\s*(-?\d+)\s*,\s*(-?\d+)", s)
                if m:
                    state["pos"] = (int(m.group(1)), int(m.group(2)))
                m = re.search(r"Gen\s*=\s*(\d+)", s)
                if m:
                    state["gen"] = int(m.group(1))
            elif s[:2] == "#r" and state["rule"] is None:
                state["rule"] = s[2:].split()[0] if s[2:].split() else None
            continue
        if not state["in_data"] and s[0] in "xX" and (len(s) == 1 or s[1] in " =\t"):
            m = _HEADER.match(s)
            if not m:
                raise ValueError(f"bad RLE header: {s!r}")
            if m.group(3) and state["rule"] is None:
                state["rule"] = m.group(3)
            state["in_data"] = True
            x, y = 0, 0
            continue
        if not state["in_data"]:
            state["in_data"] = True  # data without header (Golly allows it)
            x, y = 0, 0
        n = 0
        for c in s:
            if c.isdigit():
                n = n * 10 + int(c)
                continue
            k = n or 1
            n = 0
            if c in "b.":
                x += k
            elif c == "$":
                x, y = 0, y + k
            elif c in "oA":
                px, py = state["pos"]
                state["coords"].extend((px + x + i, py + y) for i in range(k))
                x += k
            elif c == "!":
                finish()
                x = y = 0
                break
            elif ("B" <= c <= "X") or ("p" <= c <= "y"):
                raise ValueError(f"multi-state cell {c!r} in a 2-state pattern")
    if state["in_data"] and state["coords"]:
        finish()  # tolerate a missing final '!'
    return out


def parse_rle(text, rule=None, **kw):
    """Parse the first RLE pattern in text and return it as a Pattern."""
    pats = parse_rle_all(text, rule, **kw)
    if not pats:
        raise ValueError("no RLE pattern found")
    return pats[0][0]


def to_rle(cells, rule_text, pos=None, width=70):
    """Golly-style RLE for a 0/1 array; pos = (x0, y0, gen) adds a #CXRLE line."""
    cells = np.asarray(cells)
    h, w = cells.shape if cells.size else (0, 0)
    head = ""
    if pos is not None:
        head = f"#CXRLE Pos={pos[0]},{pos[1]} Gen={pos[2]}\n"
    head += f"x = {w}, y = {h}, rule = {rule_text}\n"
    runs = []

    def emit(n, c):
        runs.append((str(n) if n > 1 else "") + c)

    pending_rows = 0
    for row in cells:
        nz = np.flatnonzero(row)
        if nz.size == 0:
            pending_rows += 1
            continue
        if pending_rows:
            emit(pending_rows, "$")
        pending_rows = 1
        row = row[:nz[-1] + 1]
        changes = np.flatnonzero(np.diff(row)) + 1
        starts = np.concatenate(([0], changes))
        ends = np.concatenate((changes, [len(row)]))
        for a, b in zip(starts, ends):
            emit(int(b - a), "o" if row[a] else "b")
    runs.append("!")
    lines, cur = [], ""
    for tok in runs:
        if len(cur) + len(tok) > width:
            lines.append(cur)
            cur = ""
        cur += tok
    lines.append(cur)
    return head + "\n".join(lines) + "\n"


def parse_apgcode(code, rule="B3/S23", **kw):
    """Decode an apgcode body (xs/xp/xq prefix optional) into a Pattern.

    Extended Wechsler format: each character 0-9a-v is a 5-cell column strip
    (bit k = row k of the strip), 'z' starts the next strip of 5 rows,
    'w' = 2 empty columns, 'x' = 3, 'y<c>' = 4 + value(c).
    """
    m = re.fullmatch(r"(?:x[spq]\d+_)?([0-9a-z]+)", code.strip())
    if not m:
        raise ValueError(f"not an apgcode: {code!r}")
    digits = "0123456789abcdefghijklmnopqrstuvwxyz"
    coords, x, strip = [], 0, 0
    body = m.group(1)
    i = 0
    while i < len(body):
        c = body[i]
        i += 1
        if c == "z":
            x, strip = 0, strip + 1
        elif c == "w":
            x += 2
        elif c == "x":
            x += 3
        elif c == "y":
            x += 4 + digits.index(body[i])
            i += 1
        else:
            v = digits.index(c)
            coords.extend((x, strip * 5 + k) for k in range(5) if v >> k & 1)
            x += 1
    return Pattern.from_coords(coords, rule, **kw)
