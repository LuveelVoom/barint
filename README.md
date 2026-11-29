# barrINTer

Barrister (Mitchell Riley's catalyst searcher, [mvr/barrister](https://github.com/mvr/barrister),
upstream commit 9fb5e0c) for isotropic non-totalistic (Hensel) and MAP rules. The still-life solver
is driven by the rule's own 3×3 table, so any INT or MAP rule without B0 works. B0 rules are rejected.

```
make
./barrINTer search.toml
```

Apple clang++; toml11 is included as a plain copy in `toml/`. The search source keeps upstream's
file names (`Barrister.cpp` etc.). The full parameter reference is upstream's, in
[README-upstream.md](README-upstream.md); input format and pattern states are unchanged.

## Additions to upstream

| Key | Default | |
|---|---|---|
| `rule` | `"B3/S23"` | Hensel INT, B/S, or `MAP…` |
| `output-file` | `<input>-results.rle` | all solutions, one per 70×70 tile, 8 per row |
| `distinct-results` | `true` | also write `<input>-distinct.rle` (below) |

- Each completed result gets an `INT check:` line: stable in the rule, catalyst region restored.
- stderr gets a progress line every 10 s. The results file is rewritten at most every 10 s, at
  the end, and on Ctrl-C (which then exits).
- **Distinct results**, written at the end to `<input>-distinct.rle` and printed as
  "Distinct solutions". The full list is not changed. For each completed result:
  1. Pieces of the catalyst (separated by at least two dead cells) whose removal leaves the
     evolution unchanged until recovery + `min-stable-interval` are dropped.
  2. Results that are then equal after a shift along the starting object's path by whole
     periods, or after a symmetry of the rule that maps the starting object onto one of its own
     phases moving the same way (glide symmetries included), are merged. The smallest is kept.

  The starting object is the state-1 cells. If it has no period up to 256, or the input has
  stable cells that start OFF (state 4), only step 1 is done. Results whose completion failed
  are kept as they are.

## Limits

Not exhaustive: unknown cells are only those inside the box marked in the input (state 2). Every
other cell is fixed OFF and completions don't reach beyond it, so a catalyst that needs a cell
outside the box is never found. More in [dev/HANDOFF.md](dev/HANDOFF.md).

## Tests

`bash tests/run.sh` runs the known-answer searches below (about 10 s) and checks every
distinct-results merge by simulation (`tests/distinct_check.py`, needs casim next to this folder).

| Input | Rule | Solutions | Distinct |
|---|---|---|---|
| `tests/intB.toml` | B2i3/S23-c | 1 | 1 |
| `tests/minimal.toml` | B3/S23 | 17 | 13 |
| `tests/c4ship.toml` | B2cin3aceiy4cqr5k6eik78/S12-ck3cikqy4-knrtw5aknqr6ac7e8 | 1627 | 818 |

`tests/intA.toml` (B2i3/S23-c, whole catalyst unknown) gives 6 completions in about 90 s.
`tests/check.py <output>` re-simulates a run's completions with casim.

## Folders

| Folder | |
|---|---|
| `tests/` | known-answer inputs and checkers |
| `inputs/` | upstream's example inputs (B3/S23) |
| `work/` | searches run with it and their post-processing, see [work/README.md](work/README.md) |
| `upstream/` | local only (git-ignored): unmodified upstream clone, the oracle for B3/S23 behaviour |
| `bitslicing/` | upstream's Life still-life circuits, unused here |
