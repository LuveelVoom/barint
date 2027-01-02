<p align="center"><img src="barint.png" alt="barint"></p>

# barint

Barrister (Mitchell Riley's catalyst searcher, [mvr/barrister](https://github.com/mvr/barrister),
upstream commit 9fb5e0c) for isotropic non-totalistic (Hensel) and MAP rules. The still-life solver
is driven by the rule's own 3×3 table, so any INT or MAP rule without B0 works. B0 rules are rejected.

```
make
./barint search.toml
```

clang++ on macOS or Linux; toml11 is included as a plain copy in `toml/`. The search source keeps upstream's
file names (`Barrister.cpp` etc.). The full parameter reference is upstream's, in
[README-upstream.md](README-upstream.md); input format and pattern states are unchanged.

## Additions to upstream

| Key | Default | |
|---|---|---|
| `rule` | `"B3/S23"` | Hensel INT, B/S, or `MAP…` |
| `max-active-footprint` | `-1` (none) | maximum number of 2×2 windows containing an active cell, in any generation |
| `max-active-trail` | `-1` (none) | maximum, in any generation, of (number of 2×3 and 3×2 windows containing an active cell) + ¾ of the previous generation's value, rounded down |
| `symmetry` | `"C1"` | only symmetric catalysts, for a symmetric start: `C2`, `C4`, `D2\|`, `D2-`, `D2\`, `D2/`, `D4+`, `D4x`, `D8` (below) |
| `symmetry-center` | middle of the drawing | `[x, y]`, whole or half |
| `output-file` | `<input>-results.rle` | all solutions, one per 70×70 tile, 8 per row |
| `distinct-results` | `true` | also write `<input>-distinct.rle` (below) |
| `distinct-by-reaction` | `true` | distinct list: also merge results with the same reaction and different catalysts (step 3 below) |
| `history-output` | `false` | also write `<input>-distinct-history.rle`: same tiles in `<rule>History`, starting active cells state 1, the rest state 3 |
| `investigator-output` | `false` | also write `<input>-distinct-investigator.rle`: the distinct list with uncompletable results pinned (below) |
| `threads` | `0` | `0` = all cores but one |
| `split-depth` | `10` | depth at which the tree is cut into tasks (the unit of resume) |
| `dynamic-split` | `true` | hand off branches to idle threads |
| `max-time` | `0` (none) | seconds; then stops as on Ctrl-C |

- Each completed result gets an `INT check:` line: stable in the rule, catalyst region restored.
Command line: `./barint search.toml [--threads n] [--split-depth n] [--max-time s] [--resume]`
(overrides the keys).

- stderr gets a progress line every 10 s. The results file is rewritten at most every 10 s and at
  the end.
- **Active limits.** `max-active-cells`, `max-active-footprint` and `max-active-trail` can be used alone or together (a result
  must then fit all of them). Each is exhaustive for its own limit but admits different results. Limits of about equal cost
  (medians over 42 searches in four rules): cells 6, footprint 16, trail 100; cells 7, footprint 19, trail 125. At the lowest
  limit that finds a given reaction, footprint took about half the nodes of cells, and trail a little over half the nodes of
  footprint. Long reactions (the Snark) favour `max-active-cells`.
- **Symmetric searches.** `symmetry = 'C2'` (single quotes, because of `D2\`) searches only for catalysts with that symmetry. The
  whole input (active cells, unknown region, given stable cells) must have it too, and so must the rule.
  - Without `symmetry-center`, the input must be drawn in full, and the centre or axis is the middle of its bounding box.
  - With `symmetry-center = [x, y]`, images of everything drawn are added, so one copy is enough. Coordinates are those of the
    pattern, top left cell `[0, 0]`; `.5` puts the axis between two cells. `C4`, `D4x`, `D8` and the diagonal `D2`s need both
    whole or both half. For a `D2` only the position across the axis matters.
  - The symmetry holds generation by generation: a glider on the axis of `D2\` is only glide-symmetric and is refused.
  - Limits such as `max-active-cells` count all copies together, so `C2` needs twice the limit of one side.
  - Unless `pattern-center` is set, the centre is placed in the middle of the result tiles.
- **Tasks and threads.** The tree is walked to `split-depth`; each node there is a task, run on
  `threads` threads. While a thread is idle, a busy one hands off the second branch of the node
  it is about to split and takes it back if nobody started it (`dynamic-split`, default true).
  Outputs are joined in search order, so stdout and all result files are the same for any thread
  count. `tests/intA.toml` (M4 Pro): 1 thread 79 s, 4 threads 23.6 s, 10 threads 10.5 s,
  14 threads 9.3 s; 30-160 MB.
- **Ctrl-C / max-time** stop the run, write the results of the finished tasks and the distinct
  list, and save `<input>.resume`. `--resume` skips the finished tasks; the final output equals an
  uninterrupted run. Unfinished tasks restart from their beginning, including the branches they
  had handed off, so when one task holds most of the work (intA) resume saves little. The resume file is
  tied to the input file's text, `split-depth` and the build, and is deleted when a run finishes.
  Not with `report-oscillators` (always one thread, no resume) or metasearch (Ctrl-C keeps the
  finished rounds, no resume).
- **Distinct results**, written at the end (also on Ctrl-C and after a metasearch) to `<input>-distinct.rle` and printed as
  "Distinct solutions". The full list is not changed. For each completed result:
  1. Pieces of the catalyst (separated by at least two dead cells) whose removal leaves the
     evolution unchanged until recovery + `min-stable-interval` are dropped.
  2. Results that are then equal after a shift along the starting object's path by whole
     periods, or after a symmetry of the rule that maps the starting object onto one of its own
     phases moving the same way (glide symmetries included), are merged. The smallest is kept.
  3. With `distinct-by-reaction`, results whose reactions are equal under the same shifts and
     symmetries are merged whatever the catalyst. The reaction is world XOR catalyst from the
     first generation that differs from the unperturbed object to recovery + `min-stable-interval`.
     The smallest catalyst is kept. Escaping objects may still hit the dropped variants
     differently later.

  The starting object is the state-1 cells. If it has no period up to 256, or the input has
  stable cells that start OFF (state 4), step 2 is skipped and step 3 uses no shifts or symmetries. Results whose completion failed
  are kept as they are.

- **Pinned results** (`investigator-output`). For results with no still-life completion (stator doesn't fit in the box,
  or `stabilise-results-timeout`), `<input>-distinct-investigator.rle` holds a version that works in `<rule>Investigator`:
  the part the search found, undecided cells OFF, and every cell that wouldn't be stable pinned as state 4 (eternal ON) or 5
  (eternal OFF). Cells the reaction changes are never pinned; where one needs support, the fewest possible undecided cells are
  turned ON. The file has the same tiles as the distinct list, but pinned results also go through steps 1-3
  above, so one with the same reaction as a real catalyst is merged into it. Among equal results the
  fewest pins win, then the fewest cells. Results that can't be pinned are kept as they are and counted in the `#C` line.
  A pinned result shows the reaction, not that a stator exists. `-distinct.rle` still lists every uncompleted result separately.

## Catlist generator (`tools/catgen.py`)

Builds CatForce catlists for a rule from barint searches next to the rule's common active objects.

```
python3 tools/catgen.py OUTDIR --rule B3/S23-a5 [--object glider='bo$2bo$3o!' ...]
```

| Stage | Output in OUTDIR |
|---|---|
| census: `transcensus-int -l` (`life-misc/transcensus`; the fixed build for the rule if there is one) | `census.txt`, `census.rle` |
| seeds: the `--seeds` most common precursors, the oscillators and spaceships they settle into, and `--object`s. Still lifes are dropped, and seeds that reach a common state within `--early` gens are merged | `seeds.json` |
| regions: W×W windows (`--window`, default 8) beside the most rarely alive edge cells of each seed's envelope (envelope over one period, or over `--early` gens for transients), or across the lanes ahead of a spaceship | `regions.json` |
| search: barint per window, `max-active-cells` up the `--ladder` (3,5,7,9) while each step finishes under `--step-time` s; `--jobs` runs at once | `search/*.json` |
| merge: every catalyst re-simulated on the plane with its object (stable, touched, intact at `--verify-gens`), minimised to the fewest pieces, grouped into distinct reactions (object just before contact + catalyst's working end + result, up to the rule's symmetries); a reaction goes to the smallest catalyst that does it, and reactions that share a generation up to symmetry are merged | `catalysts.json` |
| score: the catlist run through CatForce on every seed, one catalyst at a time (`--catforce`); each solution re-verified on the plane; distinct contact sites (seed, first-contact gen, object cells next to the catalyst) per catalyst | `catforce.json` |
| lists: catalysts ranked by `--score`: `catforce` (contact sites, default), `reactions` (distinct barint reactions), or either weighted by the census share of the seed | `catlist-<tier>.in`, `catalysts.rle` |

Tiers: `--tier NAME:SPEC` (repeatable) writes `catlist-NAME.in`. SPEC is a comma list of `top=F` (top fraction
of the ranking), `min-score=N`, `max-cells=N`, `max-act=N`, `effect=eater+unchanged+transformer` (catalysts
with such a reaction) and `cover` (greedy pick: each next catalyst handles the most contact sites not yet
handled). Default: `large:top=1`, `medium:top=0.5`, `small:top=0.2,min-score=2`. Each catalyst gets a
`# score N` line, then `cat RLE MAXACT auto SYM locus RLE X Y`.
the smallest CatForce symmetry character that covers every orientation of catalyst plus locus. For rules
without all 8 symmetries, each stable orientation gets its own `.` line. `catalysts.rle` has every catalyst,
one row each with all its distinct reactions (object state 1, catalyst state 3). Its comments give each
catalyst's details and, for each reaction, the object, the first contact generation and the outcome.

Options are saved in `OUTDIR/config.json`; later runs reuse every option not given again. `--exclude RLE` drops any seed that reaches that object (the census ash included). By default windows keep
clear of the seed's whole envelope; `--clear-gens N --window-inset D` keeps clear only of its first N gens and
moves windows D cells inwards, which reaches catalysts that act early and close (B3/S23-a5: 84 catalysts
instead of 19, mostly different ones).

Each stage is skipped when its output exists, so a stopped run continues where it was (finished
windows are kept). Use `--redo STAGE` to rerun from that stage, and `--only STAGE` to stop after it.
Re-ranking with new `--tier`/`--score` only reruns `lists`.

Not exhaustive: only the chosen windows are searched, a catalyst must fit in its window, and
barint's 64×64 torus can bend reactions of large objects (merge drops anything that fails on the plane).
Only still-life catalysts. B0 rules are rejected. transcensus rejects non-isotropic rules, so for
those use `--no-census --object ...`.

## Envelope region (`tools/envelope.py`)

```
python3 tools/envelope.py IN.rle --last-gen N --buffer N [--first-gen N] [--min-dist N] [--rule R]
                          [-o OUT.rle] [--toml TEMPLATE OUT.toml]
```

Runs the pattern to `--last-gen` and marks as unknown (state 2) every cell within Chebyshev distance
`--buffer` of the envelope of gens `--first-gen` (default 0) to `--last-gen` (the cells that differ
from the stable background in any of those gens). `--min-dist` leaves cells closer than that OFF
(1 = the envelope itself stays clear). IN is a file, `-` for stdin, or an RLE body in single quotes
(`'o$obo$3o!'`; unquoted, the shell expands `$obo`). It is a
two-state RLE (live cells become state 1) or a LifeHistory RLE in barint's states; states 3 and 5
count as the stable background, existing cells keep their states. The rule comes from the header
(`…History` suffix dropped) unless `--rule` is given. `--toml` copies a template with `pattern` and
`rule` replaced; other keys (e.g. `first-active-range`) are left as they are. Warns when the box
exceeds barint's 64×64 torus. Output has no `#` lines, since barint's pattern parser doesn't skip them.

## Limits

Not exhaustive: unknown cells are only those inside the box marked in the input (state 2). Every
other cell is fixed OFF and completions don't reach beyond it, so a catalyst that needs a cell
outside the box is never found. If a branch has to be dropped because no cell is left to branch
on, the run ends with a warning that solutions may be missing. More in [dev/HANDOFF.md](dev/HANDOFF.md).

## Tests

`bash tests/run.sh` runs the known-answer searches below (about 10 s), checks every
distinct-results merge by simulation and that 4 threads and the default give the same output as 1 (`tests/distinct_check.py`).
`tests/pinned_check.py search.toml FILE` steps a `-distinct-investigator.rle` with casim.

| Input | Rule | Solutions | Distinct |
|---|---|---|---|
| `tests/intB.toml` | B2i3/S23-c | 1 | 1 |
| `tests/minimal.toml` | B3/S23 | 17 | 4 |
| `tests/c4ship.toml` | B2cin3aceiy4cqr5k6eik78/S12-ck3cikqy4-knrtw5aknqr6ac7e8 | 1627 | 42 |
| `tests/pinned.toml` (`investigator-output`) | B3/S23-a5 | 3 | 2, 1 of them pinned |

`bash tests/catgen_kat.sh` (about 5 s) runs catgen on B3/S23 with glider + pi seeds and compares the
large catlist with `tests/catgen_life_kat.in`.

`tests/intA.toml` (B2i3/S23-c, whole catalyst unknown) gives 6 completions in about 90 s.
`tests/check.py <output>` re-simulates a run's completions with casim.

## Folders

| Folder | |
|---|---|
| `tests/` | known-answer inputs and checkers |
| `inputs/` | upstream's example inputs (B3/S23) |
| `tools/` | `catgen.py` (above) |
| `work/` | searches run with it and their post-processing, see [work/README.md](work/README.md) |
| `upstream/` | local only (git-ignored): unmodified upstream clone, the oracle for B3/S23 behaviour |
| `bitslicing/` | upstream's Life still-life circuits, unused here |
