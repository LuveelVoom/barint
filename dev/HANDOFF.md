# barint: handoff and change notes

barint = barrister-int2 from `life-misc/testing-int-barrister`, made its own repository on
2026-11-28 (history kept via `git subtree split`). Layout: source at the top level (upstream file
names kept), `tests/` (was `tests-int/`), `work/`, binary `barint`. Dropped from the tree (still
in history): `barrister-int/` (first port), `LifeStableState.life.hpp.orig`, `.gitmodules`.
The old folder in life-misc is still there (a stopped job from 10 Nov runs its binary).

## 2027-01-01: symmetric searches (`symmetry`, `symmetry-center`)

- `Symmetry.hpp` (`gSym`): orbits of the 64x64 torus under the group, set up in `ApplySymmetry` (Params.hpp). Start, unknown region and rule
  symmetric, so every generation is; the search only has to keep the catalyst symmetric. `LifeStableState::SetOn/SetOff(cell)` set the whole
  orbit, `SetForced` and `TestUnknowns` handle each orbit once, and 3x3 windows near an axis use tables that skip windows whose tied cells differ.
  `max-active-cells` and `max-ever-active-cells` also force off cells whose whole orbit would not fit. Footprint and trail limits don't do that
  (weaker pruning, same results). `TransformCell` and `RuleHasSymmetry` moved there from `Distinct.inc`.
- Checks (`tests/sym_check.py`, `sym_brute.cpp`; 900 cases in `run.sh`): 7000 random starts with 9-17 free orbits, all nine symmetries, odd and even centres,
  B3/S23, B2n3/S23-q and MAPs with only the tested symmetry: 482 catalysts by brute force, none missed, no invalid result. A build with the orbit
  limit off by one fails it. Option off: intB, minimal, c4ship byte-identical to 5840e62. 4 threads = 1 thread on three symmetric searches.
- Two R-pentominoes, a 6x7 box each, total limit 8: 3.16M nodes / 21.5 s without, 4.3k / 0.2 s with C2 (D2| the same). Limit 16 (8 per side): 21.9k nodes.
- Upstream's `sym-hack` branch (2024, unmerged) does something else: one object, and C2 tried at every offset once the copies would touch.
  Not ported. Not done either: a list of offsets, catalysts symmetric under glide (moving start), asymmetric completion of a symmetric
  result (reported as uncompletable), merging distinct results over the symmetries of a start without a period.
- Only run, not checked against anything: `report-oscillators` and metasearch with a symmetry (one small D2| input each).
- Old quirks seen, not changed, both only add results: `TryAdvance` doesn't recheck limits, so results can exceed `max-active-cells` (without symmetry 3 of
  2390, e.g. 10 at limit 8); the constructor ignores `TryAdvance`'s result, so a first contact one generation after `first-active-range` can get through
  (seen once, with symmetry). `max-ever-active-cells` is only tested with `==`, so it is skipped when several
  cells become active at once: minimal at limit 5 gives 10 of 12 results with 9 ever-active cells. Symmetric searches test it with `>`.

## 2027-01-01: active limits `max-active-footprint` and `max-active-trail`

- In the source, README and `tests/run.sh`. Defaults off, output then
  byte-identical to 5d1b401 (intB, minimal, c4ship).
- Goucher's Silk heuristic: limit the number of 2x2 windows containing an active cell instead of the active cells. Option
  `max-active-footprint` (default off), applied in `ForcedInactiveCells`; near the limit, cells that would exceed it are forced inactive.
  Same kind of limit as `max-active-cells`: complete for its own limit, but a different set of results.
- Nodes at the lowest limit that finds the known result (A = active cells, F = footprint, 1 thread unless noted):
  q4i beehive lane 6 (`work/gcoll/hits`): A17 4.09M (43.6 s), F33 185k (2.1 s). q4i block -2, all 13 reactions: A8 75k, F22 49k.
  HighLife block -2: A6 6.7k, F18 6.1k. MAP glider box: A9 654k, F22 421k. Snark control: A12 3.25M, F34 9.15M (worse).
- Wide sample (6 objects x 2 windows x 3 rules, 9 s per step), nodes to get all restored reactions of a search: 27 searches, F cheaper
  in 17, geomean 1.54x (0.27-4.47x). Peak A 8-9: 5 of 5, 3.9x. Few large cases, so the trend with size is weak evidence.
- Both limits together at the known thresholds: Snark 2.94M, beehive 185k, block 33k, MAP 361k (never more than the better one alone).
- Cost per node about 6% higher. Typical footprint is 2-3x the active cells; 2 footprint steps cost about as much as 1 active-cell step.
- Checks: footprint and forced cells against brute force (70200 cases); no restored reaction missing from any run whose limit admits it
  (2112); tests identical with the option off.
- Seen on the way, old behaviour: a result whose region is not restored ("INT check ... =NO") can have a recorded peak below the limit
  needed to find it (b-heptomino next to the window: found at A5, not A4, recorded peak 4).
- Trail: trail(g) = (2x3 + 3x2 windows touched) + floor(3/4 trail(g-1)). Chosen from a screen on B3/S23 + B2n3/S23-q (21 searches), checked
  on held-out B3/S23-a5 + Life-like MAP (19). Nodes at a reaction's own threshold, log-interpolated, geomean per search:
  footprint / trail 1.65 tuning, 1.77 held out (better in 19/21, 18/19). Both sets, thresholds inside both ladders, 40 searches: cells / footprint
  1.97 (better in 37), footprint / trail 1.77 (36), cells / trail 3.5 (38). The 27-search figure above ran even footprint limits only.
- Other metrics, footprint / metric on the tuning set (worst search): 1x2+2x1 windows 1.10 (0.67), cells + 2x2 0.99, 3x3 1.19 (0.93), 2x3+3x2 1.17
  (1.01), sum of cells 1.17 (0.30), sum of 2x2 1.63 (0.35), sum of 2x3+3x2 1.77 (0.34), decay 0.5 1.48 (1.00), 0.9 1.64 (0.53), 0.75 on 2x2 1.33 (0.92).
  Plain sums are better on short reactions and bad on long ones, hence the decay.
- Hard cases, nodes: beehive lane 6 trail 228: 38k (sum of 2x2: 16k). Snark trail 288: 20.0M, sums not finished at 3.2-4.3M.
- Time per node, one search: cells 6.1 us, footprint 6.5, trail 7.2.
- Prepass to pick the limit, rejected: the cheapest reaction's winner (cells or footprint) was the dearest one's in 17 of 24 searches, and following it
  costs the same as always using footprint (1.19x the better choice on average). Equal-cost limits hardly vary, so they don't predict either.
- Old quirk, not changed: the 6-generation lookahead can prune on a second hit that comes just after `min-stable-interval`, so a result
  that fits a tight limit can be missing (b-heptomino + beehive, 2 active cells, second hit at gen 21: not found at `max-active-cells` 2, found at 3).
- `RefineFrontier` is never reached in this port (every branch clears `frontierCells`).
- Scripts: `dev/limits/` (written for the scratchpad, paths need adjusting; they used a prototype with generic `x-windows` keys).
- Not done: catgen ladder in footprint or trail steps; rerunning the empty collisions of `work/gcoll` / `work/highlife`.

## 2026-12-26: `investigator-output` (pinned results)

- `Pinned.inc`, used by `DistinctSolutions` when it is given `outPins`; writes `<input>-distinct-investigator.rle`. States
  from Golly's superalgo.cpp: 4 and 5 never change and count as plain ON / OFF. Search, stdout and the other
  files are unchanged with the option on or off.
- Pinnable = cells whose known values over gens 0..recovery + min-stable-interval (three-valued rerun of the search's
  evolution) never differ from the pinned value. Each pinned result is re-simulated against that rerun before it is accepted.
- B3/S23-a5 glider search (13x10 box, 585 results, 61 without a completion): -distinct.rle 71, investigator list 11, 1 of them
  pinned. The other 60 failures are the reactions of completed results: the ordinary distinct list never merges
  uncompleted results. c4ship: 42 = 36 + 6 uncompleted; investigator list 36.
- Checks: 1621 completed c4ship results and 17 of minimal, pinned as if uncompleted: same world XOR catalyst as the
  completed version in every generation. All completions made to time out (`stabilise-results-timeout = 0`): same distinct counts
  as the completed runs on minimal, c4ship (36), two Life boxes, two non-isotropic MAP boxes (Life + N-only S1). Output files
  stepped with lifeweb's Investigator (9 files) and casim + pins (`tests/pinned_check.py`): all recover.
- Extra ON cells were never needed in those runs (not counted on the glider search). Forcing the case (no pins next to
  active cells): 2 of minimal's 17 needed one cell, and the output recovers.
- A resume file from the previous build works with this one (same output).
- Not checked: the files in Golly itself; state 4 inputs; metasearch.
- Not done: merging uncompleted results in `-distinct.rle`; retrying the completion with cells outside the box.

## 2026-12-06: distinct-by-reaction; transition branching tried and shelved

- Cause of the many still-life variants: the INT port branches on the value of one unknown still-life cell
  in the frontier cell's 3x3 (upstream branches on the frontier cell's transition), so cells that don't
  change the outcome are enumerated anyway and each variant reruns the rest of the reaction. The user's
  `in.toml` run (B34j/S23, interrupted, 144 results): 7 distinct reactions (world XOR catalyst, gens
  0-199, casim), 48/32/24/16/12/8/4 catalysts each.
- `distinct-by-reaction` (default true; `Distinct.inc` step 3): merges results whose reaction (world XOR
  catalyst from the first generation it differs from the unperturbed object to recovery +
  min-stable-interval) is equal under the same shift/symmetry maps; keeps the smallest catalyst. Search
  unchanged (stdout/results byte-identical apart from the distinct section). minimal 13 -> 4,
  c4ship 818 -> 42, MAP (Life + N-only S1) variant of minimal 7 -> 3; every merged pair re-checked by
  simulation (`tests/distinct_check.py`, DREACT lines), 0 wrong. catgen writes
  `distinct-by-reaction = false` (its own reaction grouping; KAT identical). Not checked: barint's merge
  on the user's 144 results (a 150 s rerun found none; the old resume file would need the full run).
- Transition branching (dev/transition-branching.patch, against 12097e4 plus the step above; not in the
  build): branch on the frontier cell's transition, keep a WindowConstraint per branch (forced cells,
  pruning, re-applied when the generation is recomputed, honoured by completion, cells pinned in the
  recorded solution). Far slower: minimal 97k nodes / 2.7 s with value branching vs > 976k nodes and
  unfinished at 30 s; intB 0.4 s vs unfinished at 120 s (57% of transition branches had one option, 147
  constraints at depth 156 by gen 12). Cause: constrained still-life cells stay unknown, the three-valued
  step can't use the constraints, so every generation re-branches along the catalyst's edge. Probing
  constraint cells both ways (TRPROBE in the patch): 40k nodes in 30 s, still unfinished. It would need
  constraint-aware stepping (upstream gets this from Life's per-cell count options). Its correctness was
  never tested (no run finished).

## 2026-12-06: `tools/envelope.py`

- Search region from the envelope of gens `--first-gen`..`--last-gen` dilated by `--buffer` (Chebyshev), optional
  `--min-dist`, `--toml`. (Positional A B C in 12097e4.)
- Checks: brute-force distance check of the region on B3/S23 glider (gens 4-8, buffer 2, min-dist 1), B2i3/S23-c head,
  B34j/S23 object; ran on a non-isotropic MAP (Life + N-only S1) and glider + state-C block (block kept,
  not in the envelope). Round trip of `tests/minimal.toml`'s pattern (buffer 0): barint gives the same 17
  solutions and identical stdout. Two generated glider regions (buffer 2-4 rings) gave 0 solutions, no
  independent answer to compare with.
- barint's `ParseWHeader` keeps every line not starting with `x`, so `#C` lines would be read as cells;
  the script writes none.
- Not checked: whether Golly accepts `<rule>History` for INT/MAP rules (barint ignores the header rule).

## 2026-12-02: catlist generator `tools/catgen.py`

- From the cloud-session prototype in `work.tar.gz` (`work/catgen/`: pick2.py, run2.py, merge7.py; rule
  B2n3-cy4ce5y/S23-q4y5e6ei, 6 hand-picked seeds). Merge logic ported unchanged (minimise, reaction key,
  tail-swap, orbit pass), generalised to the rule's own symmetry group. New: seeds from a transcensus census
  plus the oscillators/ships the census seeds settle into ("ash"), seed merging by shared early generations,
  spaceship lanes from the ship's own displacement (prototype hard-coded the glider), barint runs with
  `pattern-center` and `max-time` (capped steps keep their results), results read from `-distinct.rle`, tiers.
- Checks: merge on the prototype's own raw results (m_res*.json) = gen_v7.in exactly (126 raw, 117 verified,
  23 reactions, same 14 catalysts, same max-active and locus). Stepper = casim on 200 random patterns x
  B3/S23, the q4y rule, B3/S23-a5, a non-isotropic MAP (Life + N-only S1). B0 refused. MAP path writes one
  `.` line per orientation. CatForce reads the Life lists (R-pentomino, 1 catalyst: every small-list line
  used in solutions).
- Tile coordinates (measured): tile cell = input cell - pattern-center + 32 (mod 64), tiles 70 apart.
- barint keeps results whose completion failed (`Completion Failed: Inconsistent`) in its result
  files; their catalysts are not still lifes. merge lets them run 60 gens and keeps them if they settle
  (the prototype did the same); all are re-verified anyway.
- Prototype rule, 50k soups + glider: 77 catalysts / 169 reactions in 52 s. Of the 9 still lifes in the user's
  r78 lists it has 5 (prototype 4). It lacks 3 prototype catalysts, which came from the prototype's hand-picked
  seeds (p13seed, p15plus, ...); pass them with `--object`.
- Ladder timings: m7 at most 0.8 s and m9 at most 1.9 s per window on these rules, so the default ladder is 3,5,7,9.
- Fixed during testing: census precursors that eventually die were dropped as "dies" (9 of the top 21 in a5);
  now they are transients (only patterns dead within 2 gens are dropped). `--redo` lost the first run's
  options; OUTDIR/config.json now keeps every option and fills in the ones not given again.
- B3/S23-a5 run (work/catgen/a5, 200k soups, glider + Tship): 162 windows, 249 raw, 208 verified,
  88 reactions, 62 catalysts (large 62 / medium 31 / small 13), about 2 min. All 88 reactions re-checked in casim.
- User's a5 catalyst `2b2o$2bo$3bo$2b2o$5o$obo!` (13 cells) was never in barint's raw output. CatForce
  (1 catalyst, every seed, 0.3 s) finds it on 11 of 15 seeds, 175 verified placements, but only 14 lie
  inside a searched window: most sit 0-1 cells from the 30-gen envelope, which the regions excluded. Even
  inside a window barint completes the smallest still life that works (here often the snake). Added
  `--clear-gens`, `--window-inset`, `--exclude`. a5 without the glider/Tship seeds: default geometry 19 catalysts / 40
  reactions (144 windows, ~1 min), `--clear-gens 2 --window-inset 3` 84 / 129 (107 windows, 76 s), only 6
  catalysts in common; the user's catalyst is in neither.
- Built after discussion: `score` stage (CatForce per seed, one catalyst, all lines; solutions re-verified,
  counted as distinct contact sites; default `--score catforce`), `--tier` with top / min-score / max-cells /
  max-act / effect / cover. Rejected by the user: enumerating the rule's small still lifes as extra
  candidates (catgen is meant for non-transparent catalysts found in real reactions).
- CatForce scoring favours big composites (more working parts and placements): use max-cells in a tier.
  Sites are in seed coordinates, so symmetric sides of an object count separately. CatForce runs with `keep-duplicates yes`: its duplicate removal keeps whichever equivalent solution a thread
  finds first, which changed the site counts between runs (KAT 20 vs 21); now 3 runs identical.
  a5-near: 769 sites over 84 catalysts in 3 s (same before and after the fix); 1 catalyst gets 0 sites (CatForce doesn't reproduce its barint reaction; not looked into).
- Old OUTDIR configs keep `score: reactions`; pass `--score catforce` once.
- Not done: oscillating catalysts (barint finds still lifes only); ranking that penalises size (Life ranks
  some 14-17-cell composites high on reaction count); seeds of the next census tier when a list looks thin.

## 2026-11-28 (evening): dynamic split

- `Node` / `RunNode` / `Flatten` in Barrister.cpp: a node about to branch, while
  queued < idle threads, puts its second branch in a queue and runs the first; afterwards it
  claims the second back (atomic flag) or, if a thief took it, records a Marker (text position,
  solution count, child) so the joined output is in serial order. A top task is finished when
  its own run and every stolen branch are (`outstanding` counter); then it is flattened and
  the tree freed (`refs`: queue + handing node / Marker).
- Measured on intA (single-threaded oracle output, identical at every count):
  1 thread 78.9 s, 4: 23.6 s, 10: 10.5 s (10.7 s on a second run), 14: 9.3 s. A game was running
  (~20% of a core). First version (hand off only when the queue is empty, 200 us idle sleep):
  10 threads 27 s; queue up to the number of idle threads + 20 us sleep: 10.7 s.
- Memory bug found and fixed on the way: Node held `std::optional<SearchState>` (inline, so full
  size after reset) and nodes were kept to the end: 7.1 GB after 15 s on intA. Now heap pointers,
  freed after use; intA 10 threads peak 132 MB.
- intB, minimal, c4ship identical for 1/4/10 threads (tests/run.sh checks 1 vs 4).
- Checked also: resume with 10 threads (intA, max-time 4 then --resume: identical output; the big
  task restarts, 528 of 529 small ones skipped); metasearch (2 rounds, minimal) and
  report-oscillators (minimal) give the old binary's stdout plus the Distinct section and the same
  results file; Ctrl-C in metasearch writes the finished rounds; distinct with a blinker as
  starting object: 7 symmetries (D8 with phase shifts), 83 -> 44, distinct_check 39 pairs, 0 wrong.
- Not done: finer resume (would need saving the handed-off branches); default `threads` stays 1.

## 2026-11-28 (later): renamed barint; tasks, threads, resume, max-time, history output

- Renamed barrINTer -> barint (folder, binary).
- Normal mode always runs as tasks (`RunTasks`): collection walk to `split-depth` (default 10),
  solutions found above it kept between the tasks in order; per-task stdout buffer (`gOut`,
  thread_local) and solution list; each task keeps a copy of `stableAtInteraction` as its node saw
  it. Threads are pthreads with a 16 MB stack (std::thread's 512 KB crashed: deep recursion).
  Main thread prints finished tasks in order, writes `<input>.resume` every 60 s and on stop.
  Checked: intB, minimal, c4ship byte-identical for 1 and 4 threads and split-depth 0/10/20/30/40;
  stdout equal to the old binary apart from the new Distinct section; intA 4 threads = old output.
- Speed: no gain on the test searches. minimal: time is in CompleteStable (minimise-results)
  inside one task; c4ship: 0.66 s, mostly serial. intA: 90 s -> 77 s on 4 threads. The work sits
  in few tasks (minimal: 652 of 653 done after 0.5 s; intA: none of 529 done after 3 s).
  Next step would be dynamic splitting (busy threads hand off untried branches), not done.
- Resume: stores finished tasks (stdout text + raw Solution bytes; Solution is trivially
  copyable, static_assert). Checked: interrupt + `--resume` gives byte-identical stdout, results and
  distinct files; a resume file from another input is refused. Coarse when one task holds the work.
- `max-time` / `--max-time`: sets the interrupt flag from the main loop.
- `history-output`: `<input>-distinct-history.rle`; checked: same live cells as the distinct file.
  Whether Golly reads `<INT rule>History` / `MAP...History` names was not checked here.
- Inert pieces (investigated, not changed): on c4ship all 601 results with dropped pieces have
  cells the search itself set ON (242 also have completion cells). A safe search-time prune would
  need to know a cell never affects the reaction before the end; rejected for now.

## 2026-11-28: results-file throttle, distinct results

- Profile of `tests/c4ship.toml` (1627 solutions): ~90% of samples in `PrintSummary`, from rewriting
  the whole results file after every solution (quadratic). Now at most every 10 s, at the end, and
  on Ctrl-C (SIGINT sets a flag checked once per node; writes the file, exits 130).
  c4ship 8.3 s -> 0.52 s (3 runs 0.66/0.52/0.52, single thread, idle machine apart from a game at
  ~25% of one core); stdout and results file byte-identical; intA and intB byte-identical to the
  old binary.
- `Distinct.inc`, `distinct-results` (default true): see README. Checked by simulation
  (`tests/distinct_check.py`, every merged pair evolves the same up to symmetry, time shift and
  translation for 150 gens): c4ship 812 classes / 809 pairs, minimal (glider) 4 pairs, 0 wrong.
  A non-isotropic MAP variant of minimal (B3/S23 + survival with only the N neighbour) uses
  0 symmetries, as it should. `DISTINCTDBG=1` prints the classes to stderr.
- On c4ship: 601 of 1627 results carry pieces that never matter (2 or 3 separate pieces);
  dropping them leaves ~1040 distinct catalysts, shifts along the path and the transpose glide
  bring it to 818. Pure path shifts without inert pieces: none.
- Not done: distinct list on Ctrl-C or in metasearch; trimmed / filtered lists still use the raw list.

## Earlier notes (barrister-int2)

New TOML keys:
- `rule = "B2i3/S23-c"` (Hensel INT or MAP; default B3/S23). B0 rejected.
- `unsafe-allow-unrepresented-survival = true` (default false): accept rules with survival
  outside counts 2-3 (e.g. S4i). The still-life solver cannot represent those cells, so
  still lifes using them are never found.

Changes vs upstream (mvr/barrister 9fb5e0c):
- `IntRule.hpp` (+ `hensel_*.inc` from ntCatForce-plus): rule tables, exact step,
  three-valued step table over all 3^9 neighbourhoods, neighbour-count shadows.
- `LifeUnknownState.hpp`: all three `StepMaintaining*` replaced by a per-cell version
  (exact where the 3x3 is known; stable value where the 3x3 matches the background;
  three-valued lookup otherwise). The Life circuits in `bitslicing/` are unused.
- `Barrister.cpp`: `OptionsFor` uses the rule's count shadows; branching is on the
  value of an unknown stable cell next to the frontier cell instead of on the
  frontier cell's transition; interaction start is set in `TryAdvance`; each
  completed result gets an exact `INT check:` line.
- `LifeAPI.h`: `Step`/`StepFor` use the rule table for non-Life rules.

Limits:
- Still-life solver and completion are still Life's. Accepted rules: survival only
  at counts 2-3, B3 complete. Completions may be Life-stable but not stable in the
  rule (flagged `still-life=NO`); results whose only INT-stable completion was
  missed are lost. Not exhaustive.
- The `catalyst-region-restored` flag looks at one generation only; repeated or later
  hits make it say NO for valid catalysts.
- Slower than upstream: no count reasoning in the step, and the frontier is
  recomputed in full after every branch.

Tests (`tests-int/`): `intB.toml` (top of the catalyst given) and `intA.toml` (whole
catalyst unknown) both find the catalyst from `int_example.rle`; `check.py <output>`
re-simulates completed results with casim.

Fixes:
- 2026-11-07: branches were pruned when the chosen frontier cell had no unknown stable
  neighbour. The cause was a stale `frontier.next` (the neighbourhood had become known after
  it was computed). Now the frontier is recomputed instead. Found because a valid boat
  catalyst (B3/S23-q4i test in work/q4i2) was missed in a large region but found in a small
  one. After the fix: minimal.toml 16 results (was 7), searches run longer.
  `INTDBG=1` in the environment logs the remaining prune points to stderr.
- Remaining crude prune: a frontier cell whose 3x3 holds active (non-stable) unknowns
  and no stable unknown is still pruned (`PRUNE active-unknown-neighbour`).
- 2026-12-21: both crude prunes are counted and the run ends with a warning if any fired (0 on 12 inputs).
  `threads` now defaults to 0, which means all cores but one.

## barrister-int2: generic still-life solver (2026-11-07)

`barrister-int2` replaces upstream's Life-specific still-life solver (per-cell neighbour-count
options live2/live3/dead0..dead6 and the espresso circuits in `bitslicing/`) with one that uses
the rule itself, so any INT or MAP rule without B0 works and `unsafe-allow-unrepresented-survival`
is ignored. The old file is kept as `LifeStableState.life.hpp.orig`.

- `IntRule.hpp`: table `still[(unk9<<9)|on9]` over all on/off/unknown 3x3 windows: whether some
  completion is stable at the centre, and which unknown cells are forced.
- `LifeStableState.hpp` (rewritten, same interface): `Propagate` applies the table to every window
  around a known ON cell, incrementally (only windows near cells changed since the last check;
  `fullCheck` after direct assignments). Windows without a known ON cell can always be completed
  with OFF cells (no B0), so no inconsistency is missed; forced cells there (B1/B2 rules) are not
  deduced, which only weakens pruning. `TestUnknowns` tries both values of unknown cells next to
  ON cells. `CompleteStable` branches on unknowns next to ON cells, then checks "rest OFF" exactly.
  `dead0` now means "ON or next to a known ON cell" (the catalyst's zone, which is how Barrister
  uses it).
- `LifeUnknownState.hpp`: since the background is a real still life of the rule, every cell whose
  3x3 equals the background keeps its background value without a lookup.
- `Barrister.cpp`: `SetForced` is generic: for a frontier cell, each allowed transition is checked
  by enumerating the unknown stable cells of its 3x3; impossible transitions are removed and cells
  equal in every remaining case are forced. The count-based `OptionsFor` is gone.

Measured (single thread, M4 Pro; other searches were running, so timings are rough):
- B3/S23 `minimal.toml`: 17 results, all stable; search nodes 97k vs 83k for barrister-int
  (Life counts), 3 s vs 1 s (completion with minimise-results is the difference).
- B2i3/S23-c tests A/B: still find the 19-cell catalyst; all completions stable (the old build
  produced unstable ones).
- B3/S23-a5: no catalyst unstable in the rule (old build: 48 of 267). The search tree is larger
  (4.7M vs 0.75M nodes on one test) because still lifes with S5 cells are now allowed; the old
  solver excluded them.

Rejected idea: keeping each frontier transition as a lasting window constraint on the stable
cells (like upstream's per-cell options): no fewer nodes on the a5 test (30 s vs 26 s), removed.

## Results file and progress (2026-11-27)
- Results go to `output-file`, default `<input>-results.rle` (next to the .toml). Normal mode rewrites
  it after every new solution (via `<file>.tmp` + rename) and once more at the end; the `#C` first line
  says whether the search was still running. The file holds all solutions (the "All solutions" list);
  the trimmed and filtered lists are still only printed. Metasearch writes it after each round, as before.
- stderr gets a line every 10 s: `progress: P% (rough), path ..., nodes, solutions, seconds`. P counts
  each node as 2^-depth of the tree and both halves of a branch as equal, so it reaches exactly 100%
  at the end but can sit near 0 for most of a run (intA: 0.0000% until 90 s of 92 s). `path` is the
  current node's first 32 branch choices (0 = cell set off first, 1 = the second branch).
- Search output on stdout unchanged (intA, intB byte-identical to the previous build).
  The previous binary is `Barrister.pre-progress`.

## 2026-12-21: enumerated still lifes as catalyst candidates (tried, not adopted)

- Checks the earlier rejection. All irreducible still lifes of B3/S23-a5 up to 11 cells (141) and 13 cells (736), scored with
  catgen's own CatForce stage on the a5 seeds, against catgen's 62 catalysts (max-active at least 20 for all). Distinct
  contact sites, "object unchanged" left out: catgen 176; 11 cells 113 (105 shared); 13 cells 188 (150 shared, 38 new).
  catgen has 26 sites the 13-cell set lacks. Enumeration takes 3 s, scoring 10 s / 50 s with 3 processes.
- 13 of the 38 new sites come from one still life, `2o$o2bo$2b2o$b5o$3bobo!`; the next five add 2-4 each.
- Oscillators and other rules not tried. PGO and -O2 on c4ship: no gain (12.6 / 12.7 G instructions against 12.3).
