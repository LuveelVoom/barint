# work/

Searches run with barint and its earlier versions (`barrister-int`, the first port, and
`barrister-int2`, both in the git history), plus their post-processing.
`pipeline/pipeline.sh` still calls the first port by its old path.

| Folder | Search |
|---|---|
| `pi/` | B36/S23 pi catalysts (first port). |
| `q4i/`, `q4i2/`, `q4i3/` | B3/S23-q4i: catalysts for a glider + block reaction; `q4i2` is where the stale-frontier pruning bug was found. |
| `c4ship/` | B2cin3aceiy4cqr5k6eik78/S12-ck3cikqy4-knrtw5aknqr6ac7e8: catalysts for a c/4 diagonal ship (`in.toml`, 1627 solutions; copy in `tests/c4ship.toml`). |
| `pipeline/` | Lone-object catalyst searches: B3/S23-a5 `b3o$o2bo$o2bo` (near and `far` regions) and B3/S23-q4i pi (`piq4i_*`). |
| `v2/` | B3/S23-a5 reruns comparing `barrister-int` and `barrister-int2`; `miss/` holds the cases checked for missed results. |
| `ships/` | B3/S23-a5 c/4 ships: `tAhead`, `tSide` (Tship `bo$2o$bo`), `gAhead` (glider). |
| `conduit/` | B3/S23-a5 conduits for `2bo$2bo$bobo$o2bo$b2o`. |
| `scratch/` | Ad-hoc inputs: B34k/S23 and B3/S23-q4i searches. |
| `obj4/` | B3/S23-a5 catalysts for `2bo$bobo$2ob2o$2bo`. |
| `gblock/` | B3/S23-q4i glider + block: catalysts that restore the block, kept ≥ 3 cells from everything on before generation 8 (`t8`) or 16 (`t16`) and from the glider's lane (`gen.py`, `check.py`). |
| `selfcopy/` | B2i3/S23-c: catalysts for the head `2bo$b3o$2o2bo` that stay intact ≥ 30 generations (`headcats.py`), and reactions that leave an isolated copy of the start pattern (`copies.py`). Summaries in `*_cats.txt`, `copies_now.txt`, `hw6_noneaters.txt`. |
| `catgen/` | `tools/catgen.py` runs: `a5/` = B3/S23-a5, 200k-soup census, top 12 precursors + glider + Tship (`a5.log`; `a5-run1.log` is an earlier run that still dropped dying precursors). | `a5-noships/`: same without glider/Tship seeds (`--exclude`); `a5-near/`: also `--clear-gens 2 --window-inset 3`. |

Scripts (all need casim, found relative to this folder):
- `pipeline/genlone.py name rule rle x0 x1 y0 y1 [maxact]`: writes a search TOML whose region is a box
  minus the cells within 2 of the object.
- `pipeline/reactions.py rule base.rle out_prefix result.out ...`: keeps catalysts stable in the rule
  that recover for 10 generations, groups them by reaction (first-hit generation, leftover at gen
  300, first 8 generations after the hit), writes the smallest catalyst of each group. `--exact`
  groups by the whole reaction. Each group is labelled with its leftover (spaceships with period,
  displacement and direction, still lifes, oscillators, catalyst cells lost later);
  `--min-leftover 1` drops plain eaters. "Leftover" counts everything that isn't the catalyst at gen 300, so a
  ship escaping from a reflector shows up as leftover.
- `pipeline/lonecheck.py`: older grouping (by interacting catalyst cells and leftover).
- `conduit/conduitcheck.py rule object out ...`: results where an isolated copy of the object appears
  after the hit.
- `align.py`: finds the object's offset in a result from the Winner block. `regrid.py`: re-lays out
  summary RLEs.

Raw outputs over 1 MB are not in the repository (`../.gitignore`): `gblock/t16.out` (11 MB),
`selfcopy/hw6.out` (19 MB), `selfcopy/h25.out`, `selfcopy/hcat.out`, `pipeline/piq4i_far6.out`
(7.9 MB), `pipeline/piq4i_far6.snap`, `pipeline/piq4i_N.out`, `pipeline/a5_farW.out`, `pi/R6.out`,
`pi/R6.fin`. Their summaries are.
