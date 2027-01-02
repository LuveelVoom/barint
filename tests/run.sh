#!/bin/bash
# Known-answer tests: bash tests/run.sh [binary]. Runs in a temporary folder.
here="$(cd "$(dirname "$0")" && pwd)"
bin="$(cd "$(dirname "${1:-$here/../barint}")" && pwd)/$(basename "${1:-barint}")"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
cp "$here"/*.toml "$here"/*.rle "$tmp"/; cd "$tmp"
fail=0
for t in "intB 1 1" "minimal 17 4" "c4ship 1627 42" "symC2 2 2"; do
  set -- $t
  DISTINCTDBG=1 "$bin" $1.toml --threads 1 > $1.out 2> $1.err
  n=$(head -1 $1-results.rle | awk '{print $2}'); d=$(head -1 $1-distinct.rle | awk '{print $2}')
  if [ "$n" = "$2" ] && [ "$d" = "$3" ]; then echo "ok   $1: $n solutions, $d distinct"
  else echo "FAIL $1: $n solutions, $d distinct (expected $2, $3)"; fail=1; fi
  python3 "$here/distinct_check.py" $1.err > $1.chk 2>&1 || { echo "FAIL $1 merge check:"; cat $1.chk; fail=1; }
done
# the other active limits alone, on minimal: limit, distinct results (4 = all of them)
for t in "footprint 13 3" "footprint 14 4" "trail 70 1" "trail 76 4"; do
  set -- $t
  sed "s/^max-active-cells.*/max-active-$1 = $2/" minimal.toml > $1$2.toml
  "$bin" $1$2.toml --threads 1 > /dev/null 2>&1
  d=$(head -1 $1$2-distinct.rle | awk '{print $2}')
  if [ "$d" = "$3" ]; then echo "ok   $1 $2: $d distinct"
  else echo "FAIL $1 $2: $d distinct (expected $3)"; fail=1; fi
done
# investigator-output: 3 results, 2 without a still-life completion; 1 pinned one left
"$bin" pinned.toml > pinned.out 2> pinned.err
c=$(python3 "$here/pinned_check.py" pinned.toml pinned-distinct-investigator.rle)
if [ "$c" = "2 results, 1 pinned, 0 wrong" ]; then echo "ok   pinned: $c"
else echo "FAIL pinned: $c (expected 2 results, 1 pinned, 0 wrong)"; fail=1; fi
# symmetric searches against brute force, random small cases in all nine symmetries
if clang++ -std=c++20 -O3 -o sym_brute "$here/sym_brute.cpp" && python3 "$here/sym_check.py" "$bin" ./sym_brute 900 symcases > sym.chk 2>&1
then echo "ok   symmetry: $(tail -1 sym.chk)"
else echo "FAIL symmetry:"; grep FAIL sym.chk; fail=1; fi
# threads: output must equal the single-threaded run
for t in minimal c4ship; do
  cp $t.out $t.1.out; cp $t-results.rle $t-results.1.rle
  "$bin" $t.toml --threads 4 > $t.out 2> /dev/null
  if cmp -s $t.out $t.1.out && cmp -s $t-results.rle $t-results.1.rle; then echo "ok   $t: 4 threads = 1 thread"
  else echo "FAIL $t: 4 threads differ from 1"; fail=1; fi
  "$bin" $t.toml > $t.out 2> /dev/null   # default: all cores but one
  if cmp -s $t.out $t.1.out && cmp -s $t-results.rle $t-results.1.rle; then echo "ok   $t: default threads = 1 thread"
  else echo "FAIL $t: default threads differ from 1"; fail=1; fi
done
[ $fail = 0 ] && echo "all match"; exit $fail
