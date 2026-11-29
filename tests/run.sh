#!/bin/bash
# Known-answer tests: bash tests/run.sh [binary]. Runs in a temporary folder.
here="$(cd "$(dirname "$0")" && pwd)"
bin="$(cd "$(dirname "${1:-$here/../barrINTer}")" && pwd)/$(basename "${1:-barrINTer}")"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
cp "$here"/*.toml "$here"/*.rle "$tmp"/; cd "$tmp"
fail=0
for t in "intB 1 1" "minimal 17 13" "c4ship 1627 818"; do
  set -- $t
  DISTINCTDBG=1 "$bin" $1.toml > $1.out 2> $1.err
  n=$(head -1 $1-results.rle | awk '{print $2}'); d=$(head -1 $1-distinct.rle | awk '{print $2}')
  if [ "$n" = "$2" ] && [ "$d" = "$3" ]; then echo "ok   $1: $n solutions, $d distinct"
  else echo "FAIL $1: $n solutions, $d distinct (expected $2, $3)"; fail=1; fi
  python3 "$here/distinct_check.py" $1.err > $1.chk 2>&1 || { echo "FAIL $1 merge check:"; cat $1.chk; fail=1; }
done
[ $fail = 0 ] && echo "all match"; exit $fail
