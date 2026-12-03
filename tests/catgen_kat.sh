#!/bin/bash
# catgen known answer: B3/S23, glider + pi seeds (no census), ladder 3,5. Compares the large catlist.
cd "$(dirname "$0")/.." || exit 1
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
python3 tools/catgen.py "$T/o" --rule B3/S23 --no-census --object 'glider=bo$2bo$3o!' --object 'pi=3o$obo$obo!' \
    --ladder 3,5 --jobs 4 > "$T/log" 2>&1 || { cat "$T/log"; exit 1; }
if diff -q "$T/o/catlist-large.in" tests/catgen_life_kat.in > /dev/null; then
    echo "catgen known answer: IDENTICAL ($(grep -c '^cat' tests/catgen_life_kat.in) catalysts)"
else
    echo "catgen known answer: DIFFERENT"; diff "$T/o/catlist-large.in" tests/catgen_life_kat.in | head -20; exit 1
fi
