#!/bin/sh
# Differential test of inchi-simple against a reference inchi-1 on all five structure sets.
# set SHUFFLE=<seed> to test randomly renumbered copies of the records.
# usage: diff_all.sh [reference inchi-1]   (default build-std/bin/inchi-1)
set -e
root=$(cd "$(dirname "$0")/../.." && pwd)
C=${1:-$root/build-std/bin/inchi-1}
R=$root/rust/scripts/inchi-simple-checked
t=$(mktemp -d); trap 'rm -rf "$t"' EXIT
sh "$root/rust/scripts/fetch_corpora.sh" "$t"
h=$root/INCHI-1-TEST/tests/test_executable/data
zcat "$h/organometallic_structures_CCDC.sdf.gz" > "$t/ccdc.sdf"
zcat "$h/alex_clark_structures.sdf.gz" > "$t/alex.sdf"
for f in ext mcule pubfull ccdc alex; do
    echo "== $f"
    if [ -n "$SHUFFLE" ]; then
        python3 "$root/rust/scripts/shuffle_sdf.py" "$t/$f.sdf" "$t/$f.shuf.sdf" "$SHUFFLE"
        python3 "$root/rust/scripts/diff_inchi.py" "$C" "$R" "$t/$f.shuf.sdf"
    else
        python3 "$root/rust/scripts/diff_inchi.py" "$C" "$R" "$t/$f.sdf"
    fi
done
