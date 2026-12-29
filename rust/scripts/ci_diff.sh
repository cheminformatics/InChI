#!/bin/sh
# The differential test CI runs: inchi-simple against a reference inchi-1 on the record sets kept in git,
# in both modes (the default, and --check-order which refuses what depends on the atom order; its lines are
# prefixed "fast-" below, the checked mode is the unprefixed one) and with -FixedH (default mode, lines "fixedh-", PLANS.md
# entry 419), with the counts per set pinned in scripts/ci_baseline.txt. Any change fails, an improvement too:
# run with --update and commit the new baseline with the code that changed it.
# Needs target/release/inchi-simple (cargo build --release) and build-std/bin/inchi-1 (build_std_oracle.sh).
# usage: ci_diff.sh [--update]
set -e
cd "$(dirname "$0")/.."
root=$(cd .. && pwd)
C=$root/build-std/bin/inchi-1
R=$PWD/target/release/inchi-simple
RC=$PWD/scripts/inchi-simple-checked
for x in "$C" "$R" "$RC"; do
    [ -x "$x" ] || { echo "missing $x" >&2; exit 1; }
done
t=$(mktemp -d); trap 'rm -rf "$t"' EXIT
h=$root/INCHI-1-TEST/tests/test_executable/data
m=$root/INCHI-1-TEST/tests/test_meta/data
cp "$root/INCHI-1-SRC/INCHI_EXE/bin/Linux/InChI_TestSet_ext.sdf" "$t/ext.sdf"
zcat "$m/mcule_20000.sdf.gz" > "$t/mcule.sdf"
zcat "$h/organometallic_structures_CCDC.sdf.gz" > "$t/ccdc.sdf"
zcat "$h/alex_clark_structures.sdf.gz" > "$t/alex.sdf"
python3 scripts/shuffle_sdf.py "$t/ext.sdf" "$t/ext-shuffled.sdf" 1 >&2
sets="ext ext-shuffled ccdc alex mcule"
pids=
for f in $sets; do
    python3 scripts/diff_inchi.py "$C" "$RC" "$t/$f.sdf" > "$t/$f.log" &
    pids="$pids $!"
    python3 scripts/diff_inchi.py "$C" "$R" "$t/$f.sdf" > "$t/fast-$f.log" &
    pids="$pids $!"
    FIXEDH=1 python3 scripts/diff_inchi.py "$C" "$R" "$t/$f.sdf" > "$t/fixedh-$f.log" &
    pids="$pids $!"
done
for p in $pids; do wait "$p"; done
for f in $sets $(for f in $sets; do echo fast-$f; done) $(for f in $sets; do echo fixedh-$f; done); do
    echo "== $f" >&2
    cat "$t/$f.log" >&2
    echo "$f $(grep "} of " "$t/$f.log")" >> "$t/counts"
done
if [ "$1" = --update ]; then
    cp "$t/counts" scripts/ci_baseline.txt
else
    diff -u scripts/ci_baseline.txt "$t/counts" || { echo "counts differ from scripts/ci_baseline.txt" >&2; exit 1; }
    echo "counts equal scripts/ci_baseline.txt"
fi
