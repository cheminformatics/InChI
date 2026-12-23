#!/bin/sh
# The full local gate for a change to the live path: five-set differential test (plain and two atom-order shuffles),
# the synthetic tests (dsyn: D/T on N/O/S; dsyn2: mass shifts on heavy atoms; dsyn3: charge, bond-order, wedge and
# element mutations) and the probe suite. Takes about 40 minutes. Needs target/release/inchi-simple (cargo build --release).
# usage: gate.sh <dir with ext.sdf mcule.sdf pubfull.sdf ccdc.sdf alex.sdf>   (output ends with GATE-DONE)
# Pass if: no line with MISMATCH / err-mismatch / "bad [1-9]" / 'BAD': [1-9], except the known ext 1690 family in dsyn3 (PLANS.md entry 391).
cd "$(dirname "$0")/.." || exit 1
S=${1:?directory with the five sdf files}
C=$PWD/../build-std/bin/inchi-1
R=$PWD/scripts/inchi-simple-checked
sh scripts/diff_all.sh 2>&1 | grep -v '^unsupp'
SHUFFLE=1 sh scripts/diff_all.sh 2>&1 | grep -v '^unsupp\|shuffled'
SHUFFLE=2 sh scripts/diff_all.sh 2>&1 | grep -v '^unsupp\|shuffled'
for f in ext mcule pubfull ccdc alex; do
    python3 scripts/dsyn.py $C $R $S/$f.sdf 4000 2>&1 | grep -v "^n .* bad 0$" | cut -c1-200
    python3 scripts/dsyn2.py $C $R $S/$f.sdf 3000 2>&1 | grep -v "^n .* bad 0$" | cut -c1-200
    for m in chg bond wedge elem; do
        MUT=$m python3 scripts/dsyn3.py $C $R $S/$f.sdf 2000 2>&1 | grep -v "^n .* bad 0$" | cut -c1-200
    done
done
sh scripts/probes/run_all.sh 2>&1 | grep -i "bad"
echo GATE-DONE
