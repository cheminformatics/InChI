#!/bin/sh
# Which functions of C's normaliser does Standard InChI generation actually execute on the test structures?
# Builds the v1.07.5 reference with gcov, runs it over the five structure sets, lists functions of
# ichi_bns/ichitaut/ichinorm/ichiqueu with their call counts. Run build_std_oracle.sh first.
# usage: norm_coverage.sh  -> <repo>/build-std/cov/functions.txt  (calls file lines function)
# MODULES="ichican2 ichister ..." lists other source files instead (e.g. canonicalisation and stereo).
set -e
root=$(cd "$(dirname "$0")/../.." && pwd)
s=$root/build-std/source/INCHI-1-SRC
w=$root/build-std/cov
rm -rf "$w"; mkdir -p "$w/data"
cd "$w"
for f in "$s"/INCHI_BASE/src/*.c "$s"/INCHI_EXE/inchi-1/src/*.c; do
    gcc -O0 --coverage -fno-strict-aliasing -w -DADD_AMI_MODE -DCOMPILE_ANSI_ONLY -DTARGET_EXE_STANDALONE \
        -I"$s/INCHI_BASE/src" -I"$s/INCHI_EXE/inchi-1/src" -c "$f" -o "$(basename "$f" .c).o"
done
gcc --coverage *.o -lm -o inchi-1-cov
sh "$root/rust/scripts/fetch_corpora.sh" data
h=$root/INCHI-1-TEST/tests/test_executable/data
zcat "$h/organometallic_structures_CCDC.sdf.gz" > data/ccdc.sdf
zcat "$h/alex_clark_structures.sdf.gz" > data/alex.sdf
for f in ext mcule pubfull ccdc alex; do
    ./inchi-1-cov "data/$f.sdf" "data/$f.out" -AuxNone -NoLabels >/dev/null 2>&1 || echo "$f: exit $?" >&2
done
MODULES=${MODULES:-"ichi_bns ichitaut ichinorm ichiqueu"} python3 - <<'PY'
import os, subprocess, json
modules = os.environ['MODULES'].split()
rows = []
for f in modules:
    d = json.loads(subprocess.run(['gcov', '--json-format', '--stdout', f + '.gcda'], capture_output=True, check=True).stdout)
    for fl in d['files']:
        if not fl['file'].endswith(f + '.c'):
            continue
        for fn in fl['functions']:
            rows.append((fn['execution_count'], f, fn['end_line'] - fn['start_line'] + 1, fn['name']))
rows.sort(reverse=True)
open('functions.txt', 'w').write(''.join(f'{c}\t{f}\t{n}\t{name}\n' for c, f, n, name in rows))
for f in modules:
    r = [x for x in rows if x[1] == f]
    u = [x for x in r if x[0]]
    print(f'{f}: {len(u)} of {len(r)} functions run, {sum(x[2] for x in u)} of {sum(x[2] for x in r)} function lines')
PY
rm -rf data
