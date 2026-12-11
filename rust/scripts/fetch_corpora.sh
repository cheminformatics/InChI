#!/bin/sh
# Unpack the three differential-test corpora into a directory.
# usage: fetch_corpora.sh <outdir>   (-> ext.sdf, mcule.sdf, pubfull.sdf)
set -e
root=$(cd "$(dirname "$0")/../.." && pwd)
d=$root/INCHI-1-TEST/tests/test_meta/data
mkdir -p "$1"
zcat "$d/mcule_20000.sdf.gz" > "$1/mcule.sdf"
zcat "$d/Compound_029500001_030000000.sdf.gz" > "$1/pubfull.sdf"
cp "$root/INCHI-1-SRC/INCHI_EXE/bin/Linux/InChI_TestSet_ext.sdf" "$1/ext.sdf"
