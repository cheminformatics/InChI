#!/bin/sh
# Build the reference inchi-1 for released Standard InChI (InChI=1S) from an upstream release tag, without cmake.
# usage: build_std_oracle.sh [tag]   (default v1.07.5) -> <repo>/build-std/bin/inchi-1
set -e
tag=${1:-v1.07.5}
root=$(cd "$(dirname "$0")/../.." && pwd)
d=$root/build-std
git -C "$root" rev-parse -q --verify "refs/tags/$tag" >/dev/null || git -C "$root" fetch upstream tag "$tag"
rm -rf "$d"
mkdir -p "$d/source" "$d/bin"
git -C "$root" archive "$tag" INCHI-1-SRC | tar -x -C "$d/source"
s=$d/source/INCHI-1-SRC
gcc -O3 -DNDEBUG -fno-strict-aliasing -w -DADD_AMI_MODE -DCOMPILE_ANSI_ONLY -DTARGET_EXE_STANDALONE \
    -I"$s/INCHI_BASE/src" -I"$s/INCHI_EXE/inchi-1/src" \
    "$s"/INCHI_BASE/src/*.c "$s"/INCHI_EXE/inchi-1/src/*.c -lm -o "$d/bin/inchi-1"
echo "built $d/bin/inchi-1"
