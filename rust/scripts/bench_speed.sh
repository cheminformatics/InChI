#!/bin/sh
# Wall time and peak memory of the C inchi-1 and of inchi-simple (default mode) on one SDF, one pinned core, median of N runs.
# usage: bench_speed.sh file.sdf [runs=3] [core=2] [rust binary = target/release/inchi-simple]
cd "$(dirname "$0")/.." || exit 1
F=${1:?sdf file}; N=${2:-3}; CORE=${3:-2}; R=${4:-$PWD/target/release/inchi-simple}
C=$PWD/../build-std/bin/inchi-1
t=$(mktemp -d); trap 'rm -rf "$t"' EXIT
med() { sort -n | awk '{a[NR]=$1} END{print a[int((NR+1)/2)]}'; }
for who in C R; do
    : > "$t/$who.t"; : > "$t/$who.m"
    i=0
    while [ $i -lt "$N" ]; do
        if [ $who = C ]; then
            taskset -c "$CORE" /usr/bin/time -f '%e %M' -o "$t/x" "$C" "$F" "$t/out" -AuxNone -NoLabels >/dev/null 2>&1
        else
            taskset -c "$CORE" /usr/bin/time -f '%e %M' -o "$t/x" "$R" "$F" >/dev/null 2>&1
        fi
        awk '{print $1}' "$t/x" >> "$t/$who.t"; awk '{print $2}' "$t/x" >> "$t/$who.m"; rm -f "$t/out"
        i=$((i + 1))
    done
done
c=$(med < "$t/C.t"); r=$(med < "$t/R.t"); rm_=$(med < "$t/R.m")
echo "$(basename "$F") C ${c}s Rust ${r}s ratio $(echo "$r $c" | awk '{printf "%.2f", $1/$2}') rust peak $((rm_ / 1024)) MB"
