#!/bin/sh
# The stereo types of inchi-simple (--stereo none|rel|rac) against C's -SNon, -SRel, -SRac on an SDF file: every
# Rust string must be among C's (the strings C has and Rust has not are refusals). Prints one line per type; a
# non-zero "rust-not-in-c" is a mismatch.
# usage: diff_stereo.sh file.sdf [more.sdf ...]
cd "$(dirname "$0")/.." || exit 1
C=$PWD/../build-std/bin/inchi-1
R=$PWD/target/release/inchi-simple
T=$(mktemp -d)
for f in "$@"; do
    for o in none:SNon rel:SRel rac:SRac; do
        "$R" --stereo "${o%%:*}" "$f" 2>/dev/null | grep '^InChI=' | sort > "$T/r"
        "$C" "$f" "$T/c" "$T/log" /dev/null -AuxNone -NoLabels "-${o##*:}" > /dev/null 2>&1
        grep '^InChI=' "$T/c" | sort > "$T/cs"
        echo "$(basename "$f") ${o%%:*}: rust $(wc -l < "$T/r") c $(wc -l < "$T/cs") rust-not-in-c $(comm -23 "$T/r" "$T/cs" | wc -l)"
    done
done
rm -rf "$T"
