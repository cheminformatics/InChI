#!/bin/sh
# Full probe gate: every list in every mode; the only acceptable result is BAD 0 everywhere. Takes ~20 min (3d is slow).
cd "$(dirname "$0")"
L="bonds.txt graphs.txt n1.txt n2.txt n3.txt n4.txt n5.txt n6.txt n7.txt n8.txt n9.txt symmetric.txt ringylidene.txt enamine.txt meso.txt ylide.txt chalcogen.txt mixedorbit.txt sulfoximine.txt imineh.txt mesoring.txt betweenring.txt ylidene4.txt"
for m in flat wedge 3d jitter linear; do
    echo "== $m"
    python3 probe.py --mode $m --seeds 2 --max-show 4 $L
    python3 probe.py --mode $m --seeds 40 --max-show 4 centres.txt symmetric.txt
done
for k in heavy dt; do
    for m in flat wedge; do
        echo "== iso $k $m"
        python3 probe.py --iso $k --mode $m --seeds 20 --max-show 4 iso_*.txt
        python3 probe.py --iso $k --mode $m --seeds 2 --max-show 4 $L centres.txt
    done
done
# aromatic (type 4) bond input; not in 3d mode (slow)
for m in flat wedge jitter linear; do
    echo "== aromatic $m"
    python3 probe.py --mode $m --seeds 2 --max-show 4 aromatic.txt aromatic2.txt
done
for k in heavy dt; do
    echo "== aromatic iso $k"
    python3 probe.py --iso $k --mode flat --seeds 2 --max-show 4 aromatic.txt aromatic2.txt
done
