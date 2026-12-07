#!/bin/bash
# B2b Stage 0 gates G0-G5 (docs/b2b_durability.md section 3), one after another (G2 uses G1's
# runs; G5's speed is in G1). Usage on aida: B2DIR=~/smol-b2b gates.sh OUTDIR (GATES="g0 g3" for a subset).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
O=$1; mkdir -p -- "$O" || exit 2
for g in ${GATES:-g0 g1 g2 g3 g4}; do bash $HERE/$g.sh $O/$g > $O/$g.log 2>&1; done
cat $O/g*/g*.txt > $O/gates.txt
date -u +%F' '%T > $O/done
