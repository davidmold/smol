#!/bin/bash
# Stage 0 gates V0-V3s (docs/b2_vesicles.md section 5), one after another; each writes its
# results file, collected in OUTDIR/gates.txt. Usage on aida: gates.sh OUTDIR (GATES="v0 v3" for a subset).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
O=$1; mkdir -p -- "$O" || exit 2
for g in ${GATES:-v0 v3 v1 v2}; do bash $HERE/$g.sh $O/$g > $O/$g.log 2>&1; done
cat $O/v*/v*.txt > $O/gates.txt
