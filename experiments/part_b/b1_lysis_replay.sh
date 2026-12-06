#!/bin/bash
# Criterion-1 follow-up (B1_PLAN.md): replay 100k steps from a kept checkpoint of a Stage 1 run
# with SMOL_LYSISLOG on (which species dissolves which), in a copy of the run's folder.
# Usage: b1_lysis_replay.sh RUNDIR STEP OUTDIR
RUN=$1; STEP=$2; O=$3; NEW=${NEW:-~/smol-src/target/release/smol}
rm -rf $O; mkdir -p $O
cp $RUN/checkpoint_$STEP.txt.gz $O/
cp $RUN/species.tsv.gz $O/ 2>/dev/null; cp $RUN/species.tsv $O/ 2>/dev/null
cd $O && SMOL_LYSISLOG=$O/lysis.tsv $NEW resume checkpoint_$STEP.txt.gz --nsteps $((STEP + 100000)) > out.txt 2>&1
# the log must not change the run: energy.tsv rows for the replayed steps must match the original
python3 - $RUN $O $STEP <<'PY'
import sys
run, o, step = sys.argv[1], sys.argv[2], int(sys.argv[3])
rows = lambda d: {l.split("\t")[0]: l for l in open(f"{d}/energy.tsv") if l[0].isdigit() and step < int(l.split("\t")[0]) <= step + 100000}
a, b = rows(run), rows(o)
same = len(b) > 0 and all(a.get(k) == v for k, v in b.items())
print(f"replay check: {len(b)} energy.tsv rows, {'identical to the original run' if same else 'DIFFERENT from the original run'}")
PY
