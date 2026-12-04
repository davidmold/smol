#!/bin/bash
# PLAN_transplant.md driver: latency, then the two arms (one after the other, 10 at a time), then
# scans (transition_scan.py --every 50000, as §14) and tp_agg.py per arm. Usage: tp_all.sh OUTDIR
set -u
O=$1; S=~/smol-src; PY=~/smenv/bin/python
mkdir -p -- "$O" && cd -- "$O" || exit 2
# trimmed copies of the communities (species list = species in the 2.5M checkpoint only)
for c in seed21021 seed29029 seed36036 seed40040 seed47047 seed56056; do [ -f src/$c/species.tsv.gz ] || echo "$c src/$c"; done | \
  xargs -r -P 6 -L 1 bash -c '$0 '"$S"'/experiments/phased/tp_trim.py ~/smol/runs/pr0x/$1 $2' $PY > trim.log 2>&1 || { echo "trim failed"; exit 1; }
SRC=$O/src $S/experiments/phased/tp_latency.sh $O/latency > latency.log 2>&1
for arm in current phased; do $PY $S/experiments/phased/tp_run.py $O/$arm $arm --jobs 10 --src $O/src > $arm.log 2>&1; done
for arm in current phased; do
  mkdir -p scan_$arm
  for d in $arm/*/*/rep*; do
    r=$(echo $d | cut -d/ -f2); t=$(echo $d | cut -d/ -f3); k=$(basename $d)
    [ -f $d/DONE ] || { echo "NOT DONE: $d"; continue; }
    echo "$d scan_$arm/${r}_${t}_${k}"
  done
done > scanjobs.txt
cat scanjobs.txt | grep -v "^NOT" | xargs -r -P 10 -L 1 bash -c '$0 -I '"$S"'/tools/transition_scan.py $1 --every 50000 --react '"$S"'/target/release/smol-react --json $2.json > $2.txt 2>&1' $PY
for arm in current phased; do $PY $S/experiments/processive/tp_agg.py scan_$arm > agg_$arm.txt 2>&1; done
touch ALLDONE
