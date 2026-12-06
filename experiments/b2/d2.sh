#!/bin/bash
# D2, graded mixing (docs/b2_vesicles.md section 7; settings in B2_PLAN.md): V_MIGRATE 100 (V5)
# with V_MIGRATE_FRAC m in {0, 0.0001, 0.0003, 0.001, 0.003, 0.01} (range shifted before D2 ran,
# B2_PLAN.md), V_DECAY 0.0005 (V4), 20 x 20, V_CAP 40, 30 worlds per m (Part B seeds k = 0..29),
# to 500k; each m a batch of 30. m = 0 runs as V_MIGRATE_FRAC 0 (identical to no migration: gate m1).
# Card 0: m = 0, 0.0003, 0.003; card 1: m = 0.0001, 0.001, 0.01; three batches at a time per card.
# Logs: GZIPLOGS, SPECIESFORGET, COPYEVERY 1000, CKPTEVERY 50k (vesmembers at 100k, 250k, 500k).
# Usage on aida: B2DIR=<gated build> d2.sh OUTDIR. Analysis: d2.py OUTDIR.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd)
LOGS=("CKPTEVERY 50000" "GZIPLOGS 1" "SPECIESFORGET 1" "COPYEVERY 1000")
MS="0 0.0001 0.0003 0.001 0.003 0.01"
batch() {  # DIR DEVICE
  (cd $1 && $GPU run --device $2 w*/run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done); }
echo "d2 $(date -u +%F' '%T) $GPU" > $O/started
for m in $MS; do for k in $(seq 0 29); do
  d=$O/m$m/w$k; rm -rf $d; mkdir -p $d
  vconf $(seed $k) 500000 "${LOGS[@]}" "V_CAP 40" "V_DECAY 0.0005" "V_MIGRATE 100" "V_MIGRATE_FRAC $m" > $d/run.conf
done; done
batch $O/m0 0 & batch $O/m0.0003 0 & batch $O/m0.003 0 &
batch $O/m0.0001 1 & batch $O/m0.001 1 & batch $O/m0.01 1 &
wait
date -u +%F' '%T > $O/done
