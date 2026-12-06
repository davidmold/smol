#!/bin/bash
# D1 (docs/b2_vesicles.md section 7) and V4 (section 5), side by side on the two cards.
#   D1: 30 worlds per arm (Part B seeds k = 0..29, V_DECAY 0.0002, 20 x 20) to 100k,
#       V_MEMBERS_EVERY 1000; arms VES (none), SHUF (V_SHUFFLE 1300), BREAK (V_BREAK 1300),
#       MIG1 (V_MIGRATE 1300, V_MIGRATE_FRAC 1.0); each arm a batch of 30.
#   V4: 10 worlds per V_DECAY (k = 0..9) to 500k, V_CAP 40, V_DECAY 0.0001, 0.0002, 0.0005, 0.001;
#       each V_DECAY a batch of 10.
# Card 0: the D1 arms one after another, beside V4 0.0001 and 0.0002; card 1: V4 0.0005 and 0.001.
# Logs: GZIPLOGS, SPECIESFORGET, COPYEVERY 1000, CKPTEVERY 50k.
# Usage on aida: B2DIR=<gated build> d1v4.sh OUTDIR (OUTDIR/d1, OUTDIR/v4). Analysis: d1.py, v4.py.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd)
LOGS=("CKPTEVERY 50000" "GZIPLOGS 1" "SPECIESFORGET 1" "COPYEVERY 1000")
declare -A D1=([ves]="" [shuf]="V_SHUFFLE 1300" [brk]="V_BREAK 1300" [mig1]="V_MIGRATE 1300|V_MIGRATE_FRAC 1.0")
lines() { local IFS='|'; [ -n "$1" ] && printf '%s\n' $1; }
batch() {  # DIR DEVICE
  (cd $1 && $GPU run --device $2 w*/run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done); }
echo "d1v4 $(date -u +%F' '%T) $GPU" > $O/started
for arm in ves shuf brk mig1; do for k in $(seq 0 29); do
  d=$O/d1/$arm/w$k; rm -rf $d; mkdir -p $d
  vconf $(seed $k) 100000 "${LOGS[@]}" "V_MEMBERS_EVERY 1000" "$(lines "${D1[$arm]}")" > $d/run.conf
done; done
for vd in 0.0001 0.0002 0.0005 0.001; do for k in $(seq 0 9); do
  d=$O/v4/d$vd/w$k; rm -rf $d; mkdir -p $d
  vconf $(seed $k) 500000 "${LOGS[@]}" "V_CAP 40" "V_DECAY $vd" > $d/run.conf
done; done
(for arm in ves shuf brk mig1; do batch $O/d1/$arm 0; done; date -u +%F' '%T > $O/d1/done) &
batch $O/v4/d0.0001 0 & batch $O/v4/d0.0002 0 &
batch $O/v4/d0.0005 1 & batch $O/v4/d0.001 1 &
wait
date -u +%F' '%T > $O/done
