#!/bin/bash
# Gates V3 and V3s (docs/b2_vesicles.md section 5): VESICLES 1 with V_DEBUG 1 (membership after
# the reactions and at the end of every step, and every vesicle event), 5 seeds (Part B k = 0..4)
# x 20k steps, an 8 x 8 vesicle grid (V_CAP 40, V_DECAY 0.0002, the defaults otherwise), with
# V_SHUFFLE 0 (card 0) and V_SHUFFLE $SHUF (default 500; card 1), each arm a batch of 5. Then
# check_invariants.py (written from the spec) on each arm: the invariants per run, the
# statistics pooled over the arm's runs.
# Usage on aida: v3.sh OUTDIR. Results: OUTDIR/v3.txt.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/v3.txt; : > $R
SHUF=${SHUF:-500}; N=${N:-20000}
say "V3 $(date -u +%F' '%T) $GPU"
dev=0
for arm in s0 s$SHUF; do
  sh=${arm#s}
  for k in 0 1 2 3 4; do
    d=$O/$arm/w$k; rm -rf $d; mkdir -p $d
    vconf $(seed $k) $N "CKPTEVERY 5000" "COPYEVERY 1000" "VGRIDX 8" "VGRIDY 8" "V_DEBUG 1" "V_SHUFFLE $sh" > $d/run.conf
  done
  (cd $O/$arm && $GPU run --device $dev w*/run.conf > out.txt 2> err.txt; echo $? > status) &
  dev=1
done
wait
v=PASS
for arm in s0 s$SHUF; do
  [ "$(cat $O/$arm/status)" = 0 ] || { say "V3 $arm: RUN FAILED"; v=FAIL; continue; }
  say "V3 $arm: V_SHUFFLE ${arm#s}"
  $HOME/smenv/bin/python $HERE/check_invariants.py $O/$arm/w* > $O/$arm/check.txt 2>&1 || v=FAIL
  sed 's/^/  /' $O/$arm/check.txt | tee -a $R
done
say "V3 and V3s: $v"
