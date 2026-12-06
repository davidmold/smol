#!/bin/bash
# After V4 (V_DECAY fixed at 0.0005, B2_PLAN.md): three jobs, side by side on the two cards.
#   mech: the D1 mechanism rerun, VES and MIG1 (V_MIGRATE 1300, V_MIGRATE_FRAC 1.0), 30 worlds
#         each (Part B seeds k = 0..29) to 30k, V_DECAY 0.0002 as D1, V_MEMBERS_EVERY 100
#         (analysis: mech.py). Card 0.
#   div:  the division interval at the chosen setting: worlds k = 0, 1, 2 of V4's V_DECAY 0.0005
#         arm resumed from their 500k checkpoints for 10k steps with V_DEBUG 1 (v4.py --div).
#         Card 0, after mech.
#   fine: V4 for information only, V_DECAY 0.0006, 0.0007, 0.0008, 0.0009, 10 worlds each to 500k
#         (v4.py). Card 1, two batches at a time.
# Usage on aida: B2DIR=<gated build> mech_v5.sh RUNS_DIR (V4's arm in RUNS_DIR/v4; outputs in
# RUNS_DIR/mech, RUNS_DIR/div, RUNS_DIR/v4fine).
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; cd -- "$O" || exit 2; O=$(pwd)
LOGS=("CKPTEVERY 50000" "GZIPLOGS 1" "SPECIESFORGET 1" "COPYEVERY 1000")
batch() {  # DIR DEVICE [INPUTS]
  (cd $1 && $GPU run --device $2 w*/run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done); }
for arm in ves mig1; do for k in $(seq 0 29); do
  d=$O/mech/$arm/w$k; rm -rf $d; mkdir -p $d
  if [ $arm = ves ]; then vconf $(seed $k) 30000 "${LOGS[@]}" "V_MEMBERS_EVERY 100" > $d/run.conf
  else vconf $(seed $k) 30000 "${LOGS[@]}" "V_MEMBERS_EVERY 100" "V_MIGRATE 1300" "V_MIGRATE_FRAC 1.0" > $d/run.conf; fi
done; done
for k in 0 1 2; do
  d=$O/div/w$k; rm -rf $d; mkdir -p $d; cp $O/v4/d0.0005/w$k/checkpoint_500000.txt.gz $d/
done
for vd in 0.0006 0.0007 0.0008 0.0009; do for k in $(seq 0 9); do
  d=$O/v4fine/d$vd/w$k; rm -rf $d; mkdir -p $d
  vconf $(seed $k) 500000 "${LOGS[@]}" "V_CAP 40" "V_DECAY $vd" > $d/run.conf
done; done
(batch $O/mech/ves 0; batch $O/mech/mig1 0
 cd $O/div && $GPU resume --device 0 --steps 10000 --set V_DEBUG=1 w*/checkpoint_500000.txt.gz > out.txt 2> err.txt; echo $? > status
 date -u +%F' '%T > $O/div/done) &
(batch $O/v4fine/d0.0006 1 & batch $O/v4fine/d0.0007 1 & wait
 batch $O/v4fine/d0.0008 1 & batch $O/v4fine/d0.0009 1 & wait
 date -u +%F' '%T > $O/v4fine/done) &
wait
