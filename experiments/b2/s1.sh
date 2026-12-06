#!/bin/bash
# B2a Stage 1 (experiments/b2/B2_PLAN.md, "Arms and runs"), step 2 of "Order": all three arms to
# 2M. VESICLES 1, 20 x 20, V_CAP 40, V_DECAY 0.0005, V_MIGRATE 100 with V_MIGRATE_FRAC 0 (M0),
# 0.0003 (M03) and 0.001 (M10); Part B seeds k = 0..29 in every arm. Logs as D2 (GZIPLOGS,
# SPECIESFORGET, COPYEVERY 1000) with checkpoints and vesmembers.tsv.gz every 100k, every
# checkpoint kept (KEEPCKPT 1000: the knockouts start from them).
# Card 0: M0 (batch of 30) and M10 w0-14; card 1: M03 (batch of 30) and M10 w15-29 (a batch's
# output does not depend on its other worlds: gate V1).
# Usage on aida: B2DIR=<gated build> s1.sh OUTDIR [NSTEPS]. Analysis: census.py, knockout.py.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; N=${2:-2000000}; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd)
LOGS=("CKPTEVERY 100000" "KEEPCKPT 1000" "V_MEMBERS_EVERY 100000" "GZIPLOGS 1" "SPECIESFORGET 1" "COPYEVERY 1000")
declare -A M=([M0]=0 [M03]=0.0003 [M10]=0.001)
echo "s1 $(date -u +%F' '%T) $GPU to $N" > $O/started
for arm in M0 M03 M10; do for k in $(seq 0 29); do
  d=$O/$arm/w$k; [ -e $d ] && { echo "$d exists: not overwriting"; exit 2; }; mkdir -p $d
  vconf $(seed $k) $N "${LOGS[@]}" "V_CAP 40" "V_DECAY 0.0005" "V_MIGRATE 100" "V_MIGRATE_FRAC ${M[$arm]}" > $d/run.conf
done; done
batch() {  # DEVICE NAME DIRS...
  local dev=$1 name=$2; shift 2
  (cd $O && $GPU run --device $dev $(for d in "$@"; do echo $d/run.conf; done) > $name.out 2> $name.err; st=$?; for d in "$@"; do echo $st > $d/status; done); }
batch 0 M0 $(for k in $(seq 0 29); do echo M0/w$k; done) &
batch 0 M10a $(for k in $(seq 0 14); do echo M10/w$k; done) &
batch 1 M03 $(for k in $(seq 0 29); do echo M03/w$k; done) &
batch 1 M10b $(for k in $(seq 15 29); do echo M10/w$k; done) &
wait
date -u +%F' '%T > $O/done
