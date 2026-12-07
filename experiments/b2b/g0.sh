#!/bin/bash
# Gate G0 (docs/b2b_durability.md section 3): default unchanged. With V_DECAY_CHEM 0 this branch's
# build writes byte-identical output to main's (~/smol-mainref): (a) B2a's V0 (base.conf and a B1
# config, one world and a batch, GPU; and the CPU smol: PHASED 0, PHASED 1, B1), run by
# experiments/b2/v0.sh against main's build; (b) VESICLES 1 with B2a's gate settings, without
# migration (V1's logs) and with migration (D2's: V_MIGRATE 100, V_MIGRATE_FRAC 0.001, V_DECAY
# 0.0005), a batch of 10 worlds (Part B seeds k = 0..9) to 100k each, branch on card 0, main on
# card 1: every file identical. Usage on aida: g0.sh OUTDIR. Results: OUTDIR/g0.txt.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/g0.txt; : > $R
say "G0 $(date -u +%F' '%T) branch $GPU vs main $MGPU"
v=PASS
MGPU=$MGPU MCPU=$MCPU B2DIR=$B2DIR bash $B2DIR/experiments/b2/v0.sh $O/v0 > $O/v0.log 2>&1
sed 's/^/  /' $O/v0/v0.txt | tee -a $R
grep -q "main: FAIL" $O/v0/v0.txt && v=FAIL
LOGS=("CKPTEVERY 50000" "GZIPLOGS 1" "SPECIESFORGET 1" "OFFSPRINGLOG 1" "COPYEVERY 1000" "LIVEEVERY 1000")
declare -A SET=([nomig]="" [mig]="V_MIGRATE 100|V_MIGRATE_FRAC 0.001|V_DECAY 0.0005")
lines() { local IFS='|'; [ -n "$1" ] && printf '%s\n' $1; }
for arm in nomig mig; do for side in branch main; do for k in $(seq 0 9); do
  d=$O/ves/$arm/$side/w$k; rm -rf $d; mkdir -p $d; vconf $(seed $k) 100000 "${LOGS[@]}" "$(lines "${SET[$arm]}")" > $d/run.conf
done; done; done
batch() { (cd $1 && $2 run --device $3 w*/run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done); }
(batch $O/ves/nomig/branch $GPU 0; batch $O/ves/mig/branch $GPU 0) & (batch $O/ves/nomig/main $MGPU 1; batch $O/ves/mig/main $MGPU 1) & wait
for arm in nomig mig; do
  n=0
  for k in $(seq 0 9); do
    r=$(same $O/ves/$arm/main/w$k $O/ves/$arm/branch/w$k $O/ves/$arm/main/w$k/log.txt $O/ves/$arm/branch/w$k/log.txt) && n=$((n + 1)) || { v=FAIL; say "G0 VESICLES $arm w$k: $r"; }
  done
  say "G0 VESICLES 1 $arm (${SET[$arm]:-no migration}), batch of 10 to 100k: $n of 10 worlds identical, branch vs main"
done
say "G0 default unchanged: $v"
