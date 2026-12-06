#!/bin/bash
# Gate V1 (docs/b2_vesicles.md section 5): batch invariance and devices. VESICLES 1 worlds, 100k
# steps, Part B seeds k = 0..29, with every log on (GZIPLOGS, SPECIESFORGET, OFFSPRINGLOG,
# COPYEVERY 1000, LIVEEVERY 1000, CKPTEVERY 50k): a batch of 30 on card 0 and the same batch on
# card 1 (each world compared across the cards), and worlds k = 0, 11, 29 run alone on each card
# (compared with the batch's). Every output file byte-identical (vesicles.tsv and
# vesmembers.tsv.gz among them) and the progress lines (steps/s masked). Two arms: V_SHUFFLE 0
# and V_SHUFFLE $SHUF (default 1300; a test value, not V5's: shuffled 20 x 20 worlds die out at
# about 20-45k, so that arm tests the steps until then).
# Usage on aida: v1.sh OUTDIR. Results: OUTDIR/v1.txt.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/v1.txt; : > $R
SHUF=${SHUF:-1300}; ALONE="0 11 29"
LOGS=("CKPTEVERY 50000" "GZIPLOGS 1" "SPECIESFORGET 1" "OFFSPRINGLOG 1" "COPYEVERY 1000" "LIVEEVERY 1000")
say "V1 $(date -u +%F' '%T) $GPU"
for arm in s0 s$SHUF; do
  sh=${arm#s}
  for g in b0 b1; do for k in $(seq 0 29); do
    d=$O/$arm/$g/w$k; rm -rf $d; mkdir -p $d; vconf $(seed $k) 100000 "${LOGS[@]}" "V_SHUFFLE $sh" > $d/run.conf
  done; done
  for g in a0 a1; do for k in $ALONE; do
    d=$O/$arm/$g/w$k; rm -rf $d; mkdir -p $d; cp $O/$arm/b0/w$k/run.conf $d/
  done; done
done
card() {  # device
  local dev=$1 arm k
  for arm in s0 s$SHUF; do
    (cd $O/$arm/b$dev && $GPU run --device $dev w*/run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done)
    for k in $ALONE; do
      (cd $O/$arm/a$dev/w$k && $GPU run --device $dev --log log.txt run.conf > out.txt 2> err.txt; echo $? > status) &
    done
    wait
  done; }
card 0 & card 1 & wait
v=PASS
for arm in s0 s$SHUF; do
  n=0; bad=0
  for k in $(seq 0 29); do
    r=$(same $O/$arm/b0/w$k $O/$arm/b1/w$k $O/$arm/b0/w$k/log.txt $O/$arm/b1/w$k/log.txt) || { v=FAIL; bad=$((bad + 1)); say "V1 $arm w$k batch card 0 vs card 1: $r"; }
    n=$((n + 1))
  done
  surv=$(for k in $(seq 0 29); do grep -L EXTINCT $O/$arm/b0/w$k/log.txt; done | wc -l)
  say "V1 $arm: batch of 30 on card 0 vs card 1: $((n - bad)) of $n worlds identical ($surv alive at 100k)"
  for k in $ALONE; do for dev in 0 1; do
    r=$(same $O/$arm/b0/w$k $O/$arm/a$dev/w$k $O/$arm/b0/w$k/log.txt $O/$arm/a$dev/w$k/log.txt) || v=FAIL
    say "V1 $arm w$k alone on card $dev vs in the batch (card 0): $r"
  done; done
done
grep -h steps_per_s $O/*/b*/err.txt $O/*/a*/w*/err.txt | sed 's/^/    /' >> $R
say "V1 batch invariance and devices: $v"
