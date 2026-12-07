#!/bin/bash
# Gate G1 (docs/b2b_durability.md section 3, as B2a's V1): batch and card invariance, coupled and
# decoupled. V_DECAY_CHEM 10 (table 1), V_DECAY 0.0005, 20 x 20, Stage 1's logs (V_DIVLOG 1,
# V_MEMBERS_EVERY 10000 here) and V1's (GZIPLOGS, SPECIESFORGET, OFFSPRINGLOG, COPYEVERY 1000,
# LIVEEVERY 1000, CKPTEVERY 50k), to 100k: a batch of 30 (Part B seeds k = 0..29) on card 0 and on
# card 1, each world compared across the cards; worlds k = 0, 11, 29 alone on each card against the
# batch. Also G5's speed (steps/s of the batches of 30). Usage on aida: g1.sh OUTDIR.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/g1.txt; : > $R
ALONE="0 11 29"
LOGS=("CKPTEVERY 50000" "GZIPLOGS 1" "SPECIESFORGET 1" "OFFSPRINGLOG 1" "COPYEVERY 1000" "LIVEEVERY 1000" "V_DIVLOG 1" "V_MEMBERS_EVERY 10000" "V_DECAY 0.0005")
say "G1 $(date -u +%F' '%T) $GPU"
for arm in cpl dec; do
  dc=0; [ $arm = dec ] && dc=1
  for g in b0 b1; do for k in $(seq 0 29); do
    d=$O/$arm/$g/w$k; rm -rf $d; mkdir -p $d; vconf $(seed $k) 100000 "${LOGS[@]}" "$(chem 1 $dc)" > $d/run.conf
  done; done
  for g in a0 a1; do for k in $ALONE; do d=$O/$arm/$g/w$k; rm -rf $d; mkdir -p $d; cp $O/$arm/b0/w$k/run.conf $d/; done; done
done
card() {
  local dev=$1 arm k
  for arm in cpl dec; do
    (cd $O/$arm/b$dev && $GPU run --device $dev w*/run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done)
    for k in $ALONE; do (cd $O/$arm/a$dev/w$k && $GPU run --device $dev --log log.txt run.conf > out.txt 2> err.txt; echo $? > status) & done
    wait
  done; }
card 0 & card 1 & wait
v=PASS
for arm in cpl dec; do
  n=0
  for k in $(seq 0 29); do
    r=$(same $O/$arm/b0/w$k $O/$arm/b1/w$k $O/$arm/b0/w$k/log.txt $O/$arm/b1/w$k/log.txt) && n=$((n + 1)) || { v=FAIL; say "G1 $arm w$k card 0 vs 1: $r"; }
  done
  surv=$(for k in $(seq 0 29); do grep -L EXTINCT $O/$arm/b0/w$k/log.txt; done | wc -l)
  say "G1 $arm: batch of 30 on card 0 vs card 1: $n of 30 worlds identical ($surv alive at 100k)"
  for k in $ALONE; do for dev in 0 1; do
    r=$(same $O/$arm/b0/w$k $O/$arm/a$dev/w$k $O/$arm/b0/w$k/log.txt $O/$arm/a$dev/w$k/log.txt) || v=FAIL
    say "G1 $arm w$k alone on card $dev vs in the batch (card 0): $r"
  done; done
done
say "G5 speed (batches of 30, 20 x 20, to 100k; while the other card ran the same):"
for arm in cpl dec; do for dev in 0 1; do say "  $arm card $dev: $(grep -o 'steps_per_s[[:space:]]*[0-9.]*' $O/$arm/b$dev/err.txt | head -n 1)"; done; done
say "G1 batch and card invariance: $v"
