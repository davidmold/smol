#!/bin/bash
# Gate G4 (docs/b2b_durability.md section 3): survival, no grid. Per table (V_DECAY_CHEM_SEED 1,
# 2, 3; V_DECAY_CHEM 10), coupled and decoupled, 10 worlds (Part B seeds k = 0..9) to 500k at
# V_DECAY 0.0005, 20 x 20, V_CAP 40: >= 8 of 10 alive in every arm. A table with an arm below 8 is
# rerun once, all its arms, at V_DECAY 0.0004; if that fails too: stop and report. Logs: GZIPLOGS,
# SPECIESFORGET, COPYEVERY 1000, CKPTEVERY 100k, V_DIVLOG 1. Analysis (g4.py): survival, w_seed
# per table, w_v over time (vesicles.tsv), median division interval (V_DIVLOG, 400k-500k).
# Usage on aida: g4.sh OUTDIR. Results: OUTDIR/g4.txt.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/g4.txt; : > $R
LOGS=("CKPTEVERY 100000" "GZIPLOGS 1" "SPECIESFORGET 1" "COPYEVERY 1000" "V_DIVLOG 1" "V_CAP 40")
say "G4 $(date -u +%F' '%T) $GPU"
batch() { (cd $1 && $GPU run --device $2 w*/run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done); }
setup() {  # DIR VDECAY TABLE DECOUPLE
  for k in $(seq 0 9); do d=$1/w$k; rm -rf $d; mkdir -p $d; vconf $(seed $k) 500000 "${LOGS[@]}" "V_DECAY $2" "$(chem $3 $4)" > $d/run.conf; done; }
alive() { for k in $(seq 0 9); do grep -L EXTINCT $1/w$k/log.txt; done | wc -l; }
for t in 1 2 3; do for a in cpl dec; do dc=0; [ $a = dec ] && dc=1; setup $O/vd0.0005/t$t/$a 0.0005 $t $dc; done; done
(batch $O/vd0.0005/t1/cpl 0 & batch $O/vd0.0005/t1/dec 0 & batch $O/vd0.0005/t2/cpl 0 & wait) &
(batch $O/vd0.0005/t2/dec 1 & batch $O/vd0.0005/t3/cpl 1 & batch $O/vd0.0005/t3/dec 1 & wait) &
wait
v=PASS; redo=""
for t in 1 2 3; do
  ok=1
  for a in cpl dec; do n=$(alive $O/vd0.0005/t$t/$a); say "G4 V_DECAY 0.0005 table $t $a: $n/10 alive at 500k"; [ $n -ge 8 ] || ok=0; done
  [ $ok = 1 ] || redo="$redo $t"
done
for t in $redo; do
  say "G4 table $t: an arm below 8/10 at 0.0005: rerun at V_DECAY 0.0004"
  for a in cpl dec; do dc=0; [ $a = dec ] && dc=1; setup $O/vd0.0004/t$t/$a 0.0004 $t $dc; done
  batch $O/vd0.0004/t$t/cpl 0 & batch $O/vd0.0004/t$t/dec 1 & wait
  for a in cpl dec; do n=$(alive $O/vd0.0004/t$t/$a); say "G4 V_DECAY 0.0004 table $t $a: $n/10 alive at 500k"; [ $n -ge 8 ] || v="FAIL (stop and report)"; done
done
$PY $HERE/g4.py $O >> $R 2>&1
say "G4 survival: $v"
