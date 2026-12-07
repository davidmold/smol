#!/bin/bash
# Gate G3 (docs/b2b_durability.md section 3): invariants and statistics, from V_DEBUG logs read by
# check_b2b.py (written from the spec). (a) Coupled and (b) decoupled: 5 worlds each (Part B seeds
# k = 0..4), 8 x 8, V_DECAY_CHEM 10 (table 1), V_DECAY 0.0005, 20k steps, a batch of 5 per arm.
# (c) Fillers: an 8 x 8 coupled world (k = 0) run to 30k without V_DEBUG; at 30k 25% of its
# molecules replaced by AA with --filler-weight keep, 10% with 0.3 and 10% with 3.0 (disjoint, at
# random); the expected override of every filler computed here independently (keep: the replaced
# molecule's strand weight in the spec's table, as f32; W: f32(W)) and checked against the
# knockout checkpoint; then resumed with V_DEBUG 1 and migration (V_MIGRATE 100, V_MIGRATE_FRAC
# 0.05) 3k steps and resumed again 3k more, and the whole log checked with --fillers.
# Usage on aida: g3.sh OUTDIR. Results: OUTDIR/g3.txt.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/g3.txt; : > $R
N=${N:-20000}
say "G3 $(date -u +%F' '%T) $GPU"
for arm in cpl dec; do
  dc=0; [ $arm = dec ] && dc=1
  for k in 0 1 2 3 4; do
    d=$O/$arm/w$k; rm -rf $d; mkdir -p $d
    vconf $(seed $k) $N "CKPTEVERY 5000" "COPYEVERY 1000" "VGRIDX 8" "VGRIDY 8" "V_DECAY 0.0005" "V_DEBUG 1" "$(chem 1 $dc)" > $d/run.conf
  done
done
F=$O/fill; rm -rf $F; mkdir -p $F/base
vconf $(seed 0) 30000 "CKPTEVERY 10000" "COPYEVERY 1000" "VGRIDX 8" "VGRIDY 8" "V_DECAY 0.0005" "$(chem 1 0)" > $F/base/run.conf
(cd $O/cpl && $GPU run --device 0 w*/run.conf > out.txt 2> err.txt; echo $? > status) &
(cd $O/dec && $GPU run --device 1 w*/run.conf > out.txt 2> err.txt; echo $? > status) &
(cd $F/base && $GPU run --device 0 --log log.txt run.conf > out.txt 2> err.txt; echo $? > status)
CK=$F/base/checkpoint_30000.txt.gz
zcat $CK | awk 'BEGIN {srand(11)} /^MOLS /{m=1; next} m && NF>5 && $6=="F" {r=rand(); if (r < 0.25) print $2, $3 > "'$F'/keep.txt"; else if (r < 0.35) print $2, $3 > "'$F'/w03.txt"; else if (r < 0.45) print $2, $3 > "'$F'/w30.txt"}'
$GPU knockout $CK $F/k1 $F/keep.txt --filler AA --filler-weight keep 2> $F/k.err
$GPU knockout $F/k1/checkpoint_30000.txt.gz $F/k2 $F/w03.txt --filler AA --filler-weight 0.3 2>> $F/k.err
$GPU knockout $F/k2/checkpoint_30000.txt.gz $F/k3 $F/w30.txt --filler AA --filler-weight 3.0 2>> $F/k.err
# expected overrides, independently (fill_expected.py: the spec's table, the original strands, f32)
$PY $HERE/fill_expected.py $CK $F/k3/checkpoint_30000.txt.gz $F/keep.txt $F/w03.txt $F/w30.txt $F/base/run.conf > $F/expected.tsv 2> $F/expected.err || { say "G3 fillers: expected overrides do not match the knockout checkpoint: $(head -3 $F/expected.err)"; }
say "G3 fillers: $(tail -n 1 $F/expected.err)"
mkdir -p $F/run; cp $F/k3/checkpoint_30000.txt.gz $F/run/; cp $F/base/run.conf $F/run/run.conf   # (for the checker: the settings)
(cd $F/run && $GPU resume checkpoint_30000.txt.gz --steps 3000 --set V_DEBUG=1 --set V_MIGRATE=100 --set V_MIGRATE_FRAC=0.05 --set CKPTEVERY=3000 --log log.txt --device 0 > out.txt 2> err.txt \
  && $GPU resume checkpoint_33000.txt.gz --steps 3000 --log log.txt --device 0 >> out.txt 2>> err.txt; echo $? > status)
wait
v=PASS
for arm in cpl dec; do
  [ "$(cat $O/$arm/status)" = 0 ] || { say "G3 $arm: RUN FAILED"; v=FAIL; continue; }
  say "G3 $arm:"
  $PY $HERE/check_b2b.py $O/$arm/w* > $O/$arm/check.txt 2>&1 || v=FAIL
  sed 's/^/  /' $O/$arm/check.txt | tee -a $R
done
[ "$(cat $F/run/status)" = 0 ] || { say "G3 fillers: RUN FAILED"; v=FAIL; }
say "G3 fillers (keep, 0.3, 3.0; divisions, migration, resume):"
$PY $HERE/check_b2b.py --fillers $F/expected.tsv $F/run > $F/check.txt 2>&1 || v=FAIL
sed 's/^/  /' $F/check.txt | tee -a $R
say "G3 invariants and statistics: $v"
