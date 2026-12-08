#!/bin/bash
# Gate G2 (docs/b2b_durability.md section 3, as B2a's V2): exact resume and kill -9 recovery,
# coupled and decoupled (V_DECAY_CHEM 10, table 1, V_DECAY 0.0005), seed k = 1: H (50k) + resume to
# 2H against the straight run to 2H (every file, gzip logs decompressed, and the progress lines);
# a run to 3H killed after step K (120k), trimmed to 2H and resumed to 3H against the straight run
# (compare_crash.py). Logs: KEEPCKPT 10, GZIPLOGS, COPYEVERY 1000, LIVEEVERY 1000, V_DIVLOG 1 (no
# SPECIESFORGET or OFFSPRINGLOG: not resume-exact, B2a findings 40). Plus fillers: from G1's
# coupled world k = 0 at 50k ($G1, default OUTDIR/../g1), 20% of molecules replaced by AA with
# --filler-weight keep and 5% with 0.5; resumed 25k + 25k against straight to 50k more.
# Usage on aida: g2.sh OUTDIR. Results: OUTDIR/g2.txt.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/g2.txt; : > $R
G1=${G1:-$O/../g1}
LOGS=("KEEPCKPT 10" "GZIPLOGS 1" "COPYEVERY 1000" "LIVEEVERY 1000" "V_DIVLOG 1" "V_DECAY 0.0005")
say "G2 $(date -u +%F' '%T) $GPU"
crash() {  # DIR KILL_AFTER TRIM_TO END DEVICE (as B2a's v2.sh)
  local d=$1 k=$2 c=$3 e=$4 dev=$5
  ( cd $d && exec $GPU run --device $dev run.conf > out.txt 2> err.txt ) &
  local pid=$!; echo $pid > $d/pid
  until grep -q "^Step $k done" $d/out.txt 2>/dev/null; do
    sleep 0.2; kill -0 $pid 2>/dev/null || { echo "ended before step $k" > $d/crash.txt; return; }
  done
  kill -9 $pid; wait $pid 2>/dev/null; sleep 1
  echo "killed after $(grep -c '^Step' $d/out.txt) progress lines" > $d/crash.txt
  (cd $d && $TRIM . $c >> crash.txt 2>&1 && $GPU resume checkpoint_$c.txt.gz --nsteps $e --device $dev > out_res.txt 2>> err.txt; echo $? > status)
}
v=PASS
arm() {  # NAME DECOUPLE DEVICE
  local a=$1 dc=$2 dev=$3 h=50000 k=120000 d=$O/$1 sd=$(seed 1)
  rm -rf $d; mkdir -p $d/straight $d/split $d/straight3 $d/crash
  vconf $sd $((2 * h)) "${LOGS[@]}" "CKPTEVERY $h" "$(chem 1 $dc)" > $d/straight/run.conf
  cp $d/straight/run.conf $d/split/
  vconf $sd $((3 * h)) "${LOGS[@]}" "CKPTEVERY $h" "$(chem 1 $dc)" > $d/straight3/run.conf
  cp $d/straight3/run.conf $d/crash/
  (cd $d/straight && $GPU run run.conf --device $dev > out.txt 2> err.txt; echo $? > status
   cd $d/straight3 && $GPU run run.conf --device $dev > out.txt 2> err.txt; echo $? > status
   cd $d/split && $GPU run run.conf --nsteps $h --device $dev > out.txt 2> err.txt && $GPU resume checkpoint_$h.txt.gz --nsteps $((2 * h)) --device $dev >> out.txt 2>> err.txt; echo $? > status
   crash $d/crash $k $((2 * h)) $((3 * h)) $dev)
}
arm cpl 0 0 & arm dec 1 1 & wait
for a in cpl dec; do
  d=$O/$a
  r=$(same $d/straight $d/split $d/straight/out.txt $d/split/out.txt decompressed) || v=FAIL
  say "G2 $a resume: 50k + resume to 100k vs straight: $r"
  e=$(grep -h -m1 "^EXTINCT" $d/straight3/out.txt)
  if [ -n "$e" ]; then r="the straight run died out first ($e)"; v=FAIL
  elif [ "$(cat $d/crash/status 2>/dev/null)" = 0 ] && [ "$(cat $d/straight3/status)" = 0 ]; then
    r=$($PY $B2DIR/experiments/b2/compare_crash.py $d/straight3 $d/crash 100000) || v=FAIL
  else r="RUN FAILED ($(head -1 $d/crash/crash.txt 2>/dev/null))"; v=FAIL; fi
  say "G2 $a crash: $(head -1 $d/crash/crash.txt), trimmed to 100k and resumed to 150k vs straight: $r"
done
# fillers through resume: from the coupled straight run's 50k checkpoint (this gate's logs: no
# SPECIESFORGET), 20% of free molecules replaced by AA with --filler-weight keep and 5% with 0.5;
# straight 4k against 2k + resume 2k (checkpoints every 2k, while most fillers are still alive)
F=$O/fill; rm -rf $F; mkdir -p $F
CK=$O/cpl/straight/checkpoint_50000.txt.gz
zcat $CK | awk 'BEGIN {srand(7)} /^MOLS /{m=1; next} m && NF>5 && $6=="F" {r=rand(); if (r < 0.2) print $2, $3 > "'$F'/keep.txt"; else if (r < 0.25) print $2, $3 > "'$F'/w05.txt"}'
$GPU knockout $CK $F/k1 $F/keep.txt --filler AA --filler-weight keep 2> $F/k1.err
$GPU knockout $F/k1/checkpoint_50000.txt.gz $F/k2 $F/w05.txt --filler AA --filler-weight 0.5 2> $F/k2.err
say "G2 fillers: $(cut -c1-80 $F/k1.err); $(cut -c1-80 $F/k2.err)"
mkdir -p $F/straight $F/split
for x in straight split; do cp $F/k2/checkpoint_50000.txt.gz $F/$x/; done
(cd $F/straight && $GPU resume checkpoint_50000.txt.gz --nsteps 54000 --set CKPTEVERY=2000 --device 0 > out.txt 2> err.txt; echo $? > status)
(cd $F/split && $GPU resume checkpoint_50000.txt.gz --nsteps 52000 --set CKPTEVERY=2000 --device 0 > out.txt 2> err.txt && $GPU resume checkpoint_52000.txt.gz --nsteps 54000 --device 0 >> out.txt 2>> err.txt; echo $? > status)
# Resuming a checkpoint copied into a directory without its run's species log gives a resumed
# run different species ids (one extra id) from the straight run, with identical dynamics: main's
# build does the same on a B2a world (results.txt, G2). So here: every file but the species-id
# logs identical, and the checkpoints identical with species ids blanked, w= lines included.
r="identical"
for f in vesicles.tsv divlog.tsv.gz vesmembers.tsv.gz decay_weights.tsv; do cmp -s <(zcat -f $F/straight/$f) <(zcat -f $F/split/$f) || { r="DIFF $f"; v=FAIL; }; done
for st in 52000 54000; do
  blank() { zcat $1 | awk '{$4=""; if ($6=="A") {$8=""; $9=""}; print}' | grep -v NEXTSPECIES; }
  cmp -s <(blank $F/straight/checkpoint_$st.txt.gz) <(blank $F/split/checkpoint_$st.txt.gz) || { r="DIFF checkpoint_$st (species ids blanked)"; v=FAIL; }
done
n0=$(zcat $F/k2/checkpoint_50000.txt.gz | grep -c " w="); n2=$(zcat $F/split/checkpoint_52000.txt.gz | grep -c " w="); n4=$(zcat $F/straight/checkpoint_54000.txt.gz | grep -c " w=")
say "G2 fillers (keep and 0.5 weights) 2k + resume to 4k vs straight: $r (vesicles.tsv, divlog, vesmembers, checkpoints with species ids blanked, w= lines included); molecules with an override: $n0 at the knockout, $n2 at +2k, $n4 at +4k"
say "G2 resume and crash recovery: $v"
