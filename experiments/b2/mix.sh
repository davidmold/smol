#!/bin/bash
# Gates for section 7's switches (docs/b2_vesicles.md: V_BREAK, V_MIGRATE, V_MIGRATE_FRAC), in
# the style of V0-V3s. Usage on aida: mix.sh OUTDIR (ONLY="m0 m1 m2 m3 m4" for a subset; m1 needs
# m0's runs, m3 m2's). Results: OUTDIR/mix.txt.
#   m0, defaults unchanged: V0 again with this build (VESICLES off == main), and VESICLES 1 with
#       no new switch (V1's V_SHUFFLE 0 and 1300 batches of 30, 100k) byte-identical to the gated
#       build's V1 outputs ($OLDV1, default ~/gpuruns/b2/final/v1).
#   m1, V_MIGRATE_FRAC 0 (V_MIGRATE 1300): the batch of 30 against m0's V_SHUFFLE 0 batch: every
#       file identical, but vesicles.tsv (its first 11 columns identical; breaks, swaps and skips
#       0) and the checkpoints (identical but for their CONFIG block).
#   m2, batch invariance and devices (as V1): V_BREAK 1300, V_MIGRATE 1300 at m 0.1 and 1; a
#       batch of 30 (Part B seeds k = 0..29) on each card, worlds k = 0, 11, 29 alone on each.
#   m3, resume and crash (as V2): each arm, H 9k, kill after 20k, to 27k, on the lowest k alive
#       at 100k in m2's batch (else the longest-lived).
#   m4, invariants and statistics (as V3/V3s, check_invariants.py): V_DEBUG 1, 8 x 8 grid, 5
#       seeds x 20k, V_BREAK 300, V_MIGRATE 300 at m 0.1 and 1.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/mix.txt; [ -n "${ONLY:-}" ] || : > $R
OLDV1=${OLDV1:-$HOME/gpuruns/b2/final/v1}; N4=${N4:-20000}; ALONE="0 11 29"
LOGS=("CKPTEVERY 50000" "GZIPLOGS 1" "SPECIESFORGET 1" "OFFSPRINGLOG 1" "COPYEVERY 1000" "LIVEEVERY 1000")
declare -A SET=([brk]="V_BREAK 1300" [m01]="V_MIGRATE 1300|V_MIGRATE_FRAC 0.1" [m1]="V_MIGRATE 1300|V_MIGRATE_FRAC 1"
                [m0]="V_MIGRATE 1300|V_MIGRATE_FRAC 0")
lines() { local IFS='|'; printf '%s\n' $1; }
say "MIX $(date -u +%F' '%T) $GPU"
batch() {  # DIR DEVICE: run DIR/w*/run.conf as one batch
  (cd $1 && $GPU run --device $2 w*/run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done); }
v=PASS

if run_gate m0; then
  B2DIR=$B2DIR bash $HERE/v0.sh $O/v0 > $O/v0.log 2>&1
  sed 's/^/  /' $O/v0/v0.txt | tee -a $R
  grep -q "branch == main: FAIL" $O/v0/v0.txt && v=FAIL
  for arm in s0 s1300; do for k in $(seq 0 29); do
    d=$O/m0/$arm/w$k; rm -rf $d; mkdir -p $d; cp $OLDV1/$arm/b0/w$k/run.conf $d/
  done; done
  batch $O/m0/s0 0 & batch $O/m0/s1300 1 & wait
  for arm in s0 s1300; do
    n=0
    for k in $(seq 0 29); do
      r=$(same $OLDV1/$arm/b0/w$k $O/m0/$arm/w$k $OLDV1/$arm/b0/w$k/log.txt $O/m0/$arm/w$k/log.txt) && n=$((n + 1)) || { v=FAIL; say "m0 $arm w$k: $r"; }
    done
    say "m0 VESICLES 1 $arm (no new switch), batch of 30: $n of 30 worlds identical to the gated build's V1"
  done
fi

if run_gate m1; then
  for k in $(seq 0 29); do
    d=$O/m1/w$k; rm -rf $d; mkdir -p $d; { cat $O/m0/s0/w$k/run.conf; lines "${SET[m0]}"; } > $d/run.conf
  done
  batch $O/m1 0
  n=0
  for k in $(seq 0 29); do
    a=$O/m0/s0/w$k; b=$O/m1/w$k; bad=
    [ "$(cat $b/status)" = 0 ] || bad="run failed"
    [ "$(outfiles $a)" = "$(outfiles $b)" ] || bad="$bad file sets differ"
    for f in $(outfiles $a); do
      case $f in
        vesicles.tsv) cmp -s $a/$f <(cut -f1-11 $b/$f) || bad="$bad vesicles.tsv(1-11)"
                      [ -z "$(awk -F'\t' 'NR > 1 && ($12 != 0 || $14 != 0 || $15 != 0)' $b/$f)" ] || bad="$bad vesicles.tsv(breaks/swaps/skips)" ;;
        checkpoint_*) cmp -s <(zcat $a/$f | awk '/^CONFIG /{n=$2; next} n>0{n--; next} 1') \
                             <(zcat $b/$f | awk '/^CONFIG /{n=$2; next} n>0{n--; next} 1') || bad="$bad $f" ;;
        *) cmp -s $a/$f $b/$f || bad="$bad $f" ;;
      esac
    done
    cmp -s <(mask $a/log.txt) <(mask $b/log.txt) || bad="$bad progress"
    [ -z "$bad" ] && n=$((n + 1)) || { v=FAIL; say "m1 w$k: DIFF$bad"; }
  done
  say "m1 V_MIGRATE_FRAC 0 == no migration: $n of 30 worlds identical (migration events counted: $(awk -F'\t' 'NR > 1 {s += $13} END {print s}' $O/m1/w0/vesicles.tsv) in w0)"
fi

if run_gate m2; then
  for arm in brk m01 m1; do
    for g in b0 b1; do for k in $(seq 0 29); do
      d=$O/m2/$arm/$g/w$k; rm -rf $d; mkdir -p $d; vconf $(seed $k) 100000 "${LOGS[@]}" "$(lines "${SET[$arm]}")" > $d/run.conf
    done; done
    for g in a0 a1; do for k in $ALONE; do
      d=$O/m2/$arm/$g/w$k; rm -rf $d; mkdir -p $d; cp $O/m2/$arm/b0/w$k/run.conf $d/
    done; done
  done
  card() {
    local dev=$1 arm k
    for arm in brk m01 m1; do
      batch $O/m2/$arm/b$dev $dev
      for k in $ALONE; do
        (cd $O/m2/$arm/a$dev/w$k && $GPU run --device $dev --log log.txt run.conf > out.txt 2> err.txt; echo $? > status) &
      done
      wait
    done; }
  card 0 & card 1 & wait
  for arm in brk m01 m1; do
    n=0
    for k in $(seq 0 29); do
      r=$(same $O/m2/$arm/b0/w$k $O/m2/$arm/b1/w$k $O/m2/$arm/b0/w$k/log.txt $O/m2/$arm/b1/w$k/log.txt) && n=$((n + 1)) || { v=FAIL; say "m2 $arm w$k card 0 vs 1: $r"; }
    done
    surv=$(for k in $(seq 0 29); do grep -L EXTINCT $O/m2/$arm/b0/w$k/log.txt; done | wc -l)
    say "m2 $arm (${SET[$arm]}): batch of 30 on card 0 vs card 1: $n of 30 worlds identical ($surv alive at 100k)"
    for k in $ALONE; do for dev in 0 1; do
      r=$(same $O/m2/$arm/b0/w$k $O/m2/$arm/a$dev/w$k $O/m2/$arm/b0/w$k/log.txt $O/m2/$arm/a$dev/w$k/log.txt) || v=FAIL
      say "m2 $arm w$k alone on card $dev vs in the batch (card 0): $r"
    done; done
  done
fi

if run_gate m3; then
  LOGS3=("KEEPCKPT 10" "GZIPLOGS 1" "COPYEVERY 1000" "LIVEEVERY 1000")
  crash() {  # DIR KILL_AFTER TRIM_TO END (as v2.sh)
    local d=$1 k=$2 c=$3 e=$4
    ( cd $d && exec $GPU run --device 1 run.conf > out.txt 2> err.txt ) &
    local pid=$!; echo $pid > $d/pid
    until grep -q "^Step $k done" $d/out.txt 2>/dev/null; do
      sleep 0.2; kill -0 $pid 2>/dev/null || { echo "ended before step $k" > $d/crash.txt; return; }
    done
    kill -9 $pid; wait $pid 2>/dev/null; sleep 1
    echo "killed after $(grep -c '^Step' $d/out.txt) progress lines" > $d/crash.txt
    (cd $d && $TRIM . $c >> crash.txt 2>&1 && $GPU resume checkpoint_$c.txt.gz --nsteps $e --device 1 > out_res.txt 2>> err.txt; echo $? > status)
  }
  h=9000; kk=20000
  for arm in brk m01 m1; do
    # the seed: lowest k alive at 100k in m2, else the longest-lived
    sk=$(for k in $(seq 0 29); do l=$O/m2/$arm/b0/w$k/log.txt; e=$(grep -m1 -o 'EXTINCT[^0-9]*[0-9]*' $l | grep -o '[0-9]*$'); echo "${e:-999999999} $k"; done | sort -k1,1nr -k2,2n | head -1 | cut -d' ' -f2)
    sd=$(seed $sk); d=$O/m3/$arm
    rm -rf $d; mkdir -p $d/straight $d/split $d/straight3 $d/crash
    vconf $sd $((2 * h)) "${LOGS3[@]}" "CKPTEVERY $h" "$(lines "${SET[$arm]}")" > $d/straight/run.conf
    cp $d/straight/run.conf $d/split/
    vconf $sd $((3 * h)) "${LOGS3[@]}" "CKPTEVERY $h" "$(lines "${SET[$arm]}")" > $d/straight3/run.conf
    cp $d/straight3/run.conf $d/crash/
    (cd $d/straight && $GPU run run.conf --device 0 > out.txt 2> err.txt; echo $? > status
     cd $d/straight3 && $GPU run run.conf --device 0 > out.txt 2> err.txt; echo $? > status) &
    (cd $d/split && $GPU run run.conf --nsteps $h --device 1 > out.txt 2> err.txt && $GPU resume checkpoint_$h.txt.gz --nsteps $((2 * h)) --device 1 >> out.txt 2>> err.txt; echo $? > status
     crash $d/crash $kk $((2 * h)) $((3 * h))) &
    wait
    e=$(grep -h -m1 "^EXTINCT" $d/straight3/out.txt)
    r=$(same $d/straight $d/split $d/straight/out.txt $d/split/out.txt decompressed) || v=FAIL
    say "m3 $arm (${SET[$arm]}, seed $sd) resume: $h + resume to $((2 * h)) vs straight: $r"
    if [ -n "$e" ]; then r="the straight run died out first ($e)"; v=FAIL
    elif [ "$(cat $d/crash/status 2>/dev/null)" = 0 ] && [ "$(cat $d/straight3/status)" = 0 ]; then
      r=$($HOME/smenv/bin/python $HERE/compare_crash.py $d/straight3 $d/crash $((2 * h))) || v=FAIL
    else r="RUN FAILED ($(head -1 $d/crash/crash.txt 2>/dev/null))"; v=FAIL; fi
    say "m3 $arm crash: $(head -1 $d/crash/crash.txt), trimmed to $((2 * h)) and resumed to $((3 * h)) vs straight: $r"
  done
fi

if run_gate m4; then
  declare -A SET4=([brk]="V_BREAK 300" [m01]="V_MIGRATE 300|V_MIGRATE_FRAC 0.1" [m1]="V_MIGRATE 300|V_MIGRATE_FRAC 1")
  for arm in brk m01 m1; do for k in 0 1 2 3 4; do
    d=$O/m4/$arm/w$k; rm -rf $d; mkdir -p $d
    vconf $(seed $k) $N4 "CKPTEVERY 5000" "COPYEVERY 1000" "VGRIDX 8" "VGRIDY 8" "V_DEBUG 1" "$(lines "${SET4[$arm]}")" > $d/run.conf
  done; done
  (batch $O/m4/brk 0; batch $O/m4/m1 0) & batch $O/m4/m01 1 & wait
  for arm in brk m01 m1; do
    [ "$(cat $O/m4/$arm/w0/status)" = 0 ] || { say "m4 $arm: RUN FAILED"; v=FAIL; continue; }
    say "m4 $arm: ${SET4[$arm]}"
    $HOME/smenv/bin/python $HERE/check_invariants.py $O/m4/$arm/w* > $O/m4/$arm/check.txt 2>&1 || v=FAIL
    sed 's/^/  /' $O/m4/$arm/check.txt | tee -a $R
  done
fi
say "MIX gates (${ONLY:-all}): $v"
