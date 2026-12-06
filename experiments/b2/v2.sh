#!/bin/bash
# Gate V2 (docs/b2_vesicles.md section 5): exact resume and crash recovery, VESICLES 1.
# Logs: GZIPLOGS, COPYEVERY 1000, LIVEEVERY 1000, KEEPCKPT 10 (no SPECIESFORGET or OFFSPRINGLOG:
# their resume is not byte-exact, findings 40).
#   resume: to H (--nsteps H) then resumed to 2H, against the straight run to 2H: every file
#     identical (gzip logs decompressed: their members split where the run stopped) and the
#     progress lines (steps/s masked)
#   crash: a run to 3H killed (kill -9) once it has printed step K, its logs trimmed to
#     checkpoint 2H (tools/trim_logs.py) and resumed from it to 3H, against the straight run to 3H
#     (compare_crash.py; as experiments/gpu/accept test 4)
# Arms: V_SHUFFLE 0, seed $SEED0 (default Part B k = 1), H 50k, K 120k (CKPTEVERY 50k); and
# V_SHUFFLE $SHUF (default 1300), seed $SEEDS (default k = 5, 23023), H 9k, K 20k (CKPTEVERY 9k):
# shuffled 20 x 20 worlds die out at about 20-45k, so that arm runs to 27k (the seed must live
# that long: k = 5 lived longest in V1's V_SHUFFLE 1300 arm, to 28529).
# Straight runs on card 0, the others on card 1. Usage on aida: v2.sh OUTDIR. Results: OUTDIR/v2.txt.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/v2.txt; : > $R
SHUF=${SHUF:-1300}; SEED0=${SEED0:-$(seed 1)}; SEEDS=${SEEDS:-$(seed 5)}
LOGS=("KEEPCKPT 10" "GZIPLOGS 1" "COPYEVERY 1000" "LIVEEVERY 1000")
say "V2 $(date -u +%F' '%T) $GPU"
crash() {  # DIR KILL_AFTER TRIM_TO END: run, kill -9 after step KILL_AFTER, trim, resume to END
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
arm() {  # NAME SHUFFLE SEED H KILL
  local a=$1 sh=$2 sd=$3 h=$4 k=$5 d=$O/$1
  rm -rf $d; mkdir -p $d/straight $d/split $d/straight3 $d/crash
  vconf $sd $((2 * h)) "${LOGS[@]}" "CKPTEVERY $h" "V_SHUFFLE $sh" > $d/straight/run.conf
  cp $d/straight/run.conf $d/split/
  vconf $sd $((3 * h)) "${LOGS[@]}" "CKPTEVERY $h" "V_SHUFFLE $sh" > $d/straight3/run.conf
  cp $d/straight3/run.conf $d/crash/
  (cd $d/straight && $GPU run run.conf --device 0 > out.txt 2> err.txt; echo $? > status
   cd $d/straight3 && $GPU run run.conf --device 0 > out.txt 2> err.txt; echo $? > status) &
  (cd $d/split && $GPU run run.conf --nsteps $h --device 1 > out.txt 2> err.txt && $GPU resume checkpoint_$h.txt.gz --nsteps $((2 * h)) --device 1 >> out.txt 2>> err.txt; echo $? > status
   crash $d/crash $k $((2 * h)) $((3 * h))) &
  wait
  local e=$(grep -h -m1 "^EXTINCT" $d/straight3/out.txt) r
  r=$(same $d/straight $d/split $d/straight/out.txt $d/split/out.txt decompressed) || v=FAIL
  say "V2 $a (V_SHUFFLE $sh, seed $sd) resume: $h + resume to $((2 * h)) vs straight: $r"
  if [ -n "$e" ]; then r="the straight run died out first ($e)"; v=FAIL
  elif [ "$(cat $d/crash/status 2>/dev/null)" = 0 ] && [ "$(cat $d/straight3/status)" = 0 ]; then
    r=$($HOME/smenv/bin/python $HERE/compare_crash.py $d/straight3 $d/crash $((2 * h))) || v=FAIL
  else r="RUN FAILED ($(head -1 $d/crash/crash.txt 2>/dev/null))"; v=FAIL; fi
  say "V2 $a crash: $(head -1 $d/crash/crash.txt), trimmed to $((2 * h)) and resumed to $((3 * h)) vs straight: $r"
}
v=PASS
arm s0 0 $SEED0 50000 120000
arm s$SHUF $SHUF $SEEDS 9000 20000
say "V2 resume and crash recovery: $v"
