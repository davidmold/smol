#!/bin/bash
# acceptance test 4 (PLAN4.md). Usage on aida: bash test4.sh OUTDIR REFDIR
set -u
O=$1; REF=$2; mkdir -p $O; cd $O
GPU=~/smol-gpu/target/release/smol-gpu; CPU=~/smol-gpu/target/release/smol
TRIM="$HOME/smenv/bin/python $HOME/smol-gpu/tools/trim_logs.py"
crash() {  # crash DIR RUNBIN RESBIN
  local d=$1 rb=$2 sb=$3; mkdir -p $d; cp $REF/run.conf $d/
  local ra=(); [ $rb = $GPU ] && ra=(--device 1)
  local sa=(); [ $sb = $GPU ] && sa=(--device 0)
  ( cd $d && exec $rb run run.conf "${ra[@]}" > out.txt 2> err.txt ) &
  local pid=$!; echo $pid > $d/pid
  until grep -q "^Step 170000 done" $d/out.txt 2>/dev/null; do sleep 0.2; kill -0 $pid 2>/dev/null || { echo died > $d/crash.txt; return; }; done
  kill -9 $pid; wait $pid 2>/dev/null; sleep 1
  [ -z "$(readlink /proc/$pid/exe 2>/dev/null)" ] || { echo "kill failed" > $d/crash.txt; return; }
  echo "killed at $(grep -c '^Step' $d/out.txt) progress lines" > $d/crash.txt
  (cd $d && $TRIM . 150000 >> crash.txt 2>&1 && $sb resume checkpoint_150000.txt.gz --nsteps 300000 "${sa[@]}" > out_res.txt 2>> err.txt; echo $? > status)
}
crash $O/gg $GPU $GPU
crash $O/cc $CPU $CPU &
crash $O/gc $GPU $CPU
crash $O/cg $CPU $GPU
wait; touch $O/DONE
