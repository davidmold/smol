#!/bin/bash
# acceptance tests 2 and 3 (PLAN23.md). Usage on aida: bash test23.sh OUTDIR
set -u
O=$1; mkdir -p $O; cd $O
GPU=~/smol-gpu/target/release/smol-gpu; CPU=~/smol-gpu/target/release/smol; TRIM="$HOME/smenv/bin/python $HOME/smol-gpu/tools/trim_logs.py"
BASE=~/smol-gpu/designs/base.conf; BB=~/smol/runs/partb/b1/big_b1
B1SET=("CELL_ENERGY 1" "LYSIS 2" "E_INIT 80" "E_MAX 80" "E_INFLUX 0.015" "E_DIFFUSE 0.05" "E_RETURN 0.85" "E_LYSIS 0.85" "E_MOL_MAX 80")
conf() { grep -v -E "^(NSTEPS|CKPTEVERY|RANDSEED)" $BASE; printf 'RANDSEED 21021\nNSTEPS 300000\nGZIPLOGS 1\nCOPYEVERY 1000\nCKPTEVERY 50000\nKEEPCKPT 3\nSNAPEVERY 10000\nPHASED 1\nTHREADS 1\n'; printf '%s\n' "${B1SET[@]}" "$@"; }
crash() {  # crash DIR BIN [ARGS...]: run until step 170000 shows, SIGKILL, trim, resume to 300k
  local d=$1 bin=$2; shift 2
  ( cd $d && exec "$bin" run run.conf "$@" > out.txt 2> err.txt ) &
  local pid=$!; echo $pid > $d/pid
  sleep 2; kill -0 $pid 2>/dev/null || { echo "did not start" > $d/crash.txt; return; }
  until grep -q "^Step 170000 done" $d/out.txt 2>/dev/null; do sleep 0.2; done
  kill -9 $pid; wait $pid 2>/dev/null; sleep 1
  [ "$(readlink /proc/$pid/exe 2>/dev/null)" = "" ] || { echo "kill failed" >> $d/crash.txt; return; }
  echo "killed at $(grep -c '^Step' $d/out.txt) progress lines" > $d/crash.txt
  (cd $d && $TRIM . 150000 >> crash.txt 2>&1 && "$bin" resume checkpoint_150000.txt.gz --nsteps 300000 "$@" > out_res.txt 2>> err.txt; echo $? > status)
}
if [ "${ONLY:-}" != t3 ]; then
# test 2
for side in cpu gpu; do mkdir -p t2/$side; cp $BB/checkpoint_10000000.txt.gz $BB/species.tsv.gz t2/$side/; done
(cd t2/cpu && $CPU resume checkpoint_10000000.txt.gz --nsteps 10200000 --set PHASED=1 --set THREADS=8 > out.txt 2> err.txt; echo $? > status) &
(cd t2/gpu && $GPU resume checkpoint_10000000.txt.gz --nsteps 10200000 --set PHASED=1 --set THREADS=8 --device 0 > out.txt 2> err.txt; echo $? > status) &
fi
# test 3
mkdir -p t3a/S t3a/K t3b/gpu t3b/cpu
conf > t3a/S/run.conf; conf > t3a/K/run.conf
conf "SPECIESFORGET 1" "OFFSPRINGLOG 1" > t3b/gpu/run.conf; cp t3b/gpu/run.conf t3b/cpu/run.conf
(cd t3a/S && $GPU run run.conf --device 1 > out.txt 2> err.txt; echo $? > status)
crash $O/t3a/K $GPU --device 1
crash $O/t3b/gpu $GPU --device 1 &
crash $O/t3b/cpu "$CPU" &
wait
touch $O/ALL.DONE
