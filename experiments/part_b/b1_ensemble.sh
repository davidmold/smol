#!/bin/bash
# B1 ensemble (B1_ENSEMBLE_PLAN.md). Usage on aida: bash b1_ensemble.sh OUTDIR
O=$1; mkdir -p $O; GPU=~/smol-gpu/target/release/smol-gpu; SRC=~/smol/runs/partb/b1/b1/s21021/run.conf
mk() { local s=$1 d=$O/s$1; mkdir -p $d
  grep -v -E "^(RANDSEED|NSTEPS|PHASED|THREADS)" $SRC > $d/run.conf; printf 'RANDSEED %s\nNSTEPS 10000000\nPHASED 1\nTHREADS 1\n' $s >> $d/run.conf; }
A=(); B=()
for k in $(seq 30 157); do s=$((18018 + 1001 * k)); mk $s; if [ $k -le 93 ]; then A+=($O/s$s/run.conf); else B+=($O/s$s/run.conf); fi; done
( $GPU run "${A[@]}" --device 0 --drain ${DRAIN:-100} --log out.txt > $O/batchA.stdout 2> $O/batchA.stderr; touch $O/A.DONE ) &
( $GPU run "${B[@]}" --device 1 --drain ${DRAIN:-100} --log out.txt > $O/batchB.stdout 2> $O/batchB.stderr; touch $O/B.DONE ) &
wait
