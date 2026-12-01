#!/bin/bash
# B1 Stage 1 (experiments/part_b/B1_PLAN.md). Usage: b1_stage1.sh OUTDIR small|big
# small: 3 arms x 30 seeds to 2M, then the first 10 seeds per arm alive at 2M continued to 10M.
# big:   one 400x300 world per energy arm (RANDSEED 19019) to 10M.
O=$1; MODE=$2; NEW=~/smol-src/target/release/smol; BASE=~/smol-src/designs/base.conf
ENERGY="CELL_ENERGY 1\nE_INIT 80\nE_MAX 80\nE_INFLUX 0.015\nE_DIFFUSE 0.05\nE_RETURN 0.85\nE_LYSIS 0.85\nE_MOL_MAX 80\n"
armkeys() { case $1 in base) printf "";; energy) printf "$ENERGY";; b1) printf "${ENERGY}LYSIS 2\n";; esac; }
common="SPECIESFORGET 1\nOFFSPRINGLOG 1\nGZIPLOGS 1\nCOPYEVERY 1000\nCKPTEVERY 100000\nKEEPCKPT 3\nCKPTKEEPEVERY 100000\n"
export NEW O
if [ $MODE = small ]; then
  for arm in base energy b1; do for k in $(seq 0 29); do s=$((18018 + 1001 * k)); d=$O/$arm/s$s; mkdir -p $d
    { grep -v -E "^(NSTEPS|RANDSEED|CKPTEVERY)" $BASE; printf "NSTEPS 2000000\nRANDSEED $s\n$common"; armkeys $arm; } > $d/run.conf
    echo $d; done; done > $O/small_jobs.txt
  cat $O/small_jobs.txt | xargs -P 10 -I{} bash -c 'cd {} && [ -f DONE ] || { $NEW run run.conf > out.txt 2>&1; touch DONE; }'
  touch $O/small_2M.done
  for arm in base energy b1; do n=0; for k in $(seq 0 29); do s=$((18018 + 1001 * k)); d=$O/$arm/s$s
    if ! grep -q EXTINCT $d/out.txt && [ $n -lt 10 ]; then echo $d; n=$((n + 1)); fi; done; done > $O/long_jobs.txt
  cat $O/long_jobs.txt | xargs -P 10 -I{} bash -c 'cd {} && [ -f DONE10M ] || { $NEW resume checkpoint_2000000.txt.gz --nsteps 10000000 >> out.txt 2>&1; touch DONE10M; }'
  touch $O/small_10M.done
else
  for arm in energy b1; do d=$O/big_$arm; mkdir -p $d
    { grep -v -E "^(NSTEPS|RANDSEED|CKPTEVERY|GRIDX|GRIDY|GRIDPOS)" $BASE | grep -v "^AGENT"
      printf "GRIDX 400\nGRIDY 300\nNSTEPS 10000000\nRANDSEED 19019\nLIVEEVERY 10000\n$common"; armkeys $arm
      grep "^AGENT" $BASE; grep "^GRIDPOS" $BASE | awk '{print "GRIDPOS\t" $2+135 "\t" $3+100}'; } > $d/run.conf
    (cd $d && setsid nohup $NEW run run.conf > out.txt 2>&1 < /dev/null &)
  done
fi
