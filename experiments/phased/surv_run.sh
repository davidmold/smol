#!/bin/bash
# PHASED early-survival runs (experiments/phased/PLAN_survival.md). Usage: surv_run.sh OUTDIR [PARALLEL]
# Seeds k = 30..99 (RANDSEED 18018 + 1001 k), 500k steps, arms current (PHASED off) and phased
# (PHASED 1, THREADS 1), interleaved, PARALLEL at a time (default 10).
O=$1; P=${2:-10}; NEW=~/smol-phased/target/release/smol; BASE=~/smol-phased/designs/base.conf
common="GZIPLOGS 1\nCKPTEVERY 500000\nKEEPCKPT 1\nSNAPEVERY 10000\n"
export NEW; mkdir -p $O
for k in $(seq 30 99); do s=$((18018 + 1001 * k))
  for arm in current phased; do d=$O/$arm/s$s; mkdir -p $d
    x=""; [ $arm = phased ] && x="PHASED 1\nTHREADS 1\n"
    { grep -v -E "^(NSTEPS|RANDSEED|CKPTEVERY|SNAPEVERY)" $BASE; printf "NSTEPS 500000\nRANDSEED $s\n${common}${x}"; } > $d/run.conf
    echo $d; done; done > $O/jobs.txt
cat $O/jobs.txt | xargs -P $P -I{} bash -c 'cd {} && [ -f DONE ] || { $NEW run run.conf > out.txt 2>&1 && touch DONE; }'
# DONE only after a clean exit; all.done once every job has been tried (check the DONE files)
touch $O/all.done
