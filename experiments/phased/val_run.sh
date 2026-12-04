#!/bin/bash
# PHASED validation runs (experiments/phased/PLAN.md). Usage: val_run.sh OUTDIR [PARALLEL]
# 30 seeds of designs/base.conf with PHASED 1 to 2M, PARALLEL runs at a time (default 10, each
# with THREADS 1: the output does not depend on it). The base arm to compare with is ~/smol/runs/partb/b1/base.
O=$1; P=${2:-10}; NEW=~/smol-phased/target/release/smol; BASE=~/smol-phased/designs/base.conf
common="SPECIESFORGET 1\nOFFSPRINGLOG 1\nGZIPLOGS 1\nCOPYEVERY 1000\nCKPTEVERY 100000\nKEEPCKPT 3\nCKPTKEEPEVERY 100000\n"
export NEW; mkdir -p $O
for k in $(seq 0 29); do s=$((18018 + 1001 * k)); d=$O/s$s; mkdir -p $d
  { grep -v -E "^(NSTEPS|RANDSEED|CKPTEVERY)" $BASE; printf "NSTEPS 2000000\nRANDSEED $s\n${common}PHASED 1\nTHREADS 1\n"; } > $d/run.conf
  echo $d; done > $O/jobs.txt
cat $O/jobs.txt | xargs -P $P -I{} bash -c 'cd {} && [ -f DONE ] || { $NEW run run.conf > out.txt 2>&1 && touch DONE; }'
# DONE only after a clean exit; all.done once every job has been tried (check the DONE files)
touch $O/all.done
