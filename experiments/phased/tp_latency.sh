#!/bin/bash
# Single-run latency (PLAN_transplant.md): one transplant (M1 into pr0x/seed29029, replicate 0)
# run alone, current update and PHASED 1 with THREADS 1, 2, 4, 8. Usage: tp_latency.sh OUTDIR
set -u
O=$1; S=~/smol-src; BIN=$S/target/release/smol; ED="python3 $S/tools/ckpt_edit.py"
M1=$(python3 -c "import json; print(json.load(open('$S/experiments/processive/seqs.json'))['M1'])")
mkdir -p -- "$O" && cd -- "$O" || exit 2
printf "variant\tseconds\tsteps\tsteps_per_s\n" > latency.tsv
for v in current t1 t2 t4 t8; do
  d=$v; rm -rf $d
  x=""; [ $v != current ] && x="--set PHASED 1 --set THREADS ${v#t}"
  $ED ${SRC:-~/smol/runs/pr0x}/seed29029 checkpoint_2500000.txt.gz $d --rng-seed 1 --set NSTEPS 2800000 --set GZIPLOGS 1 \
      --set CKPTEVERY 50000 --set CKPTKEEPEVERY 100000 $x --region 60,64,48,52 --clear --add "$M1" 20 > /dev/null || exit 1
  t=$(date +%s.%N); (cd $d && $BIN resume checkpoint_2500000.txt.gz --reseed 9100 > log.txt 2>&1) || { echo "$v FAILED"; exit 1; }
  s=$(echo "$(date +%s.%N) - $t" | bc)
  printf "%s\t%.1f\t300000\t%.0f\n" $v $s $(echo "300000 / $s" | bc -l) | tee -a latency.tsv
done
