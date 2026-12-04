#!/bin/bash
# PHASED gate P5 (speed; a report, not pass/fail). Usage: p5_speed.sh OUTDIR [STEPS]
# Resumes copies of two big 400x300 worlds for STEPS steps (default 2000) at PHASED 0 and at
# PHASED 1 with THREADS 1, 2, 4, 8, one run at a time. Step time = wall time of the run minus
# wall time of a 0-step resume (load + final checkpoint), from the same copy.
set -u
NEW=${NEW:-~/smol-phased/target/release/smol}; O=$1; N=${2:-2000}
declare -A CK=(
  [classic]=~/smol/runs/big/classic_400x300/checkpoint_9800000.txt.gz
  [big_b1]=~/smol/runs/partb/b1/big_b1/checkpoint_8100000.txt.gz
)
mkdir -p $O; cd $O
wall() { local t0=$(date +%s.%N); "$@" > /dev/null 2>&1; echo "$(date +%s.%N) - $t0" | bc; }
printf "world\tmode\tsteps\tseconds\tsteps_per_s\tmols_end\n" > p5.tsv
for w in classic big_b1; do
  ck=${CK[$w]}; step=$(zcat $ck | sed -n 2p | cut -d' ' -f2); end=$((step + N))
  for mode in p0 t1 t2 t4 t8; do
    if [ $mode = p0 ]; then set_="--set PHASED=0"; else set_="--set PHASED=1 --set THREADS=${mode#t}"; fi
    d=$w/$mode; rm -rf $d; mkdir -p $d/zero; cp $ck $d/; cp $ck $d/zero/
    # no live view or checkpoints during the timed steps
    extra="--set LIVEEVERY=0 --set CKPTEVERY=100000000"
    t0=$(cd $d/zero && wall $NEW resume $(basename $ck) --nsteps $step $set_ $extra)
    t=$(cd $d && wall $NEW resume $(basename $ck) --nsteps $end $set_ $extra)
    mols=$(zcat $d/checkpoint_$end.txt.gz | grep -m1 ^MOLS | cut -d' ' -f2)
    s=$(echo "$t - $t0" | bc); r=$(echo "$N / $s" | bc -l)
    printf "%s\t%s\t%d\t%.2f\t%.1f\t%s\n" $w $mode $N $s $r $mols | tee -a p5.tsv
    rm -f $d/*.gz $d/zero/*.gz
  done
done
