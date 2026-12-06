#!/bin/bash
# acceptance test 1 (PLAN.md): rerun the PHASED validation runs on the GPU, two batches, one per card.
set -e
B=~/smol-gpu/target/release/smol-gpu; R=~/smol/runs/phased; O=~/smol/runs/gpu/accept
for set in val surv; do
  src=$R/$set; [ $set = surv ] && src=$R/surv/phased
  for d in $src/s*; do s=$(basename $d); mkdir -p $O/$set/$s; cp $d/run.conf $O/$set/$s/run.conf; done
done
cd $O
( /usr/bin/time -f "val wall %e s" $B run val/s*/run.conf --device 0 --log out.txt > val.stdout 2> val.stderr; touch val.DONE ) &
( /usr/bin/time -f "surv wall %e s" $B run surv/s*/run.conf --device 1 --log out.txt > surv.stdout 2> surv.stderr; touch surv.DONE ) &
wait
