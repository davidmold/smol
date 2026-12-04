#!/bin/bash
# Quick speed check between changes (not a gate): big world 9.8M, N steps (default 3000), logging
# off; and the 64 small worlds of batch64.txt, N/4 steps, their own logging. Prints the binary's
# own loop timings. Usage: quick_bench.sh OUTDIR [N]. Nothing else may be running.
set -u
GPU=${GPU:-~/smol-gpu/target/release/smol-gpu}
BIG=${BIG:-~/smol/runs/big/classic_400x300/checkpoint_9800000.txt.gz}
VAL=${VAL:-~/smol/runs/phased/val}; LIST=${LIST:-~/smol-gpu/experiments/gpu/batch64.txt}
O=$1; N=${2:-3000}
mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd)
s0=$(zcat $BIG | sed -n 2p | cut -d' ' -f2)
rm -rf big; mkdir big; cp $BIG big/
(cd big && $GPU resume $(basename $BIG) --nsteps $((s0 + N)) --set PHASED=1 --set LIVEEVERY=0 > out.txt 2> err.txt) || { echo "big FAILED"; exit 1; }
echo "big   $(grep -o -P 'steps_per_s\t[0-9.]+' big/err.txt)"
rm -rf b64; i=0
while read f; do d=b64/$(printf w%02d $i); mkdir -p $d; cp $VAL/$f $VAL/$(dirname $f)/species.tsv.gz $d/; i=$((i + 1)); done < $LIST
(cd b64 && $GPU resume $(for d in w*; do echo $d/$(ls -v $d | grep checkpoint_ | head -1); done) --steps $((N / 4)) --set PHASED=1 --set OFFSPRINGLOG=0 > out.txt 2> err.txt) || { echo "batch FAILED"; exit 1; }
echo "batch $(grep -o -P 'mol_steps_per_s\t[0-9.e+]+' b64/err.txt)"
