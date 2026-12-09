#!/bin/bash
# Speed and generation-rate benchmark for the L2 GPU-hour estimate (not L2 data; scratch, discard):
# each of the 8 L2 languages as one batch of 60 classic small worlds (Part B seeds k = 0..59,
# compiled seed, PHASED 1, OFFSPRINGLOG 1) for NSTEPS (default 30000); 4 languages per card in turn.
# Usage on aida: bench.sh OUTDIR. Then gen.py on each batch.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/bench.txt; : > $R
N=${N:-30000}; L8=${L8:-"1010 2010 2000 0111 1021 2100 0101 2001"}
for code in $L8; do for k in $(seq 0 59); do
  d=$O/$code/w$k; rm -rf $d; mkdir -p $d
  lconf $code $(seed $k) $N "PHASED 1" "OFFSPRINGLOG 1" "GZIPLOGS 1" "CKPTEVERY 1000000" "COPYEVERY 1000" > $d/run.conf
done; done
card() { for code in $@; do s=$(date +%s); (cd $O/$code && $GPU run --device $dev w*/run.conf > out.txt 2> err.txt; echo $? > status); echo "$code $(( $(date +%s) - s ))" >> $O/wall_$dev.txt; done; }
set -- $L8
dev=0 card $1 $3 $5 $7 & dev=1 card $2 $4 $6 $8 & wait
cat $O/wall_*.txt | tee -a $R
date -u +%F' '%T > $O/done
