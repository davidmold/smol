#!/bin/bash
# Speed and generation-rate benchmark for the L2 GPU-hour estimate (not L2 data; scratch, discard):
# each of the 8 L2 languages as one batch of 60 classic small worlds (Part B seeds k = 0..59,
# compiled seed, PHASED 1, OFFSPRINGLOG 1) for NSTEPS (default 30000); 4 languages per card in turn.
# SCALE_DECAY=1 (David, 10 Dec 2026): DECAY = 0.0005 x 231 / (the language's seed steps per copy,
# L1 screen: 231 classic-speed copy, 515 fine copy), equal copies per lifetime; classic unchanged.
# Usage on aida: bench.sh OUTDIR. Then gen.py on each batch.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/bench.txt; : > $R
N=${N:-30000}; L8=${L8:-"1010 2010 2000 1111 1021 2100 1120 2001"}
# lang_decay CODE: the DECAY line for language CODE (base.conf's unless SCALE_DECAY=1 and fine copy)
lang_decay() { local spc=231; [ ${1:0:1} = 2 ] && spc=515; [ ${1:0:1} = 0 ] && spc=41; awk -v s=$spc 'BEGIN { printf "%.9g\n", 0.0005 * 231 / s }'; }
for code in $L8; do for k in $(seq 0 59); do
  d=$O/$code/w$k; rm -rf $d; mkdir -p $d
  lconf $code $(seed $k) $N "PHASED 1" "OFFSPRINGLOG 1" "GZIPLOGS 1" "CKPTEVERY 1000000" "COPYEVERY 1000" |
    if [ "${SCALE_DECAY:-0}" = 1 ]; then awk -v d=$(lang_decay $code) '/^DECAY[ \t]/ { $0 = "DECAY\t\t" d } { print }'; else cat; fi > $d/run.conf
done; done
card() { for code in $@; do s=$(date +%s); (cd $O/$code && $GPU run --device $dev w*/run.conf > out.txt 2> err.txt; echo $? > status); echo "$code $(( $(date +%s) - s ))" >> $O/wall_$dev.txt; done; }
set -- $L8
dev=0 card $1 $3 $5 $7 & dev=1 card $2 $4 $6 $8 & wait
cat $O/wall_*.txt | tee -a $R
date -u +%F' '%T > $O/done
