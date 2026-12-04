#!/bin/bash
# CPU speed check between changes (not a gate). Usage: cpu_bench.sh SMOL_BINARY DIR
# DIR holds big.ckpt.gz (the 400x300 classic world at 9.8M) and small.ckpt.gz (published run 2 at
# 2M, converted with smol's rules). Prints steps/s per case (wall time minus a 0-step resume) and
# the md5 of the final checkpoint text, to compare with another binary's.
set -u
EXE=$(readlink -f $1); D=$2; cd $D || exit 2
run() {  # name ckpt steps options...
  local name=$1 ck=$2 n=$3; shift 3
  local s0=$(zcat $ck | sed -n 2p | cut -d' ' -f2) w=$D/run_$name
  for z in 0 $n; do
    rm -rf $w; mkdir -p $w; cp $ck $w/checkpoint_$s0.txt.gz
    local t0=$(date +%s.%N)
    (cd $w && $EXE resume checkpoint_$s0.txt.gz --nsteps $((s0 + z)) --set POPDYEVERY=1000 --set SNAPEVERY=100000000 --set CKPTEVERY=100000000 --set LIVEEVERY=0 "$@" > out.txt 2>&1) || { echo "$name FAILED"; return; }
    local t1=$(date +%s.%N); [ $z = 0 ] && tz=$(echo "$t1 - $t0" | bc) || tn=$(echo "$t1 - $t0" | bc)
  done
  printf "%-14s %8.1f steps/s  %s\n" $name $(echo "$n / ($tn - $tz)" | bc -l) $(zcat $w/checkpoint_$((s0 + n)).txt.gz | md5sum | cut -c1-10); }
run big_p0 big.ckpt.gz 300
run big_p1t1 big.ckpt.gz 300 --set PHASED=1 --set THREADS=1
run big_p1t8 big.ckpt.gz 1000 --set PHASED=1 --set THREADS=8
run small_p0 small.ckpt.gz 3000 --reseed 1
run small_p1t8 small.ckpt.gz 5000 --reseed 1 --set PHASED=1 --set THREADS=8
run long_p1t1 long.ckpt.gz 300 --set PHASED=1 --set THREADS=1 --set SPECIESFORGET=0 --set OFFSPRINGLOG=0
