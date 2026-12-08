#!/bin/bash
# Batch-size benchmark on one card (card 0; card 1 left idle): 30, 60, 120 and 240 worlds, 20k steps
# each, for (a) a B2b vesicle world (Stage 1's t1cpl settings) and (b) a 125 x 100 classic world
# (base.conf, PHASED 1). Every world in a batch starts from a distinct developed state (the GPU's
# binding cache is shared by a batch, so copies of one state would flatter big batches):
# (a) the 30 t1cpl worlds of Stage 1 at their checkpoints 1.3M .. 2.0M (240 states);
# (b) 240 base.conf worlds (Part B seeds 18018 + 1001 k, k = 0..239) run to 100k here first; the
#     states are the 100k checkpoints of the living ones, then their 50k checkpoints.
# Reported per batch: steps/s (each world advances that many steps per second), world-steps/s
# (x batch size), wall time and peak memory used on card 0 (nvidia-smi every 0.5 s).
# Usage on aida: B2DIR=~/smol-b2b bench.sh OUTDIR S1_DIR. Results: OUTDIR/bench.txt.
set -u
# a batch keeps several log files open per world: raise the open-file limit to the hard limit
ulimit -n $(ulimit -Hn)
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; S1=$2; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/bench.txt; [ -n "${SIZES:-}" ] || : > $R
say "bench $(date -u +%F' '%T) $GPU"
# (b) the classic states
if [ ! -e $O/cprep/done ]; then
  for k in $(seq 0 239); do d=$O/cprep/w$k; rm -rf $d; mkdir -p $d; conf $(seed $k) 100000 "PHASED 1" "CKPTEVERY 50000" "KEEPCKPT 10" "GZIPLOGS 1" > $d/run.conf; done
  for g in 0 1 2 3; do
    (cd $O/cprep && $GPU run --device $((g % 2)) $(for k in $(seq $((60 * g)) $((60 * g + 59))); do echo w$k/run.conf; done) > out$g.txt 2> err$g.txt) &
    [ $g = 1 ] && wait
  done
  wait; date -u > $O/cprep/done
fi
ls $O/cprep/w*/checkpoint_100000.txt.gz > $O/cls_pool.txt 2>/dev/null
ls $O/cprep/w*/checkpoint_50000.txt.gz >> $O/cls_pool.txt
say "classic states: $(ls $O/cprep/w*/checkpoint_100000.txt.gz 2>/dev/null | wc -l) worlds alive at 100k, $(wc -l < $O/cls_pool.txt) states in the pool"
for st in 2000000 1900000 1800000 1700000 1600000 1500000 1400000 1300000; do ls $S1/t1cpl/w*/checkpoint_$st.txt.gz; done > $O/ves_pool.txt
say "vesicle states: $(wc -l < $O/ves_pool.txt)"
peak() {  # PID: max memory.used on card 0 while PID lives
  local m=0 x
  while kill -0 $1 2>/dev/null; do
    x=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits -i 0)
    [ "$x" -gt "$m" ] && m=$x
    sleep 0.5
  done; echo $m; }
for kind in ves cls; do
  for N in ${SIZES:-30 60 120 240}; do
    B=$O/$kind$N; rm -rf $B; mkdir -p $B
    head -n $N $O/${kind}_pool.txt | nl -v0 | while read i p; do mkdir -p $B/w$i; cp $p $B/w$i/; done
    ins=$(cd $B && ls w*/checkpoint_*.txt.gz)
    t0=$(date +%s.%N)
    (cd $B && $GPU resume --device 0 --steps 20000 --log log.txt $ins > out.txt 2> err.txt; echo $? > status) &
    pid=$!
    m=$(peak $pid)
    wait $pid
    t1=$(date +%s.%N)
    sps=$(grep -o 'steps_per_s[[:space:]]*[0-9.]*' $B/err.txt | head -n 1 | awk '{print $2}')
    st=$(cat $B/status)
    say "$(printf '%-3s %3d worlds: status %s, steps/s per world %8s, world-steps/s %8.0f, wall %6.1f s, peak card-0 memory %6s MiB' $kind $N $st "${sps:-?}" $(echo "${sps:-0} * $N" | bc) $(echo "$t1 - $t0" | bc) $m)"
    [ "$st" = 0 ] || tail -n 3 $B/err.txt | sed 's/^/    /' | tee -a $R
  done
done
say "bench done $(date -u +%F' '%T)"
