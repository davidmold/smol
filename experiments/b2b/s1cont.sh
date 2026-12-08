#!/bin/bash
# B2b Stage 1 continuation (experiments/b2b/B2B_PLAN.md, "10M continuation"): every world of the six
# arms (all 30 per arm alive at 2M) continued from its 2M checkpoint to 10M with the gated build;
# logs as before (resume appends to each world's files). One batch of 30 per arm, three per card
# as at 2M (card 0: t1cpl, t1dec, t2cpl; card 1: t2dec, t3cpl, t3dec). Batches of 30 keep many
# log files open, so the open-file limit is raised to the hard limit.
# Usage on aida: B2DIR=<gated build> s1cont.sh S1_DIR [NSTEPS].
set -u
ulimit -n $(ulimit -Hn)
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; N=${2:-10000000}; cd -- "$O" || exit 2; O=$(pwd)
[ -e $O/cont_started ] && { echo "$O/cont_started exists: not relaunching"; exit 2; }
for a in t1cpl t1dec t2cpl t2dec t3cpl t3dec; do for k in $(seq 0 29); do
  f=$O/$a/w$k/checkpoint_2000000.txt.gz; [ -s $f ] || { echo "missing $f"; exit 2; }
  grep -q EXTINCT $O/$a/w$k/log.txt && { echo "$a/w$k extinct at 2M: plan assumed 30/30 alive"; exit 2; }
done; done
echo "b2b s1cont $(date -u +%F' '%T) $GPU to $N" > $O/cont_started
batch() {  # DEVICE ARM
  (cd $O/$2 && $GPU resume --device $1 --nsteps $N --log log.txt $(for k in $(seq 0 29); do echo w$k/checkpoint_2000000.txt.gz; done) > cont_out.txt 2> cont_err.txt
   st=$?; for k in $(seq 0 29); do echo $st > w$k/status_cont; done; date -u +%F' '%T > cont_done); }
(batch 0 t1cpl & batch 0 t1dec & batch 0 t2cpl & wait) &
(batch 1 t2dec & batch 1 t3cpl & batch 1 t3dec & wait) &
wait
date -u +%F' '%T > $O/cont_done
