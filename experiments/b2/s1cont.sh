#!/bin/bash
# B2a Stage 1, Order step 3 (experiments/b2/B2_PLAN.md): the first 10 worlds alive at 2M per arm
# (lowest k) continued to 10M from their 2M checkpoints, with the gated build. Logs as before
# (resume appends to each world's files). Card 0: M0 (10) and M10 w0-4; card 1: M03 (10) and M10
# w5-9. Usage on aida: B2DIR=<gated build> s1cont.sh S1_DIR [NSTEPS].
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; N=${2:-10000000}; cd -- "$O" || exit 2; O=$(pwd)
pick() {  # ARM: the first 10 worlds alive at 2M, lowest k first
  local k n=0
  for k in $(seq 0 29); do
    [ $n -ge 10 ] && break
    grep -q EXTINCT $1/w$k/log.txt || { echo $1/w$k; n=$((n + 1)); }
  done; }
echo "s1cont $(date -u +%F' '%T) $GPU to $N" > $O/cont_started
batch() {  # DEVICE NAME DIRS...
  local dev=$1 name=$2; shift 2
  (cd $O && $GPU resume --device $dev --nsteps $N --log log.txt $(for d in "$@"; do echo $d/checkpoint_2000000.txt.gz; done) > $name.out 2> $name.err
   st=$?; for d in "$@"; do echo $st > $d/status_cont; done); }
M10=($(pick M10))
batch 0 cM0 $(pick M0) &
batch 0 cM10a "${M10[@]:0:5}" &
batch 1 cM03 $(pick M03) &
batch 1 cM10b "${M10[@]:5:5}" &
wait
date -u +%F' '%T > $O/cont_done
