#!/bin/bash
# GPU build-out, B5 speed (docs/gpu_buildout.md, section 5). Usage: speed_b5.sh OUTDIR [STEPS]
#   (a) the big classic world from 9.8M, STEPS steps (default 5000) with its run.conf logging
#       (POPDYEVERY 1000, SNAPEVERY 10000, LIVEEVERY 200; no checkpoint inside the window), on
#       device 0; target: at least 90% of the spike's 1381 steps/s (logging off)
#   (b) the same with logging off, as the spike measured it (LIVEEVERY 0); and the spike's own
#       build (SPIKE) with the same settings in the same session (its speed varies by session)
#   (c) both cards at once: (a) on device 0 and on device 1 together
#   (d) the 64 small worlds of batch64.txt, STEPS/2 steps, one batch, with their own logging
#       (SPECIESFORGET, GZIPLOGS, COPYEVERY 1000, POPDYEVERY 100, SNAPEVERY 500; OFFSPRINGLOG
#       off), species.tsv.gz included
#   (e) stage 2: big_b1 from its latest checkpoint (BIGB1), STEPS steps with its run.conf logging
#       (CELL_ENERGY, LYSIS 2, OFFSPRINGLOG, SPECIESFORGET, COPYEVERY 1000: energy.tsv every 1000)
# Time = the step loop's time as the binary reports it (load and the final checkpoint excluded;
# subtracting a 0-step run's wall time, as speed.sh, proved noisy by up to a second).
# Each test runs twice; both are reported. Nothing else may be running.
set -u
GPU=${GPU:-~/smol-gpu/target/release/smol-gpu}; SPIKE=${SPIKE:-~/smol-gpuspike/target/release/smol-gpu}
BIG=${BIG:-~/smol/runs/big/classic_400x300/checkpoint_9800000.txt.gz}
VAL=${VAL:-~/smol/runs/phased/val}; LIST=${LIST:-~/smol-gpu/experiments/gpu/batch64.txt}
O=$1; N=${2:-5000}; M=$((N / 2))
mkdir -p -- "$O" && cd -- "$O" || { echo "cannot create or enter OUTDIR $O"; exit 2; }
O=$(pwd); R=$O/speed_b5.tsv
busy=$(pgrep -f -a '(smol|smol-gpu) (run|resume)' | grep -v -e pgrep -e speed_b5.sh)
[ -z "$busy" ] || { echo "other runs are going: $busy"; exit 2; }
fail() { echo "FAILED: $*" | tee -a $O/speed_log.txt; exit 1; }
# loop seconds as reported (smol-gpu: stderr; the spike: stdout)
secs() { grep -h -o -P 'seconds\t[0-9.]+' $1/out.txt $1/err.txt 2>/dev/null | head -1 | cut -f2; }
printf "test\trep\tsteps\tseconds\tsteps_per_s\n" > $R
row() {  # name rep steps dir
  local s=$(secs $4); [ -n "$s" ] || fail "$1: no timing in $4"
  printf "%s\t%s\t%d\t%.3f\t%.1f\n" $1 $2 $3 $s $(echo "$3 / $s" | bc -l) | tee -a $R; }
s0=$(zcat $BIG | sed -n 2p | cut -d' ' -f2); ck=$(basename $BIG)
big() {  # dir exe device extra-options...
  local d=$1 exe=$2 dev=$3; shift 3
  rm -rf $d; mkdir -p $d; cp $BIG $d/
  (cd $d && $exe resume $ck --nsteps $((s0 + N)) --device $dev --set PHASED=1 "$@" > out.txt 2> err.txt); }
for rep in 1 2; do
  big $O/a$rep $GPU 0 || fail "(a)"; row a_big_logging $rep $N $O/a$rep
  big $O/b$rep $GPU 0 --set LIVEEVERY=0 || fail "(b)"; row b_big_nolog $rep $N $O/b$rep
  if [ -x "$SPIKE" ]; then big $O/s$rep $SPIKE 0 --set LIVEEVERY=0 || fail "(b) spike"; row b_spike_nolog $rep $N $O/s$rep; fi
  for dev in 0 1; do big $O/c$rep$dev $GPU $dev & done; wait
  for dev in 0 1; do row c_big_both_cards_dev$dev $rep $N $O/c$rep$dev; done
done
# (d)
rm -rf $O/d; i=0
while read f; do d=$O/d/$(printf w%02d $i); mkdir -p $d; cp $VAL/$f $VAL/$(dirname $f)/species.tsv.gz $d/; i=$((i + 1)); done < $LIST
ins=$(cd $O/d && for d in w*; do echo $d/$(ls -v $d | grep checkpoint_ | head -1); done)
for rep in 1 2; do
  rm -rf $O/d$rep; cp -r $O/d $O/d$rep
  (cd $O/d$rep && $GPU resume $ins --steps $M --set PHASED=1 --set OFFSPRINGLOG=0 > out.txt 2> err.txt) || fail "(d)"
  row d_batch64_logging $rep $M $O/d$rep
done
# (e)
BIGB1=${BIGB1:-$(ls -t ~/smol/runs/partb/b1/big_b1/checkpoint_*.txt.gz | head -1)}
e0=$(zcat $BIGB1 | sed -n 2p | cut -d' ' -f2)
for rep in 1 2; do
  d=$O/e$rep; rm -rf $d; mkdir -p $d; cp $BIGB1 $d/
  (cd $d && $GPU resume $(basename $BIGB1) --nsteps $((e0 + N)) --device 0 --set PHASED=1 > out.txt 2> err.txt) || fail "(e)"
  row e_big_b1_logging $rep $N $d
done
