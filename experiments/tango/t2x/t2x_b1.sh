#!/bin/bash
# t2x_launch.sh's b1 batch failed (WORLD1 is 125x100, WORLD3 250x50: one batch needs one grid):
# run b1 as two batches on card 1, wait for t2x_launch.sh (pid $1) to finish, then rerun the b1
# analysis (t2x_launch.sh's b1 analysis ran on unresumed directories). Ends with "done".
set -u
G=~/smol-execlog/target/release/smol-gpu; T=~/gpuruns/tango; X=$T/t2x; PY=~/smenv/bin/python
log(){ echo "$(date '+%F %T') $*"; }
for L in WORLD1 WORLD3; do
  ins=(); for w in $(grep $L $X/b1.list); do ins+=($X/b1/$w/checkpoint_1500000.txt.gz); done
  (timeout 14400 $G resume --device 1 --drain 100 --nsteps 2000000 --set EXECLOG=1 "${ins[@]}" > $X/b1_$L.out 2> $X/b1_$L.err; log "b1 $L (${#ins[@]} worlds) resume exit $?") &
done
wait
while kill -0 $1 2>/dev/null; do sleep 30; done
args=(); for w in $(cat $X/b1.list); do args+=("$w=$X/b1/$w=$T/t2b1/$w"); done
(cd $T && $PY t2x_analysis.py $X/an_b1.tsv "${args[@]}" > $X/an_b1.log 2>&1); log "b1 analysis exit $?: $(tail -n 1 $X/an_b1.log)"
log done
