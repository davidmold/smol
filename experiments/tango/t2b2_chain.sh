#!/bin/bash
# Two to Tango T2 batch 2 (TANGO_PLAN, 14 Dec 2026): three arms in sequence, each all 81 conditions x
# WORLD1 + WORLD3, 2M, paper rules, normal start, tag tango-v1 build: sr4 (RND01-20), simon3 (Simon's
# 3-letter original, RND01-10), pi1 (RND01-20). Waits for the batch-1 analysis to finish first
# (its run.log ends with ALLDONE), then runs t2_launch.sh per arm. Ends with "done".
#
#   t2b2_chain.sh DIR    (DIR holds t2_launch.sh and viable_*.txt; arms go to DIR/t2b2_<arm>;
#                         log DIR/t2b2_chain.log, which this script's stdout must append to)
#
# Order changed 14 Dec (David): sr4 -> simon3 -> pi1, as pi1 may be dropped (Simon and Susan).
# This version replaces a running chain without disturbing its arm:
# - an arm already ended in the log is not run again;
# - an arm already started in the log (by the previous chain) is not relaunched: the script waits
#   for its launcher (and any WAIT_PIDS, e.g. the old chain's `tail`) to exit, then logs its end.
#   Nothing is written before then, since the old chain's log fd is not O_APPEND;
# - an arm with a file DIR/t2b2_skip_<arm> when its turn comes is logged "arm <arm> skipped".
set -u
D=$(cd "$1" && pwd); L=$D/t2b2_chain.log
ts() { date -u +%F' '%T; }
while pgrep -f "t2_launch.sh $D/t2b2_" > /dev/null; do sleep 60; done
for p in ${WAIT_PIDS:-}; do while kill -0 $p 2>/dev/null; do sleep 10; done; done
until grep -q ALLDONE $D/t2an/run.log 2>/dev/null; do sleep 60; done
grep -q "starting batch 2" $L 2>/dev/null || echo "$(ts) analysis done; starting batch 2"
arm() {  # name nseed viable_file seq
  grep -q "arm $1 end" $L 2>/dev/null && return
  if grep -q "arm $1 start" $L 2>/dev/null; then
    echo "$(ts) arm $1 was started by an earlier chain; its launcher has exited"
  elif [ -e $D/t2b2_skip_$1 ]; then
    echo "$(ts) arm $1 skipped ($D/t2b2_skip_$1)"; return
  else
    echo "$(ts) arm $1 start"
    SEEDSEQ="$4" VIABLE="$D/$3" NSEED=$2 LABEL="T2 batch 2 $1" bash $D/t2_launch.sh $D/t2b2_$1 | tail -n 1
  fi
  echo "$(ts) arm $1 end: $(ls $D/t2b2_$1/*/done 2>/dev/null | wc -l) of $(ls -d $D/t2b2_$1/*_WORLD* | wc -l) worlds done"
}
arm sr4 20 viable_sr4.txt '$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH'
arm simon3 10 viable_all.txt '$$??$$OX$BLU>C$=?BLU>$$BLU===%}OYH'
arm pi1 20 viable_pi1.txt 'RAKEDQWGENXRQDJT$Z>B$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH'
echo done
