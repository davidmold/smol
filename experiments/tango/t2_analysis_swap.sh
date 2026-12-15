#!/bin/bash
# Swap in a new t2_analysis.py between two arms of the batch-2 analysis (15 Dec 2026: nulls gzipped,
# free-space guard). aida's Python 3.14 starts ProcessPool workers with forkserver, which re-imports
# the script from disk, so the file must not change while an arm's analysis is running.
#
#   t2_analysis_swap.sh DIR DONE_ARM NEXT_ARM     (DIR = ~/gpuruns/tango; log ends with "done")
#
# Waits until t2b2_analysis2.log says DONE_ARM's analysis is complete or FAILED, then, if NEXT_ARM's
# analysis has not started (no "<NEXT_ARM> equiv" line), keeps the old file as
# t2_analysis.py.pre15dec-nullgz and moves DIR/t2_analysis.py.new into place. If NEXT_ARM has started,
# it changes nothing and says so.
set -u
D=$1; A=$2; N=$3; L=$D/t2b2_analysis2.log
ts() { date -u +%F' '%T; }
echo "$(ts) waiting for arm $A's analysis to end ($L)"
until grep -q -E "arm $A analysis (complete|FAILED)" $L 2>/dev/null; do sleep 60; done
echo "$(ts) $(grep -E "arm $A analysis (complete|FAILED)" $L | tail -n 1)"
if grep -q -E "^[0-9-]+ [0-9:]+ $N (equiv|nulls|run)" $L; then
  echo "$(ts) arm $N's analysis has already started: NOT swapped"
else
  cp -p $D/t2_analysis.py $D/t2_analysis.py.pre15dec-nullgz
  mv $D/t2_analysis.py.new $D/t2_analysis.py
  echo "$(ts) swapped: $(md5sum $D/t2_analysis.py)"
fi
echo done
