#!/bin/bash
# Two to Tango T2 batch 2 (TANGO_PLAN, 14 Dec 2026): three arms in sequence, each all 81 conditions x
# WORLD1 + WORLD3, 2M, paper rules, normal start, tag tango-v1 build: sr4 (RND01-20), pi1 (RND01-20),
# simon3 (Simon's 3-letter original, RND01-10). Waits for the batch-1 analysis to finish first
# (its run.log ends with ALLDONE), then runs t2_launch.sh per arm. Ends with "done".
#
#   t2b2_chain.sh DIR    (DIR holds t2_launch.sh and viable_*.txt; arms go to DIR/t2b2_<arm>)
set -u
D=$(cd "$1" && pwd)
until grep -q ALLDONE $D/t2an/run.log 2>/dev/null; do sleep 60; done
echo "$(date -u +%F' '%T) analysis done; starting batch 2"
arm() {  # name nseed viable_file seq
  echo "$(date -u +%F' '%T) arm $1 start"
  SEEDSEQ="$4" VIABLE="$D/$3" NSEED=$2 LABEL="T2 batch 2 $1" bash $D/t2_launch.sh $D/t2b2_$1 | tail -1
  echo "$(date -u +%F' '%T) arm $1 end: $(ls $D/t2b2_$1/*/done 2>/dev/null | wc -l) of $(ls -d $D/t2b2_$1/*_WORLD* | wc -l) worlds done"
}
arm sr4 20 viable_sr4.txt '$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH'
arm pi1 20 viable_pi1.txt 'RAKEDQWGENXRQDJT$Z>B$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH'
arm simon3 10 viable_all.txt '$$??$$OX$BLU>C$=?BLU>$$BLU===%}OYH'
echo done
