#!/bin/bash
# Two to Tango T2 batch 2, second chain (15 Dec 2026; TANGO_PLAN). The first chain (sr4 -> simon3 ->
# pi1, log t2b2_chain.log) died when aida's root filled: sr4 finished, simon3 and pi1 failed. David's
# restart order: P16 -> S16 -> padsr4 (padded sr4) -> pi1. Each arm: all 81 conditions x WORLD1 +
# WORLD3, 2M, paper rules, normal (plain) start, tag tango-v1 build, RND01-20, run by t2_launch.sh
# (GZIPLOGS 1 and the free-space guard), batched by the arm's T1 plain-start viable list
# DIR/viable_<arm>.txt. Log: DIR/t2b2_chain2.log (this script's stdout must append to it). Ends with
# "done".
#
#   t2b2_chain.sh DIR
#
# - An arm already ended in the log is not run again.
# - An arm with a file DIR/t2b2_skip_<arm> when its turn comes is logged "arm <arm> skipped".
# - An arm whose sequence is given as a file (seq=@FILE) waits, logging once, until DIR/FILE exists
#   (one line: the sequence); its viable file is waited for the same way.
set -u
D=$(cd "$1" && pwd); L=$D/t2b2_chain2.log
ts() { date -u +%F' '%T; }
arm() {  # name nseed viable_file seq|@seqfile
  local q=$4
  grep -q "arm $1 end" $L 2>/dev/null && return
  if [ -e $D/t2b2_skip_$1 ]; then echo "$(ts) arm $1 skipped ($D/t2b2_skip_$1)"; return; fi
  if [ "${q:0:1}" = @ ]; then
    [ -s $D/${q:1} ] && [ -s $D/$3 ] || echo "$(ts) arm $1 waits for its sequence ($D/${q:1}) and viable list ($D/$3)"
    until [ -s $D/${q:1} ] && [ -s $D/$3 ]; do
      sleep 300; [ -e $D/t2b2_skip_$1 ] && { echo "$(ts) arm $1 skipped ($D/t2b2_skip_$1)"; return; }
    done
    q=$(head -n 1 $D/${q:1} | tr -d '[:space:]')
  fi
  echo "$(ts) arm $1 start: $q"
  SEEDSEQ="$q" VIABLE="$D/$3" NSEED=$2 LABEL="T2 batch 2 $1" bash $D/t2_launch.sh $D/t2b2_$1 | tail -n 1
  echo "$(ts) arm $1 end: $(ls $D/t2b2_$1/*/done 2>/dev/null | wc -l) of $(ls -d $D/t2b2_$1/*_WORLD*/ | wc -l) worlds done"
}
arm P16 20 viable_P16.txt 'WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO^B>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB'
arm S16 20 viable_S16.txt 'WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB'
arm padsr4 20 viable_padsr4.txt @seq_padsr4.txt
arm pi1 20 viable_pi1.txt 'RAKEDQWGENXRQDJT$Z>B$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH'
echo done
