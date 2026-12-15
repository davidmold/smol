#!/bin/bash
# T2 batch 2 watcher, run on aida (by t2b2_watch.sh over ssh): prints one line per event worth
# reporting; t2b2_watch.sh keeps the lines it has seen and shows only new ones.
#   FAIL      a batch that ended with a non-zero status (the known 16:09:35 sr4 duplicate excepted)
#   CLAIM     a launcher skipped a batch (duplicate claim / already done) or moved partial output
#   SPACE     a launcher paused for free space (LOW SPACE) or resumed (SPACE OK)
#   CHAIN     a line of the second chain's log, t2b2_chain2.log (arm start / end / skipped / waits,
#             done); the first chain (t2b2_chain.log) is finished
#   ANALYSIS  an arm's analysis completed, FAILED or was skipped; done
#   BYTECHECK the sr4 batch-0 rerun's lines (t2b2_bytecheck.log)
#   DEAD      the chain or the analysis script is not running and its log does not end in "done"
# 15 Dec 2026: second chain (P16 -> S16 -> padsr4 -> pi1), SPACE, FAILED, BYTECHECK added; the
# failed first-chain arms (simon3, pi1.failed15dec) are no longer scanned.
D=~/gpuruns/tango; cd $D || exit 1
for a in sr4 P16 S16 padsr4 pi1; do
  f=t2b2_$a/launch.txt; [ -e $f ] || continue
  grep -E "status [^0]" $f | grep -v "^2026-12-14 16:09:35 " | sed "s/^/FAIL $a: /"
  grep -E "DUPLICATE CLAIM|ALREADY DONE|partial output moved" $f | sed "s/^/CLAIM $a: /"
  grep -E "LOW SPACE|SPACE OK" $f | sed "s/^/SPACE $a: /"
done
[ -e t2b2_chain2.log ] && sed "s/^/CHAIN /" t2b2_chain2.log
[ -e t2b2_analysis2.log ] && grep -E "analysis complete|analysis FAILED|skipped|^done$" t2b2_analysis2.log | sed "s/^/ANALYSIS /"
[ -e t2b2_bytecheck.log ] && sed "s/^/BYTECHECK /" t2b2_bytecheck.log
chk() {  # name log
  [ -e $2 ] || return 0
  pgrep -f "^bash $1 " > /dev/null || [ "$(tail -n 1 $2)" = done ] || echo "DEAD $1 is not running and $2 does not end in done"
}
chk t2b2_chain.sh t2b2_chain2.log
chk t2b2_analysis.sh t2b2_analysis2.log
