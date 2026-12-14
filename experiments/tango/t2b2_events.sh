#!/bin/bash
# T2 batch 2 watcher, run on aida (by t2b2_watch.sh over ssh): prints one line per event worth
# reporting; t2b2_watch.sh keeps the lines it has seen and shows only new ones.
#   FAIL      a batch that ended with a non-zero status (the known 16:09:35 sr4 duplicate excepted)
#   CLAIM     a launcher skipped a batch (duplicate claim / already done) or moved partial output
#   CHAIN     a line of t2b2_chain.log (arm start / end / skipped, done)
#   ANALYSIS  an arm's analysis completed or was skipped; bytecheck lines; done
#   DEAD      the chain or the analysis script is not running and its log does not end in "done"
D=~/gpuruns/tango; cd $D || exit 1
for f in t2b2_*/launch.txt; do
  a=${f%/launch.txt}; a=${a#t2b2_}
  grep -E "status [^0]" $f | grep -v "^2026-12-14 16:09:35 " | sed "s/^/FAIL $a: /"
  grep -E "DUPLICATE CLAIM|ALREADY DONE|partial output moved" $f | sed "s/^/CLAIM $a: /"
done
sed "s/^/CHAIN /" t2b2_chain.log
grep -E "analysis complete|skipped|bytecheck|^done$" t2b2_analysis.log | sed "s/^/ANALYSIS /"
chk() {  # name log
  pgrep -f "^bash $1 " > /dev/null || [ "$(tail -n 1 $2)" = done ] || echo "DEAD $1 is not running and $2 does not end in done"
}
chk t2b2_chain.sh t2b2_chain.log
chk t2b2_analysis.sh t2b2_analysis.log
