#!/bin/bash
# pi1 analysis rerun with 36 conditions (18 Dec 2026, David): the 28 T1-viable conditions plus the 8
# I0 conditions T1 called non-viable whose worlds replicate in the arena (308/320 alive at 2M):
# I0R0W1F2 I0R0W2F2 I0R1W0F0 I0R1W1F2 I0R1W2F0 I0R1W2F2 I0R2W1F2 I0R2W2F2 (TANGO_PLAN "pi1: the 8
# T1-non-viable I0 conditions"). Same steps and code as t2b2_analysis.sh's analyse(), without the
# wait on the chain log (pi1's runs ended 18 Dec 05:09 UTC). The 28-condition outputs are kept:
# t2b2_pi1_eq.v28, t2b2_pi1_eq.v28.log, t2b2_pi1_an.v28 (caches already deleted), viable_pi1.v28.txt.
#
#   t2b2_pi1_rerun.sh DIR    (DIR = ~/gpuruns/tango; log lines, ends with "done")
set -u
D=$(cd "$1" && pwd); PY=~/smenv/bin/python; export JOBS=10
cd $D
log() { echo "$(date -u +%F' '%T) $*"; }
a=pi1 R=$D/t2b2_pi1 E=$D/t2b2_pi1_eq O=$D/t2b2_pi1_an v=$D/viable_pi1.txt
export IRMAP=$D/irmap/irmap_pi1.tsv
if [ ! -e $D/viable_pi1.v28.txt ]; then
  mv $E $E.v28; mv $E.log $E.v28.log; mv $O $O.v28
  cp $v $D/viable_pi1.v28.txt
  { cat $D/viable_pi1.v28.txt; printf '%s\n' 0012 0022 0100 0112 0120 0122 0212 0222; } | sort -u > $v.new
  mv $v.new $v
fi
log "pi1 rerun: $(wc -l < $v) conditions in $v"
mkdir -p $O
for c in cache_viable.tsv cache_selfrep_s5.tsv cache_pairs_s5.tsv; do
  [ -e $O/$c ] || cp $D/t2an2/$c $O/$c
done
md5sum $D/t2_analysis.py $D/t2_equiv.py $D/net_family.py $D/net_track.py > $O/script.md5
VIABLE=$v $PY t2_equiv.py $R $E > $E.log 2>&1; st=$?; log "$a equiv: status $st: $(tail -n 1 $E.log)"
[ $st = 0 ] || { log "arm $a analysis FAILED at equiv"; echo done; exit 1; }
VIABLE=$v $PY t2_analysis.py nulls $R $O > $O/nulls.log 2>&1; st=$?; log "$a nulls: status $st: $(tail -n 1 $O/nulls.log)"
[ $st = 0 ] || { log "arm $a analysis FAILED at nulls"; echo done; exit 1; }
VIABLE=$v $PY t2_analysis.py run $R $O > $O/run.log 2>&1; st=$?; log "$a run: status $st: $(tail -n 1 $O/run.log)"
[ $st = 0 ] || { log "arm $a analysis FAILED at run"; echo done; exit 1; }
mkdir -p $O/net
awk -F'\t' -v R=$R 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} {print $h["cond"]":"$h["regime"]":"$h["world"]"="R"/"$h["world"]}' \
  $O/alive_worlds.tsv > $O/net/list.txt
$PY net_track.py $O/net/track.tsv $(cat $O/net/list.txt) > $O/net/track.log 2>&1; st=$?
log "$a net_track: status $st: $(tail -n 1 $O/net/track.log 2>/dev/null)"
[ $st = 0 ] || { log "arm $a analysis FAILED at net_track"; echo done; exit 1; }
log "arm $a analysis complete (36 conditions)"
echo done
