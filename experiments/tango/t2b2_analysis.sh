#!/bin/bash
# T2 batch 2: the corrected batch-1 analysis, run unchanged on each arm as it finishes (David, 14 Dec
# 2026).
#
#   t2b2_analysis.sh DIR      (DIR = ~/gpuruns/tango; ends with "done")
#
# Second version (15 Dec 2026, after aida's root filled and the first run died): sr4 first (its
# arm ended in the first chain's log, t2b2_chain.log), then the second chain's arms as they end
# (t2b2_chain2.log): P16 -> S16 -> padsr4 -> pi1; an arm the chain logs as skipped is not analysed.
# "arm <arm> analysis complete" is logged only if every step exits 0; otherwise "arm <arm>
# analysis FAILED at <step>" and the next arm is taken. The byte check of two sr4 batch-0 worlds
# is a separate script now (t2b2_bytecheck.sh).
#
# Per arm (scope = the arm's viable file, as given to t2_launch.sh), outputs in DIR/t2b2_<arm>_eq,
# DIR/t2b2_<arm>_an and DIR/t2b2_<arm>_an/net:
#   t2_equiv.py      survival per condition, WORLD1/WORLD3, Fisher + McNemar; equivalence classes
#   t2_analysis.py   nulls, then run (death run-up, booms, survivors, classifier, regimes, networks)
#   net_track.py     formation of the survivors' networks (50k bins)
# The in-vitro caches of t2an2 are copied in first when absent: they are keyed by (condition,
# sequence) and the rules are unchanged, so a cached entry is what a fresh reaction would give.
# The tools read logs plain or gzipped (GZIPLOGS / compressed in place) with identical results.
#
# Third version (15 Dec 2026, after Gemini's review of the sr4 analysis; log t2b2_analysis3.log):
# the fixed t2_analysis.py / t2_equiv.py / net_family.py / net_track.py (copier attribution under
# I0, I-R factor, family-cycle networks, fatal booms ending in extinction, quartile strata, no
# dedup, coverage exclusion, per-condition tests). Order: sr4 again (its v2 outputs were moved to
# t2b2_sr4_{eq,an}.v2), batch 1 again (t2b1 -> t2eq3, t2an3; batch 1's nulls reused from t2an2,
# the nulls do not depend on the fixes), then P16 -> S16 -> padsr4 -> pi1 as they end. The
# network list is every surviving world (no dedup). The I-R level of each condition comes from the
# arm's seed molecule in vitro (irmap/irmap_<seed>.tsv from irmap.py, passed as IRMAP; David, 15 Dec
# 2026: toggleable pointers classified by what the reaction does, not their starting side).
set -u
D=$(cd "$1" && pwd); PY=~/smenv/bin/python; export JOBS=10
cd $D
log() { echo "$(date -u +%F' '%T) $*"; }
analyse() {  # arm viable_file chain_log irmap_file
  local a=$1 v=$D/$2 C=$D/$3 R=$D/t2b2_$1 E=$D/t2b2_$1_eq O=$D/t2b2_$1_an st
  export IRMAP=$D/irmap/$4
  until grep -q -E "arm $a (end|skipped)" $C 2>/dev/null; do sleep 120; done
  if grep -q "arm $a skipped" $C; then log "arm $a skipped: not analysed"; return; fi
  log "arm $a finished: $(grep "arm $a end" $C)"
  [ -s $IRMAP ] || { log "arm $a analysis FAILED: no $IRMAP"; return; }
  mkdir -p $O
  for c in cache_viable.tsv cache_selfrep_s5.tsv cache_pairs_s5.tsv; do
    [ -e $O/$c ] || cp $D/t2an2/$c $O/$c
  done
  md5sum $D/t2_analysis.py $D/t2_equiv.py $D/net_family.py $D/net_track.py > $O/script.md5
  VIABLE=$v $PY t2_equiv.py $R $E > $E.log 2>&1; st=$?; log "$a equiv: status $st: $(tail -n 1 $E.log)"
  [ $st = 0 ] || { log "arm $a analysis FAILED at equiv"; return; }
  VIABLE=$v $PY t2_analysis.py nulls $R $O > $O/nulls.log 2>&1; st=$?; log "$a nulls: status $st: $(tail -n 1 $O/nulls.log)"
  [ $st = 0 ] || { log "arm $a analysis FAILED at nulls"; return; }
  VIABLE=$v $PY t2_analysis.py run $R $O > $O/run.log 2>&1; st=$?; log "$a run: status $st: $(tail -n 1 $O/run.log)"
  [ $st = 0 ] || { log "arm $a analysis FAILED at run"; return; }
  mkdir -p $O/net
  awk -F'\t' -v R=$R 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} {print $h["cond"]":"$h["regime"]":"$h["world"]"="R"/"$h["world"]}' \
    $O/alive_worlds.tsv > $O/net/list.txt
  if [ -s $O/net/list.txt ]; then
    $PY net_track.py $O/net/track.tsv $(cat $O/net/list.txt) > $O/net/track.log 2>&1; st=$?
    log "$a net_track: status $st: $(tail -n 1 $O/net/track.log 2>/dev/null)"
    [ $st = 0 ] || { log "arm $a analysis FAILED at net_track"; return; }
  else
    log "$a net_track: no surviving worlds"
  fi
  log "arm $a analysis complete"
}
b1() {  # batch 1 (the seed) through the same code: classic T1-viable scope (no VIABLE)
  local R=$D/t2b1 E=$D/t2eq3 O=$D/t2an3 st
  export IRMAP=$D/irmap/irmap_orig.tsv
  [ -s $IRMAP ] || { log "batch 1 analysis FAILED: no $IRMAP"; return; }
  mkdir -p $O
  [ -e $O/nulls ] || ln -s $D/t2an2/nulls $O/nulls
  for c in cache_viable.tsv cache_selfrep_s5.tsv cache_pairs_s5.tsv; do
    [ -e $O/$c ] || cp $D/t2an2/$c $O/$c
  done
  md5sum $D/t2_analysis.py $D/t2_equiv.py $D/net_family.py $D/net_track.py > $O/script.md5
  $PY t2_equiv.py $R $E > $E.log 2>&1; st=$?; log "b1 equiv: status $st: $(tail -n 1 $E.log)"
  [ $st = 0 ] || { log "batch 1 analysis FAILED at equiv"; return; }
  $PY t2_analysis.py run $R $O > $O/run.log 2>&1; st=$?; log "b1 run: status $st: $(tail -n 1 $O/run.log)"
  [ $st = 0 ] || { log "batch 1 analysis FAILED at run"; return; }
  mkdir -p $O/net
  awk -F'\t' -v R=$R 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} {print $h["cond"]":"$h["regime"]":"$h["world"]"="R"/"$h["world"]}' \
    $O/alive_worlds.tsv > $O/net/list.txt
  $PY net_track.py $O/net/track.tsv $(cat $O/net/list.txt) > $O/net/track.log 2>&1; st=$?
  log "b1 net_track: status $st: $(tail -n 1 $O/net/track.log 2>/dev/null)"
  [ $st = 0 ] || { log "batch 1 analysis FAILED at net_track"; return; }
  log "batch 1 analysis complete"
}
analyse sr4 viable_sr4.txt t2b2_chain.log irmap_sr4.tsv
b1
analyse P16 viable_P16.txt t2b2_chain2.log irmap_P16.tsv
analyse S16 viable_S16.txt t2b2_chain2.log irmap_S16.tsv
analyse padsr4 viable_padsr4.txt t2b2_chain2.log irmap_sr4pad.tsv
analyse pi1 viable_pi1.txt t2b2_chain2.log irmap_pi1.tsv
echo done
