#!/bin/bash
# T2 batch 2: the corrected batch-1 analysis, run unchanged on each arm as it finishes (David, 14 Dec
# 2026), then the byte-for-byte rerun check of two sr4 batch-0 worlds once the cards are free.
#
#   t2b2_analysis.sh DIR      (DIR = ~/gpuruns/tango; reads t2b2_chain.log; ends with "done")
#
# Order changed 14 Dec (David): sr4 -> simon3 -> pi1, following the chain; an arm the chain logs as
# skipped is not analysed.
#
# Per arm (scope = the arm's viable file, as given to t2_launch.sh), outputs in DIR/t2b2_<arm>_eq,
# DIR/t2b2_<arm>_an and DIR/t2b2_<arm>_an/net:
#   t2_equiv.py      survival per condition, WORLD1/WORLD3, Fisher + McNemar; equivalence classes
#   t2_analysis.py   nulls, then run (death run-up, booms, survivors, classifier, regimes, networks)
#   net_track.py     formation of the survivors' networks (50k bins)
# The in-vitro caches of t2an2 are copied in first: they are keyed by (condition, sequence) and the
# rules are unchanged, so a cached entry is what a fresh reaction would give (saves hours).
set -u
D=$(cd "$1" && pwd); PY=~/smenv/bin/python; export JOBS=10
cd $D
log() { echo "$(date -u +%F' '%T) $*"; }
analyse() {  # arm viable_file
  local a=$1 v=$D/$2 R=$D/t2b2_$1 E=$D/t2b2_$1_eq O=$D/t2b2_$1_an
  until grep -q -E "arm $a (end|skipped)" $D/t2b2_chain.log 2>/dev/null; do sleep 120; done
  if grep -q "arm $a skipped" $D/t2b2_chain.log; then log "arm $a skipped: not analysed"; return; fi
  log "arm $a finished: $(grep "arm $a end" $D/t2b2_chain.log)"
  mkdir -p $O
  for c in cache_viable.tsv cache_selfrep_s5.tsv cache_pairs_s5.tsv; do
    [ -e $O/$c ] || cp $D/t2an2/$c $O/$c
  done
  md5sum $D/t2_analysis.py $D/t2_equiv.py $D/net_family.py $D/net_track.py > $O/script.md5
  VIABLE=$v $PY t2_equiv.py $R $E > $E.log 2>&1; log "$a equiv: $(tail -n 1 $E.log)"
  VIABLE=$v $PY t2_analysis.py nulls $R $O > $O/nulls.log 2>&1; log "$a nulls: $(tail -n 1 $O/nulls.log)"
  VIABLE=$v $PY t2_analysis.py run $R $O > $O/run.log 2>&1; log "$a run: $(tail -n 1 $O/run.log)"
  mkdir -p $O/net
  awk -F'\t' -v R=$R 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $h["dup"]==""{print $h["cond"]":"$h["regime"]":"$h["world"]"="R"/"$h["world"]}' \
    $O/alive_worlds.tsv > $O/net/list.txt
  if [ -s $O/net/list.txt ]; then
    $PY net_track.py $O/net/track.tsv $(cat $O/net/list.txt) > $O/net/track.log 2>&1
  fi
  log "$a net_track: $(tail -n 1 $O/net/track.log 2>/dev/null)"
  log "arm $a analysis complete"
}
analyse sr4 viable_sr4.txt
analyse simon3 viable_all.txt
analyse pi1 viable_pi1.txt

# byte-for-byte check (TANGO_PLAN, batch-2 launch anomaly): two sr4 batch-0 worlds (first and last
# of the batch) rerun alone with the same build and run.conf once the chain has freed the cards
until tail -n 1 $D/t2b2_chain.log | grep -qx done; do sleep 120; done
GPU=~/smol-main-6bfeaaf/target/release/smol-gpu; B=$D/t2b2_bytecheck; mkdir -p $B
ws="I0R0W0F0_WORLD1_RND01 I0R1W2F2_WORLD1_RND04"
confs=()
for w in $ws; do mkdir -p $B/$w; cp $D/t2b2_sr4/$w/run.conf $B/$w/; confs+=($B/$w/run.conf); done
(ulimit -n 65536; $GPU run --device 0 --drain 100 "${confs[@]}" > $B/gpu.out 2> $B/gpu.err); log "bytecheck gpu status $?"
for w in $ws; do
  for f in popdy001.dat species.tsv copies.tsv grid.snap; do
    if cmp -s $B/$w/$f $D/t2b2_sr4/$w/$f; then log "bytecheck $w $f SAME"; else log "bytecheck $w $f DIFFERENT"; fi
  done
done
echo done
