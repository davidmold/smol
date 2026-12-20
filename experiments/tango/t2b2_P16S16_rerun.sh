#!/bin/bash
# P16 and S16 analysis reruns with the T1-non-viable conditions whose worlds replicate in the arena
# (20 Dec 2026, David; check in t2b2/nv_P16S16, TANGO_PLAN "P16 and S16: the T1-non-viable
# survivors"), one founder at a time, P16 first. As t2b2_pi1_rerun.sh: same steps and code as
# t2b2_analysis.sh's analyse() (script md5s recorded in script.md5, unchanged since the first runs).
#   P16 26 -> 30: + I0R0W0F2 I0R0W2F2 I0R2W0F0 I0R2W2F0
#   S16 28 -> 34: + I0R0W1F2 I0R0W2F2 I0R1W2F2 I0R2W0F2 I0R2W1F2 I0R2W2F2
# (P16 I0R0W0F2 and S16 I0R2W0F2 are carried by a screen-passing ^ point mutant, not a self-made
# helper; included, flagged in the report.) The first runs' outputs are kept: t2b2_<f>_eq.vNN,
# t2b2_<f>_eq.vNN.log, t2b2_<f>_an.vNN, viable_<f>.vNN.txt (NN = their condition count).
#
#   t2b2_P16S16_rerun.sh DIR    (DIR = ~/gpuruns/tango; log lines, ends with "done")
set -u
D=$(cd "$1" && pwd); PY=~/smenv/bin/python; export JOBS=10
cd $D
log() { echo "$(date -u +%F' '%T) $*"; }
rerun() {  # founder old_count new_digits...
  local a=$1 nn=$2; shift 2
  local R=$D/t2b2_$a E=$D/t2b2_${a}_eq O=$D/t2b2_${a}_an v=$D/viable_$a.txt st
  export IRMAP=$D/irmap/irmap_$a.tsv
  [ -s $IRMAP ] || { log "arm $a analysis FAILED: no $IRMAP"; return 1; }
  if [ ! -e $D/viable_$a.v$nn.txt ]; then
    [ "$(wc -l < $v)" = $nn ] || { log "arm $a: $v does not hold $nn conditions"; return 1; }
    mv $E $E.v$nn; mv $E.log $E.v$nn.log; mv $O $O.v$nn
    cp $v $D/viable_$a.v$nn.txt
    { cat $D/viable_$a.v$nn.txt; printf '%s\n' "$@"; } | sort -u > $v.new
    mv $v.new $v
  fi
  log "$a rerun: $(wc -l < $v) conditions in $v"
  mkdir -p $O
  for c in cache_viable.tsv cache_selfrep_s5.tsv cache_pairs_s5.tsv; do
    [ -e $O/$c ] || cp $D/t2an2/$c $O/$c
  done
  md5sum $D/t2_analysis.py $D/t2_equiv.py $D/net_family.py $D/net_track.py > $O/script.md5
  cmp -s <(awk '{print $1}' $O/script.md5) <(awk '{print $1}' $O.v$nn/script.md5) \
    || { log "arm $a analysis FAILED: script md5 differs from the first run"; return 1; }
  VIABLE=$v $PY t2_equiv.py $R $E > $E.log 2>&1; st=$?; log "$a equiv: status $st: $(tail -n 1 $E.log)"
  [ $st = 0 ] || { log "arm $a analysis FAILED at equiv"; return 1; }
  VIABLE=$v $PY t2_analysis.py nulls $R $O > $O/nulls.log 2>&1; st=$?; log "$a nulls: status $st: $(tail -n 1 $O/nulls.log)"
  [ $st = 0 ] || { log "arm $a analysis FAILED at nulls"; return 1; }
  VIABLE=$v $PY t2_analysis.py run $R $O > $O/run.log 2>&1; st=$?; log "$a run: status $st: $(tail -n 1 $O/run.log)"
  [ $st = 0 ] || { log "arm $a analysis FAILED at run"; return 1; }
  mkdir -p $O/net
  awk -F'\t' -v R=$R 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} {print $h["cond"]":"$h["regime"]":"$h["world"]"="R"/"$h["world"]}' \
    $O/alive_worlds.tsv > $O/net/list.txt
  $PY net_track.py $O/net/track.tsv $(cat $O/net/list.txt) > $O/net/track.log 2>&1; st=$?
  log "$a net_track: status $st: $(tail -n 1 $O/net/track.log 2>/dev/null)"
  [ $st = 0 ] || { log "arm $a analysis FAILED at net_track"; return 1; }
  log "arm $a analysis complete ($(wc -l < $v) conditions)"
}
rerun P16 26 0002 0022 0200 0220 && rerun S16 28 0012 0022 0122 0202 0212 0222
echo done
