#!/bin/bash
# Measured executors (David, 16 Dec 2026): resume T2 survivors from their 1.5M checkpoint to 2M
# with EXECLOG 1 on the execlog build, in new directories (originals untouched):
#   b1:  all 71 batch-1 survivors (t2an3/alive_worlds.tsv), one batch on card 1;
#   sr4: 20 sr4 other-strand survivors, 10 other/act + 10 other/pas, taken round-robin over the
#        conditions of each level in name order (first surviving seed of each condition, then the
#        second...), one batch on card 0.
# Then t2x_analysis.py on each set. Ends with "done".
set -u
G=~/smol-execlog/target/release/smol-gpu; T=~/gpuruns/tango; X=$T/t2x; PY=~/smenv/bin/python
log(){ echo "$(date '+%F %T') $*"; }
mkdir -p $X/b1 $X/sr4
awk -F'\t' 'NR>1{print $1}' $T/t2an3/alive_worlds.tsv > $X/b1.list
$PY - $T/t2b2_sr4_an/alive_worlds.tsv > $X/sr4.list <<'PY'
import sys, collections
rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])][1:]
for lev in ("other/act", "other/pas"):
    by = collections.defaultdict(list)
    for r in rows:
        if r[2] == lev:
            by[r[1]].append(r[0])
    cs = sorted(by); pick = []; i = 0
    while len(pick) < 10:
        for c in cs:
            ws = sorted(by[c])
            if i < len(ws) and len(pick) < 10:
                pick.append(ws[i])
        i += 1
    print("\n".join(pick))
PY
log "b1 $(wc -l < $X/b1.list) worlds, sr4 $(wc -l < $X/sr4.list) worlds"
stage(){  # set src
  local ins=()
  for w in $(cat $X/$1.list); do
    d=$X/$1/$w; mkdir -p $d
    [ -e $d/checkpoint_1500000.txt.gz ] || cp $2/$w/checkpoint_1500000.txt.gz $2/$w/species.tsv.gz $d/
    ins+=($d/checkpoint_1500000.txt.gz)
  done
  echo "${ins[@]}"
}
B1=$(stage b1 $T/t2b1); S4=$(stage sr4 $T/t2b2_sr4)
(timeout 14400 $G resume --device 1 --drain 100 --nsteps 2000000 --set EXECLOG=1 $B1 > $X/b1.out 2> $X/b1.err; log "b1 resume exit $?") &
(timeout 14400 $G resume --device 0 --drain 100 --nsteps 2000000 --set EXECLOG=1 $S4 > $X/sr4.out 2> $X/sr4.err; log "sr4 resume exit $?") &
wait
for s in b1 sr4; do
  src=$T/t2b1; [ $s = sr4 ] && src=$T/t2b2_sr4
  args=(); for w in $(cat $X/$s.list); do args+=("$w=$X/$s/$w=$src/$w"); done
  (cd $T && $PY t2x_analysis.py $X/an_$s.tsv "${args[@]}" > $X/an_$s.log 2>&1); log "$s analysis exit $?: $(tail -n 1 $X/an_$s.log)"
done
log done
