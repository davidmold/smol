#!/bin/bash
# Two to Tango T2 batch 1 (docs/two_to_tango.md section 5; TANGO_PLAN): the original seed
# replicator, normal start (no POINTERS_WEND / POINTERS_FEND), all 81 POINTERS conditions, block
# worlds 1 (box: 125 x 100) and 3 (slot: 250 x 50), 20 seeds each, 2M steps, the arena's paper
# rules (the observe base configs: COMPAT_PARTNER, ENCOUNTER_TURN, COMPAT_DELETION, DECAY 0.0005,
# MUTATE 0.0002), PHASED 1 on smol-gpu.
#
#   t2_launch.sh ROOT [--dry]
#
# Worlds: ROOT/<I.R.W.F.>_WORLD<1|3>_RND<01-20>/ (run.conf and the per-world outputs, the layout
# of paper_launch.sh). RNDnn = RANDSEED 18018 + 1001 (nn - 1), the project's seed list; the same
# 20 seeds in every condition and both worlds (matched).
#
# Batches (a batch needs one grid shape, so one world): the 16 conditions where T1 found the seed
# viable with the plain start (I in {1,2}, R in {0,2}, W in {1,2}, F in {1,2}) in batches of
# 160 (expected to live to 2M; 240 box worlds need ~11 GB at --drain 100 on a 16 GB card), first;
# then the 65 others in batches of up to 240 (expected extinct by ~30k steps). One worker per card
# takes batches from a shared queue. A world with a `done` file is skipped; an interrupted world's
# partial output is moved to interrupted_<time>/ and the world reruns from the start
# (deterministic). Batch status, wall time and the binary's md5 go to ROOT/launch.txt; ends with
# a "done" line on stdout.
#
# Env: GPU (default ~/smol-main-6bfeaaf/target/release/smol-gpu, tag tango-v1), PB (layout configs,
# ~/smol/runs/observe/base), DEVS (0,1), NSTEPS (2000000), NSEED (20), DRAIN (100), BV (160), BD (240)
#
# Batch 2 (14 Dec 2026): SEEDSEQ replaces the seed sequence on every AGENT line (the same 121-copy
# block); VIABLE names a file of condition digit codes (e.g. 1111) batched as expected to live
# (default: the classic seed's T1 rule above); LABEL names the batch in launch.txt. With none of
# them set, every run.conf is as batch 1's.
#
# 15 Dec 2026 (David, after batch 2 filled aida's root): GZIPLOGS (default 1) adds `GZIPLOGS 1` to
# every new run.conf, so popdy001.dat, species.tsv, copies.tsv and lives.tsv are written gzipped
# (decompressed, byte-identical to a plain run; the analysis tools read either); GZIPLOGS=0 gives
# the old run.conf. Free-space guard: before each batch a worker waits (logging "LOW SPACE" in
# launch.txt, rechecking every 5 min) until the free space on ROOT's filesystem is at least
# max(MINFREE_GB, the batch's estimated size); estimate = worlds x max(EST_MB, the mean size of up
# to 10 finished worlds of ROOT) (MINFREE_GB 150, EST_MB 300).
set -u
SEEDSEQ=${SEEDSEQ:-}; VIABLE=${VIABLE:-}; LABEL=${LABEL:-T2 batch 1}
GPU=${GPU:-~/smol-main-6bfeaaf/target/release/smol-gpu}; PB=${PB:-~/smol/runs/observe/base}
DEVS=${DEVS:-0,1}; NS=${NSTEPS:-2000000}; NSEED=${NSEED:-20}; DRAIN=${DRAIN:-100}
BV=${BV:-160}; BD=${BD:-240}
GZ=${GZIPLOGS:-1}; MINFREE_GB=${MINFREE_GB:-150}; EST_MB=${EST_MB:-300}
die() { echo "t2_launch: $*" >&2; exit 2; }
[ $# -ge 1 ] || die "usage: t2_launch.sh ROOT [--dry]"
ROOT=$1; DRY=0; [ "${2:-}" = --dry ] && DRY=1
[ -x $GPU ] || die "no smol-gpu at $GPU"
mkdir -p $ROOT && ROOT=$(cd $ROOT && pwd) || die "cannot create $ROOT"
R=$ROOT/launch.txt

if [ -n "$VIABLE" ]; then
  [ -f "$VIABLE" ] || die "no VIABLE file $VIABLE"
  viable() { grep -qx "$1" "$VIABLE"; }
else
  viable() { [[ ${1:0:1} != 0 && ${1:1:1} != 1 && ${1:2:1} != 0 && ${1:3:1} != 0 ]]; }
fi
[ -z "$SEEDSEQ" ] || [[ "$SEEDSEQ" =~ ^[A-Z\$%^?}\>=]+$ ]] || die "SEEDSEQ has symbols outside the alphabet"
name() { echo "I${1:0:1}R${1:1:1}W${1:2:1}F${1:3:1}"; }
declare -A LAYOUT=([1]=box [3]=slot)
lv=(); ld=()   # "world batchsize name name ..." per group: viable groups run first
for wn in 1 3; do
  L=${LAYOUT[$wn]}; [ -f $PB/$L.conf ] || die "no $PB/$L.conf"
  v=""; d=""
  for i in 0 1 2; do for r in 0 1 2; do for w in 0 1 2; do for f in 0 1 2; do
    c=$i$r$w$f
    for k in $(seq 0 $((NSEED - 1))); do
      n=$(name $c)_WORLD${wn}_RND$(printf %02d $((k + 1))); s=$((18018 + 1001 * k))
      mkdir -p $ROOT/$n
      cf=$( { grep -v -E "^(NSTEPS|RANDSEED|PHASED|THREADS|POINTERS[A-Z_]*|LOCK_TOGGLE)[[:space:]]" $PB/$L.conf |
                if [ -n "$SEEDSEQ" ]; then awk -v q="$SEEDSEQ" '$1 == "AGENT" { $2 = q } { print }'; else cat; fi
              printf 'RANDSEED %s\nNSTEPS %s\nPHASED 1\nPOINTERS %s\n' $s $NS $c
              [ "$GZ" = 1 ] && printf 'GZIPLOGS 1\n'; } )
      if [ -e $ROOT/$n/run.conf ]; then
        [ "$cf" = "$(cat $ROOT/$n/run.conf)" ] || die "$n/run.conf exists and differs"
      else echo "$cf" > $ROOT/$n/run.conf; fi
      [ -e $ROOT/$n/done ] && continue
      if viable $c; then v="$v $n"; else d="$d $n"; fi
    done
  done; done; done; done
  lv+=("$wn $BV$v"); ld+=("$wn $BD$d")
done
# split each group into near-equal batches of at most its size
batches=()
for g in "${lv[@]}" "${ld[@]}"; do
  set -- $g; wn=$1; b=$2; shift 2; t=$#; [ $t = 0 ] && continue
  nb=$(( (t + b - 1) / b )); per=$(( (t + nb - 1) / nb )); ws=("$@")
  for i in $(seq 0 $((nb - 1))); do batches+=("${ws[*]:$((i * per)):$per}"); done
done
echo "$(date -u +%F' '%T) $LABEL: $(ls -d $ROOT/*_WORLD* | wc -l) worlds, ${#batches[@]} batch(es) to run on card(s) $DEVS; $GPU $(md5sum < $GPU | cut -c1-32)" | tee -a $R
for i in "${!batches[@]}"; do set -- ${batches[$i]}; echo "  batch $i: $# worlds, $1 .. ${!#}" | tee -a $R; done
[ $DRY = 1 ] && { echo done; exit 0; }
[ ${#batches[@]} -gt 0 ] || { echo done; exit 0; }

est_mb() {  # worlds: estimated MB for a batch of this many worlds
  local per=$EST_MB m
  m=$(ls -d $ROOT/*_WORLD*/done 2>/dev/null | head -n 10 | xargs -r -n1 dirname | xargs -r du -sm | awk '{s += $1; n++} END {if (n) printf "%d", s / n}')
  [ -n "$m" ] && [ "$m" -gt "$per" ] && per=$m
  echo $(( $1 * per ))
}
space_wait() {  # card nworlds first: wait until free space >= max(MINFREE_GB, estimate)
  local need avail warned=0
  need=$(est_mb $2); [ $need -lt $((MINFREE_GB * 1024)) ] && need=$((MINFREE_GB * 1024))
  while avail=$(df -Pm $ROOT | awk 'NR == 2 {print $4}'); [ "$avail" -lt "$need" ]; do
    if [ $warned = 0 ] || [ $((warned % 12)) = 0 ]; then
      echo "$(date -u +%F' '%T) LOW SPACE: card $1 waits before the batch starting $3 ($2 worlds): $((avail / 1024)) GB free < $((need / 1024)) GB needed" | tee -a $R
    fi
    warned=$((warned + 1)); sleep ${SPACE_POLL:-300}
  done
  [ $warned -gt 0 ] && echo "$(date -u +%F' '%T) SPACE OK: card $1 resumes ($((avail / 1024)) GB free)" | tee -a $R
  return 0
}
run_batch() {  # card worlds...
  local dev=$1 w f ins=() got=() t0=$(date +%s) st ts=$(date -u +%Y%m%dT%H%M%S); shift
  cd $ROOT
  space_wait $dev $# $1
  # claim every world (atomic mkdir); if any is already claimed, release ours and skip the batch
  for w in "$@"; do
    if mkdir $w/.claim 2>/dev/null; then got+=($w); else
      for f in "${got[@]}"; do rmdir $f/.claim; done
      echo "$(date -u +%F' '%T) DUPLICATE CLAIM: card $dev skipped the batch starting $1 ($w already claimed)" | tee -a $R
      return 0
    fi
  done
  # a world finished since the queue was built (e.g. by another launcher) is never rerun
  local fin=()
  for w in "$@"; do [ -e $w/done ] && fin+=($w); done
  if [ ${#fin[@]} -gt 0 ]; then
    for w in "$@"; do rmdir $w/.claim; done
    echo "$(date -u +%F' '%T) ALREADY DONE: card $dev skipped the batch starting $1 (${#fin[@]} of $# worlds finished)" | tee -a $R
    return 0
  fi
  for w in "$@"; do
    f=$(cd $w && ls | grep -v -E '^(run\.conf|interrupted_.*)$')   # (.claim is hidden from ls)
    if [ -n "$f" ]; then
      mkdir $w/interrupted_$ts && (cd $w && mv $f interrupted_$ts/)
      echo "  $w: partial output moved to interrupted_$ts" >> $R
    fi
    ins+=($w/run.conf)
  done
  ulimit -n 65536
  $GPU run --device $dev --drain $DRAIN "${ins[@]}" > batch_$1.card$dev.out 2> batch_$1.card$dev.err; st=$?
  [ $st = 0 ] && for w in "$@"; do date -u +%F' '%T > $w/done; done
  for w in "$@"; do rmdir $w/.claim 2>/dev/null; done
  echo "$(date -u +%F' '%T) batch of $# ($1 ..) card $dev status $st wall $(( $(date +%s) - t0 )) s" | tee -a $R
}
Q=$ROOT/.queue.$$; mkdir -p $Q
# Claims (changed 14 Dec 2026 after batch 2's sr4 arm launched batch 0 on both cards at once, cause
# not found): each claim is made under an exclusive flock on the queue and written to a claim
# ledger (card, slot, pid); run_batch also claims each world, so a batch is never run twice.
L=$ROOT/claims.txt
worker() {  # card
  local i=0 b ok
  for b in "${batches[@]}"; do
    i=$((i + 1))
    ok=$( { flock -x 9; if mkdir $Q/$i 2>/dev/null; then echo 1; else echo 0; fi; } 9> $Q.lock )
    echo "$(date -u +%F' '%T.%N) card $1 slot $i $( [ "$ok" = 1 ] && echo claimed || echo taken ) pid $BASHPID" >> $L
    [ "$ok" = 1 ] || continue
    run_batch $1 $b
  done
}
IFS=, read -ra cards <<< "$DEVS"
for c in "${cards[@]}"; do worker $c & done
wait
rm -rf $Q $Q.lock
echo "$(date -u +%F' '%T) $LABEL finished: $(ls $ROOT/*/done 2>/dev/null | wc -l) of $(ls -d $ROOT/*_WORLD* | wc -l) done" | tee -a $R
echo done
