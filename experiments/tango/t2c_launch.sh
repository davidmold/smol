#!/bin/bash
# Two to Tango confirmatory runs (docs/tango_confirmatory.md, amendment 1): 520 worlds.
#   founders: orig (I2R0W2F2, I2R2W2F2; 40 seeds), sr4 (I2R0W2F2, I2R1W2F2, I0R1W2F2, I2R2W2F2),
#   P16 and S16 (I2R0W2F2, I2R1W2F2, I2R2W2F2); 20 seeds; WORLD1 (box) and WORLD3 (slot);
#   RANDSEED = B + 1001 k, B = 100003 orig, 200003 sr4, 300003 P16, 400003 S16; 2M steps, PHASED 1,
#   the observe base configs (paper rules, plain start), EXECLOG 1, GZIPLOGS 1; smol-gpu of the
#   EXECLOG build (adeec4b, ~/smol-execlog), --drain 100.
# run.conf is built as t2_launch.sh builds it (the founder's sequence on every AGENT line; the
# original keeps the base config's), plus EXECLOG 1 and GZIPLOGS 1.
#
#   t2c_launch.sh ROOT [--dry]
#
# Starts only when (1) the pre-run gate log GATE (default ~/gpuruns/execlog/gate_gz.log) ends with
# "fail=0" / "done" (stops, logging "GATE FAILED", if it ends otherwise) and (2) the chain log
# CHAIN (default ~/gpuruns/tango/t2b2_chain2.log) has "arm P16 end". Batches: one founder and one
# layout each (smol-gpu needs one grid and the same first AGENT per batch; 16 Dec: the first
# version mixed founders and those batches failed at once), at most 80 worlds (about 4 GB), so one
# fits on a card beside an arm's batch. One worker per card
# takes batches from a shared queue and starts a batch only when its card has >= MINMEM_MB
# (6000) free and ROOT's filesystem >= MINFREE_GB (150) free, else waits 5 min (logged once).
# A world with `done` is skipped; an interrupted world's partial output goes to
# interrupted_<time>/ and it reruns from the start (deterministic). Log: ROOT/launch.txt. Ends
# with "done".
set -u
ROOT=$(mkdir -p "$1" && cd "$1" && pwd); DRY=0; [ "${2:-}" = --dry ] && DRY=1
GPU=${GPU:-~/smol-execlog/target/release/smol-gpu}; PB=${PB:-~/smol/runs/observe/base}
GATE=${GATE:-~/gpuruns/execlog/gate_gz.log}; CHAIN=${CHAIN:-~/gpuruns/tango/t2b2_chain2.log}
DEVS=${DEVS:-0,1}; BMAX=${BMAX:-80}; MINMEM_MB=${MINMEM_MB:-6000}; MINFREE_GB=${MINFREE_GB:-150}
NS=2000000; R=$ROOT/launch.txt
ts() { date -u +%F' '%T; }
log() { echo "$(ts) $*" | tee -a $R; }
die() { log "ERROR: $*"; exit 1; }
[ -x $GPU ] || die "no smol-gpu at $GPU"
declare -A SEQ=([orig]="" [sr4]='$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH'
  [P16]='WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO^B>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB'
  [S16]='WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB')
declare -A BASE=([orig]=100003 [sr4]=200003 [P16]=300003 [S16]=400003)
declare -A NSEED=([orig]=40 [sr4]=20 [P16]=20 [S16]=20)
declare -A CONDS=([orig]="2022 2222" [sr4]="2022 2122 0122 2222" [P16]="2022 2122 2222" [S16]="2022 2122 2222")
declare -A LAYOUT=([1]=box [3]=slot)
name() { echo "I${1:0:1}R${1:1:1}W${1:2:1}F${1:3:1}"; }
declare -A Q=()
for f in orig sr4 P16 S16; do
  for wn in 1 3; do
    L=${LAYOUT[$wn]}; [ -f $PB/$L.conf ] || die "no $PB/$L.conf"
    for c in ${CONDS[$f]}; do
      for k in $(seq 0 $((${NSEED[$f]} - 1))); do
        n=$f/$(name $c)_WORLD${wn}_RND$(printf %02d $((k + 1))); s=$((${BASE[$f]} + 1001 * k))
        mkdir -p $ROOT/$n
        cf=$( { grep -v -E "^(NSTEPS|RANDSEED|PHASED|THREADS|POINTERS[A-Z_]*|LOCK_TOGGLE)[[:space:]]" $PB/$L.conf |
                  if [ -n "${SEQ[$f]}" ]; then awk -v q="${SEQ[$f]}" '$1 == "AGENT" { $2 = q } { print }'; else cat; fi
                printf 'RANDSEED %s\nNSTEPS %s\nPHASED 1\nPOINTERS %s\nGZIPLOGS 1\nEXECLOG 1\n' $s $NS $c; } )
        if [ -e $ROOT/$n/run.conf ]; then
          [ "$cf" = "$(cat $ROOT/$n/run.conf)" ] || die "$n/run.conf exists and differs"
        else echo "$cf" > $ROOT/$n/run.conf; fi
        [ -e $ROOT/$n/done ] || Q["$f $wn"]="${Q["$f $wn"]:-} $n"
      done
    done
  done
done
batches=()
for fw in "orig 1" "orig 3" "sr4 1" "sr4 3" "P16 1" "P16 3" "S16 1" "S16 3"; do
  set -- ${Q[$fw]:-}; t=$#; [ $t = 0 ] && continue
  nb=$(( (t + BMAX - 1) / BMAX )); per=$(( (t + nb - 1) / nb )); ws=("$@")
  for i in $(seq 0 $((nb - 1))); do batches+=("${ws[*]:$((i * per)):$per}"); done
done
log "T2 confirmatory: $(ls -d $ROOT/*/*_WORLD* | wc -l) worlds, ${#batches[@]} batch(es) to run on card(s) $DEVS; $GPU $(md5sum < $GPU | cut -c1-32)"
for i in "${!batches[@]}"; do set -- ${batches[$i]}; log "  batch $i: $# worlds, $1 .. ${!#}"; done
[ $DRY = 1 ] && { echo done; exit 0; }
[ ${#batches[@]} -gt 0 ] || { echo done; exit 0; }
# wait for the gate and for the chain's P16 arm
w=0
until tail -n 2 $GATE 2>/dev/null | grep -q '^done$'; do [ $w = 0 ] && log "waiting for the gate ($GATE)"; w=1; sleep 300; done
grep -q '^fail=0$' $GATE || die "GATE FAILED: $(grep '^fail=' $GATE)"
log "gate passed: $(grep -c SAME $GATE) SAME lines, fail=0"
w=0
until grep -q "arm P16 end" $CHAIN 2>/dev/null; do [ $w = 0 ] && log "waiting for the chain's P16 arm to end ($CHAIN)"; w=1; sleep 300; done
log "P16 arm ended; starting"
QF=$ROOT/.queue; LK=$ROOT/.queue.lock
printf '%s\n' "${batches[@]}" > $QF
worker() {  # card
  local dev=$1 b st t0 waited
  while true; do
    b=$(flock $LK bash -c "head -n 1 $QF; sed -i 1d $QF")
    [ -z "$b" ] && return
    waited=0
    while true; do
      fm=$(nvidia-smi --id=$dev --query-gpu=memory.free --format=csv,noheader,nounits | tr -d ' ')
      fg=$(df -BG --output=avail $ROOT | tail -n 1 | tr -dc 0-9)
      [ "$fm" -ge $MINMEM_MB ] && [ "$fg" -ge $MINFREE_GB ] && break
      [ $waited = 0 ] && log "card $dev waits (free ${fm} MB, disk ${fg} GB)"; waited=1; sleep 300
    done
    ins=()
    for n in $b; do
      d=$ROOT/$n
      if [ -n "$(ls $d | grep -v -E '^(run.conf|interrupted_.*)$')" ]; then
        ib=$d/interrupted_$(date -u +%Y%m%d%H%M%S); mkdir -p $ib; find $d -maxdepth 1 -type f ! -name run.conf -exec mv {} $ib/ \;
        log "$n: partial output moved to $(basename $ib)"
      fi
      ins+=($d/run.conf)
    done
    set -- $b; t0=$(date +%s)
    log "batch of $# ($1 ..) card $dev start"
    timeout 36000 $GPU run --device $dev --drain 100 "${ins[@]}" > $ROOT/batch_$(basename $1).card$dev.out 2> $ROOT/batch_$(basename $1).card$dev.err; st=$?
    if [ $st = 0 ]; then for n in $b; do echo "$(ts) card $dev" > $ROOT/$n/done; done; fi
    log "batch of $# ($1 ..) card $dev status $st wall $(( $(date +%s) - t0 )) s"
  done
}
IFS=, read -ra DV <<< "$DEVS"
for dv in "${DV[@]}"; do worker $dv & done
wait
log "$(ls $ROOT/*/*_WORLD*/done 2>/dev/null | wc -l) of $(ls -d $ROOT/*/*_WORLD* | wc -l) worlds done"
echo done
