#!/bin/bash
# Tango long runs (docs/tango_long.md, Amendment 1): resume every sr4 I2R0W2F2 / I2R1W2F2 / I2R2W2F2
# confirmatory world alive at 2M (has checkpoint_2000000) to 10,000,000 steps.
#   each world in ROOT/<world>, seeded with a copy of its checkpoint_2000000.txt.gz and
#   species.tsv.gz (the t2x pattern); the confirmatory directories (T) are only read.
#   one batch per layout: WORLD1 on card 0, WORLD3 on card 1 (smol-gpu needs one grid per batch);
#   the confirmatory build (~/smol-execlog, md5 checked), --drain 100, timeout 16 h per batch.
#   a world gets `done` when its batch exits 0. Refuses to start if a world directory already has
#   output beyond the two seeded files. Log: ROOT/launch.txt; ends with "done".
#   launch.sh [ROOT] [--dry]          (default ~/gpuruns/tango/t2long/sr4)
set -u
G=~/smol-execlog/target/release/smol-gpu; MD5=465b85fc96ddb6ad313102b2cf7a6328
T=~/gpuruns/tango/t2c/sr4; ROOT=${1:-~/gpuruns/tango/t2long/sr4}; DRY=0; [ "${2:-}" = --dry ] && DRY=1
NS=10000000; TMO=57600; MINFREE_GB=100
mkdir -p $ROOT; R=$ROOT/launch.txt
ts() { date -u +%F' '%T; }
log() { echo "$(ts) $*" | tee -a $R; }
die() { log "ERROR: $*"; echo done; exit 1; }
[ "$(md5sum < $G | cut -c1-32)" = $MD5 ] || die "smol-gpu md5 is not $MD5"
fg=$(df -BG --output=avail $ROOT | tail -n 1 | tr -dc 0-9); [ $fg -ge $MINFREE_GB ] || die "only $fg GB free"
declare -A IN=([1]="" [3]="")
n=0
for c in I2R0W2F2 I2R1W2F2 I2R2W2F2; do
  for wn in 1 3; do
    for o in $T/${c}_WORLD${wn}_RND*; do
      [ -e $o/checkpoint_2000000.txt.gz ] || continue
      w=$(basename $o); d=$ROOT/$w
      if [ -d $d ]; then
        extra=$(ls $d | grep -v -x -E 'checkpoint_2000000.txt.gz|species.tsv.gz')
        [ -z "$extra" ] || die "$d already has output ($extra)"
      fi
      if [ $DRY = 0 ]; then
        mkdir -p $d; cp $o/checkpoint_2000000.txt.gz $o/species.tsv.gz $d/
        cmp -s $o/checkpoint_2000000.txt.gz $d/checkpoint_2000000.txt.gz && cmp -s $o/species.tsv.gz $d/species.tsv.gz || die "copy $w"
      fi
      IN[$wn]="${IN[$wn]} $d/checkpoint_2000000.txt.gz"; n=$((n + 1))
    done
  done
done
log "tango long: $n worlds (WORLD1 $(echo ${IN[1]} | wc -w) on card 0, WORLD3 $(echo ${IN[3]} | wc -w) on card 1) to $NS; $G $MD5; disk ${fg} GB free"
[ $DRY = 1 ] && { echo done; exit 0; }
run() {  # layout card
  local wn=$1 dev=$2 t0 st
  t0=$(date +%s); log "WORLD$wn card $dev start"
  timeout $TMO $G resume --device $dev --drain 100 --nsteps $NS ${IN[$wn]} > $ROOT/batch_WORLD$wn.card$dev.out 2> $ROOT/batch_WORLD$wn.card$dev.err; st=$?
  if [ $st = 0 ]; then for i in ${IN[$wn]}; do echo "$(ts) card $dev" > $(dirname $i)/done; done; fi
  log "WORLD$wn card $dev status $st wall $(( $(date +%s) - t0 )) s"
}
run 1 0 &
run 3 1 &
wait
log "$(ls $ROOT/*/done 2>/dev/null | wc -l) of $n worlds done"
echo done
