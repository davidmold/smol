#!/bin/bash
# Tango long runs (docs/tango_long.md): time and disk estimate. Every sr4 I2R0W2F2 / I2R1W2F2 /
# I2R2W2F2 confirmatory world with a 2M checkpoint is resumed 2M -> 2.05M in scratch, one batch
# per layout (smol-gpu needs one grid per batch), on card DEV, as the real resume would be run.
# Scratch output only (ROOT); read-only on ~/gpuruns/tango/t2c. Waits for resume_check.sh's
# resume batch (its "res exit" line in WAITLOG) so card DEV is free.
#   timing.sh [ROOT] [WAITLOG]   (default ~/gpuruns/tango/t2long/timing, ../check.log; ends "done")
set -u
G=~/smol-execlog/target/release/smol-gpu; T=~/gpuruns/tango/t2c/sr4; DEV=${DEV:-1}; NS=50000
ROOT=${1:-~/gpuruns/tango/t2long/timing}; WAITLOG=${2:-~/gpuruns/tango/t2long/check.log}; mkdir -p $ROOT
until grep -q '^res exit' $WAITLOG 2>/dev/null; do sleep 30; done
for wn in 1 3; do
  ins=()
  for c in I2R0W2F2 I2R1W2F2 I2R2W2F2; do
    for o in $T/${c}_WORLD${wn}_RND*; do
      [ -e $o/checkpoint_2000000.txt.gz ] || continue
      d=$ROOT/W$wn/$(basename $o); mkdir -p $d
      cp $o/checkpoint_2000000.txt.gz $o/species.tsv.gz $d/
      ins+=($d/checkpoint_2000000.txt.gz)
    done
  done
  t0=$(date +%s)
  timeout 7200 $G resume --device $DEV --drain 100 --nsteps $((2000000 + NS)) "${ins[@]}" > $ROOT/W$wn.out 2> $ROOT/W$wn.err; st=$?
  t=$(( $(date +%s) - t0 ))
  kb=0; sk=0
  for i in "${ins[@]}"; do
    d=$(dirname $i); o=$T/$(basename $d)
    kb=$(( kb + $(du -sk --exclude=checkpoint_2000000.txt.gz --exclude=species.tsv.gz $d | cut -f1) ))
    sk=$(( sk + ($(stat -c %s $d/species.tsv.gz) - $(stat -c %s $o/species.tsv.gz)) / 1024 ))
  done
  alive=0; for i in "${ins[@]}"; do zcat $(dirname $i)/popdy001.dat.gz | grep -q "^$((2000000 + NS))," && alive=$((alive + 1)); done
  echo "W$wn worlds ${#ins[@]} exit $st wall $t s steps $NS steps/s $(( NS / (t > 0 ? t : 1) )) out_kb $kb species_growth_kb $sk alive_at_end $alive"
done
echo done
