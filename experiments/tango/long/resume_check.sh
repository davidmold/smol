#!/bin/bash
# Tango long runs (docs/tango_long.md), pre-resume check: exact resume on one sr4 confirmatory world
# per arm (I2R0W2F2, I2R1W2F2, I2R2W2F2; WORLD3 RND01, alive at 2M), with the confirmatory build.
#   cont/<w>: a continuous run from step 0 to 2.1M (the world's run.conf with NSTEPS 2100000),
#             one batch of 3 on card 0
#   res/<w>:  resume from the original's checkpoint_2000000 (+ species.tsv.gz) to 2.1M, one batch
#             of 3 on card 1
# Checks (decompressed text, md5):
#   A. continuous up to 2M = the original: checkpoint_2000000; each log's original content is a
#      prefix of the continuous one
#   B. continuous = original (rows <= 2M, i.e. the whole original file) + resumed rows > 2M, for
#      popdy001.dat, copies.tsv, exec.tsv, lives.tsv; species.tsv whole file; checkpoint_2100000;
#      grid.snap (2.1M)
# lives.tsv is expected to differ: OFFSPRINGLOG 1 (on in these configs) does not checkpoint birth
# steps (docs/findings.md, Dec 4 side checks; TANGO_PLAN G4). Read-only on ~/gpuruns/tango/t2c.
#   resume_check.sh [ROOT]      (default ~/gpuruns/tango/t2long/check; ends with "done")
#   COMPARE_ONLY=1 resume_check.sh [ROOT]   redo the comparisons on existing output (no runs)
# Checkpoints are compared without the config block's NSTEPS line (it records each run's own
# NSTEPS); grid.snap holds a snapshot every SNAPEVERY, so continuous = original + resumed.
set -u
G=~/smol-execlog/target/release/smol-gpu; T=~/gpuruns/tango/t2c/sr4
ROOT=${1:-~/gpuruns/tango/t2long/check}; mkdir -p $ROOT/cont $ROOT/res
W="I2R0W2F2_WORLD3_RND01 I2R1W2F2_WORLD3_RND01 I2R2W2F2_WORLD3_RND01"
echo "smol-gpu $(md5sum < $G | cut -c1-32) (confirmatory: 465b85fc96ddb6ad313102b2cf7a6328)"
if [ "${COMPARE_ONLY:-0}" = 0 ]; then
ci=(); ri=()
for w in $W; do
  [ -e $T/$w/checkpoint_2000000.txt.gz ] || { echo "ERROR no 2M checkpoint for $w"; exit 1; }
  mkdir -p $ROOT/cont/$w $ROOT/res/$w
  sed 's/^NSTEPS 2000000$/NSTEPS 2100000/' $T/$w/run.conf > $ROOT/cont/$w/run.conf
  [ "$(diff $T/$w/run.conf $ROOT/cont/$w/run.conf | grep -c '^[<>]')" = 2 ] || { echo "ERROR conf edit $w"; exit 1; }
  cp $T/$w/checkpoint_2000000.txt.gz $T/$w/species.tsv.gz $ROOT/res/$w/
  ci+=($ROOT/cont/$w/run.conf); ri+=($ROOT/res/$w/checkpoint_2000000.txt.gz)
done
t0=$(date +%s)
( timeout 14400 $G run --device 0 --drain 100 "${ci[@]}" > $ROOT/cont.out 2> $ROOT/cont.err; echo "cont exit $? wall $(( $(date +%s) - t0 )) s" ) &
( timeout 3600 $G resume --device 1 --drain 100 --nsteps 2100000 "${ri[@]}" > $ROOT/res.out 2> $ROOT/res.err; echo "res exit $? wall $(( $(date +%s) - t0 )) s" ) &
wait
fi
cat_() { if [ -e $1.gz ]; then zcat $1.gz; elif [ -e $1 ]; then cat $1; fi; }
m() { md5sum | cut -c1-32; }
fail=0
ok() { if [ "$2" = "$3" ]; then echo "  SAME $1"; else echo "  DIFF $1"; [ "${4:-}" = expected ] || fail=$((fail + 1)); fi; }
post() {  # rows of a log with a numeric first field > 2M (field separator $1)
  awk -F"$1" '$1 ~ /^[0-9]+$/ && $1 > 2000000'
}
ck() {  # checkpoint text without the config block's NSTEPS line (it records the run's own NSTEPS)
  zcat $1 | grep -v '^NSTEPS '
}
for w in $W; do
  o=$T/$w; c=$ROOT/cont/$w; r=$ROOT/res/$w
  echo "$w"
  ok "A checkpoint_2000000 (NSTEPS line excluded)" "$(ck $o/checkpoint_2000000.txt.gz | m)" "$(ck $c/checkpoint_2000000.txt.gz | m)"
  ok "A checkpoint_2000000 differs only in NSTEPS" 1 "$(diff <(zcat $o/checkpoint_2000000.txt.gz) <(zcat $c/checkpoint_2000000.txt.gz) | grep -c '^[<>]' | awk '{print ($1 == 2)}')"
  for f in popdy001.dat copies.tsv exec.tsv lives.tsv species.tsv; do
    n=$(cat_ $o/$f | wc -l)
    ok "A $f prefix ($n lines)" "$(cat_ $o/$f | m)" "$(cat_ $c/$f | head -n $n | m)"
  done
  ok "B popdy001.dat" "$(cat_ $c/popdy001.dat | m)" "$( { cat_ $o/popdy001.dat; cat_ $r/popdy001.dat | post , ; } | m)"
  for f in copies.tsv exec.tsv; do
    ok "B $f" "$(cat_ $c/$f | m)" "$( { cat_ $o/$f; cat_ $r/$f | post '\t'; } | m)"
  done
  ok "B lives.tsv (OFFSPRINGLOG; expected to differ)" "$(cat_ $c/lives.tsv | m)" "$( { cat_ $o/lives.tsv; cat_ $r/lives.tsv | post '\t'; } | m)" expected
  ok "B species.tsv" "$(cat_ $c/species.tsv | m)" "$(cat_ $r/species.tsv | m)"
  ok "B checkpoint_2100000 (NSTEPS line excluded)" "$(ck $c/checkpoint_2100000.txt.gz | m)" "$(ck $r/checkpoint_2100000.txt.gz | m)"
  ok "B grid.snap (original + resumed)" "$(m < $c/grid.snap)" "$(cat $o/grid.snap $r/grid.snap | m)"
  echo "  rows > 2M: popdy $(cat_ $r/popdy001.dat | post , | wc -l), copies $(cat_ $r/copies.tsv | post '\t' | wc -l), exec $(cat_ $r/exec.tsv | post '\t' | wc -l)"
  echo "  resumed output 2M->2.1M: $(du -sk --exclude=checkpoint_2000000.txt.gz --exclude=species.tsv.gz $r | cut -f1) KB (+ species.tsv.gz growth $(( $(stat -c %s $r/species.tsv.gz) - $(stat -c %s $o/species.tsv.gz) )) B)"
done
echo "fail=$fail"
echo done
