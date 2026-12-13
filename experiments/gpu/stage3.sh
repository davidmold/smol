#!/bin/bash
# Stage 3 of docs/gpu_paper.md, unattended. Usage on aida: setsid nohup stage3.sh L2PID &
#  1. wait until the L2 driver (pid L2PID) has exited and both cards have had no compute process
#     for two checks 5 minutes apart (David, 11 Dec: the phased arm runs after L2 finishes);
#  2. phased arm: paper_launch.sh box paper_box_ph 40 2000000 (seeds 18018 + 1001k, k = 0..39),
#     both cards;
#  3. wait for the sequential arm (runs/paper_box_seq, k = 10..39; k = 0..9 are observe/box):
#     every world's log has EXTINCT or step 2000000;
#  4. section 18 windows in $W/cls/{seq,ph}/seed<N>/t<T>/ for each world alive at T: at 1M the
#     run's own copies.tsv over (1M, 1.02M]; at 2M a 20k-step resume (CPU: ~/smol-src for SEQ,
#     this build's smol for PH, PHASED 1 from the checkpoint: identical to the GPU by gate P3);
#  5. paper_compare.py -> experiments' results file $OUT.
set -u
L2PID=$1
HERE=$(cd "$(dirname "$0")" && pwd)
RUNS=~/smol/runs; SEQ=$RUNS/paper_box_seq; PH=$RUNS/paper_box_ph; OBS=$RUNS/observe/box
W=${W:-~/gpuruns/paper/stage3}; OUT=$W/stage3_results.txt; LOG=$W/stage3.log
CSEQ=~/smol-src/target/release/smol; CPH=~/smol-gpu-paper/target/release/smol
mkdir -p $W
say() { echo "$(date -u +%F' '%T) $*" >> $LOG; }
idle() { [ -z "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader)" ]; }

say "waiting for L2 (pid $L2PID) and idle cards"
while kill -0 $L2PID 2>/dev/null; do sleep 300; done
while :; do idle && { sleep 300; idle && break; }; sleep 300; done
say "cards idle; launching the phased arm"
$HERE/paper_launch.sh box paper_box_ph 40 2000000 --devices 0,1 \
  --desc "2021 paper rules (COMPAT_PARTNER, ENCOUNTER_TURN, COMPAT_DELETION; DECAY 0.0005, MUTATE 0.0002), box layout, PHASED 1 on smol-gpu (~/smol-gpu-paper, gated byte-identical to CPU PHASED 1), seeds k = 0..39; stage 3 of docs/gpu_paper.md (sequential vs phased)" >> $LOG 2>&1
say "phased arm finished: $(ls $PH/seed*/done 2>/dev/null | wc -l) of 40 done"

seqdirs=""; for k in $(seq 0 39); do s=$((18018 + 1001 * k)); if [ $k -lt 10 ]; then seqdirs="$seqdirs $OBS/seed$s"; else seqdirs="$seqdirs $SEQ/seed$s"; fi; done
phdirs=""; for k in $(seq 0 39); do phdirs="$phdirs $PH/seed$((18018 + 1001 * k))"; done
fin() { grep -q -E "^(EXTINCT at step|Step 2000000 done)" $1/log.txt 2>/dev/null; }
say "waiting for the sequential arm"
while :; do n=0; for d in $seqdirs; do fin $d && n=$((n + 1)); done; [ $n = 40 ] && break; sleep 300; done
for d in $phdirs; do fin $d || say "WARNING: $d not finished"; done
say "both arms finished; classification windows"

jobs=$W/windows.txt; : > $jobs
# 1M: the run's own copies.tsv over (1M, 1.02M] (the run continues past 1M). 2M: a 20k resume
# with a copy of the run's species.tsv beside the checkpoint: without it the resumed run does not
# know the earlier species and gives exact copies new ids (P share 0 instead of 0.38 on observe
# seed 20020 at 1M); with it, its copies.tsv equals the original run's window byte for byte.
# The copy is deleted afterwards (resume appends to it, so the run's own file is never used).
for arm in seq ph; do
  dirs=$seqdirs; exe=$CSEQ; [ $arm = ph ] && { dirs=$phdirs; exe=$CPH; }
  for d in $dirs; do
    c=$W/cls/$arm/$(basename $d)/t1000000
    if [ -f $d/checkpoint_1000000.txt.gz ] && [ ! -f $c/status ]; then
      mkdir -p $c; ln -sf $d/checkpoint_1000000.txt.gz $c/
      awk -F'\t' '$1 > 1000000 && $1 <= 1020000' $d/copies.tsv > $c/copies.tsv && echo 0 > $c/status
    fi
    c=$W/cls/$arm/$(basename $d)/t2000000
    [ -f $d/checkpoint_2000000.txt.gz ] || continue
    [ -f $c/status ] && [ "$(cat $c/status)" = 0 ] && continue
    rm -rf $c; mkdir -p $c; cp $d/checkpoint_2000000.txt.gz $d/species.tsv $c/
    echo "cd $c && $exe resume checkpoint_2000000.txt.gz --nsteps 2020000 > log.txt 2>&1; echo \$? > status; rm -f species.tsv" >> $jobs
  done
done
xargs -P 10 -I{} sh -c '{}' < $jobs
say "windows done: $(grep -L '^0$' $W/cls/*/*/*/status 2>/dev/null | wc -l) failed; $(ls -d $W/cls/*/*/t* | wc -l) windows"

~/smenv/bin/python $HERE/paper_compare.py --seq $seqdirs --ph $phdirs --cls $W/cls \
  --react ~/smol-src/target/release/smol-react > $OUT 2> $W/compare.err
say "comparison written to $OUT (status $?)"
date -u +%F' '%T > $W/stage3.done
