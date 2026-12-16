#!/bin/bash
# EXECLOG gates on aida (GPU). NEWG/MAING = smol-gpu of this build / of main 6431777; NEWC = smol.
# 1 default GPU byte-identical to main; 2 EXECLOG 1 changes no other GPU output (checkpoints
# compared without x= tokens); 3 CPU = GPU with EXECLOG 1 (every file, exec.tsv and checkpoints
# included); 4 GPU resume from 100k gives the same exec.tsv / copies.tsv rows; 5 hand-made cases.
set -u
NEWG=~/smol-execlog/target/release/smol-gpu; MAING=~/smol-execlog-main/target/release/smol-gpu
NEWC=~/smol-execlog/target/release/smol
B=~/gpuruns/execlog; cd $B; NS=${NS:-200000}; DEV=${DEV:-1}
sums() { (cd $1 && for f in $(ls | grep -v -E '^(run.conf|log|exec.tsv|gpu.*)$' | sort); do
  case $f in checkpoint*) printf '%s  %s\n' "$(zcat $f | sed -E 's/ x=[0-9a-f]+//' | grep -v '^EXECLOG ' | md5sum | cut -c1-32)" "$f";; *) md5sum $f;; esac; done); }
allsums() { (cd $1 && for f in $(ls | grep -v -E '^(run.conf|log|gpu.*)$' | sort); do
  case $f in *.gz) printf '%s  %s\n' "$(zcat $f | md5sum | cut -c1-32)" "$f";; *) md5sum $f;; esac; done); }
fail=0
for pc in 2222 2022 0122 0022; do
  t=g_$pc; rm -rf $t; mkdir -p $t/{main,new,on,cpu,res}
  { grep -v -E '^(NSTEPS|RANDSEED|PHASED|THREADS|POINTERS)' sr4box.conf; printf 'RANDSEED 18018\nNSTEPS %s\nPHASED 1\nTHREADS 4\nPOINTERS %s\nCKPTEVERY 100000\n' $NS $pc; } > $t/base.conf
  cp $t/base.conf $t/main/run.conf; cp $t/base.conf $t/new/run.conf
  { cat $t/base.conf; echo 'EXECLOG 1'; } > $t/on/run.conf; cp $t/on/run.conf $t/cpu/run.conf
  (cd $t/main && timeout 3600 $MAING run --device $DEV run.conf > log 2>&1) &
  (cd $t/new && timeout 3600 $NEWG run --device $DEV run.conf > log 2>&1) &
  (cd $t/on && timeout 3600 $NEWG run --device $DEV run.conf > log 2>&1) &
  (cd $t/cpu && timeout 7000 $NEWC run run.conf > log 2>&1) &
  wait
  if diff <(sums $t/main) <(sums $t/new) > /dev/null; then echo "$pc GPU default=main SAME"; else echo "$pc GPU default=main DIFFERENT"; fail=1; fi
  if diff <(sums $t/new) <(sums $t/on) > /dev/null; then echo "$pc GPU on-vs-off other output SAME"; else echo "$pc GPU on-vs-off DIFFERENT"; diff <(sums $t/new) <(sums $t/on) | head -4; fail=1; fi
  if diff <(allsums $t/cpu) <(allsums $t/on) > /dev/null; then echo "$pc CPU=GPU with EXECLOG SAME ($(allsums $t/on | wc -l) files, exec.tsv $(wc -l < $t/on/exec.tsv) rows)"; else echo "$pc CPU=GPU DIFFERENT"; diff <(allsums $t/cpu) <(allsums $t/on) | head -6; fail=1; fi
  cp $t/on/checkpoint_100000.txt.gz $t/on/species.tsv $t/res/
  (cd $t/res && timeout 3600 $NEWG resume --device $DEV checkpoint_100000.txt.gz > log 2>&1)
  for f in exec.tsv copies.tsv; do
    if diff <(awk -F'\t' '$1 > 100000' $t/on/$f) $t/res/$f > /dev/null; then echo "$pc GPU resume $f SAME ($(wc -l < $t/res/$f) rows)"; else echo "$pc GPU resume $f DIFFERENT"; fail=1; fi
  done
done
# hand-made cases (PHASED 1) on the GPU, and the same checkpoints on the CPU
rm -rf hand_gpu hand_cpu; python3 mk.py make hand_gpu gpu; python3 mk.py make hand_cpu gpu
for d in hand_gpu/*/; do (cd $d && timeout 120 $NEWG resume --device $DEV checkpoint_1.txt.gz > log 2>&1 || tail -3 log); done
for d in hand_cpu/*/; do (cd $d && timeout 120 $NEWC resume checkpoint_1.txt.gz > log 2>&1 || tail -3 log); done
python3 mk.py check hand_gpu gpu
for d in hand_gpu/*/; do n=$(basename $d); if diff <(allsums hand_cpu/$n) <(allsums hand_gpu/$n) > /dev/null; then echo "hand $n CPU=GPU SAME"; else echo "hand $n CPU=GPU DIFFERENT"; fail=1; fi; done
echo "fail=$fail"; echo done
