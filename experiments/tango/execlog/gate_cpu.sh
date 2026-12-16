#!/bin/bash
# EXECLOG CPU gates. NEW = this build, MAIN = committed main (6431777).
# 1 default byte-identical to main; 2 EXECLOG 1 changes no other output (checkpoints compared
# with their x= tokens removed); 3 resume from the 100k checkpoint gives the same exec.tsv rows.
set -u
NEW=~/projects/smol/target/release/smol; MAIN=/tmp/smol-main/target/release/smol
B=~/smolruns/execlog; cd $B; NS=${NS:-200000}
sums() { (cd $1 && for f in $(ls | grep -v -E '^(run.conf|log|exec.tsv)$' | sort); do
  case $f in checkpoint*) printf '%s  %s\n' "$(zcat $f | sed -E 's/ x=[0-9a-f]+//' | grep -v -E '^(EXECLOG |CONFIG )' | md5sum | cut -c1-32)" "$f";; *) md5sum $f;; esac; done); }
fail=0
for ph in 0 1; do for pc in 2222 2022 0122 0022; do
  t=ph${ph}_$pc; rm -rf g/$t; mkdir -p g/$t/{main,new,on,res}
  { grep -v -E '^(NSTEPS|RANDSEED|PHASED|THREADS|POINTERS)' sr4box.conf; printf 'RANDSEED 18018\nNSTEPS %s\nPHASED %s\nTHREADS 4\nPOINTERS %s\nCKPTEVERY 100000\n' $NS $ph $pc; } > g/$t/base.conf
  cp g/$t/base.conf g/$t/main/run.conf; cp g/$t/base.conf g/$t/new/run.conf
  { cat g/$t/base.conf; echo 'EXECLOG 1'; } > g/$t/on/run.conf
  for d in main new on; do b=$NEW; [ $d = main ] && b=$MAIN; (cd g/$t/$d && timeout 1800 $b run run.conf > log 2>&1) & done; wait
  if diff <(sums g/$t/main) <(sums g/$t/new) > /dev/null; then echo "$t default=main SAME"; else echo "$t default=main DIFFERENT"; fail=1; fi
  if diff <(sums g/$t/new) <(sums g/$t/on) > /dev/null; then echo "$t on-vs-off other output SAME"; else echo "$t on-vs-off DIFFERENT"; diff <(sums g/$t/new) <(sums g/$t/on) | head -5; fail=1; fi
  echo "$t exec.tsv rows $(wc -l < g/$t/on/exec.tsv); products $(awk -F'\t' '{n+=$9} END{print n}' g/$t/on/exec.tsv) vs copies.tsv $(awk -F'\t' '{n+=$5} END{print n}' g/$t/on/copies.tsv)"
  # resume: copy the run dir state at 100k and continue
  ck=g/$t/on/checkpoint_100000.txt.gz
  [ -e $ck ] || { echo "$t no 100k checkpoint"; fail=1; continue; }
  cp $ck g/$t/on/species.tsv g/$t/res/
  (cd g/$t/res && timeout 1800 $NEW resume checkpoint_100000.txt.gz > log 2>&1)
  for f in exec.tsv copies.tsv; do
    if diff <(awk -F'\t' '$1 > 100000' g/$t/on/$f) g/$t/res/$f > /dev/null; then echo "$t resume $f SAME ($(wc -l < g/$t/res/$f) rows)"; else echo "$t resume $f DIFFERENT"; fail=1; fi
  done
done; done
echo "fail=$fail"; echo done
