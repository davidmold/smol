#!/bin/bash
# Pre-run gate for the confirmatory runs (docs/tango_confirmatory.md): EXECLOG 1 + GZIPLOGS 1.
# sr4 box layout, RANDSEED 18018, 200k steps, POINTERS 2022 and 0122. Per condition:
#   GPU GZIPLOGS 0, GPU GZIPLOGS 1, CPU (PHASED 1) GZIPLOGS 1, and a GPU GZIPLOGS 1 resume from 100k.
# Pass: every log's decompressed content (X.gz members then any plain X) equal across all three
# runs; checkpoints equal after dropping the GZIPLOGS / CONFIG-count lines; exec.tsv non-empty;
# the resumed run's rows after 100k equal the straight run's. Ends with "fail=N" and "done".
set -u
G=~/smol-execlog/target/release/smol-gpu; C=~/smol-execlog/target/release/smol
B=~/gpuruns/execlog; cd $B; NS=200000; DEV=${DEV:-1}
cont() { local d=$1 f=$2; { [ -e $d/$f.gz ] && zcat $d/$f.gz; [ -e $d/$f ] && cat $d/$f; } 2>/dev/null; }
names() { (cd $1 && ls | sed 's/\.gz$//' | grep -v -E '^(run.conf|log|checkpoint_.*|gpu.*)$' | sort -u); }
ck() { zcat $1 | grep -v -E '^(GZIPLOGS|CONFIG) '; }
fail=0
for pc in 2022 0122; do
  t=gz_$pc; rm -rf $t; mkdir -p $t/{g0,g1,c1,r1}
  { grep -v -E '^(NSTEPS|RANDSEED|PHASED|THREADS|POINTERS|GZIPLOGS|EXECLOG)' sr4box.conf
    printf 'RANDSEED 18018\nNSTEPS %s\nPHASED 1\nTHREADS 4\nPOINTERS %s\nCKPTEVERY 100000\nEXECLOG 1\n' $NS $pc; } > $t/base.conf
  { cat $t/base.conf; echo 'GZIPLOGS 0'; } > $t/g0/run.conf
  { cat $t/base.conf; echo 'GZIPLOGS 1'; } > $t/g1/run.conf; cp $t/g1/run.conf $t/c1/run.conf
  (cd $t/g0 && timeout 3600 $G run --device $DEV run.conf > log 2>&1) &
  (cd $t/g1 && timeout 3600 $G run --device $DEV run.conf > log 2>&1) &
  (cd $t/c1 && timeout 9000 $C run run.conf > log 2>&1) &
  wait
  ls $t/g1 | tr '\n' ' '; echo
  for f in $(names $t/g0) $(names $t/g1); do echo $f; done | sort -u > $t/names
  for f in $(cat $t/names); do
    a=$(cont $t/g0 $f | md5sum); b=$(cont $t/g1 $f | md5sum); c=$(cont $t/c1 $f | md5sum)
    if [ "$a" = "$b" ] && [ "$b" = "$c" ]; then echo "$pc $f SAME ($(cont $t/g1 $f | wc -l) lines)"; else echo "$pc $f DIFFERENT g0/g1/cpu ${a:0:8} ${b:0:8} ${c:0:8}"; fail=$((fail+1)); fi
  done
  for k in $(cd $t/g0 && ls checkpoint_*); do
    a=$(ck $t/g0/$k | md5sum); b=$(ck $t/g1/$k | md5sum); c=$(ck $t/c1/$k | md5sum)
    if [ "$a" = "$b" ] && [ "$b" = "$c" ]; then echo "$pc $k SAME"; else echo "$pc $k DIFFERENT"; fail=$((fail+1)); fi
  done
  [ "$(cont $t/g1 exec.tsv | wc -l)" -gt 1 ] || { echo "$pc exec.tsv empty"; fail=$((fail+1)); }
  cp $t/g1/checkpoint_100000.txt.gz $t/r1/; cont $t/g1 species.tsv | awk -F'\t' '$1 ~ /^[0-9]+$/' > /dev/null
  # species ids for the resume come from species.tsv(.gz): give it the straight run's file(s)
  for f in species.tsv species.tsv.gz; do [ -e $t/g1/$f ] && cp $t/g1/$f $t/r1/; done
  (cd $t/r1 && timeout 3600 $G resume --device $DEV checkpoint_100000.txt.gz > log 2>&1)
  for f in exec.tsv copies.tsv; do
    a=$(cont $t/g1 $f | awk -F'\t' '$1 ~ /^[0-9]+$/ && $1 > 100000' | md5sum); b=$(cont $t/r1 $f | awk -F'\t' '$1 ~ /^[0-9]+$/ && $1 > 100000' | md5sum)
    if [ "$a" = "$b" ]; then echo "$pc resume $f SAME"; else echo "$pc resume $f DIFFERENT"; fail=$((fail+1)); fi
  done
done
echo "fail=$fail"; echo done
