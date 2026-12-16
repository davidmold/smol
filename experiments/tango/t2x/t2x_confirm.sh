#!/bin/bash
# resume 3 worlds from their 1.5M checkpoint with EXECLOG 1 (execlog build); copies.tsv rows after
# 1.5M must equal the originals', and the 2M checkpoint (normalised) too
set -u
G=~/smol-execlog/target/release/smol-gpu; T=~/gpuruns/tango; X=$T/t2x/confirm; mkdir -p $X
W="t2b1/I2R0W1F1_WORLD1_RND03 t2b1/I1R2W2F2_WORLD1_RND02 t2b2_sr4/I0R1W0F0_WORLD1_RND01"
for w in $W; do
  d=$X/$(basename $(dirname $w))_$(basename $w); mkdir -p $d
  cp $T/$w/checkpoint_1500000.txt.gz $T/$w/species.tsv.gz $d/
  (cd $d && timeout 3600 $G resume --device 1 --drain 100 --nsteps 2000000 --set EXECLOG=1 checkpoint_1500000.txt.gz > log 2> err; echo "$w exit $?")
done
cat_(){ if [ -e $1.gz ]; then zcat $1.gz; fi; if [ -e $1 ]; then cat $1; fi; }
for w in $W; do
  d=$X/$(basename $(dirname $w))_$(basename $w)
  a=$(cat_ $T/$w/copies.tsv | awk -F'\t' '$1 ~ /^[0-9]+$/ && $1 > 1500000' | md5sum); b=$(cat_ $d/copies.tsv | awk -F'\t' '$1 ~ /^[0-9]+$/ && $1 > 1500000' | md5sum)
  n=$(cat_ $d/copies.tsv | awk -F'\t' '$1 ~ /^[0-9]+$/ && $1 > 1500000' | wc -l)
  [ "$a" = "$b" ] && echo "$w copies.tsv >1.5M SAME ($n rows)" || echo "$w copies.tsv DIFFERENT"
  a=$(cat_ $T/$w/popdy001.dat | awk -F, '$1 > 1500000' | md5sum); b=$(cat_ $d/popdy001.dat | awk -F, '$1 > 1500000' | md5sum)
  [ "$a" = "$b" ] && echo "$w popdy >1.5M SAME" || echo "$w popdy DIFFERENT"
  a=$(zcat $T/$w/checkpoint_2000000.txt.gz | grep -v -E '^(EXECLOG|CONFIG) ' | sed 's/ x=[0-9a-f][0-9a-f]//' | md5sum); b=$(zcat $d/checkpoint_2000000.txt.gz | grep -v -E '^(EXECLOG|CONFIG) ' | sed 's/ x=[0-9a-f][0-9a-f]//' | md5sum)
  [ "$a" = "$b" ] && echo "$w checkpoint 2M SAME (normalised)" || echo "$w checkpoint 2M DIFFERENT"
  e=$(cat_ $d/exec.tsv | awk -F'\t' '$1 ~ /^[0-9]+$/{s+=$10} END{print s}'); c=$(cat_ $d/copies.tsv | awk -F'\t' '$1 ~ /^[0-9]+$/ && $1 > 1500000{s+=$7} END{print s}')
  echo "$w placed: exec.tsv $e copies.tsv $c"
done
echo done
