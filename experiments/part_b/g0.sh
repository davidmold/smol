#!/bin/bash
# Part B gate G0: partner cuts in evolved Part A states (100k steps; big worlds 20k)
B=~/smol-src/target/release/smol; R=~/smol/runs; O=~/smol/runs/partb/g0; mkdir -p $O
run() { name=$1; ck=$2; n=$3; d=$O/$name; rm -rf $d; mkdir -p $d; cd $d
  s=$(echo $ck | sed -E 's/.*checkpoint_([0-9]+).*/\1/'); e=$((s+n))
  SMOL_CUTLOG=$d/cuts.tsv $B resume $ck --nsteps $e > log.txt 2>&1; echo "$name done $s->$e" >> $O/progress.txt; }
export -f run; export B R O
cat > $O/jobs.txt <<J
pr0x_s20020_1M $R/pr0x/seed20020/checkpoint_1000000.txt.gz 100000
pr0x_s20020_2M $R/pr0x/seed20020/checkpoint_2000000.txt.gz 100000
pr0x_s21021_1M $R/pr0x/seed21021/checkpoint_1000000.txt.gz 100000
pr0x_s21021_2M $R/pr0x/seed21021/checkpoint_2000000.txt.gz 100000
pr0x_s22022_1M $R/pr0x/seed22022/checkpoint_1000000.txt.gz 100000
pr0x_s22022_2M $R/pr0x/seed22022/checkpoint_2000000.txt.gz 100000
proc_base_rep3_r1 $R/cont/base_rep3_r1/checkpoint_20200000.txt.gz 100000
proc_base_rep18_r1 $R/cont/base_rep18_r1/checkpoint_20200000.txt.gz 100000
proc_clustered_rep35_r2 $R/cont/clustered_rep35_r2/checkpoint_20200000.txt.gz 100000
big_proc_14.8M $R/cont/classic_400x300/checkpoint_14800000.txt.gz 20000
big_rep19019_5M $R/big/classic_rep19019/checkpoint_5000000.txt.gz 20000
J
cat $O/jobs.txt | xargs -P 11 -L 1 bash -c 'run $0 $1 $2'
touch $O/DONE
