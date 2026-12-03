#!/bin/bash
# Do hypercycles resist parasites better than a self-copier? (HYPER_PLAN.md)
# Each of the 4 evolved obligate pairs with its own parasite (as batch 1), against the plain
# copier with one of two matched deletion-type parasites; plus parasite-free baselines.
# 10 seeds, 200k steps, 125x100, copy-strand chemistry, mutation 0 and 0.0002.
# Host:parasite = 2:1 in one 11x11 checkerboard block at the centre in every condition.
# Usage on aida: bash hyper.sh   (writes ~/smol/runs/hyper/, 9 at a time)
set -e
R=~/smol/runs/hyper; M=~/smol/experiments/partners/mkconf.py; BIN=~/smol-src/target/release/smol
COP='RERERERE^BQQ$=?>%}'
declare -A A B P
A[s1]='S^BO$=J?>G}';      B[s1]='F^O>';      P[s1]='FIO>'
A[s2]='RER$Y$^BQQ$=?>H}'; B[s2]='ERE^AEBP>'; P[s2]='ERE^'
A[s3]='FSF^BQ$=?>G}';     B[s3]='SES^AQ';    P[s3]='SES'
A[g1]='FUS^YF^BPQ$=?L>}'; B[g1]='SIF^ABQ';   P[g1]='SIF'
# copier parasites, chosen by probe to match the pair parasites (copied when the host
# initiates, never copy back, no trapping):
CT='RERERERE^B'          # prefix: copied in 43 steps vs 67 for a self-copy (0.64; pairs 0.62-0.65)
CP='RERERERE%BQQ$=?>%}'  # ^ -> %, full length: copied at the host's own speed (as s1's FIO>)
mkdir -p $R; : > $R/jobs.txt
add() { local c=$1 s=$2 m=$3 host=$4 par=$5; shift 5; local d=$R/${c}_m$m/seed$s; mkdir -p $d
  python3 $M $d/run.conf --seed $s --mutate $m "$@"
  printf '{"host": "%s", "par": "%s"}\n' "$host" "$par" > $d/names.json; echo $d >> $R/jobs.txt; }
for m in 0 0.0002; do
  for s in 18018 19019 20020 21021 22022 23023 24024 25025 26026 27027; do
    for p in s1 s2 s3 g1; do
      add ${p}_none $s $m "${A[$p]} ${B[$p]}" "" "${A[$p]}+${B[$p]}@62,50"
      add ${p}_own  $s $m "${A[$p]} ${B[$p]}" "${P[$p]}" "${A[$p]}+${B[$p]}+${P[$p]}@62,50"
    done
    add cop_none  $s $m "$COP" "" "$COP@62,50"
    add cop_trunc $s $m "$COP" "$CT" "$COP+$COP+$CT@62,50"
    add cop_point $s $m "$COP" "$CP" "$COP+$COP+$CP@62,50"
  done
done
cat $R/jobs.txt | xargs -P 9 -I{} sh -c 'cd {} && [ -e log.txt ] || '$BIN' run run.conf > log.txt 2>&1'
echo DONE > $R/DONE
