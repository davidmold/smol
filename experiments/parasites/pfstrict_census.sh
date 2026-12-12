#!/bin/bash
# PFSTRICT impact on the B2a/B2b census candidate lists (Dec 11): rerun the censuses with
# smol-selfcopy --strict (criterion (1) by net gain). B2a 2M is also rerun lax with --tmax 2000000,
# to check it reproduces the recorded census_s1 (worlds w0-9 now run on to 10M).
# Outputs in ~/smol/runs/pfstrict/census/<name>/<arm>; marker census/done.
# Usage on aida: pfstrict_census.sh [WAIT_FILE]  (starts when WAIT_FILE exists)
B=~/smol-pfstrict; PY=~/smenv/bin/python; SC=$B/target/release/smol-selfcopy
O=~/smol/runs/pfstrict/census
[ -n "$1" ] && until [ -e "$1" ]; do sleep 60; done
mkdir -p $O
jobs=$O/jobs.txt; : > $jobs
ws() { for k in $(seq 0 $(($2 - 1))); do echo -n " $1/w$k"; done; }
for a in M0 M03 M10; do
  echo "cd ~/smol/runs/b2 && $PY $B/experiments/b2/census.py --tmax 2000000 --selfcopy $SC --out $O/b2_2M_lax/$a $(ws s1/$a 30) > $O/b2_2M_lax_$a.txt 2>&1" >> $jobs
  echo "cd ~/smol/runs/b2 && $PY $B/experiments/b2/census.py --tmax 2000000 --strict --selfcopy $SC --out $O/b2_2M_strict/$a $(ws s1/$a 30) > $O/b2_2M_strict_$a.txt 2>&1" >> $jobs
  echo "cd ~/smol/runs/b2 && $PY $B/experiments/b2/census.py --strict --selfcopy $SC --out $O/b2_10M_strict/$a $(ws s1/$a 10) > $O/b2_10M_strict_$a.txt 2>&1" >> $jobs
done
for a in t1cpl t1dec t2cpl t2dec t3cpl t3dec; do
  echo "cd ~/smol/runs/b2b && $PY $B/experiments/b2b/census.py --tmax 2000000 --strict --selfcopy $SC --out $O/b2b_2M_strict/$a $(ws s1/$a 30) > $O/b2b_2M_strict_$a.txt 2>&1" >> $jobs
  echo "cd ~/smol/runs/b2b && $PY $B/experiments/b2b/census.py --tmax 10000000 --strict --selfcopy $SC --out $O/b2b_10M_strict/$a $(ws s1/$a 30) > $O/b2b_10M_strict_$a.txt 2>&1" >> $jobs
done
for d in b2_2M_lax b2_2M_strict b2_10M_strict b2b_2M_strict b2b_10M_strict; do mkdir -p $O/$d; done
tr '\n' '\0' < $jobs | xargs -0 -P 7 -I{} timeout 43200 bash -c {}
date -u +%F" "%T > $O/done
