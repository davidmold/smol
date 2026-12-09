#!/bin/bash
# B2b 10M census, tests and copier regions (chained; markers census_10M/done)
cd ~/smol/runs/b2b
PY=~/smenv/bin/python; E=~/smol-b2b/experiments/b2b
for a in t1cpl t1dec t2cpl t2dec t3cpl t3dec; do
  mkdir -p census_10M/$a
  timeout 14400 $PY $E/census.py --tmax 10000000 --out census_10M/$a $(for k in $(seq 0 29); do echo s1/$a/w$k; done) > census_10M/$a.txt 2>&1 &
done
wait
timeout 3600 $PY $E/tests.py census_10M --t 10000000 > census_10M/tests.txt 2>&1
timeout 7200 $PY $E/regions.py s1 --t 10000000 > census_10M/regions.txt 2>&1
date -u +%F" "%T > census_10M/done
