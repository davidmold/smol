#!/bin/bash
cd /tmp/oeg_loc
E=~/projects/smol/experiments/tango/oe_generic/engine.py
R=~/projects/smol/target/release/smol-react
for p in 2222_rest 2022 2122 0122; do
  ptr=${p%_rest}
  echo "start $p $(date +%T)"
  JOBS=11 timeout 14400 python3 $E smol $R $ptr needs_$p.tsv cache_smol_$p.tsv 2>&1 | sed -u "s/^/$p /"
done
echo "all done $(date +%T)"
