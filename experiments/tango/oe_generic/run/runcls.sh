#!/bin/bash
cd /tmp/oeg_loc
K=~/projects/smol/experiments/tango/oe_generic/classes.py
run() { echo "start $1 $(date +%T)"; timeout 7200 python3 $K pairs.tsv.gz cls_$1.tsv "${@:2}" --cond $1 2>&1; }
run I2R0W2F2 cache_smol_2022.tsv
run I0R1W2F2 cache_smol_0122.tsv
run I2R1W2F2 cache_smol_2122.tsv
run I2R2W2F2 cache_smol_orig.tsv cache_smol_2222_rest.tsv
echo "all done $(date +%T)"
