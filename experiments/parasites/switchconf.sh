#!/bin/bash
# partner-switch confirmation (SWITCH_PLAN.md). Usage on aida: bash switchconf.sh OUTDIR [WAITFOR]
O=$1; W=${2:-}; BIN=~/smol-src/target/release/smol; P=~/smol/runs/pfree
[ -n "$W" ] && while [ ! -e "$W" ]; do sleep 30; done
for arm in q000 q100; do src=$P/ctl/s201; [ $arm = q100 ] && src=$P/pf2/s201
  for s in $(seq 211 235); do d=$O/$arm/s$s; mkdir -p $d; sed "s/^RANDSEED .*/RANDSEED $s/" $src/run.conf > $d/run.conf; echo $d; done
done > $O/jobs.txt
cat $O/jobs.txt | xargs -P 11 -I{} sh -c 'cd {} && [ -e out.txt ] || '$BIN' run run.conf > out.txt 2>&1'
cd ~/smol/runs && python3 complexity.py $O > $O/complexity.txt 2>&1
cd $O && ~/smenv/bin/python ~/smol/experiments/parasites/trace_flow.py complexity.txt trace_flow.tsv > trace_flow.txt 2>&1
~/smenv/bin/python ~/smol/experiments/parasites/switchconf_summary.py trace_flow.tsv > summary.txt 2>&1
touch $O/DONE
