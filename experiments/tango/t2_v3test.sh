#!/bin/bash
# v3 analysis test on a 4-condition subset of sr4 (scratch; the live analysis is not touched):
# I0R0W0F0 (same/pas), I0R1W2F2 (other/pas), I2R0W2F2 (other/act: deaths, networks), I2R2W2F2 (control)
set -u
D=~/gpuruns/tango; T=$D/v3test; PY=~/smenv/bin/python
mkdir -p $T/code $T/root
cp $D/v3/*.py $T/code/
printf '0000\n0122\n2022\n2222\n' > $T/viable.txt
for c in I0R0W0F0 I0R1W2F2 I2R0W2F2 I2R2W2F2; do for w in $D/t2b2_sr4/${c}_WORLD*; do ln -sfn $w $T/root/$(basename $w); done; done
cd $T/code
export JOBS=10 VIABLE=$T/viable.txt
echo "$(date -u +%T) equiv"; $PY t2_equiv.py $T/root $T/eq > $T/eq.log 2>&1; echo "equiv rc $?"
echo "$(date -u +%T) nulls"; $PY t2_analysis.py nulls $T/root $T/an > $T/an_nulls.log 2>&1; echo "nulls rc $?"
echo "$(date -u +%T) run"; $PY t2_analysis.py run $T/root $T/an > $T/an_run.log 2>&1; echo "run rc $?"
mkdir -p $T/an/net
awk -F'\t' -v R=$T/root 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} {print $h["cond"]":"$h["regime"]":"$h["world"]"="R"/"$h["world"]}' $T/an/alive_worlds.tsv > $T/an/net/list.txt
echo "$(date -u +%T) net_track $(wc -l < $T/an/net/list.txt) worlds"; $PY net_track.py $T/an/net/track.tsv $(cat $T/an/net/list.txt) > $T/an/net/track.log 2>&1; echo "net_track rc $?"
echo "$(date -u +%T) done"
echo done
