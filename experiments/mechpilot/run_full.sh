#!/bin/bash
# all t2c confirmatory worlds, uncapped: every productive pair (cover 1, no cap), toggle knockout, 8 in parallel
# binary: ~/smol-mech-ko (separate checkout; ~/smol-mech, the v1 build, is left as it is)
cd ~/mechpilot
mkdir -p v2
ls -d ~/gpuruns/tango/t2c/{orig,P16,S16,sr4}/*_WORLD* > v2/worlds.txt
n=$(wc -l < v2/worlds.txt); echo "worlds $n"
cat v2/worlds.txt | xargs -P 8 -I{} bash -c 'w={}; f=$(basename $(dirname $w)); ~/smenv/bin/python ko_scripts/mechprobe.py $w ~/smol-mech-ko/target/release/smol-mech v2/${f}__$(basename $w) --cover 1 --cap 0 --knockout 2>&1 | tail -1' | awk "{print NR\"/'\$n' \"\$0; fflush()}"
echo done
