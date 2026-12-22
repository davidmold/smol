#!/bin/bash
# all t2c confirmatory worlds: mechprobe with cap 1000, 10 in parallel
cd ~/mechpilot
ls -d ~/gpuruns/tango/t2c/{orig,P16,S16,sr4}/*_WORLD* | awk "{print}" > v1/worlds.txt
n=$(wc -l < v1/worlds.txt); echo "worlds $n"
cat v1/worlds.txt | xargs -P 10 -I{} bash -c 'w={}; f=$(basename $(dirname $w)); ~/smenv/bin/python mechprobe.py $w ~/smol-mech/target/release/smol-mech v1/${f}__$(basename $w) --cap 1000 2>&1 | tail -1' | awk "{print NR\"/'\$n' \"\$0; fflush()}"
echo done
