#!/bin/bash
# cont_pipeline.sh small|big: run the continuations (cont_setup.py) and their scans.
cd $HOME/smol/runs && mkdir -p cont && cd cont
python3 $HOME/smol-src/experiments/continue/cont_setup.py $1 > setup_$1.txt 2>&1 || exit 1
xargs -P 12 -I{} bash -c "{}" < jobs_$1.txt
cat */scan_summary.txt > summary_$1.txt 2>/dev/null; touch $1.done
