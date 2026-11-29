#!/bin/bash
# f16_pipeline.sh: the findings-16 test (F16_TEST_PLAN.md): sites and setup done first; runs, score.
cd $HOME/smol/runs/f16 && xargs -P 12 -I{} bash -c "{}" < jobs.txt
~/smenv/bin/python $HOME/smol-src/experiments/whyfail/f16_test.py score > score.txt 2>&1
touch f16.done
