#!/bin/bash
# confirmatory analysis (docs/tango_confirmatory.md, amendments 1-2), from the frozen script copies
cd ~/gpuruns/tango/t2c_frozen/scripts; export JOBS=6 TOOLS=~/smol-lang/tools; O=~/gpuruns/tango/t2c_an; R=~/gpuruns/tango/t2c
echo "$(date -u +%F" "%T) extract start"
timeout 28800 ~/smenv/bin/python t2_confirm.py extract $O orig=$R/orig sr4=$R/sr4 P16=$R/P16 S16=$R/S16 > $O.extract.log 2>&1; echo "$(date -u +%F" "%T) extract exit $?"
timeout 7200 ~/smenv/bin/python t2_confirm.py tests $O > $O.tests.log 2>&1; echo "$(date -u +%F" "%T) tests exit $?"
echo done
