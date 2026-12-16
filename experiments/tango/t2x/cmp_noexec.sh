#!/bin/bash
# old vs new analysis scripts on worlds without exec.tsv: outputs must be identical
cd ~/gpuruns/tango/exectest; PY=~/smenv/bin/python; export TOOLS=~/smol-lang/tools
B1=~/gpuruns/tango/t2b1; S4=~/gpuruns/tango/t2b2_sr4
W="b1a=$B1/I2R0W1F1_WORLD1_RND03 b1b=$B1/I2R0W1F1_WORLD1_RND07 b1c=$B1/I1R2W2F2_WORLD1_RND02 s4a=$S4/I0R1W0F0_WORLD1_RND01 s4b=$S4/I1R0W1F1_WORLD1_RND02 s4c=$S4/I1R1W1F1_WORLD1_RND01"
for v in old new; do
  (cd $v && $PY net_family.py nf.tsv $W > nf.log 2>&1 && $PY net_track.py nt.tsv $W > nt.log 2>&1) &
done; wait
for f in nf.tsv nf.worlds.tsv nt.tsv nt.worlds.tsv nf.log nt.log; do cmp -s old/$f new/$f && echo "SAME $f" || echo "DIFF $f"; done
ls new/*.exec.tsv 2>/dev/null && echo "UNEXPECTED exec file"
for v in old new; do
  (cd $v && $PY - > ex.json 2> ex.err <<PYEOF
import json, os, sys
sys.path.insert(0, os.environ["TOOLS"])
import t2_analysis as T
out = {}
for root, n in [("$B1", "I2R0W1F1_WORLD1_RND03"), ("$B1", "I1R2W2F2_WORLD1_RND02"), ("$S4", "I0R1W0F0_WORLD1_RND01"), ("$S4", "I1R0W1F1_WORLD1_RND02")]:
    out[n] = T.extract_alive(root, n, "/nonexistent")
print(json.dumps(out, sort_keys=True))
PYEOF
  ) &
done; wait
cmp -s old/ex.json new/ex.json && echo "SAME extract_alive" || echo "DIFF extract_alive"; wc -c old/ex.json; cat new/ex.err | tail -3
echo done
