#!/bin/bash
# smol-mech vs smol-react gate on one surviving world per founder x condition (first 60 pairs, 3 seeds)
cd ~/mechpilot
awk -F"\t" "NR>1 && \$6==1 && !s[\$1 FS \$3]++ {print \$1, \$2}" ~/gpuruns/tango/t2c_an/worlds.tsv | while read fo w; do
  # pairs list from a quick mechprobe (cap 60) so the gate does not wait for the main run
  ~/smenv/bin/python mechprobe.py ~/gpuruns/tango/t2c/$fo/$w ~/smol-mech/target/release/smol-mech /tmp/gate_$$ --cap 60 > /dev/null
  echo "$fo $w: $(~/smenv/bin/python check_vs_react.py ~/gpuruns/tango/t2c/$fo/$w /tmp/gate_$$.pairs.tsv ~/smol-mech/target/release/smol-mech ~/smol-mech/target/release/smol-react 60 | tail -1)"
done
echo done
