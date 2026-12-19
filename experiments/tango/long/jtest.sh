#!/bin/bash
# join test of long_analysis.py (scratch): (a) all 120 worlds to 2.04M from the timing resumes;
# (b) 3 check worlds to 2.1M against their continuous runs; (c) tests stage on synthetic 10M data
set -u
B=~/gpuruns/tango/t2long; J=$B/jtest; PY=~/smenv/bin/python; S=$B/code/long_analysis.py
export TOOLS=$B/code/tools JOBS=8
for d in $B/timing/W1/* $B/timing/W3/*; do ln -sfn $d $J/res/$(basename $d); done
echo "== (a) timing join, END 2040000"
RES=$J/res END=2040000 $PY $S extract $J/outA | tail -n 2
RES=$J/res END=2040000 $PY $S tests $J/outA
echo "alive2M: $(grep -h -o '"alive2M": 1' $J/outA/worlds/*.json | wc -l); alive at 2.04M (last_point 2040000): $(grep -h -o '"last_point": 2040000' $J/outA/worlds/*.json | wc -l)"
echo "== (b) continuous vs joined, END 2100000"
ONLY=I2R0W2F2_WORLD3_RND01,I2R1W2F2_WORLD3_RND01,I2R2W2F2_WORLD3_RND01 RES=$B/check/res END=2100000 $PY $S extract $J/outB | tail -n 1
$PY $S joincheck $J/outB $B/check/cont
echo "== (b') negative control: joined to 2.1M vs the 2.04M timing resume's continuous-free series"
$PY - <<PY
import json
for w in ["I2R0W2F2_WORLD3_RND01","I2R2W2F2_WORLD3_RND01"]:
    a=json.load(open("$J/outA/worlds/%s.json"%w)); b=json.load(open("$J/outB/worlds/%s.json"%w))
    print(w, "first 103 points equal (timing vs check resume):", a["q"][:103]==b["q"][:103], "q(2.02M..2.1M):", [round(x,5) for x in b["q"][101:106]])
PY
echo "== (c) synthetic 10M tests"
$PY - <<PY
import json, os, random
random.seed(1); o="$J/outC/worlds"; os.makedirs(o, exist_ok=True)
for c in ["I2R0W2F2","I2R1W2F2","I2R2W2F2"]:
    for w in (1,3):
        for k in range(1,21):
            nm=f"{c}_WORLD{w}_RND{k:02d}"; al=random.random()<0.8
            q=[random.random()*0.02*(1.5 if c=="I2R0W2F2" else 1) for _ in range(501)]
            json.dump(dict(world=nm,cond=c,layout=f"W{w}",seed=f"{k:02d}",end=10000000,alive2M=1,last_point=10000000 if al else 3000000,
              alive={str(s):int(al or s<=3000000) for s in range(500000,10000001,500000)},q=q,pop=[1]*501,families={},strand={}),open(f"{o}/{nm}.json","w"))
PY
time $PY $S tests $J/outC
echo done
