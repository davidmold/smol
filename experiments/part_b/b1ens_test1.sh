#!/bin/bash
# B1 ensemble scoring step 2, test (1) (B1_ENSEMBLE_PLAN.md): lysis replay of each criterion-1 run
# from the checkpoint in the middle of its longest run of F4 >= 5% windows, under PHASED 1 on the CPU.
D=~/smol/runs/partb/b1ens; O=$D/test1; mkdir -p $O; E=~/smol-src/experiments
export NEW=~/smol-gpu/target/release/smol
for r in "$@"; do
  step=$(~/smenv/bin/python - $D/$r/census.tsv <<'PY'
import sys
L=[l.split("\t") for l in open(sys.argv[1])]; H={h:i for i,h in enumerate(L[0])}
best=[];cur=[];prev=None
for x in L[1:]:
    s=int(x[0]); ok=float(x[H["F4"]])>=0.05
    cur=(cur+[s] if ok and prev is not None and s-prev==100000 and cur else ([s] if ok else []))
    prev=s; best=max(best,cur,key=len)
print(best[len(best)//2])
PY
)
  echo "$r $step"
done > $O/steps.txt
cat $O/steps.txt | xargs -P 8 -L 1 sh -c 'bash '$E'/b1_lysis_replay.sh '$D'/$0 $1 '$O'/$0_$1 > '$O'/$0_$1.replay.txt 2>&1'
for x in $(awk '{print $1"_"$2}' $O/steps.txt); do cat $O/$x.replay.txt | tail -n 1; ~/smenv/bin/python $E/b1ens_prey.py $O/$x; done > $O/test1_results.txt
touch $O/DONE
