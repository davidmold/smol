#!/bin/bash
# B1 criterion 2 (B1_PLAN.md): causal tests on a run that met criterion 1, from a kept checkpoint.
# Usage: b1_crit2.sh RUNDIR STEP REPLAYDIR OUTDIR
#   REPLAYDIR: the b1_lysis_replay.sh replay from the same checkpoint (lysis.tsv, energy_sp.tsv)
# Arms, 3 reseeds each (--reseed 1..3), 100k steps:
#   ctrl    unchanged checkpoint
#   prey    every molecule of the prey species removed: species dissolved in the replay that are
#           not themselves lysis-funded (tank share >= 0.5 with lysis in the replay window)
#   rand    the same number of molecules removed at random (control for freed space)
#   nolys   LYSIS switched off (LYSIS 0) from the checkpoint; energy economy unchanged
# Scored by b1_crit2_score.py.
RUN=$1; STEP=$2; REP=$3; O=$4; NEW=~/smol-src/target/release/smol; P=~/smol-src/experiments
mkdir -p $O; CK=$RUN/checkpoint_$STEP.txt.gz
PREY=$(python3 - $REP <<'PY'
import sys, collections
rep = sys.argv[1]
vic = collections.Counter()
for l in open(f"{rep}/lysis.tsv"):
    t = l.split()
    if t[0].isdigit() and t[5] == "1":
        vic[int(t[2])] += int(t[3])
spend = collections.defaultdict(lambda: [0.0, 0.0, 0])
for l in open(f"{rep}/energy_sp.tsv"):
    t = l.split("\t")
    if t[0].isdigit():
        v = spend[int(t[1])]; v[0] += float(t[2]); v[1] += float(t[3]); v[2] += int(t[4])
eaters = {s for s, v in spend.items() if v[2] > 0 and v[0] + v[1] > 0 and v[0] / (v[0] + v[1]) >= 0.5}
print(",".join(str(s) for s in vic if s not in eaters))
PY
)
echo "$PREY" > $O/prey_species.txt
mk() { d=$O/$1; rm -rf $d; mkdir -p $d; cp $RUN/species.tsv.gz $d/ 2>/dev/null; cp $RUN/species.tsv $d/ 2>/dev/null; }
for r in 1 2 3; do
  mk ctrl_r$r; cp $CK $O/ctrl_r$r/
  mk prey_r$r; python3 $P/ckpt_remove.py $CK $O/prey_r$r/checkpoint_$STEP.txt.gz --species-file $O/prey_species.txt > $O/prey_r$r/removed.txt
  N=$(grep -o "removed [0-9]*" $O/prey_r$r/removed.txt | grep -o "[0-9]*")
  mk rand_r$r; python3 $P/ckpt_remove.py $CK $O/rand_r$r/checkpoint_$STEP.txt.gz --random $N --seed $r > $O/rand_r$r/removed.txt
  mk nolys_r$r; zcat $CK | sed "s/^LYSIS 2$/LYSIS 0/" | gzip > $O/nolys_r$r/checkpoint_$STEP.txt.gz
done
ls -d $O/*_r? | xargs -P 6 -I{} bash -c "cd {} && r=\$(basename {} | grep -o '[0-9]$') && $NEW resume checkpoint_$STEP.txt.gz --reseed \$r --nsteps $((STEP + 100000)) > out.txt 2>&1"
touch $O/DONE
