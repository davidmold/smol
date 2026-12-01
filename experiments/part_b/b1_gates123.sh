#!/bin/bash
# B1 Stage 0 gates G1-G3 (see docs/b1_sketch.md). Usage: b1_gates123.sh OUTDIR
#   G1: with CELL_ENERGY off the new binary is byte-identical to the Part A binary (base and TWOSIDED)
#   G2: energy.tsv balances over 100k steps (total = initial + influx - heat)
#   G3: a run resumed from a checkpoint is byte-identical to an uninterrupted one (one- and two-sided)
set -u
NEW=~/smol-src/target/release/smol; OLD=~/smol-base/target/release/smol
BASE=~/smol-src/designs/base.conf; O=$1; mkdir -p $O; cd $O
conf() { grep -v -E "^(NSTEPS|RANDSEED|CKPTEVERY)" $BASE; for kv in "$@"; do echo "$kv"; done; }
E="CELL_ENERGY 1|LYSIS ${LYSIS:-2}|E_INIT 80|E_MAX 80|E_INFLUX 0.005|E_DIFFUSE 0.05|E_RETURN 0.85|E_LYSIS 0.85|E_MOL_MAX 80"
econf() { IFS='|' read -ra a <<< "$E"; conf "${a[@]}" "$@"; }
# files must match byte for byte; checkpoints must match except for the NSTEPS line of their config
same() {
  for f in "$@"; do cmp -s a/$f b/$f || { echo "  DIFF $f"; return 1; }; done
  for f in $(cd a && ls checkpoint_*.txt.gz); do
    cmp -s <(zcat a/$f | grep -v ^NSTEPS) <(zcat b/$f | grep -v ^NSTEPS) || { echo "  DIFF $f"; return 1; }
  done; return 0; }
ext() { grep -h EXTINCT a/out.txt | head -1; }

for v in base twosided; do
  rm -rf a b; mkdir a b
  x="TWOSIDED 0"; [ $v = twosided ] && x="TWOSIDED 1"
  conf "NSTEPS 50000" "RANDSEED 18018" "CKPTEVERY 10000" "KEEPCKPT 10" "$x" > a/run.conf; cp a/run.conf b/
  (cd a && $OLD run run.conf > out.txt 2>&1); (cd b && $NEW run run.conf > out.txt 2>&1)
  same popdy001.dat species.tsv copies.tsv && echo "G1 $v PASS $(ext)" || echo "G1 $v FAIL"
done

rm -rf g2; mkdir g2; econf "NSTEPS 100000" "RANDSEED 18018" "CKPTEVERY 100000" "COPYEVERY 1000" > g2/run.conf
(cd g2 && $NEW run run.conf > out.txt 2>&1)
python3 - g2/energy.tsv <<'PY'
import sys
L=[l.rstrip("\n").split("\t") for l in open(sys.argv[1])]; H={h:i for i,h in enumerate(L[0])}; rows=L[1:]
e0=125*100*80.0+121*64; cum=0; worst=0
for r in rows:
    total=float(r[H["total_e"]]); influx=float(r[H["influx"]]); heat=sum(float(r[H[k]]) for k in H if k.startswith("heat_"))
    cum+=influx-heat; worst=max(worst,abs(total-(e0+cum)))
last=rows[-1]
print(f"G2 {'PASS' if worst<1e-2 else 'FAIL'}: worst ledger error {worst:.2e} over {len(rows)} windows; at {last[0]}: {last[1]} molecules, mean cell energy {float(last[H["mean_ecell"]]):.2f}")
PY

for v in one two; do
  rm -rf a b; mkdir a b
  if [ $v = one ]; then n=50000; c=25000; x="TWOSIDED 0"; else n=8000; c=4000; x="TWOSIDED 1"; fi
  econf "NSTEPS $n" "RANDSEED 18018" "CKPTEVERY $c" "KEEPCKPT 5" "COPYEVERY 1000" "$x" > a/run.conf
  econf "NSTEPS $c" "RANDSEED 18018" "CKPTEVERY $c" "KEEPCKPT 5" "COPYEVERY 1000" "$x" > b/run.conf
  (cd a && $NEW run run.conf > out.txt 2>&1)
  (cd b && $NEW run run.conf > out.txt 2>&1 && $NEW resume checkpoint_$c.txt.gz --nsteps $n >> out.txt 2>&1)
  same popdy001.dat species.tsv copies.tsv energy.tsv && echo "G3 $v-sided PASS $(ext)" || echo "G3 $v-sided FAIL"
done
