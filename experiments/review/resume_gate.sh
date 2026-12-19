#!/bin/bash
# Code review 19 Dec 2026 (docs/code-review-12-19-26.md), items 1-3: a run stopped at a
# checkpoint and resumed must match the straight run. For each case: straight run to N, and the
# same config run to K then `smol resume checkpoint_K --nsteps N`; compare species.tsv,
# copies.tsv, popdy001.dat and the checkpoints after K (CONFIG block dropped: NSTEPS differs).
#   cases: dr   DISPLACE 1, DISPLACE_RESTORE 1 (item 1)
#          sf   SPECIESFORGET 1 (item 2)
#          sfo  SPECIESFORGET 1, stopped off a checkpoint step (K + 2500: its final checkpoint)
#          def  default switches (control; resume was already exact)
# Usage: resume_gate.sh SMOL_BINARY OUTDIR. Prints one line per case and "done".
# Env: N, K (steps), CASES (default "dr sf def"), EXTRA (config lines for every case, e.g.
# 'PHASED 1\n' for smol-gpu, which has no DISPLACE: CASES="sf def").
set -u
B=$1; O=$2; SRC=$(cd "$(dirname "$0")/../.." && pwd)
N=${N:-40000}; K=${K:-20000}
mkdir -p "$O"
norm(){ zcat "$1" | awk '/^CONFIG /{n=$2; next} n>0{n--; next} {print}'; }
EXTRA=${EXTRA:-}
for c in ${CASES:-dr sf def}; do
  case $c in
    dr) extra='DISPLACE 1\nDISPLACE_RESTORE 1\nDISPLACE_RATE 0.1\n' ;;
    sf|sfo) extra='SPECIESFORGET 1\n' ;;
    def) extra='' ;;
  esac
  k=$K; [ $c = sfo ] && k=$((K + 2500))
  d=$O/$c; rm -rf "$d"; mkdir -p "$d/a" "$d/b"
  { grep -v -E '^(NSTEPS|RANDSEED|CKPTEVERY|KEEPCKPT)[[:space:]]' "$SRC/designs/base.conf"
    printf "RANDSEED 18018\nCKPTEVERY 5000\nKEEPCKPT 100\n$EXTRA$extra"; } > "$d/base.conf"
  { cat "$d/base.conf"; echo "NSTEPS $N"; } > "$d/a/run.conf"
  { cat "$d/base.conf"; echo "NSTEPS $k"; } > "$d/b/run.conf"
  (cd "$d/a" && timeout 1200 "$B" run run.conf > out.txt 2>&1)
  (cd "$d/b" && timeout 1200 "$B" run run.conf > out.txt 2>&1 && timeout 1200 "$B" resume checkpoint_$k.txt.gz --nsteps $N >> out.txt 2>&1)
  diffs=""
  for f in species.tsv copies.tsv popdy001.dat; do
    cmp -s "$d/a/$f" "$d/b/$f" || diffs="$diffs $f"
  done
  for s in $(seq $((K + 5000)) 5000 $N); do
    cmp -s <(norm "$d/a/checkpoint_$s.txt.gz") <(norm "$d/b/checkpoint_$s.txt.gz") || { diffs="$diffs ckpt$s"; break; }
  done
  alive=$(awk -F'\t' 'END{print NR}' "$d/a/species.tsv")
  echo "$c: species rows $alive, $( [ -z "$diffs" ] && echo IDENTICAL || echo "DIFFER:$diffs")"
done
echo done
