#!/bin/bash
# B2b Stage 1 (docs/b2b_durability.md section 4; experiments/b2b/B2B_PLAN.md): arms {COUPLED,
# DECOUPLED} x tables {1, 2, 3}, 30 worlds each (Part B seeds k = 0..29, the same in every arm), no
# mixing, VESICLES 1, 20 x 20, V_CAP 40, V_DECAY 0.0005 (G4), V_DECAY_CHEM 10, to 2M. Logs:
# checkpoints and vesmembers.tsv.gz every 100k (every checkpoint kept: the knockouts start from
# them), V_DIVLOG 1, GZIPLOGS, SPECIESFORGET, COPYEVERY 1000. Card 0: table 1 both modes and table 2
# coupled; card 1: table 2 decoupled and table 3 both modes; a batch of 30 per arm.
# Usage on aida: B2DIR=<gated build> s1.sh OUTDIR [NSTEPS].
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; N=${2:-2000000}; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd)
LOGS=("CKPTEVERY 100000" "KEEPCKPT 1000" "V_MEMBERS_EVERY 100000" "V_DIVLOG 1" "GZIPLOGS 1" "SPECIESFORGET 1" "COPYEVERY 1000" "V_CAP 40" "V_DECAY 0.0005")
echo "b2b s1 $(date -u +%F' '%T) $GPU to $N" > $O/started
for t in 1 2 3; do for a in cpl dec; do
  dc=0; [ $a = dec ] && dc=1
  for k in $(seq 0 29); do
    d=$O/t$t$a/w$k; [ -e $d ] && { echo "$d exists: not overwriting"; exit 2; }; mkdir -p $d
    vconf $(seed $k) $N "${LOGS[@]}" "$(chem $t $dc)" > $d/run.conf
  done
done; done
batch() {  # DEVICE ARM
  (cd $O/$2 && $GPU run --device $1 w*/run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done; date -u +%F' '%T > done); }
(batch 0 t1cpl & batch 0 t1dec & batch 0 t2cpl & wait) &
(batch 1 t2dec & batch 1 t3cpl & batch 1 t3dec & wait) &
wait
date -u +%F' '%T > $O/done
