#!/bin/bash
# B1 Stage 0 gate G5: can lysis fund copying in a calibrated world? Inject 20 molecules of a
# hand-built predator (PRED: the seed with ^% before its code; as the active it dissolves its
# partner) or of the compact processive replicator from Part A (C16: eats its partner's tail, then
# copies itself ~85 times) into 3 calibrated worlds (E_INFLUX 0.015, step 200k), mutation off,
# 50k steps. Usage: b1_g5.sh G4DIR OUTDIR
G4=$1; O=$2; mkdir -p $O; NEW=~/smol-src/target/release/smol; P=~/smol-src/experiments
PRED='WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE^%$BLUBO^B>C$=?>$$BLUBO%}OYHOB'
C16='?=?R>O>B^$O%>C^>'
job() { w=$1; name=$2; seq=$3; d=$O/${name}_$w; rm -rf $d
  python3 $P/inject.py $G4/inf0.015/$w/checkpoint_200000.txt.gz $G4/inf0.015/$w/species.tsv $d "$seq" 20 MUTATE=0 > $d.inject.txt
  cd $d && $NEW resume checkpoint_200000.txt.gz --nsteps 250000 > out.txt 2>&1; }
export -f job; export O G4 NEW P
for w in s18018 s21021 s23023; do echo "$w PRED $PRED"; echo "$w C16 $C16"; done | xargs -P 6 -L 1 bash -c 'job $0 $1 "$2"'
touch $O/DONE
