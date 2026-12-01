#!/bin/bash
# Check before Stage 1: continue surviving G4 worlds at E_INFLUX 0.015 from 200k to 1M (copies of
# their folders), to see whether the energy limit holds once ordinary replicators shorten.
G4=$1; O=$2; mkdir -p $O; NEW=~/smol-src/target/release/smol
job() { w=$1; d=$O/$w; rm -rf $d; cp -r $G4/inf0.015/$w $d; cd $d && $NEW resume checkpoint_200000.txt.gz --nsteps 1000000 >> out.txt 2>&1; }
export -f job; export O G4 NEW
echo s18018 s21021 s23023 s24024 s27027 | tr ' ' '\n' | xargs -P 5 -I{} bash -c 'job {}'
touch $O/DONE
