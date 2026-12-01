#!/bin/bash
# B1 Stage 0 gate G4: calibration. 10 seeds x 200k steps at E_INFLUX in {0.002, 0.005, 0.015},
# full B1 (CELL_ENERGY 1, LYSIS ${LYSIS:-2}), base.conf otherwise. Usage: b1_g4.sh OUTDIR
NEW=~/smol-src/target/release/smol; BASE=~/smol-src/designs/base.conf; O=$1; mkdir -p $O
job() { inf=$1; s=$2; d=$O/inf$inf/s$s; rm -rf $d; mkdir -p $d; cd $d
  { grep -v -E "^(NSTEPS|RANDSEED|CKPTEVERY)" $BASE
    printf "NSTEPS 200000\nRANDSEED $s\nCKPTEVERY 100000\nKEEPCKPT 2\nCOPYEVERY 1000\nCELL_ENERGY 1\nLYSIS ${LYSIS:-2}\nE_INIT 80\nE_MAX 80\nE_INFLUX $inf\nE_DIFFUSE 0.05\nE_RETURN 0.85\nE_LYSIS 0.85\nE_MOL_MAX 80\n"; } > run.conf
  $NEW run run.conf > out.txt 2>&1; }
export -f job; export NEW BASE O
for inf in 0.002 0.005 0.015; do for s in 18018 19019 20020 21021 22022 23023 24024 25025 26026 27027; do echo "$inf $s"; done; done \
  | xargs -P 10 -L 1 bash -c 'job $0 $1'
touch $O/DONE
