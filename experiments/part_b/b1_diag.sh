#!/bin/bash
# B1 stop-rule diagnosis (B1_DIAG_PLAN.md). Usage on aida: bash b1_diag.sh OUTDIR
O=$1; mkdir -p $O; NEW=~/smol-src/target/release/smol; P=~/smol-src/experiments; B=~/smol/runs/partb/b1/b1
PRED='WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE^%$BLUBO^B>C$=?>$$BLUBO%}OYHOB'
C16='?=?R>O>B^$O%>C^>'
job() { w=$1; name=$2; seq=$3; r=$4; d=$O/${name}_${w}_r$r; rm -rf $d; mkdir -p $d
  # species alive at 10M only (SPECIESFORGET), as a resume would load them
  ~/smenv/bin/python -c "
import gzip,sys
ck=gzip.open('$B/$w/checkpoint_10000000.txt.gz','rt').read().split('\n')
i=next(k for k,l in enumerate(ck) if l.startswith('MOLS '))
live={l.split()[3] for l in ck[i+1:] if len(l.split())>4}
out=open('$d.live_species.tsv','w')
for l in gzip.open('$B/$w/species.tsv.gz','rt'):
    if l.split('\t',1)[0] in live: out.write(l)
"
  python3 $P/inject.py $B/$w/checkpoint_10000000.txt.gz $d.live_species.tsv $d "$seq" 20 MUTATE=0 CKPTEVERY=10000 KEEPCKPT=20 CKPTKEEPEVERY=10000 > $d.inject.txt
  cd $d && $NEW resume checkpoint_10000000.txt.gz --nsteps 10100000 --reseed $r > out.txt 2>&1; }
export -f job; export O NEW P B
for w in s18018 s21021 s23023 s24024 s25025 s27027 s29029; do for r in 1 2 3; do
  echo "$w PRED $PRED $r"; echo "$w C16 $C16 $r"; done; done | xargs -P 11 -L 1 bash -c 'job $0 $1 "$2" $3'
touch $O/DONE
