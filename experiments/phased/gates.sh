#!/bin/bash
# PHASED gates P1-P3 (docs/phased_update.md, section 6). Usage: gates.sh OUTDIR [STEPS]
#   P1: PHASED 0 (the default) output byte-identical to the main binary, checkpoints included
#   P2: PHASED 1 byte-identical for THREADS 1, 2, 4, 8
#   P3: PHASED 1 run to STEPS in one go == STEPS/2, then resume to STEPS (without SPECIESFORGET
#       and OFFSPRINGLOG: a resume keeps only live species and restarts lifetimes, on any path)
# for three configs: base (one-sided), B1 (CELL_ENERGY 1, LYSIS 2, E_INFLUX 0.015), PARASITEFREE 2.
# NEW: the phased build; OLD: a build of main before the change; BASE: designs/base.conf.
# Each config's runs go in parallel, one config at a time; results to OUTDIR/gates.txt.
set -u
NEW=${NEW:-~/smol-phased/target/release/smol}; OLD=${OLD:-~/smol-main/target/release/smol}
BASE=${BASE:-~/smol-phased/designs/base.conf}; O=$1; N=${2:-100000}; H=$((N / 2))
mkdir -p $O; cd $O
LOGS0="GZIPLOGS 1|COPYEVERY 1000|CKPTEVERY $H|KEEPCKPT 10"; LOGS="SPECIESFORGET 1|OFFSPRINGLOG 1|$LOGS0"
conf() { grep -v -E "^(NSTEPS|RANDSEED|CKPTEVERY)" $BASE; IFS='|' read -ra a <<< "$LOGS"; printf '%s\n' "${a[@]}"; for kv in "$@"; do echo "$kv"; done; }
declare -A X=(
  [base]="RANDSEED 18018"
  [b1]="RANDSEED 21021|CELL_ENERGY 1|LYSIS 2|E_INIT 80|E_MAX 80|E_INFLUX 0.015|E_DIFFUSE 0.05|E_RETURN 0.85|E_LYSIS 0.85|E_MOL_MAX 80"
  [pf2]="RANDSEED 19019|PARASITEFREE 2|PFPROB 0.5"
)
# (B1 seed 21021: under PHASED 1 it survives 100k with many stalls, lysis and LYSIS 2 releases;
#  with 18018 energy never limits before extinction, so the energy paths would go untested)
# logs (decompressed, gzip member boundaries differ with run length) and checkpoints must match,
# except for the config lines that differ by design (NSTEPS, THREADS, PHASED)
FILES="popdy001.dat.gz species.tsv.gz copies.tsv.gz lives.tsv.gz"
same() {  # dir dir [energy]
  local a=$1 b=$2 f
  for f in $FILES; do cmp -s <(zcat $a/$f 2>/dev/null) <(zcat $b/$f 2>/dev/null) || { echo "DIFF $f"; return 1; }; done
  [ -f $a/energy.tsv ] && { cmp -s $a/energy.tsv $b/energy.tsv || { echo "DIFF energy.tsv"; return 1; }; }
  for f in $(cd $a && ls checkpoint_*.txt.gz); do
    cmp -s <(zcat $a/$f | grep -v -E "^(NSTEPS|THREADS|PHASED)") <(zcat $b/$f | grep -v -E "^(NSTEPS|THREADS|PHASED)") || { echo "DIFF $f"; return 1; }
  done
  echo same; }
mk() {  # dir extra...
  mkdir -p $1; local d=$1; shift; IFS='|' read -ra x <<< "$1"; shift
  conf "${x[@]}" "$@" > $d/run.conf; }
ext() { grep -h -m1 EXTINCT $1/out.txt || tail -1 $1/out.txt | sed "s/, [0-9]* steps.s//" | cut -c1-70; }

for c in base b1 pf2; do
  rm -rf $c; mkdir $c
  mk $c/old "${X[$c]}" "NSTEPS $N"
  mk $c/p0 "${X[$c]}" "NSTEPS $N"  # the default, no PHASED line
  for t in 1 2 4 8; do mk $c/t$t "${X[$c]}" "NSTEPS $N" "PHASED 1" "THREADS $t"; done
  LOGS=$LOGS0 mk $c/full "${X[$c]}" "NSTEPS $N" "PHASED 1" "THREADS 4"
  LOGS=$LOGS0 mk $c/res "${X[$c]}" "NSTEPS $H" "PHASED 1" "THREADS 4"
  (cd $c/full && $NEW run run.conf > out.txt 2>&1) &
  (cd $c/old && $OLD run run.conf > out.txt 2>&1) &
  (cd $c/p0 && $NEW run run.conf > out.txt 2>&1) &
  for t in 1 2 4 8; do (cd $c/t$t && $NEW run run.conf > out.txt 2>&1) & done
  (cd $c/res && $NEW run run.conf > out.txt 2>&1 && $NEW resume checkpoint_$H.txt.gz --nsteps $N >> out.txt 2>&1) &
  wait  # one config at a time
done

{
for c in base b1 pf2; do
  r=$(same $c/old $c/p0); [ "$r" = same ] && echo "P1 $c PASS" || echo "P1 $c FAIL ($r)"
  echo "   $c PHASED 0: $(ext $c/p0)"
  ok=PASS; for t in 2 4 8; do r=$(same $c/t1 $c/t$t); [ "$r" = same ] || { ok="FAIL (THREADS $t: $r)"; break; }; done
  echo "P2 $c $ok"; echo "   $c PHASED 1: $(ext $c/t1)"
  r=$(same $c/full $c/res); [ "$r" = same ] && echo "P3 $c PASS" || echo "P3 $c FAIL ($r)"
done
} | tee gates.txt
