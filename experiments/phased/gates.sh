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
# P3 splits the run at STEPS/2, which must fall on a COPYEVERY (1000) boundary, where the logs
# and energy.tsv are flushed; otherwise the resumed run's windows differ from the full run's
(( N % 2000 == 0 )) || { echo "STEPS must be a multiple of 2000"; exit 2; }
# stop before any cleanup or writes if the output directory cannot be made and entered
mkdir -p -- "$O" && cd -- "$O" || { echo "cannot create or enter OUTDIR $O"; exit 2; }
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
# except for the config lines that differ by design (NSTEPS, THREADS, PHASED). A comparison
# passes only if both runs exited cleanly and every expected file exists and is readable on both
# sides: a failed run must not compare equal to another failed run.
FILES="popdy001.dat.gz species.tsv.gz copies.tsv.gz lives.tsv.gz"
NEED="popdy001.dat.gz species.tsv.gz copies.tsv.gz"
# a run reached its end: a complete checkpoint at STEPS, or (if it died out) at its extinction step
endpoint() {  # dir
  local e=$(grep -h -m1 "^EXTINCT at step" $1/out.txt 2>/dev/null | awk '{print $NF}'); local s=${e:-$N}
  local f=$1/checkpoint_$s.txt.gz
  gzip -t $f 2>/dev/null && [ "$(zcat $f | ckpt_check $s)" = 1 ]; }
# checkpoint structure (output::write_checkpoint): header, STEP, RNG, a MOLS block that must be
# present with as many molecule lines (index x y species seq bond...) as it declares, then
# nothing or an ENERGY block with the declared number of values
ckpt_check() {  # step < checkpoint text
  awk -v s=$1 '
    NR == 1 { ok = ($0 == "SMOLCKPT 1") } NR == 2 { ok = ok && ($0 == "STEP " s) } NR == 3 { ok = ok && ($1 == "RNG") }
    !m && /^MOLS [0-9]+$/ { m = 1; n = $2; i = NR; next }
    m && NR <= i + n { if (NF >= 5 && $1 ~ /^[0-9]+$/ && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/) k++; next }
    m && NF { if (!e) { if ($1 == "ENERGY" && $2 ~ /^[0-9]+$/) { e = 1; en = $2 } else bad = 1 } else ev += NF }
    END { print (ok && m && k == n && !bad && (!e || ev == en)) ? 1 : 0 }'; }
same() {  # dir dir
  local a=$1 b=$2 f
  for d in $a $b; do [ "$(cat $d/status 2>/dev/null)" = 0 ] || { echo "RUN FAILED in $d (see $d/out.txt)"; return 1; }; done
  for d in $a $b; do endpoint $d || { echo "NO complete end checkpoint in $d"; return 1; }; done
  for f in $FILES; do
    [ -f $a/$f ] || [ -f $b/$f ] || case " $NEED " in *" $f "*) echo "MISSING $f"; return 1;; *) continue;; esac
    for d in $a $b; do gzip -t $d/$f 2>/dev/null || { echo "MISSING or unreadable $d/$f"; return 1; }; done
    cmp -s <(zcat $a/$f) <(zcat $b/$f) || { echo "DIFF $f"; return 1; }
  done
  if [ -f $a/energy.tsv ] || [ -f $b/energy.tsv ]; then cmp -s $a/energy.tsv $b/energy.tsv || { echo "DIFF energy.tsv"; return 1; }; fi
  local ca=$(cd $a && ls checkpoint_*.txt.gz 2>/dev/null) cb=$(cd $b && ls checkpoint_*.txt.gz 2>/dev/null)
  [ -n "$ca" ] || { echo "NO checkpoints in $a"; return 1; }
  [ "$ca" = "$cb" ] || { echo "DIFF checkpoint sets"; return 1; }
  for f in $ca; do
    for d in $a $b; do gzip -t $d/$f 2>/dev/null || { echo "unreadable $d/$f"; return 1; }; done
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
  # each run records its exit status in its directory
  (cd $c/full && { $NEW run run.conf > out.txt 2>&1; echo $? > status; }) &
  (cd $c/old && { $OLD run run.conf > out.txt 2>&1; echo $? > status; }) &
  (cd $c/p0 && { $NEW run run.conf > out.txt 2>&1; echo $? > status; }) &
  for t in 1 2 4 8; do (cd $c/t$t && { $NEW run run.conf > out.txt 2>&1; echo $? > status; }) & done
  # (no resume if the run died out before the split: P3 then reports NOT TESTED)
  (cd $c/res && { $NEW run run.conf > out.txt 2>&1 && { grep -q "^EXTINCT" out.txt || $NEW resume checkpoint_$H.txt.gz --nsteps $N >> out.txt 2>&1; }; echo $? > status; }) &
  wait  # one config at a time
done

{
for c in base b1 pf2; do
  r=$(same $c/old $c/p0); [ "$r" = same ] && echo "P1 $c PASS" || echo "P1 $c FAIL ($r)"
  echo "   $c PHASED 0: $(ext $c/p0)"
  ok=PASS; for t in 2 4 8; do r=$(same $c/t1 $c/t$t); [ "$r" = same ] || { ok="FAIL (THREADS $t: $r)"; break; }; done
  echo "P2 $c $ok"; echo "   $c PHASED 1: $(ext $c/t1)"
  e=$(grep -h -m1 "^EXTINCT at step" $c/full/out.txt 2>/dev/null | awk '{print $NF}')
  if [ -n "$e" ] && [ "$e" -le $H ]; then
    # both runs must still have exited cleanly, ended complete and agree; only then is it untested
    r=$(same $c/full $c/res)
    if [ "$r" = same ]; then
      echo "P3 $c NOT TESTED (the run died out at step $e, before the split at $H, so resume was not exercised)"
    else
      echo "P3 $c FAIL ($r)"
    fi
  else
    r=$(same $c/full $c/res); [ "$r" = same ] && echo "P3 $c PASS" || echo "P3 $c FAIL ($r)"
  fi
done
} | tee gates.txt
# exit 1 on any FAIL, 3 if nothing failed but a gate could not be tested, 0 if all passed
grep -q FAIL gates.txt && exit 1; grep -q "NOT TESTED" gates.txt && exit 3; exit 0
