#!/bin/bash
# CPU output equivalence between two smol binaries (for refactors that must not change output).
# Usage: cpu_equiv.sh REF NEW OUTDIR [STEPS]. For each config (base.conf with: the default update,
# PHASED, TWOSIDED, STRANDCOPY, STRANDCOPY+TRANSLATE, CELL_ENERGY+LYSIS 2 with and without PHASED),
# a fresh run to STEPS with every log on, then a resume of its STEPS/2 checkpoint to STEPS; every
# output file and stdout (steps/s masked) must be identical between REF and NEW.
set -u
REF=$(readlink -f $1); NEW=$(readlink -f $2); O=$3; N=${4:-20000}; H=$((N / 2))
BASE=${BASE:-$(dirname $(readlink -f $0))/../../designs/base.conf}
mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd)
LOGS=("CKPTEVERY $H" "KEEPCKPT 5" "GZIPLOGS 1" "SPECIESFORGET 1" "OFFSPRINGLOG 1" "COPYEVERY 1000" "LIVEEVERY 500" "THREADS 2")
declare -A X=(
  [p0]="RANDSEED 18018"
  [p1]="RANDSEED 20020|PHASED 1"
  [two]="RANDSEED 18018|TWOSIDED 1"
  [strand]="RANDSEED 18018|STRANDCOPY 1"
  [transl]="RANDSEED 18018|STRANDCOPY 1|TRANSLATE 1"
  [b1]="RANDSEED 21021|CELL_ENERGY 1|LYSIS 2|E_INIT 80|E_MAX 80|E_INFLUX 0.015|E_DIFFUSE 0.05|E_RETURN 0.85|E_LYSIS 0.85|E_MOL_MAX 80"
  [b1p]="RANDSEED 21021|PHASED 1|CELL_ENERGY 1|LYSIS 2|E_INIT 80|E_MAX 80|E_INFLUX 0.015|E_DIFFUSE 0.05|E_RETURN 0.85|E_LYSIS 0.85|E_MOL_MAX 80"
)
mask() { sed -E 's/, [0-9]+ steps\/s \|/, X |/' $1; }
fail=0
for c in "${!X[@]}"; do
  for side in ref new; do
    d=$O/$c/$side; rm -rf $d; mkdir -p $d/res
    { grep -v -E "^(NSTEPS|CKPTEVERY|RANDSEED)" $BASE; echo "NSTEPS $N"; printf '%s\n' "${LOGS[@]}"; IFS='|' read -ra a <<< "${X[$c]}"; printf '%s\n' "${a[@]}"; } > $d/run.conf
    exe=$REF; [ $side = new ] && exe=$NEW
    (cd $d && $exe run run.conf > out.txt 2>&1; echo $? > status
     cp checkpoint_$H.txt.gz species.tsv.gz res/ 2>/dev/null
     cd res && $exe resume checkpoint_$H.txt.gz > out.txt 2>&1; echo $? > status) &
  done
done
wait
for c in $(printf '%s\n' "${!X[@]}" | sort); do
  r=ok
  for sub in . res; do
    a=$O/$c/ref/$sub; b=$O/$c/new/$sub
    [ "$(cat $a/status)" = 0 ] && [ "$(cat $b/status)" = 0 ] || { r="RUN FAILED ($sub)"; break; }
    fa=$(cd $a && ls | grep -v -E '^(status|out\.txt|res)$'); fb=$(cd $b && ls | grep -v -E '^(status|out\.txt|res)$')
    [ "$fa" = "$fb" ] || { r="DIFF file sets ($sub)"; break; }
    for f in $fa; do cmp -s $a/$f $b/$f || { r="DIFF $sub/$f"; break 2; }; done
    cmp -s <(mask $a/out.txt) <(mask $b/out.txt) || { r="DIFF stdout ($sub)"; break; }
  done
  [ "$r" = ok ] || fail=1
  echo "$c: $r ($(ls $O/$c/new | wc -l) files; extinct: $(grep -h -o 'EXTINCT at step [0-9]*' $O/$c/new/out.txt || echo no))"
done
exit $fail
