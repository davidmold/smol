#!/bin/bash
# Speed baseline, smol vs the original C++ Stringmol (PLAN.md). Usage: run.sh OUTDIR
# Results: OUTDIR/results.tsv, OUTDIR/log.txt. Nothing else may be running.
# ONLY="check cxx_dev ...": run only these parts (names as in the results' engine column, and
# "check"), appending to an existing OUTDIR's results
set -u
N=${N:-5000}; NDEV=${NDEV:-50}; REPS=${REPS:-2}
RUN2=${RUN2:-~/published/bio/biopaperdata/raw/run2}; S0=2000000
CXXDEV=${CXXDEV:-~/upspeed/cxx/dev/release/stringmol}; CXXPRS=${CXXPRS:-~/upspeed/cxx/prs/release/stringmol}
SMOL=${SMOL:-~/smol-mainref/target/release/smol}; GPU=${GPU:-~/smol-gpu/target/release/smol-gpu}
CONV=${CONV:-~/smol-gpu/tools/pub_to_ckpt.py}
O=$1
mkdir -p -- "$O" && cd -- "$O" || { echo "cannot create or enter OUTDIR $O"; exit 2; }
O=$(pwd); R=$O/results.tsv; L=$O/log.txt; [ -n "${ONLY:-}" ] || : > $L
part() { [ -z "${ONLY:-}" ] || [[ " $ONLY " == *" $1 "* ]]; }
say() { echo "$@" | tee -a $L; }
fail() { say "FAILED: $*"; exit 1; }
busy=$(pgrep -f -a '(smol|smol-gpu) (run|resume)|stringmol 30' | grep -v -e pgrep -e run.sh)
[ -z "$busy" ] || fail "other runs are going: $busy"
for f in $CXXDEV $CXXPRS $SMOL $GPU; do [ -x $f ] || fail "missing $f"; done
wall() { local t0=$(date +%s.%N); "$@"; local st=$?; local t1=$(date +%s.%N); echo "$t1 - $t0" | bc; return $st; }
[ -n "${ONLY:-}" ] || printf "engine\trules\trep\tsteps\tseconds\tsteps_per_s\tms_per_step\tmols_start\tmols_end\tmol_steps_per_s\n" > $R
row() {  # engine rules rep steps seconds m0 m1
  local sps=$(echo "$4 / $5" | bc -l)
  printf "%s\t%s\t%s\t%d\t%.3f\t%.2f\t%.3f\t%d\t%d\t%.4e\n" $1 $2 $3 $4 $5 $sps $(echo "1000 * $5 / $4" | bc -l) $6 $7 $(echo "($6 + $7) / 2 * $sps" | bc -l) | tee -a $R; }

# ---- inputs ----
say "state: run 2 of the published runs at $S0"
rm -rf $O/ckpt; mkdir -p $O/ckpt
python3 $CONV $RUN2/out1_2000000.conf $O/ckpt/paper >> $L || fail "conversion (paper rules)"
python3 $CONV $RUN2/out1_2000000.conf $O/ckpt/new --new-rules >> $L || fail "conversion (smol rules)"
m0=$(zcat $O/ckpt/new/checkpoint_$S0.txt.gz | grep -m1 ^MOLS | cut -d' ' -f2)

# ---- C++ ----
# cxx_dir DIR EXE STEPS REPORTEVERY: a restart directory that reports (popdy) at S0 + STEPS:
# the C++ reports at step S only if NSTEPS > S, so NSTEPS is S0 + STEPS + 1 (whatever the C++
# does at its last step, a run and its baseline both do it: their difference is STEPS steps)
cxx_dir() {
  rm -rf $1; mkdir -p $1; cp $RUN2/out1_2000000.conf $RUN2/RNGstate_2000000.txt $1/; cp $2 $1/stringmol
  sed -i -E "s/^NSTEPS.*/NSTEPS $((S0 + $3 + 1))/; s/^IMAGEEVERY.*/IMAGEEVERY 100000000/; s/^REPORTEVERY.*/REPORTEVERY $4/" $1/out1_2000000.conf; }
cxx_run() { (cd $1 && ./stringmol 30 out1_2000000.conf > out.txt 2>&1 && grep -q "^Finished" out.txt); }
cxx_mols() { awk -F, -v s=$2 '$1 == s { n += $3 } END { print n + 0 }' $1/popdy001.dat; }
cxx() {  # name exe steps
  local name=$1 exe=$2 n=$3 rep t t1 d
  for rep in $(seq $REPS); do
    d=$O/$name/r$rep
    cxx_dir $d/one $exe 0 100000000; t1=$(wall cxx_run $d/one) || fail "$name rep $rep (baseline)"
    cxx_dir $d/run $exe $n $n; t=$(wall cxx_run $d/run) || fail "$name rep $rep"
    local m1=$(cxx_mols $d/run $((S0 + n))); [ "$m1" -gt 0 ] || fail "$name: no popdy at $((S0 + n))"
    row $name paper $rep $n $(echo "$t - $t1" | bc) $m0 $m1
  done; }

# ---- smol ----
# smol_run DIR EXE CKPT STEPS OPTIONS...: resume a copy of the converted checkpoint
SMOLSET=(--set POPDYEVERY=1000 --set COPYEVERY=1000 --set SNAPEVERY=100000000 --set CKPTEVERY=100000000 --set LIVEEVERY=0)
smol_run() {
  local d=$1 exe=$2 src=$3 n=$4; shift 4
  rm -rf $d; mkdir -p $d; cp $src/checkpoint_$S0.txt.gz $src/species.tsv $d/
  (cd $d && $exe resume checkpoint_$S0.txt.gz --reseed 1 --nsteps $((S0 + n)) "${SMOLSET[@]}" "$@" > out.txt 2> err.txt) && [ -s $d/checkpoint_$((S0 + n)).txt.gz ]; }
smol_mols() { zcat $1/checkpoint_$2.txt.gz | grep -m1 ^MOLS | cut -d' ' -f2; }
smol() {  # name rules exe options...
  local name=$1 rules=$2 exe=$3 rep t t0 d; shift 3
  for rep in $(seq $REPS); do
    d=$O/$name/r$rep
    t0=$(wall smol_run $d/zero $exe $O/ckpt/$rules 0 "$@") || fail "$name rep $rep (0 steps)"
    t=$(wall smol_run $d/run $exe $O/ckpt/$rules $N "$@") || fail "$name rep $rep"
    if [ $exe = $GPU ]; then t=$(grep -o -P 'seconds\t[0-9.]+' $d/run/err.txt | cut -f2); t0=0; fi
    row $name $rules $rep $N $(echo "$t - $t0" | bc) $m0 $(smol_mols $d/run $((S0 + N)))
  done; }

# ---- checks ----
if part check; then
say "check: smol-gpu vs CPU PHASED every step for 200 steps from this state"
d=$O/check; rm -rf $d; mkdir -p $d; cp $O/ckpt/new/checkpoint_$S0.txt.gz $O/ckpt/new/species.tsv $d/
(cd $d && $GPU resume checkpoint_$S0.txt.gz --reseed 1 --steps 200 --check --set PHASED=1 "${SMOLSET[@]}" > out.txt 2>&1) && grep -q "check: 200 steps identical" $d/out.txt \
  && say "check: identical every step" || fail "smol-gpu --check (see $d/out.txt)"
say "check: C++ dev vs dev+PRs, popdy after 50 steps"
for v in dev prs; do e=$CXXDEV; [ $v = prs ] && e=$CXXPRS; cxx_dir $O/check/cxx_$v $e 50 50; cxx_run $O/check/cxx_$v || fail "C++ $v check run"; done
[ "$(cxx_mols $O/check/cxx_dev $((S0 + 50)))" -gt 0 ] || fail "C++ check: no popdy at $((S0 + 50))"
cmp -s $O/check/cxx_dev/popdy001.dat $O/check/cxx_prs/popdy001.dat && say "check: C++ popdy identical (dev, dev+PRs)" || say "check: C++ popdy DIFFERS between dev and dev+PRs (speed numbers stand; noted)"
fi

# ---- timings ----
part cxx_dev && cxx cxx_dev $CXXDEV $NDEV
part cxx_prs && cxx cxx_prs $CXXPRS $N
part smol_default && smol smol_default paper $SMOL
part smol_default && smol smol_default new $SMOL
part smol_phased_t1 && smol smol_phased_t1 new $SMOL --set PHASED=1 --set THREADS=1
part smol_phased_t8 && smol smol_phased_t8 new $SMOL --set PHASED=1 --set THREADS=8
part smol_gpu && smol smol_gpu new $GPU --set PHASED=1
say "done"
