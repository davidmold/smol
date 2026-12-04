#!/bin/bash
# GPU spike, correctness (docs/gpu_phased_spike.md, sections 1 and 5). Usage: correct.sh OUTDIR
#   G0: the branch's smol (checkpoint writer refactored) gives byte-identical output to main's smol,
#       PHASED 0 and PHASED 1, 20k steps of designs/base.conf (all logs and checkpoints)
#   G1: big classic world 9.8M + 1000 steps: GPU checkpoint == CPU PHASED 1 checkpoint (bytes)
#   G2: 64 small classic worlds (validation checkpoints, batch64.txt) + 1000 steps, one GPU batch
#       vs one CPU run each: every checkpoint byte-identical
#   G3: a small world from a fresh start (designs/base.conf, PHASED 1) to 100k steps: GPU == CPU
#   G4: the GPU's per-step comparison with the CPU world (--check): 4 worlds x 5000 steps; 2 x 1000
#       steps with every alignment cooperative (--coop 0); 2 x 1000 without the binding cache;
#       2 x 1000 with every alignment on the warp path; 1 x 1000 with every alignment queued
# A comparison passes only if both runs exited 0 and both checkpoints exist and are complete gzip.
# CPU: main's smol (~/smol-src), THREADS 8 for the big world (output does not depend on THREADS).
set -u
GPU=${GPU:-~/smol-gpu/target/release/smol-gpu}; BR=${BR:-~/smol-gpu/target/release/smol}
CPU=${CPU:-~/smol-src/target/release/smol}; BASE=${BASE:-~/smol-gpu/designs/base.conf}
BIG=${BIG:-~/smol/runs/big/classic_400x300/checkpoint_9800000.txt.gz}
VAL=${VAL:-~/smol/runs/phased/val}; LIST=${LIST:-~/smol-gpu/experiments/gpu/batch64.txt}
O=$1
mkdir -p -- "$O" && cd -- "$O" || { echo "cannot create or enter OUTDIR $O"; exit 2; }
O=$(pwd); R=$O/correct.txt; [ -n "${ONLY:-}" ] || : > $R
say() { echo "$@" | tee -a $R; }
# the small validation runs use SPECIESFORGET and OFFSPRINGLOG (not implemented on the GPU; they
# do not change the dynamics): off on both sides
SMALL="--set PHASED=1 --set THREADS=1 --set SPECIESFORGET=0 --set OFFSPRINGLOG=0 --set LIVEEVERY=0 --set CKPTEVERY=100000000"
BIGSET="--set PHASED=1 --set THREADS=8 --set LIVEEVERY=0 --set CKPTEVERY=100000000"
okgz() { [ -s "$1" ] && gzip -t "$1" 2>/dev/null; }
# same CKPT_A CKPT_B STATUS_A STATUS_B
same() {
  [ "$3" = 0 ] && [ "$4" = 0 ] || { echo "RUN FAILED ($3, $4)"; return 1; }
  okgz $1 && okgz $2 || { echo "MISSING or bad checkpoint ($1, $2)"; return 1; }
  cmp -s $1 $2 || { echo "DIFF $1 $2"; return 1; }
  echo "identical $(md5sum < $1 | cut -c1-12)"; }
step_of() { zcat $1 | sed -n 2p | cut -d' ' -f2; }

# ONLY="g0 g3 ...": run only those gates (default: all)
run_gate() { [ -z "${ONLY:-}" ] || [[ " $ONLY " == *" $1 "* ]]; }

# ---- G0 ----
if run_gate g0; then
g0=PASS
for ph in 0 1; do
  for b in main branch; do
    d=$O/g0/p$ph/$b; rm -rf $d; mkdir -p $d
    { grep -v -E "^(NSTEPS|CKPTEVERY)" $BASE; printf 'NSTEPS 20000\nCKPTEVERY 10000\nGZIPLOGS 1\nPHASED %s\nTHREADS 2\n' $ph; } > $d/run.conf
    exe=$CPU; [ $b = branch ] && exe=$BR
    (cd $d && $exe run run.conf > out.txt 2>&1; echo $? > status) &
  done
done
wait
for ph in 0 1; do
  a=$O/g0/p$ph/main; b=$O/g0/p$ph/branch
  [ "$(cat $a/status)" = 0 ] && [ "$(cat $b/status)" = 0 ] || { say "G0 PHASED $ph: RUN FAILED"; g0=FAIL; continue; }
  for f in popdy001.dat.gz species.tsv.gz copies.tsv.gz checkpoint_10000.txt.gz checkpoint_20000.txt.gz; do
    okgz $a/$f && okgz $b/$f && cmp -s $a/$f $b/$f || { say "G0 PHASED $ph: DIFF or missing $f"; g0=FAIL; }
  done
  cmp -s $a/grid.snap $b/grid.snap || { say "G0 PHASED $ph: DIFF grid.snap"; g0=FAIL; }
done
say "G0 branch smol == main smol (PHASED 0 and 1, 20k steps): $g0"
fi

# ---- G1 ----
if run_gate g1; then
s0=$(step_of $BIG); s1=$((s0 + 1000))
for side in cpu gpu; do rm -rf $O/g1/$side; mkdir -p $O/g1/$side; cp $BIG $O/g1/$side/; done
(cd $O/g1/cpu && $CPU resume $(basename $BIG) --nsteps $s1 $BIGSET > out.txt 2>&1; echo $? > status) &
(cd $O/g1/gpu && $GPU resume $(basename $BIG) --nsteps $s1 --stats $BIGSET > out.txt 2>&1; echo $? > status)
wait
r=$(same $O/g1/cpu/checkpoint_$s1.txt.gz $O/g1/gpu/checkpoint_$s1.txt.gz $(cat $O/g1/cpu/status) $(cat $O/g1/gpu/status))
st=$?; [ $st = 0 ] && g1=PASS || g1=FAIL
say "G1 big world $s0 + 1000 steps: $r: $g1"
fi

# ---- G2 ----
if run_gate g2; then
mkdir -p $O/g2; cd $O/g2; rm -rf cpu gpu; ins=()
i=0
while read f; do
  w=$(printf w%02d $i)
  for side in cpu gpu; do mkdir -p $side/$w; cp $VAL/$f $side/$w/; done
  ins+=(gpu/$w/$(basename $f)); i=$((i + 1))
done < $LIST
[ $i = 64 ] || { say "G2: batch list has $i entries, not 64"; }
$GPU resume "${ins[@]}" --steps 1000 $SMALL > gpu/out.txt 2>&1; echo $? > gpu/status
ls -d cpu/w* | xargs -P 10 -I{} sh -c 'cd {} && ck=$(ls checkpoint_*.txt.gz) && s=$(zcat $ck | sed -n 2p | cut -d" " -f2) && '"$CPU"' resume $ck --nsteps $((s + 1000)) '"$SMALL"' > out.txt 2>&1; echo $? > status'
g2=PASS; n2=0
for d in cpu/w*; do
  w=$(basename $d); ck=$(cd $d && ls checkpoint_*.txt.gz | head -1); s=$(step_of $d/$ck)
  e=$(grep -h -m1 "^EXTINCT at step" $d/out.txt | awk '{print $NF}'); e=${e:-$((s + 1000))}
  r=$(same $d/checkpoint_$e.txt.gz gpu/$w/checkpoint_$e.txt.gz $(cat $d/status) $(cat gpu/status)) && n2=$((n2 + 1)) || { say "G2 $w: $r"; g2=FAIL; }
done
say "G2 64 small worlds + 1000 steps, one GPU batch: $n2 of 64 identical: $g2"
cd $O
fi

# ---- G3 ----
g3() {  # seed
  local d=$O/g3/s$1 side e ge r res
  for side in cpu gpu; do
    rm -rf $d/$side; mkdir -p $d/$side
    { grep -v -E "^(NSTEPS|CKPTEVERY|RANDSEED)" $BASE; printf 'RANDSEED %s\nNSTEPS 100000\nCKPTEVERY 100000\nPHASED 1\nTHREADS 1\n' $1; } > $d/$side/run.conf
  done
  (cd $d/cpu && $CPU run run.conf > out.txt 2>&1; echo $? > status) &
  (cd $d/gpu && $GPU run run.conf > out.txt 2>&1; echo $? > status)
  wait
  e=$(grep -h -m1 "^EXTINCT at step" $d/cpu/out.txt | awk '{print $NF}'); e=${e:-100000}
  ge=$(grep -h -m1 "EXTINCT at step" $d/gpu/out.txt | awk '{print $NF}'); ge=${ge:-100000}
  if [ "$e" != "$ge" ]; then r="extinct at $e (CPU) vs $ge (GPU)"; res=FAIL
  else r=$(same $d/cpu/checkpoint_$e.txt.gz $d/gpu/checkpoint_$e.txt.gz $(cat $d/cpu/status) $(cat $d/gpu/status)) && res=PASS || res=FAIL; fi
  say "G3 fresh start (base.conf, RANDSEED $1, PHASED 1) to step $e: $r: $res"; }
# base.conf's own seed (8008) and 18018 die out before 100k under PHASED 1 (tests of the
# extinction stop); 20020 survives (validation run s20020 reached 2M)
run_gate g3 && for sd in ${G3SEEDS:-8008 18018 20020}; do g3 $sd; done

# ---- G4 ----
if run_gate g4; then
g4=PASS
chk() {  # name steps options checkpoints...
  local n=$1 s=$2 opt=$3; shift 3; local d=$O/g4/$n; rm -rf $d; mkdir -p $d; local ins=()
  for f in "$@"; do
    # +RUN/CKPT: also copy the run's species.tsv.gz, so species ids come from it (on both sides)
    local sp=0; [ "${f:0:1}" = + ] && { sp=1; f=${f:1}; }
    local r=$(basename $(dirname $f)); mkdir -p $d/$r; cp $VAL/$f $d/$r/; ins+=($r/$(basename $f))
    [ $sp = 1 ] && cp $VAL/$r/species.tsv.gz $d/$r/
  done
  (cd $d && $GPU resume "${ins[@]}" --steps $s --check $opt $SMALL > out.txt 2>&1; echo $? > status)
  if [ "$(cat $d/status)" = 0 ] && grep -q "check: $s steps identical" $d/out.txt; then say "G4 $n: $# worlds x $s steps identical every step"
  else say "G4 $n: FAILED ($(grep -m1 -A2 'CHECK FAILED' $d/out.txt | tr '\n' ' '))"; g4=FAIL; fi; }
chk default 5000 "" s20020/checkpoint_2000000.txt.gz s22022/checkpoint_1000000.txt.gz s26026/checkpoint_1500000.txt.gz +s19019/checkpoint_100000.txt.gz
chk coop0 1000 "--coop 0" s27027/checkpoint_1800000.txt.gz s23023/checkpoint_1100000.txt.gz
chk nocache 1000 "--bcache 0" s28028/checkpoint_2000000.txt.gz s45045/checkpoint_1000000.txt.gz
# the alignment path a batch does not use by default (warp), and one world in queue mode
chk warp 1000 "--align warp --coop 0" s27027/checkpoint_1800000.txt.gz s23023/checkpoint_1100000.txt.gz
chk queue1 1000 "--align queue --coop 0" s28028/checkpoint_2000000.txt.gz
say "G4 per-step checks: $g4"
fi
