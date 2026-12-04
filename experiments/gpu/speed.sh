#!/bin/bash
# GPU spike, speed (docs/gpu_phased_spike.md, sections 1 and 5). Usage: speed.sh OUTDIR [STEPS]
#   (a) big classic world 400x300 (9.8M): CPU PHASED 1 THREADS 1 and 8, and the GPU, STEPS steps
#       (default 2000), one run at a time
#   (b) the 64 small worlds of batch64.txt, STEPS steps each: the GPU (one process, one batch) vs
#       the CPU (one THREADS 1 process per world, 10 at a time)
# Time = wall time of the runs minus wall time of the same runs resumed for 0 steps (load and
# final checkpoint), as experiments/phased/p5_speed.sh. Molecule-steps = mean of the molecule
# counts at start and end, times steps, summed over worlds. The (b) outputs are also compared
# (CPU vs GPU checkpoints, bytes). Then untimed profile runs: --stats, --profile, nsys if present.
# Nothing else may be running: the script stops if another smol or smol-gpu process is.
set -u
GPU=${GPU:-~/smol-gpu/target/release/smol-gpu}; CPU=${CPU:-~/smol-src/target/release/smol}
BIG=${BIG:-~/smol/runs/big/classic_400x300/checkpoint_9800000.txt.gz}
VAL=${VAL:-~/smol/runs/phased/val}; LIST=${LIST:-~/smol-gpu/experiments/gpu/batch64.txt}
O=$1; N=${2:-2000}
mkdir -p -- "$O" && cd -- "$O" || { echo "cannot create or enter OUTDIR $O"; exit 2; }
O=$(pwd); R=$O/speed.tsv
busy=$(pgrep -f -a '(smol|smol-gpu) (run|resume)' | grep -v -e pgrep -e speed.sh)
[ -z "$busy" ] || { echo "other runs are going: $busy"; exit 2; }
SMALL="--set PHASED=1 --set THREADS=1 --set SPECIESFORGET=0 --set OFFSPRINGLOG=0 --set LIVEEVERY=0 --set CKPTEVERY=100000000"
wall() { local t0=$(date +%s.%N); "$@"; local st=$?; local t1=$(date +%s.%N); echo "$t1 - $t0" | bc; return $st; }
mols() { zcat $1 | grep -m1 ^MOLS | cut -d' ' -f2; }
step_of() { zcat $1 | sed -n 2p | cut -d' ' -f2; }
printf "test\tmode\tworlds\tsteps\tseconds\tsteps_per_s\tmol_steps\tmol_steps_per_s\n" > $R
fail() { echo "FAILED: $*" | tee -a $O/speed_log.txt; exit 1; }

# ---- (a) ----
s0=$(step_of $BIG); s1=$((s0 + N)); m0=$(mols $BIG)
BIGSET="--set PHASED=1 --set LIVEEVERY=0 --set CKPTEVERY=100000000"
for mode in cpu1 cpu8 gpu; do
  d=$O/a/$mode; rm -rf $d; mkdir -p $d/zero; cp $BIG $d/; cp $BIG $d/zero/; ck=$(basename $BIG)
  case $mode in
    cpu1) run() { $CPU resume $ck --nsteps $1 $BIGSET --set THREADS=1 > out.txt 2>&1; } ;;
    cpu8) run() { $CPU resume $ck --nsteps $1 $BIGSET --set THREADS=8 > out.txt 2>&1; } ;;
    gpu) run() { $GPU resume $ck --nsteps $1 $BIGSET --set THREADS=8 > out.txt 2>&1; } ;;
  esac
  t0=$(cd $d/zero && wall run $s0) || fail "(a) $mode 0 steps"
  t=$(cd $d && wall run $s1) || fail "(a) $mode"
  m1=$(mols $d/checkpoint_$s1.txt.gz) || fail "(a) $mode: no checkpoint"
  s=$(echo "$t - $t0" | bc); ms=$(echo "($m0 + $m1) / 2 * $N" | bc -l)
  printf "a_big\t%s\t1\t%d\t%.3f\t%.1f\t%.4e\t%.4e\n" $mode $N $s $(echo "$N / $s" | bc -l) $ms $(echo "$ms / $s" | bc -l) | tee -a $R
done
# cpu8 and gpu ran with the same config lines (bytes); cpu1's config block says THREADS 1 (text
# without that line)
cmp -s $O/a/cpu8/checkpoint_$s1.txt.gz $O/a/gpu/checkpoint_$s1.txt.gz \
  && cmp -s <(zcat $O/a/cpu1/checkpoint_$s1.txt.gz | grep -v '^THREADS ') <(zcat $O/a/gpu/checkpoint_$s1.txt.gz | grep -v '^THREADS ') \
  && echo "(a) checkpoints at $s1 identical (cpu8 = gpu in bytes; cpu1 = gpu apart from its THREADS line)" | tee -a $O/speed_log.txt || fail "(a) checkpoints differ"

# ---- (b) ----
cd $O; rm -rf b; mkdir -p b
for side in cpu gpu; do for z in run zero; do
  i=0; while read f; do d=b/$side/$z/$(printf w%02d $i); mkdir -p $d; cp $VAL/$f $d/; i=$((i + 1)); done < $LIST
done; done
[ $(ls -d b/cpu/run/w* | wc -l) = 64 ] || fail "(b) batch list does not have 64 entries"
ms=0
for d in b/cpu/run/w*; do ck=$(ls $d/checkpoint_*.txt.gz); echo "$(step_of $ck) $(mols $ck)" > $d/start; done
cpu_side() {  # run|zero steps
  ls -d b/cpu/$1/w* | xargs -P 10 -I{} sh -c 'cd {} && ck=$(ls checkpoint_*.txt.gz | head -1) && s=$(zcat $ck | sed -n 2p | cut -d" " -f2) && '"$CPU"' resume $ck --nsteps $((s + '$2')) '"$SMALL"' > out.txt 2>&1; echo $? > status'; }
gpu_side() { (cd b/gpu/$1 && $GPU resume $(for d in w*; do echo $d/$(ls -v $d | grep checkpoint_ | head -1); done) --steps $2 $SMALL > out.txt 2>&1); }
tc0=$(wall cpu_side zero 0); tc=$(wall cpu_side run $N)
tg0=$(wall gpu_side zero 0) || fail "(b) gpu 0 steps"; tg=$(wall gpu_side run $N) || fail "(b) gpu"
nid=0
for d in b/cpu/run/w*; do
  w=$(basename $d); read st m0 < $d/start
  [ "$(cat $d/status)" = 0 ] || fail "(b) cpu $w"
  e=$(grep -h -m1 "^EXTINCT at step" $d/out.txt | awk '{print $NF}'); e=${e:-$((st + N))}
  m1=$(mols $d/checkpoint_$e.txt.gz) || fail "(b) cpu $w: no checkpoint"
  ms=$(echo "$ms + ($m0 + $m1) / 2 * ($e - $st)" | bc -l)
  cmp -s $d/checkpoint_$e.txt.gz b/gpu/run/$w/checkpoint_$e.txt.gz && nid=$((nid + 1)) || echo "(b) $w: CPU and GPU checkpoints differ" | tee -a $O/speed_log.txt
done
echo "(b) $nid of 64 checkpoints identical (CPU vs GPU)" | tee -a $O/speed_log.txt
for side in cpu gpu; do
  t=$tc; t0=$tc0; [ $side = gpu ] && { t=$tg; t0=$tg0; }
  s=$(echo "$t - $t0" | bc)
  printf "b_batch64\t%s\t64\t%d\t%.3f\t%.1f\t%.4e\t%.4e\n" $side $N $s $(echo "$N / $s" | bc -l) $ms $(echo "$ms / $s" | bc -l) | tee -a $R
done

# ---- profiles (untimed) ----
cd $O; rm -rf prof; mkdir -p prof/big prof/b64
cp $BIG prof/big/
(cd prof/big && $GPU resume $(basename $BIG) --steps $N --stats $BIGSET --set THREADS=8 > stats.txt 2>&1 && rm -f checkpoint_$s1.txt.gz \
  && $GPU resume $(basename $BIG) --steps $N --profile $BIGSET --set THREADS=8 > profile.txt 2>&1 && rm -f checkpoint_$s1.txt.gz)
(cd b/gpu/zero && $GPU resume $(for d in w*; do echo $d/$(ls -v $d | grep checkpoint_ | head -1); done) --steps $N --stats $SMALL > $O/prof/b64/stats.txt 2>&1 \
  && $GPU resume $(for d in w*; do echo $d/$(ls -v $d | grep checkpoint_ | head -1); done) --steps $N --profile $SMALL > $O/prof/b64/profile.txt 2>&1)
if command -v nsys > /dev/null; then
  (cd prof/big && nsys profile -o big --force-overwrite true $GPU resume $(basename $BIG) --steps 500 $BIGSET --set THREADS=8 > /dev/null 2>&1 \
    && nsys stats -r cuda_gpu_kern_sum,cuda_api_sum big.nsys-rep > nsys.txt 2>&1)
fi
echo done | tee -a $O/speed_log.txt
