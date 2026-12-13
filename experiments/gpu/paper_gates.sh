#!/bin/bash
# GPU gates for the 2021 paper's rules (docs/gpu_paper.md): COMPAT_PARTNER, ENCOUNTER_TURN,
# COMPAT_DELETION on smol-gpu. Usage: paper_gates.sh OUTDIR   (ONLY="p0 p1 ..." runs a subset)
#   P0: default output unchanged: this build's smol-gpu vs the current one (~/smol-gpu), every file
#       and stdout: base.conf seed 20020 fresh to 100k with small-world logging; a batch of 4 box
#       worlds with the old switches removed, 100k
#   P1: per layout (box, rand, slot: the observe base configs), a MIXED batch of 15 worlds on
#       device 0 (switch sets none, P, T, D, PTD x seeds 18018 19019 20020), 100k steps,
#       CKPTEVERY 25000, OFFSPRINGLOG on; each world identical to its own CPU run (smol PHASED 1,
#       THREADS 1): popdy, species, copies, lives, snapshots, checkpoints, progress lines
#   P2: the PTD worlds alone on device 1 (3 seeds x 3 layouts), each identical to its CPU run
#       (alone vs batched, device 1 vs device 0)
#   P3: resume, box PTD seed 20020, OFFSPRINGLOG 0: CPU to 50k then GPU to 100k; GPU to 50k
#       then GPU to 100k; GPU to 50k then CPU to 100k; each identical to the straight CPU run
#       (files decompressed, checkpoints without their NSTEPS line); control: CPU then CPU with
#       OFFSPRINGLOG 1 (lives.tsv is inexact on any resume, findings 40)
#   P4: --check (state compared with the CPU every step): box PTD seeds 19019, 20020 and box T
#       seed 18018 from P1's CPU 50k checkpoints (full grid), 3000 steps (one batch)
set -u
GPU=${GPU:-~/smol-gpu-paper/target/release/smol-gpu}; CPU=${CPU:-~/smol-gpu-paper/target/release/smol}
REF=${REF:-~/smol-gpu/target/release/smol-gpu}; BASE=${BASE:-~/smol-gpu-paper/designs/base.conf}
PB=${PB:-~/smol/runs/observe/base}; NS=${NS:-100000}; P=${P:-8}
O=$1
mkdir -p -- "$O" && cd -- "$O" || { echo "cannot create or enter OUTDIR $O"; exit 2; }
O=$(pwd); R=$O/paper_gates.txt; [ -n "${ONLY:-}" ] || : > $R
say() { echo "$@" | tee -a $R; }
run_gate() { [ -z "${ONLY:-}" ] || [[ " $ONLY " == *" $1 "* ]]; }
# ---- comparison helpers, as buildout.sh ----
ckpt_ok() {
  gzip -t $1 2>/dev/null || return 1
  [ "$(zcat $1 | awk '
    NR == 1 { ok = ($0 == "SMOLCKPT 1") } NR == 2 { ok = ok && ($1 == "STEP") } NR == 3 { ok = ok && ($1 == "RNG") }
    !m && /^MOLS [0-9]+$/ { m = 1; n = $2; i = NR; next }
    m && NR <= i + n { if (NF >= 5 && $1 ~ /^[0-9]+$/) k++; next }
    m && !e && /^ENERGY [0-9]+$/ { e = 1; ne = $2; next }
    e { v += NF; next }
    m && NF { bad = 1 }
    END { print (ok && m && k == n && !bad && (!e || v == ne)) ? 1 : 0 }')" = 1 ]; }
mask() { sed -E 's/, [0-9]+ steps\/s \|/, X steps\/s |/' $1; }
outfiles() { (cd $1 && ls | grep -v -E '^(status|out\.txt|err\.txt|log\.txt|run\.conf|start)$'); }
same() {
  local a=$1 b=$2 sa=$3 sb=$4 mode=${5:-bytes} f n=0
  for d in $a $b; do [ "$(cat $d/status 2>/dev/null)" = 0 ] || { echo "RUN FAILED in $d"; return 1; }; done
  [ "$(outfiles $a)" = "$(outfiles $b)" ] || { echo "DIFF file sets: $(outfiles $a | tr '\n' ' ') | $(outfiles $b | tr '\n' ' ')"; return 1; }
  for f in $(outfiles $a); do
    n=$((n + 1))
    case $f in
      checkpoint_*) for d in $a $b; do ckpt_ok $d/$f || { echo "INCOMPLETE $d/$f"; return 1; }; done ;;
      *.gz) for d in $a $b; do gzip -t $d/$f 2>/dev/null || { echo "BAD gzip $d/$f"; return 1; }; done ;;
    esac
    if [ $mode = bytes ]; then cmp -s $a/$f $b/$f || { echo "DIFF $f"; return 1; }
    else case $f in
      checkpoint_*) cmp -s <(zcat $a/$f | grep -v '^NSTEPS ') <(zcat $b/$f | grep -v '^NSTEPS ') || { echo "DIFF $f"; return 1; } ;;
      *.gz) cmp -s <(zcat $a/$f) <(zcat $b/$f) || { echo "DIFF $f (decompressed)"; return 1; } ;;
      *) cmp -s $a/$f $b/$f || { echo "DIFF $f"; return 1; } ;;
    esac; fi
  done
  [ -s $sa ] && [ -s $sb ] || { echo "EMPTY stdout ($sa, $sb)"; return 1; }
  cmp -s <(mask $sa) <(mask $sb) || { echo "DIFF stdout ($sa, $sb)"; return 1; }
  echo "identical: $n files ($mode) and stdout ($(wc -l < $sb) lines)"; }
# the end of a run: its extinction step, or NS
ended() { local e; e=$(grep -h -m1 "^EXTINCT at step" $1 2>/dev/null | awk '{print $NF}'); echo ${e:+extinct at }${e:-$NS}; }

# pconf LAYOUT SET SEED NSTEPS [LINES...]: the observe base config with switch set
# SET (none, P, T, D, PTD) and these settings
pconf() {
  local l=$1 set=$2 s=$3 n=$4; shift 4
  grep -v -E "^(NSTEPS|CKPTEVERY|KEEPCKPT|CKPTKEEPEVERY|RANDSEED|COMPAT_PARTNER|ENCOUNTER_TURN|COMPAT_DELETION|PHASED|THREADS)[[:space:]]" $PB/$l.conf
  [[ $set == *P* ]] && echo "COMPAT_PARTNER 1"
  [[ $set == *T* ]] && echo "ENCOUNTER_TURN 1"
  [[ $set == *D* ]] && echo "COMPAT_DELETION 1"
  printf 'RANDSEED %s\nNSTEPS %s\nPHASED 1\nTHREADS 1\n' $s $n
  [ $# -gt 0 ] && printf '%s\n' "$@"; return 0; }
SETS="none P T D PTD"; SEEDS="18018 19019 20020"; LAYOUTS="box rand slot"

# ---- P0 ----
if run_gate p0; then
d=$O/p0; rm -rf $d; p0=PASS
for side in ref new; do
  mkdir -p $d/$side/base
  grep -v -E "^(NSTEPS|CKPTEVERY|RANDSEED)" $BASE > $d/$side/base/run.conf
  printf 'RANDSEED 20020\nNSTEPS %s\nCKPTEVERY 50000\nGZIPLOGS 1\nSPECIESFORGET 1\nCOPYEVERY 1000\nPHASED 1\nTHREADS 1\n' $NS >> $d/$side/base/run.conf
  for s in $SEEDS 21021; do mkdir -p $d/$side/box$s; pconf box none $s $NS "CKPTEVERY 25000" > $d/$side/box$s/run.conf; done
done
for side in ref new; do
  exe=$REF; [ $side = new ] && exe=$GPU
  (cd $d/$side/base && $exe run run.conf > out.txt 2> err.txt; echo $? > status)
  (cd $d/$side && $exe run box*/run.conf --log out.txt > batch.out 2> batch.err; st=$?; for w in box*; do echo $st > $w/status; done)
done
for w in base box18018 box19019 box20020 box21021; do
  r=$(same $d/ref/$w $d/new/$w $d/ref/$w/out.txt $d/new/$w/out.txt) || p0=FAIL
  say "P0 $w (switches off), $(ended $d/new/$w/out.txt): new build vs current: $r"
done
say "P0 default output unchanged: $p0"
fi

# ---- P1 + P2 ----
if run_gate p1; then
p1=PASS; p2=PASS
for l in $LAYOUTS; do
  d=$O/p1/$l; rm -rf $d; mkdir -p $d
  for set in $SETS; do for s in $SEEDS; do
    for side in cpu gpu; do mkdir -p $d/$side/$set.$s; pconf $l $set $s $NS "CKPTEVERY 25000" > $d/$side/$set.$s/run.conf; done
  done; done
  for s in $SEEDS; do mkdir -p $d/alone/PTD.$s; cp $d/cpu/PTD.$s/run.conf $d/alone/PTD.$s/; done
done
# CPU runs in the background (P at a time) while the GPU batches run
(for l in $LAYOUTS; do ls -d $O/p1/$l/cpu/*; done | xargs -P $P -I{} sh -c 'cd {} && '"$CPU"' run run.conf > out.txt 2>&1; echo $? > status') &
cpupid=$!
for l in $LAYOUTS; do
  d=$O/p1/$l
  t0=$(date +%s)
  (cd $d/gpu && $GPU run --device 0 */run.conf --log out.txt > batch.out 2> batch.err; st=$?; for w in */; do echo $st > $w/status; done)
  echo "$l batch of 15: $(( $(date +%s) - t0 )) s" >> $O/p1/timing.txt
  for s in $SEEDS; do
    (cd $d/alone/PTD.$s && $GPU run --device 1 run.conf > out.txt 2> err.txt; echo $? > status)
  done
done
wait $cpupid
for l in $LAYOUTS; do
  d=$O/p1/$l; n=0
  for set in $SETS; do for s in $SEEDS; do
    r=$(same $d/cpu/$set.$s $d/gpu/$set.$s $d/cpu/$set.$s/out.txt $d/gpu/$set.$s/out.txt) && n=$((n + 1)) || { p1=FAIL; }
    say "P1 $l $set seed $s, $(ended $d/cpu/$set.$s/out.txt): $r"
  done; done
  say "P1 $l mixed batch of 15 (device 0): $n of 15 identical to CPU"
  for s in $SEEDS; do
    r=$(same $d/cpu/PTD.$s $d/alone/PTD.$s $d/cpu/PTD.$s/out.txt $d/alone/PTD.$s/out.txt) || p2=FAIL
    say "P2 $l PTD seed $s alone (device 1): $r"
  done
done
say "P1 mixed batches identical to CPU PHASED 1: $p1"
say "P2 alone on device 1 identical to CPU PHASED 1: $p2"
fi

# ---- P3 ----
# OFFSPRINGLOG 0 here: it makes any resume inexact, CPU included (findings 40, P3); the cc arm
# (CPU then CPU, OFFSPRINGLOG on) shows that only lives.tsv differs then
if run_gate p3; then
d=$O/p3; rm -rf $d; mkdir -p $d/straight $d/cg $d/gg $d/gc $d/cc_ol $d/straight_ol
for x in straight cg gg gc; do pconf box PTD 20020 $NS "CKPTEVERY 50000" "KEEPCKPT 10" | sed 's/^OFFSPRINGLOG 1$/OFFSPRINGLOG 0/' > $d/$x/run.conf; done
for x in straight_ol cc_ol; do pconf box PTD 20020 $NS "CKPTEVERY 50000" "KEEPCKPT 10" > $d/$x/run.conf; done
for x in cg gg gc cc_ol; do sed -i "s/^NSTEPS .*/NSTEPS $((NS / 2))/" $d/$x/run.conf; done
(cd $d/straight && $CPU run run.conf > out.txt 2>&1; echo $? > status) &
(cd $d/straight_ol && $CPU run run.conf > out.txt 2>&1; echo $? > status) &
(cd $d/cc_ol && $CPU run run.conf > out.txt 2>&1 && $CPU resume checkpoint_$((NS / 2)).txt.gz --nsteps $NS >> out.txt 2>&1; echo $? > status) &
(cd $d/cg && $CPU run run.conf > out.txt 2>&1 && $GPU resume checkpoint_$((NS / 2)).txt.gz --nsteps $NS >> out.txt 2> err.txt; echo $? > status) &
(cd $d/gg && $GPU run run.conf > out.txt 2> err.txt && $GPU resume checkpoint_$((NS / 2)).txt.gz --nsteps $NS >> out.txt 2>> err.txt; echo $? > status)
(cd $d/gc && $GPU run run.conf > out.txt 2> err.txt && $CPU resume checkpoint_$((NS / 2)).txt.gz --nsteps $NS >> out.txt 2>&1; echo $? > status)
wait
p3=PASS
for x in cg gg gc; do
  r=$(same $d/straight $d/$x $d/straight/out.txt $d/$x/out.txt decompressed) || p3=FAIL
  say "P3 $x ($(case $x in cg) echo CPU then GPU;; gg) echo GPU then GPU;; gc) echo GPU then CPU;; esac), box PTD seed 20020, $(ended $d/straight/out.txt), OFFSPRINGLOG 0: $r"
done
say "P3 resume from a checkpoint: $p3"
r=$(same $d/straight_ol $d/cc_ol $d/straight_ol/out.txt $d/cc_ol/out.txt decompressed)
say "P3 control, CPU then CPU with OFFSPRINGLOG 1 (inexact by design): $r"
fi

# ---- P4 ----
if run_gate p4; then
d=$O/p4; rm -rf $d; mkdir -p $d; ins=()
for x in PTD.19019 PTD.20020 T.18018; do
  ck=$O/p1/box/cpu/$x/checkpoint_50000.txt.gz
  [ -f $ck ] || { say "P4: no $ck (run p1 first, or the world died before 50k)"; continue; }
  mkdir -p $d/$x; cp $ck $O/p1/box/cpu/$x/species.tsv $d/$x/; ins+=($x/checkpoint_50000.txt.gz)
done
(cd $d && $GPU resume "${ins[@]}" --steps 3000 --check --log log.txt > out.txt 2>&1; echo $? > status)
if [ "$(cat $d/status)" = 0 ] && grep -q "check: 3000 steps identical" $d/out.txt; then
  say "P4 --check: ${#ins[@]} box worlds (${ins[*]%%/*}) x 3000 steps from 50k: identical every step: PASS"
else say "P4 --check: FAILED ($(grep -m1 -A2 'CHECK FAILED' $d/out.txt | tr '\n' ' '))"; fi
fi

# ---- P5 ----
# slot fills slowly (7-10k molecules by 300-600k in the sequential runs) and P1's slot PTD worlds
# all died before 100k: a slot batch to 400k (PTD seeds 21021..26026, D 18018, T 19019), each
# world identical to its CPU run
if run_gate p5; then
d=$O/p5; rm -rf $d; mkdir -p $d; p5=PASS; NS5=${NS5:-400000}
W5="PTD.21021 PTD.22022 PTD.23023 PTD.24024 PTD.25025 PTD.26026 D.18018 T.19019"
for x in $W5; do for side in cpu gpu; do mkdir -p $d/$side/$x; pconf slot ${x%.*} ${x#*.} $NS5 "CKPTEVERY 100000" > $d/$side/$x/run.conf; done; done
(ls -d $d/cpu/* | xargs -P $P -I{} sh -c 'cd {} && '"$CPU"' run run.conf > out.txt 2>&1; echo $? > status') &
t0=$(date +%s)
(cd $d/gpu && $GPU run --device 0 */run.conf --log out.txt > batch.out 2> batch.err; st=$?; for w in */; do echo $st > $w/status; done)
echo "slot batch of 8 to $NS5: $(( $(date +%s) - t0 )) s" >> $d/timing.txt
wait
for x in $W5; do
  mx=$(awk -F, '{n[$1]+=$3} END {m=0; for (s in n) if (n[s]>m) m=n[s]; print m}' $d/cpu/$x/popdy001.dat)
  r=$(same $d/cpu/$x $d/gpu/$x $d/cpu/$x/out.txt $d/gpu/$x/out.txt) || p5=FAIL
  NS=$NS5 say "P5 slot $x, $(NS=$NS5 ended $d/cpu/$x/out.txt), peak $mx molecules: $r"
done
say "P5 slot batch to $NS5 identical to CPU PHASED 1: $p5"
fi

# ---- P6 ----
# the drain interval (--drain 100, as paper_launch.sh uses for big batches) does not change the
# output: P1's box mixed batch again with --drain 100, each world identical to P1's GPU run
if run_gate p6; then
d=$O/p6; rm -rf $d; mkdir -p $d; p6=PASS; n=0
for w in $O/p1/box/gpu/*/; do x=$(basename $w); mkdir -p $d/$x; cp $w/run.conf $d/$x/; done
(cd $d && $GPU run --device 0 --drain 100 */run.conf --log out.txt > batch.out 2> batch.err; st=$?; for w in */; do echo $st > $w/status; done)
for w in $d/*/; do
  x=$(basename $w)
  r=$(same $O/p1/box/gpu/$x $d/$x $O/p1/box/gpu/$x/out.txt $d/$x/out.txt) && n=$((n + 1)) || { p6=FAIL; say "P6 $x: $r"; }
done
say "P6 box mixed batch with --drain 100: $n of 15 identical to the default drain: $p6"
fi
