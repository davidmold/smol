#!/bin/bash
# GPU build-out gates, stages 1 and 2 (docs/gpu_buildout.md, section 5). Usage: buildout.sh OUTDIR
#   (B4, stage 2, is described where it runs, at the end)
#   B0: the branch's smol gives byte-identical output to main's smol: PHASED 0 and 1, base.conf
#       fresh to 20k with every log on (GZIPLOGS, SPECIESFORGET, LIVEEVERY, KEEPCKPT 1 with
#       CKPTKEEPEVERY: 10k and 20k are kept, 5k and 15k deleted), then
#       resumed from 10k to 20k (species read back from species.tsv.gz)
#   B1: smol-gpu vs smol --set PHASED=1, every output file and stdout (steps/s masked):
#     (a) base.conf fresh to 100k, seed 20020 (survives), small-world logging (GZIPLOGS,
#         SPECIESFORGET, COPYEVERY 1000, CKPTEVERY 50k); and seeds 8008, 18018 (die out before
#         100k: the extinction stop)
#     (b) the big classic world from 9.8M for 20k steps with its run.conf logging (POPDYEVERY
#         1000, SNAPEVERY 10000, LIVEEVERY 200; CKPTEVERY 10000 for the test). Its species.tsv.gz
#         (7.5 GB) is not copied: species ids start at NEXTSPECIES on both sides
#     (c) a batch of 16 validation worlds (batch64.txt's first 16, with their species.tsv.gz),
#         10k steps, CKPTEVERY 5000, each compared with its own CPU run
#   B2: crossover resume (logs as PHASED P3: no SPECIESFORGET/OFFSPRINGLOG): GPU to 50k then
#       CPU to 100k, and CPU to 50k then GPU to 100k, each identical to the straight CPU run
#       (logs decompressed: gzip members split where the runs stop; checkpoints apart from the
#       NSTEPS line)
#   B3: the per-step check (--check): correct.sh's G4, plus 2 worlds x 3000 steps with
#       SPECIESFORGET and a checkpoint every 1000 steps
# A comparison passes only if both runs exited 0, the same files exist on both sides, every gzip
# file is complete and every checkpoint is structurally complete. CPU: this branch's smol (B0
# shows it equals main's). Results to OUTDIR/buildout.txt; ONLY="b0 b1a ..." runs a subset.
set -u
GPU=${GPU:-~/smol-gpu/target/release/smol-gpu}; CPU=${CPU:-~/smol-gpu/target/release/smol}
MAIN=${MAIN:-~/smol-mainref/target/release/smol}; BASE=${BASE:-~/smol-gpu/designs/base.conf}
BIG=${BIG:-~/smol/runs/big/classic_400x300/checkpoint_9800000.txt.gz}
VAL=${VAL:-~/smol/runs/phased/val}; LIST=${LIST:-~/smol-gpu/experiments/gpu/batch64.txt}
HERE=$(cd "$(dirname "$0")" && pwd)
O=$1
mkdir -p -- "$O" && cd -- "$O" || { echo "cannot create or enter OUTDIR $O"; exit 2; }
O=$(pwd); R=$O/buildout.txt; [ -n "${ONLY:-}" ] || : > $R
say() { echo "$@" | tee -a $R; }
run_gate() { [ -z "${ONLY:-}" ] || [[ " $ONLY " == *" $1 "* ]]; }
# checkpoint structure (as experiments/phased/gates.sh): header, STEP, RNG, a MOLS block with as
# many molecule lines as it declares; with CELL_ENERGY, then an ENERGY block with as many values
ckpt_ok() {  # file
  gzip -t $1 2>/dev/null || return 1
  [ "$(zcat $1 | awk '
    NR == 1 { ok = ($0 == "SMOLCKPT 1") } NR == 2 { ok = ok && ($1 == "STEP") } NR == 3 { ok = ok && ($1 == "RNG") }
    !m && /^MOLS [0-9]+$/ { m = 1; n = $2; i = NR; next }
    m && NR <= i + n { if (NF >= 5 && $1 ~ /^[0-9]+$/) k++; next }
    m && !e && /^ENERGY [0-9]+$/ { e = 1; ne = $2; next }
    e { v += NF; next }
    m && NF { bad = 1 }
    END { print (ok && m && k == n && !bad && (!e || v == ne)) ? 1 : 0 }')" = 1 ]; }
# stdout with the steps/s figure masked
mask() { sed -E 's/, [0-9]+ steps\/s \|/, X steps\/s |/' $1; }
# the run's output files (not the harness's)
outfiles() { (cd $1 && ls | grep -v -E '^(status|out\.txt|err\.txt|log\.txt|run\.conf|start)$'); }
# same CPU_DIR GPU_DIR CPU_STDOUT GPU_STDOUT [decompressed]: every output file identical (bytes;
# with "decompressed", gzip contents, and checkpoints without their NSTEPS line)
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
# conf SEED NSTEPS LINES...: base.conf with these settings
conf() { local s=$1 n=$2; shift 2; grep -v -E "^(NSTEPS|CKPTEVERY|RANDSEED)" $BASE; printf 'RANDSEED %s\nNSTEPS %s\n' $s $n; printf '%s\n' "$@"; }

# ---- B0 ----
if run_gate b0; then
b0=PASS
LOGS=("CKPTEVERY 5000" "KEEPCKPT 1" "CKPTKEEPEVERY 10000" "GZIPLOGS 1" "SPECIESFORGET 1" "COPYEVERY 1000" "LIVEEVERY 200")
for ph in 0 1; do for b in main branch; do
  d=$O/b0/p$ph/$b; rm -rf $d ${d}_res; mkdir -p $d ${d}_res
  conf 18018 20000 "${LOGS[@]}" "PHASED $ph" "THREADS 2" > $d/run.conf
  exe=$MAIN; [ $b = branch ] && exe=$CPU
  # then the 10k checkpoint resumed beside the run's species.tsv.gz (ids read back from it)
  (cd $d && $exe run run.conf > out.txt 2>&1; echo $? > status
   cp checkpoint_10000.txt.gz species.tsv.gz ${d}_res/ 2>/dev/null
   cd ${d}_res && $exe resume checkpoint_10000.txt.gz > out.txt 2>&1; echo $? > status) &
done; done
wait
for ph in 0 1; do
  r=$(same $O/b0/p$ph/main $O/b0/p$ph/branch $O/b0/p$ph/main/out.txt $O/b0/p$ph/branch/out.txt) || b0=FAIL
  say "B0 PHASED $ph, fresh to 20k: $r"
  r=$(same $O/b0/p$ph/main_res $O/b0/p$ph/branch_res $O/b0/p$ph/main_res/out.txt $O/b0/p$ph/branch_res/out.txt) || b0=FAIL
  say "B0 PHASED $ph, resumed 10k to 20k: $r"
done
say "B0 branch smol == main smol: $b0"
fi

# ---- B1(a) ----
b1a() {  # seed
  local d=$O/b1a/s$1 side
  for side in cpu gpu; do
    rm -rf $d/$side; mkdir -p $d/$side
    conf $1 100000 "CKPTEVERY 50000" "GZIPLOGS 1" "SPECIESFORGET 1" "COPYEVERY 1000" "PHASED 1" "THREADS 1" > $d/$side/run.conf
  done
  (cd $d/cpu && $CPU run run.conf > out.txt 2>&1; echo $? > status) &
  (cd $d/gpu && $GPU run run.conf > out.txt 2> err.txt; echo $? > status)
  wait
  local e=$(grep -h -m1 "^EXTINCT at step" $d/cpu/out.txt | awk '{print $NF}')
  local r res; r=$(same $d/cpu $d/gpu $d/cpu/out.txt $d/gpu/out.txt) && res=PASS || res=FAIL
  say "B1a base.conf fresh, seed $1, to ${e:+extinction at }${e:-100000}: $r: $res"; }
run_gate b1a && for sd in 20020 8008 18018; do b1a $sd; done

# ---- B1(b) ----
if run_gate b1b; then
d=$O/b1b; s0=$(zcat $BIG | sed -n 2p | cut -d' ' -f2); s1=$((s0 + 20000))
SET="--set PHASED=1 --set THREADS=8 --set CKPTEVERY=10000"
for side in cpu gpu; do rm -rf $d/$side; mkdir -p $d/$side; cp $BIG $d/$side/; done
(cd $d/cpu && $CPU resume $(basename $BIG) --nsteps $s1 $SET > out.txt 2>&1; echo $? > status) &
(cd $d/gpu && $GPU resume $(basename $BIG) --nsteps $s1 $SET > out.txt 2> err.txt; echo $? > status)
wait
r=$(same $d/cpu $d/gpu $d/cpu/out.txt $d/gpu/out.txt) && res=PASS || res=FAIL
say "B1b big world $s0 + 20000 steps: $r: $res"
fi

# ---- B1(c) ----
if run_gate b1c; then
d=$O/b1c; rm -rf $d; mkdir -p $d; cd $d; ins=(); i=0
SET="--set PHASED=1 --set THREADS=1 --set OFFSPRINGLOG=0 --set CKPTEVERY=5000"
head -16 $LIST > list.txt
while read f; do
  w=$(printf w%02d $i); r=$(dirname $f)
  for side in cpu gpu; do mkdir -p $side/$w; cp $VAL/$f $VAL/$r/species.tsv.gz $side/$w/; done
  ins+=(gpu/$w/$(basename $f)); i=$((i + 1))
done < list.txt
$GPU resume "${ins[@]}" --steps 10000 --log out.txt $SET 2> gpu/err.txt; st=$?
for w in gpu/w*; do echo $st > $w/status; done
ls -d cpu/w* | xargs -P 10 -I{} sh -c 'cd {} && ck=$(ls checkpoint_*.txt.gz) && s=$(zcat $ck | sed -n 2p | cut -d" " -f2) && '"$CPU"' resume $ck --nsteps $((s + 10000)) '"$SET"' > out.txt 2>&1; echo $? > status'
b1c=PASS; n=0
for c in cpu/w*; do
  w=$(basename $c)
  r=$(same $c gpu/$w $c/out.txt gpu/$w/out.txt) && n=$((n + 1)) || { say "B1c $w: $r"; b1c=FAIL; }
done
say "B1c batch of 16 validation worlds, 10k steps: $n of 16 identical: $b1c"
cd $O
fi

# ---- B2 ----
if run_gate b2; then
d=$O/b2; rm -rf $d; mkdir -p $d/straight $d/gc $d/cg
L=("CKPTEVERY 50000" "KEEPCKPT 10" "GZIPLOGS 1" "COPYEVERY 1000" "PHASED 1" "THREADS 1")
conf 20020 100000 "${L[@]}" > $d/straight/run.conf
conf 20020 50000 "${L[@]}" > $d/gc/run.conf; cp $d/gc/run.conf $d/cg/run.conf
(cd $d/straight && $CPU run run.conf > out.txt 2>&1; echo $? > status) &
(cd $d/cg && $CPU run run.conf > out.txt 2>&1 && $GPU resume checkpoint_50000.txt.gz --nsteps 100000 >> out.txt 2> err.txt; echo $? > status) &
(cd $d/gc && $GPU run run.conf > out.txt 2> err.txt && $CPU resume checkpoint_50000.txt.gz --nsteps 100000 >> out.txt 2>&1; echo $? > status)
wait
b2=PASS
for x in gc cg; do
  r=$(same $d/straight $d/$x $d/straight/out.txt $d/$x/out.txt decompressed) || b2=FAIL
  say "B2 $( [ $x = gc ] && echo "GPU to 50k, CPU to 100k" || echo "CPU to 50k, GPU to 100k") vs straight CPU: $r"
done
say "B2 crossover resume: $b2"
fi

# ---- B3 ----
if run_gate b3; then
mkdir -p $O/b3
ONLY=g4 GPU=$GPU $HERE/correct.sh $O/b3 > /dev/null
grep "^G4" $O/b3/correct.txt | tee -a $R
d=$O/b3/forget; rm -rf $d; mkdir -p $d; ins=()
for f in s19019/checkpoint_100000.txt.gz s20020/checkpoint_1200000.txt.gz; do
  r=$(dirname $f); mkdir -p $d/$r; cp $VAL/$f $VAL/$r/species.tsv.gz $d/$r/; ins+=($r/$(basename $f))
done
(cd $d && $GPU resume "${ins[@]}" --steps 3000 --check --log log.txt --set PHASED=1 --set OFFSPRINGLOG=0 --set CKPTEVERY=1000 > out.txt 2>&1; echo $? > status)
if [ "$(cat $d/status)" = 0 ] && grep -q "check: 3000 steps identical" $d/out.txt && grep -q SPECIESFORGET $d/s19019/log.txt; then
  say "G4 forget: 2 worlds x 3000 steps with SPECIESFORGET, a checkpoint every 1000: identical every step"
else say "G4 forget: FAILED ($(grep -m1 -A2 'CHECK FAILED' $d/out.txt | tr '\n' ' '))"; fi
fi

# ---- B4 (stage 2: the B1 chemistry, OFFSPRINGLOG) ----
#   (a) a fresh B1 small world (base.conf + the B1 settings), seed 21021, to 100k, small-world
#       logging (GZIPLOGS, SPECIESFORGET, OFFSPRINGLOG, COPYEVERY 1000, CKPTEVERY 50k)
#   (b) big_b1 from its latest checkpoint for 20k steps with its run.conf logging (CKPTEVERY
#       10000 for the test; species ids start at NEXTSPECIES on both sides, as B1b)
#   (c) --check (state, energy flows, lives totals and the energy ledger every step): the B1 gate
#       world (experiments/phased) from 50k for 3000 steps (LYSIS 2, stalls); a dense 64x51
#       world with LYSIS 1, E_STEP 0.05 and little influx (stalls, tanks, lysis), 4000 steps;
#       big_b1 for 300 steps (LYSIS 2 releases)
B1SET=("CELL_ENERGY 1" "LYSIS 2" "E_INIT 80" "E_MAX 80" "E_INFLUX 0.015" "E_DIFFUSE 0.05" "E_RETURN 0.85" "E_LYSIS 0.85" "E_MOL_MAX 80")
BIGB1=${BIGB1:-$(ls -t ~/smol/runs/partb/b1/big_b1/checkpoint_*.txt.gz | head -1)}
B1CK=${B1CK:-~/smol/runs/phased/gates/b1/t1/checkpoint_50000.txt.gz}
if run_gate b4a; then
d=$O/b4a
for side in cpu gpu; do
  rm -rf $d/$side; mkdir -p $d/$side
  conf 21021 100000 "CKPTEVERY 50000" "GZIPLOGS 1" "SPECIESFORGET 1" "OFFSPRINGLOG 1" "COPYEVERY 1000" "PHASED 1" "THREADS 1" "${B1SET[@]}" > $d/$side/run.conf
done
(cd $d/cpu && $CPU run run.conf > out.txt 2>&1; echo $? > status) &
(cd $d/gpu && $GPU run run.conf > out.txt 2> err.txt; echo $? > status)
wait
r=$(same $d/cpu $d/gpu $d/cpu/out.txt $d/gpu/out.txt) && res=PASS || res=FAIL
say "B4a B1 small world fresh, seed 21021, to 100k: $r: $res"
fi
if run_gate b4b; then
d=$O/b4b; s0=$(zcat $BIGB1 | sed -n 2p | cut -d' ' -f2); s1=$((s0 + 20000))
SET="--set PHASED=1 --set THREADS=8 --set CKPTEVERY=10000"
for side in cpu gpu; do rm -rf $d/$side; mkdir -p $d/$side; cp $BIGB1 $d/$side/; done
(cd $d/cpu && $CPU resume $(basename $BIGB1) --nsteps $s1 $SET > out.txt 2>&1; echo $? > status) &
(cd $d/gpu && $GPU resume $(basename $BIGB1) --nsteps $s1 $SET > out.txt 2> err.txt; echo $? > status)
wait
r=$(same $d/cpu $d/gpu $d/cpu/out.txt $d/gpu/out.txt) && res=PASS || res=FAIL
say "B4b big_b1 $s0 + 20000 steps: $r: $res"
fi
if run_gate b4c; then
d=$O/b4c; rm -rf $d; mkdir -p $d/gate $d/dense $d/big
cp $B1CK $(dirname $B1CK)/species.tsv.gz $d/gate/
{ printf 'GRIDX 64\nGRIDY 51\nMUTATE 0.002\nRANDSEED 11\nDECAY 0.001\nPHASED 1\nNSTEPS 4000\nCELL_ENERGY 1\nLYSIS 1\nE_INFLUX 0.005\nE_STEP 0.05\nE_INIT 10\nOFFSPRINGLOG 1\nCOPYEVERY 500\nCKPTEVERY 1000\n'
  echo 'AGENT WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB'
  for y in $(seq 10 34); do for x in $(seq 15 44); do [ $(( (x * 7 + y * 3) % 4 )) -ne 0 ] && echo "GRIDPOS $x $y"; done; done; } > $d/dense/run.conf
cp $BIGB1 $d/big/
(cd $d/gate && $GPU resume --check --steps 3000 --set OFFSPRINGLOG=1 $(basename $B1CK) > out.txt 2> err.txt; echo $? > status) &
(cd $d/dense && $GPU run --check run.conf > out.txt 2> err.txt; echo $? > status) &
(cd $d/big && $GPU resume --check --steps 300 --set PHASED=1 --set THREADS=1 $(basename $BIGB1) > out.txt 2> err.txt; echo $? > status)
wait
b4c=PASS
for x in gate:3000 dense:4000 big:300; do
  w=${x%:*}; n=${x#*:}
  if [ "$(cat $d/$w/status)" = 0 ] && grep -q "check: $n steps identical" $d/$w/err.txt; then
    say "B4c --check $w: $n steps, state, energy flows, lives and ledger identical every step"
  else say "B4c --check $w: FAILED ($(grep -m1 -A2 'CHECK FAILED' $d/$w/err.txt | tr '\n' ' '))"; b4c=FAIL; fi
done
say "B4c per-step check with the B1 chemistry: $b4c"
fi
