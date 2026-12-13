#!/bin/bash
# Two to Tango T0 gates (docs/two_to_tango.md section 3): POINTERS / POINTERS_WEND.
# Usage: t0_gates.sh OUTDIR   (ONLY="g0 g2 ..." runs a subset; g4 needs g2's output)
#   G0: default unchanged: this build vs main's (REF*), every output file and stdout:
#       base.conf seed 20020 to 100k on the CPU (PHASED 0, and PHASED 1 THREADS 1) and on the GPU
#       (alone), a GPU batch of 4 arena box worlds (seeds 18018..21021) to 100k; each also with
#       "POINTERS 2222 / POINTERS_WEND 0" written out (new build); smol-react on designs/*.txt
#       (default, and --pointers 2222), seeds 1-3
#   G1: the properties test and the hand-made rule cases (cargo test --test pointers), run by hand
#       before this script (its result is copied in by the caller; see TANGO_PLAN.md)
#   G2: CPU = GPU for every condition: the arena box world (paper rules, ~/smol/runs/observe/base
#       box.conf), seed 18018, 50k steps, CKPTEVERY 25000: one MIXED GPU batch of all 81
#       conditions (WEND 0, device 0) and one of the 54 with W fixed and WEND 1 (device 1), each
#       world identical to its CPU run (smol PHASED 1, THREADS 1); and --check (GPU state compared
#       with the CPU every step) for 2000 steps, all 81 + 54 worlds
#   G3: mixed vs single-condition batches: 9 conditions x seeds 18018 19019 20020 as one mixed
#       batch (device 0) and as 9 single-condition batches (device 1), world by world identical
#   G2F (POINTERS_FEND, added later): a mixed GPU batch of a sample of F-fixed conditions with
#       FEND 1 (and WEND 1 too where W is fixed), each world identical to its CPU run, and
#       --check for 2000 steps
#   G4: resume with non-default POINTERS (the two non-2222 G2 worlds with most molecules at 50k,
#       one WEND 0 and one WEND 1; OFFSPRINGLOG 0, as gpu-paper's P3): CPU to 25k then GPU to 50k; GPU then GPU; GPU then CPU; each
#       identical to the straight CPU run; and the checkpoint carries POINTERS
# POINTERS digits: 0 = fixed on the partner's strand, 1 = own strand, 2 = toggleable (default 2222;
# the scheme changed on 13 Dec 2026, before that 1 own, 2 partner, 3 toggleable)
set -u
NEW=${NEW:-~/smol-tango/target/release}; REF=${REF:-~/smol-tango-ref/target/release}
SRC=${SRC:-~/smol-tango}; PB=${PB:-~/smol/runs/observe/base}; P=${P:-10}
O=$1
mkdir -p -- "$O" && cd -- "$O" || { echo "cannot create or enter OUTDIR $O"; exit 2; }
O=$(pwd); Rp=$O/t0_gates.txt; [ -n "${ONLY:-}" ] || : > $Rp
say() { echo "$@" | tee -a $Rp; }
run_gate() { [ -z "${ONLY:-}" ] || [[ " $ONLY " == *" $1 "* ]]; }
# ---- comparison helpers (experiments/gpu/paper_gates.sh) ----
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
# same A B STDOUT_A STDOUT_B [bytes|decompressed|noconf]: noconf compares checkpoints without
# their CONFIG block (G0's explicit-2222 arm differs from the default only in those lines)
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
    case $mode in
      bytes) cmp -s $a/$f $b/$f || { echo "DIFF $f"; return 1; } ;;
      noconf) case $f in
          checkpoint_*) cmp -s <(zcat $a/$f | grep -v -E '^(POINTERS|POINTERS_WEND|POINTERS_FEND|CONFIG) ') <(zcat $b/$f | grep -v -E '^(POINTERS|POINTERS_WEND|POINTERS_FEND|CONFIG) ') || { echo "DIFF $f"; return 1; } ;;
          *) cmp -s $a/$f $b/$f || { echo "DIFF $f"; return 1; } ;;
        esac ;;
      *) case $f in
          checkpoint_*) cmp -s <(zcat $a/$f | grep -v '^NSTEPS ') <(zcat $b/$f | grep -v '^NSTEPS ') || { echo "DIFF $f"; return 1; } ;;
          *.gz) cmp -s <(zcat $a/$f) <(zcat $b/$f) || { echo "DIFF $f (decompressed)"; return 1; } ;;
          *) cmp -s $a/$f $b/$f || { echo "DIFF $f"; return 1; } ;;
        esac ;;
    esac
  done
  [ -s $sa ] && [ -s $sb ] || { echo "EMPTY stdout ($sa, $sb)"; return 1; }
  cmp -s <(mask $sa) <(mask $sb) || { echo "DIFF stdout ($sa, $sb)"; return 1; }
  echo "identical: $n files ($mode) and stdout ($(wc -l < $sb) lines)"; }
ended() { local e; e=$(grep -h -m1 "^EXTINCT at step" $1 2>/dev/null | awk '{print $NF}'); echo ${e:+extinct at }${e:-${2:-end}}; }
# the 81 conditions, I R W F digits (0 partner, 1 own, 2 toggleable); names as docs/two_to_tango.md (I1R0W1F2 = 1012)
CONDS=${CONDS:-$(for i in 0 1 2; do for r in 0 1 2; do for w in 0 1 2; do for f in 0 1 2; do echo $i$r$w$f; done; done; done; done)}  # env CONDS: a G2 sample
WFIX=$(for c in $CONDS; do [ ${c:2:1} != 2 ] && echo $c; done)
name() { echo I${1:0:1}R${1:1:1}W${1:2:1}F${1:3:1}; }
# aconf POINTERS WEND SEED NSTEPS [LINES...]: the arena (paper rules) box world
aconf() {
  local pt=$1 we=$2 s=$3 n=$4; shift 4
  grep -v -E "^(NSTEPS|CKPTEVERY|KEEPCKPT|CKPTKEEPEVERY|RANDSEED|PHASED|THREADS|POINTERS|POINTERS_WEND|POINTERS_FEND)[[:space:]]" $PB/box.conf
  printf 'RANDSEED %s\nNSTEPS %s\nPHASED 1\nTHREADS 1\nPOINTERS %s\nPOINTERS_WEND %s\n' $s $n $pt $we
  [ $# -gt 0 ] && printf '%s\n' "$@"; return 0; }

# ---- G0 ----
if run_gate g0; then
d=$O/g0; rm -rf $d; g0=PASS
for side in ref new new3; do
  for ph in 0 1; do
    mkdir -p $d/$side/cpu$ph
    grep -v -E "^(NSTEPS|CKPTEVERY|RANDSEED|PHASED|THREADS)" $SRC/designs/base.conf > $d/$side/cpu$ph/run.conf
    printf 'RANDSEED 20020\nNSTEPS 100000\nCKPTEVERY 50000\nPHASED %s\nTHREADS 1\n' $ph >> $d/$side/cpu$ph/run.conf
  done
  mkdir -p $d/$side/gpu; cp $d/$side/cpu1/run.conf $d/$side/gpu/
  for s in 18018 19019 20020 21021; do
    mkdir -p $d/$side/box$s
    grep -v -E "^(NSTEPS|CKPTEVERY|RANDSEED|PHASED|THREADS)[[:space:]]" $PB/box.conf > $d/$side/box$s/run.conf
    printf 'RANDSEED %s\nNSTEPS 100000\nCKPTEVERY 25000\nPHASED 1\nTHREADS 1\n' $s >> $d/$side/box$s/run.conf
  done
  [ $side = new3 ] && for c in $d/$side/*/run.conf; do printf 'POINTERS 2222\nPOINTERS_WEND 0\nPOINTERS_FEND 0\n' >> $c; done
done
for side in ref new new3; do
  b=$NEW; [ $side = ref ] && b=$REF
  for ph in 0 1; do (cd $d/$side/cpu$ph && $b/smol run run.conf > out.txt 2>&1; echo $? > status) & done
  wait
  (cd $d/$side/gpu && $b/smol-gpu run run.conf > out.txt 2> err.txt; echo $? > status)
  (cd $d/$side && $b/smol-gpu run box*/run.conf --log out.txt > batch.out 2> batch.err; st=$?; for w in box*; do echo $st > $w/status; done)
done
for w in cpu0 cpu1 gpu box18018 box19019 box20020 box21021; do
  r=$(same $d/ref/$w $d/new/$w $d/ref/$w/out.txt $d/new/$w/out.txt) || g0=FAIL
  say "G0 $w, $(ended $d/new/$w/out.txt 100k): new build vs main: $r"
  r=$(same $d/ref/$w $d/new3/$w $d/ref/$w/out.txt $d/new3/$w/out.txt noconf) || g0=FAIL
  say "G0 $w with POINTERS 2222 written out: vs main: $r"
done
mkdir -p $d/react; nr=0; rf=0
for f in $SRC/designs/*.txt; do for s in 1 2 3; do
  b=$(basename $f .txt); nr=$((nr + 1))
  $REF/smol-react $f 20000 --seed $s > $d/react/$b.$s.ref 2>&1
  $NEW/smol-react $f 20000 --seed $s > $d/react/$b.$s.new 2>&1
  $NEW/smol-react $f 20000 --seed $s --pointers 2222 > $d/react/$b.$s.new3 2>&1
  { cmp -s $d/react/$b.$s.ref $d/react/$b.$s.new && cmp -s $d/react/$b.$s.ref $d/react/$b.$s.new3; } || { rf=$((rf + 1)); g0=FAIL; say "G0 smol-react $b seed $s: DIFF"; }
done; done
say "G0 smol-react on designs/*.txt x seeds 1-3: $((nr - rf)) of $nr identical (default and --pointers 2222)"
say "G0 default unchanged: $g0"
fi

# ---- G2 ----
if run_gate g2; then
d=$O/g2; rm -rf $d; g2=PASS
for c in $CONDS; do for side in cpu gpu chk; do mkdir -p $d/$side/w0/$(name $c); aconf $c 0 18018 50000 "CKPTEVERY 25000" "KEEPCKPT 5" > $d/$side/w0/$(name $c)/run.conf; done; done
for c in $WFIX; do for side in cpu gpu chk; do mkdir -p $d/$side/w1/$(name $c); aconf $c 1 18018 50000 "CKPTEVERY 25000" "KEEPCKPT 5" > $d/$side/w1/$(name $c)/run.conf; done; done
for x in $d/chk/w*/*/run.conf; do sed -i 's/^NSTEPS .*/NSTEPS 2000/' $x; done
(ls -d $d/cpu/w*/* | xargs -P $P -I{} sh -c 'cd {} && '"$NEW"'/smol run run.conf > out.txt 2>&1; echo $? > status') &
cpupid=$!
t0=$(date +%s)
(cd $d/gpu/w0 && $NEW/smol-gpu run --device 0 */run.conf --log out.txt > batch.out 2> batch.err; st=$?; for w in */; do echo $st > $w/status; done) &
g0pid=$!
(cd $d/gpu/w1 && $NEW/smol-gpu run --device 1 */run.conf --log out.txt > batch.out 2> batch.err; st=$?; for w in */; do echo $st > $w/status; done)
wait $g0pid
echo "GPU batches (81 + 54 worlds, 50k): $(( $(date +%s) - t0 )) s" >> $d/timing.txt
(cd $d/chk/w0 && $NEW/smol-gpu run --device 0 */run.conf --check --log log.txt > out.txt 2>&1; echo $? > status) &
(cd $d/chk/w1 && $NEW/smol-gpu run --device 1 */run.conf --check --log log.txt > out.txt 2>&1; echo $? > status)
wait $!
while [ ! -f $d/chk/w0/status ]; do sleep 5; done
for x in w0 w1; do
  n=$(ls -d $d/chk/$x/*/ | wc -l)
  if [ "$(cat $d/chk/$x/status)" = 0 ] && grep -q "check: 2000 steps identical" $d/chk/$x/out.txt; then
    say "G2 --check $x: $n worlds (one batch) x 2000 steps: identical every step"
  else g2=FAIL; say "G2 --check $x: FAILED ($(grep -m1 -A2 'CHECK FAILED' $d/chk/$x/out.txt | tr '\n' ' '))"; fi
done
wait $cpupid
for x in w0 w1; do
  n=0; m=0
  for w in $d/cpu/$x/*/; do
    c=$(basename $w); m=$((m + 1))
    r=$(same $d/cpu/$x/$c $d/gpu/$x/$c $d/cpu/$x/$c/out.txt $d/gpu/$x/$c/out.txt) && n=$((n + 1)) || { g2=FAIL; }
    mol=$(awk -F, '$1 == 50000 {s += $3} END {print s + 0}' $d/cpu/$x/$c/popdy001.dat)
    say "G2 $x $c ($(ended $d/cpu/$x/$c/out.txt 50k), $mol molecules at 50k): $r"
  done
  say "G2 mixed batch $x: $n of $m worlds identical to CPU PHASED 1"
done
say "G2 CPU = GPU, every condition: $g2"
fi

# ---- G2F ----
if run_gate g2f; then
d=$O/g2f; rm -rf $d; g2f=PASS
G2F=${G2F:-"2221 2220 1011 0100 2120 1210 0021 2211 2101 1110 0201 2000"}
for c in $G2F; do
  we=0; [ ${c:2:1} != 2 ] && we=1
  for side in cpu gpu chk; do mkdir -p $d/$side/$(name $c); aconf $c $we 18018 50000 "CKPTEVERY 25000" "KEEPCKPT 5" "POINTERS_FEND 1" > $d/$side/$(name $c)/run.conf; done
  sed -i 's/^NSTEPS .*/NSTEPS 2000/' $d/chk/$(name $c)/run.conf
done
(ls -d $d/cpu/* | xargs -P $P -I{} sh -c 'cd {} && '"$NEW"'/smol run run.conf > out.txt 2>&1; echo $? > status') &
cpupid=$!
(cd $d/gpu && $NEW/smol-gpu run --device 0 */run.conf --log out.txt > batch.out 2> batch.err; st=$?; for w in */; do echo $st > $w/status; done) &
(cd $d/chk && $NEW/smol-gpu run --device 1 */run.conf --check --log log.txt > out.txt 2>&1; echo $? > status)
wait
n=$(ls -d $d/chk/*/ | wc -l)
if [ "$(cat $d/chk/status)" = 0 ] && grep -q "check: 2000 steps identical" $d/chk/out.txt; then
  say "G2F --check: $n FEND worlds (one batch) x 2000 steps: identical every step"
else g2f=FAIL; say "G2F --check: FAILED ($(grep -m1 -A2 'CHECK FAILED' $d/chk/out.txt | tr '\n' ' '))"; fi
n=0; m=0
for w in $d/cpu/*/; do
  c=$(basename $w); m=$((m + 1))
  r=$(same $d/cpu/$c $d/gpu/$c $d/cpu/$c/out.txt $d/gpu/$c/out.txt) && n=$((n + 1)) || g2f=FAIL
  mol=$(awk -F, '$1 == 50000 {s += $3} END {print s + 0}' $d/cpu/$c/popdy001.dat)
  say "G2F $c FEND 1 WEND $(grep -c '^POINTERS_WEND 1' $d/cpu/$c/run.conf) ($(ended $d/cpu/$c/out.txt 50k), $mol molecules at 50k): $r"
done
say "G2F mixed FEND batch: $n of $m worlds identical to CPU PHASED 1: $g2f"
fi

# ---- G3 ----
if run_gate g3; then
d=$O/g3; rm -rf $d; g3=PASS; n=0; m=0
G3C=${G3C:-"2222 1111 0000 1012 2120 0201 2210 0122 1202"}
for c in $G3C; do for s in 18018 19019 20020; do
  mkdir -p $d/mixed/$(name $c).$s $d/single/$(name $c)/$s
  aconf $c 0 $s 50000 "CKPTEVERY 25000" > $d/mixed/$(name $c).$s/run.conf
  cp $d/mixed/$(name $c).$s/run.conf $d/single/$(name $c)/$s/
done; done
(cd $d/mixed && $NEW/smol-gpu run --device 0 */run.conf --log out.txt > batch.out 2> batch.err; st=$?; for w in */; do echo $st > $w/status; done) &
for c in $G3C; do (cd $d/single/$(name $c) && $NEW/smol-gpu run --device 1 */run.conf --log out.txt > batch.out 2> batch.err; st=$?; for w in */; do echo $st > $w/status; done); done
wait
for c in $G3C; do for s in 18018 19019 20020; do
  m=$((m + 1))
  r=$(same $d/single/$(name $c)/$s $d/mixed/$(name $c).$s $d/single/$(name $c)/$s/out.txt $d/mixed/$(name $c).$s/out.txt) && n=$((n + 1)) || { g3=FAIL; say "G3 $(name $c) seed $s: $r"; }
done; done
say "G3 mixed batch of 27 (9 conditions x 3 seeds) vs single-condition batches: $n of $m identical: $g3"
fi

# ---- G4 ----
if run_gate g4; then
d=$O/g4; rm -rf $d; g4=PASS
pick() {  # the non-2222 world of G2 arm $1 with most molecules at 50k
  for w in $O/g2/cpu/$1/*/; do
    c=$(basename $w); [ $c = I2R2W2F2 ] && continue
    echo "$(awk -F, '$1 == 50000 {s += $3} END {print s + 0}' $w/popdy001.dat) $c"
  done | sort -n | tail -1 | awk '{print $2}'; }
for x in w0 w1; do
  c=$(pick $x); [ -n "$c" ] || { say "G4: no G2 output for $x (run g2 first)"; g4=FAIL; continue; }
  digits=$(echo $c | sed -E 's/I(.)R(.)W(.)F(.)/\1\2\3\4/'); we=${x#w}
  # OFFSPRINGLOG 0: it makes any resume inexact (lives.tsv), CPU included (findings 40; gpu-paper P3)
  for a in straight cg gg gc; do mkdir -p $d/$x/$a; aconf $digits $we 18018 50000 "CKPTEVERY 25000" "KEEPCKPT 10" | sed 's/^OFFSPRINGLOG 1$/OFFSPRINGLOG 0/' > $d/$x/$a/run.conf; done
  for a in cg gg gc; do sed -i 's/^NSTEPS .*/NSTEPS 25000/' $d/$x/$a/run.conf; done
  (cd $d/$x/straight && $NEW/smol run run.conf > out.txt 2>&1; echo $? > status) &
  (cd $d/$x/cg && $NEW/smol run run.conf > out.txt 2>&1 && $NEW/smol-gpu resume checkpoint_25000.txt.gz --nsteps 50000 >> out.txt 2> err.txt; echo $? > status) &
  (cd $d/$x/gg && $NEW/smol-gpu run run.conf > out.txt 2> err.txt && $NEW/smol-gpu resume checkpoint_25000.txt.gz --nsteps 50000 >> out.txt 2>> err.txt; echo $? > status)
  (cd $d/$x/gc && $NEW/smol-gpu run run.conf > out.txt 2> err.txt && $NEW/smol resume checkpoint_25000.txt.gz --nsteps 50000 >> out.txt 2>&1; echo $? > status)
  wait
  for a in cg gg gc; do
    r=$(same $d/$x/straight $d/$x/$a $d/$x/straight/out.txt $d/$x/$a/out.txt decompressed) || g4=FAIL
    say "G4 $c WEND $we, $a ($(case $a in cg) echo CPU then GPU;; gg) echo GPU then GPU;; gc) echo GPU then CPU;; esac)), $(ended $d/$x/straight/out.txt 50k): $r"
  done
  k=$(zcat $d/$x/gg/checkpoint_25000.txt.gz | grep -c -E "^(POINTERS $digits|POINTERS_WEND $we)$")
  [ "$k" = 2 ] || g4=FAIL
  say "G4 $c WEND $we: the 25k checkpoint carries POINTERS $digits and POINTERS_WEND $we: $([ "$k" = 2 ] && echo yes || echo NO)"
done
say "G4 resume with non-default POINTERS: $g4"
fi
echo done >> $O/progress.txt
