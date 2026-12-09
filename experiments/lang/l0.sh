#!/bin/bash
# Stage L0 gates (docs/language_search.md section 7). Usage on aida: l0.sh OUTDIR
# (ONLY="default equiv resume reject unit refs" runs a subset). Results: OUTDIR/l0.txt.
#   default: every switch classic: this branch == main, byte for byte. B2a's V0 (smol-gpu one
#            world and batches, base and B1; smol PHASED 0, 1 and B1), a VESICLES 1 batch of 4
#            worlds to 50k, and smol-react on the references (with and without mutation).
#   equiv:   CPU = GPU for each non-classic level of each axis and the two combinations (LANGS),
#            on the compiled seed: smol-gpu --check for 2,000 steps (MUTATE 0.0002, and 0.005 to
#            exercise every mutation case), and a batch of 4 worlds (Part B seeds k = 0..3) to 50k
#            identical to CPU PHASED (THREADS 2), every file and the progress lines.
#   resume:  CPU <-> GPU checkpoint resume, per language: CPU 0-20k then GPU 20k-40k, and GPU
#            0-20k then CPU 20k-40k, each identical to a straight CPU run to 40k.
#   reject:  the switches with VESICLES 1, STRANDCOPY, TRANSLATE, TWOSIDED, DISPLACE, QSEARCH are
#            refused by smol and smol-gpu.
#   unit:    cargo test (unit tests of section 7, in the branch's build tree).
#   refs:    each compiled reference's viability in its language (smol-screen --refs-only).
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/l0.txt; [ -n "${ONLY:-}" ] || : > $R
say "L0 $(date -u +%F' '%T) branch $GPU vs main $MGPU; languages $LANGS"

if run_gate default; then
  MGPU=$MGPU MCPU=$MCPU B2DIR=$LDIR GPU=$GPU CPU=$CPU bash $LDIR/experiments/b2/v0.sh $O/v0 > $O/v0.log 2>&1
  sed 's/^/  /' $O/v0/v0.txt | tee -a $R
  v=PASS; grep -q "FAIL" $O/v0/v0.txt && v=FAIL
  LOGS=("CKPTEVERY 25000" "GZIPLOGS 1" "SPECIESFORGET 1" "COPYEVERY 1000")
  for side in branch main; do for k in 0 1 2 3; do
    d=$O/ves/$side/w$k; rm -rf $d; mkdir -p $d; vconf $(seed $k) 50000 "${LOGS[@]}" > $d/run.conf
  done; done
  vb() { (cd $1 && $2 run --device $3 w*/run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done); }
  vb $O/ves/branch $GPU 0 & vb $O/ves/main $MGPU 1 & wait
  n=0
  for k in 0 1 2 3; do
    r=$(same $O/ves/main/w$k $O/ves/branch/w$k $O/ves/main/w$k/log.txt $O/ves/branch/w$k/log.txt) && n=$((n + 1)) || { v=FAIL; say "  VESICLES w$k: $r"; }
  done
  say "  VESICLES 1 batch of 4 to 50k: $n of 4 worlds identical, branch vs main"
  grep -v '^%' $LDIR/designs/evolved.txt | grep '^R' > $O/refs.txt; echo "R seed $(grep '^AGENT' $BASE | awk '{print $2}')" >> $O/refs.txt
  for side in branch main; do
    dir=$LDIR; [ $side = main ] && dir=$MAINDIR
    $dir/target/release/smol-react $O/refs.txt > $O/react_$side.txt
    $dir/target/release/smol-react $O/refs.txt 20000 --mutate 0.01 --seed 7 > $O/reactm_$side.txt
  done
  for m in react reactm; do
    cmp -s $O/${m}_branch.txt $O/${m}_main.txt && say "  smol-react ($m) on the references: identical" || { v=FAIL; say "  smol-react ($m): DIFF"; }
  done
  say "L0 default unchanged: $v"
fi

if run_gate equiv; then
  v=PASS
  for code in $LANGS; do
    for m in 0.0002 0.005; do
      d=$O/equiv/$code/check_$m; rm -rf $d; mkdir -p $d
      lconf $code 20020 2000 "PHASED 1" "MUTATE $m" | grep -v '^MUTATE' > $d/run.conf; echo "MUTATE $m" >> $d/run.conf
      (cd $d && $GPU run --check --device 0 run.conf > out.txt 2> err.txt; echo $? > status)
      if [ "$(cat $d/status)" = 0 ]; then say "  $code --check 2000 steps, MUTATE $m: ok ($(grep -c . $d/out.txt) progress lines)"
      else v=FAIL; say "  $code --check MUTATE $m: FAILED: $(tail -n 3 $d/err.txt | tr '\n' ' ')"; fi
    done
  done
  # 50k batches: GPU on both cards (languages alternate), CPU PHASED runs 8 at a time
  for code in $LANGS; do for side in gpu cpu; do for k in 0 1 2 3; do
    d=$O/equiv/$code/$side/w$k; rm -rf $d; mkdir -p $d
    lconf $code $(seed $k) 50000 "PHASED 1" "THREADS 2" "CKPTEVERY 25000" "GZIPLOGS 1" "COPYEVERY 1000" > $d/run.conf
  done; done; done
  dev=0
  for code in $LANGS; do
    (cd $O/equiv/$code/gpu && $GPU run --device $dev w*/run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done) &
    dev=$((1 - dev)); [ $dev = 0 ] && wait
  done
  ls -d $O/equiv/*/cpu/w* | xargs -P 6 -I{} sh -c 'cd {} && '"$CPU"' run run.conf > out.txt 2>&1; echo $? > status'
  wait
  for code in $LANGS; do
    n=0
    for k in 0 1 2 3; do
      r=$(same $O/equiv/$code/cpu/w$k $O/equiv/$code/gpu/w$k $O/equiv/$code/cpu/w$k/out.txt $O/equiv/$code/gpu/w$k/log.txt) && n=$((n + 1)) || { v=FAIL; say "  $code w$k: $r"; }
    done
    pop=$(for k in 0 1 2 3; do grep "^Step 50000 done" $O/equiv/$code/cpu/w$k/out.txt | sed -E 's/.*molecules is ([0-9]+).*/\1/'; done | tr '\n' ' ')
    say "  $code batch of 4 to 50k: $n of 4 worlds identical to CPU PHASED (molecules at 50k: $pop)"
  done
  say "L0 CPU = GPU: $v"
fi

if run_gate resume; then
  v=PASS
  L=("CKPTEVERY 20000" "KEEPCKPT 10" "GZIPLOGS 1" "COPYEVERY 1000" "PHASED 1" "THREADS 1")
  for code in $LANGS; do
    d=$O/resume/$code; rm -rf $d; mkdir -p $d/straight $d/gc $d/cg
    lconf $code 20020 40000 "${L[@]}" > $d/straight/run.conf
    lconf $code 20020 20000 "${L[@]}" > $d/gc/run.conf; cp $d/gc/run.conf $d/cg/run.conf
  done
  for code in $LANGS; do
    d=$O/resume/$code
    (cd $d/straight && $CPU run run.conf > out.txt 2>&1; echo $? > status) &
    (cd $d/cg && $CPU run run.conf > out.txt 2>&1 && $GPU resume checkpoint_20000.txt.gz --nsteps 40000 --device 1 >> out.txt 2> err.txt; echo $? > status) &
    (cd $d/gc && $GPU run run.conf --device 0 > out.txt 2> err.txt && $CPU resume checkpoint_20000.txt.gz --nsteps 40000 >> out.txt 2>&1; echo $? > status)
    wait
    # the halves ran with NSTEPS 20000 and the straight run with 40000; checkpoints embed the config,
    # so compare copies whose checkpoints have the NSTEPS line removed (nothing else is changed)
    for x in straight gc cg; do
      rm -rf $d/m_$x; cp -r $d/$x $d/m_$x
      for f in $d/m_$x/checkpoint_*.txt.gz; do zcat $f | grep -v '^NSTEPS ' | gzip -n > $f.t && mv $f.t $f; done
    done
    for x in gc cg; do
      r=$(same $d/m_straight $d/m_$x $d/straight/out.txt $d/$x/out.txt decompressed) || v=FAIL
      say "  $code $( [ $x = gc ] && echo "GPU to 20k, CPU to 40k" || echo "CPU to 20k, GPU to 40k") vs straight CPU: $r"
    done
  done
  say "L0 CPU <-> GPU resume: $v"
fi

if run_gate reject; then
  # each case: the control (the same config, switches classic) must run; with the switch it must
  # be refused with the language error and write nothing. smol: STRANDCOPY, TRANSLATE, TWOSIDED,
  # DISPLACE, QSEARCH (PHASED 0: PHASED itself refuses TWOSIDED and DISPLACE); smol-gpu: VESICLES 1
  # (smol runs VESICLES on the GPU only; smol-gpu implements none of the others).
  v=PASS; n=0
  d=$O/reject; rm -rf $d; mkdir -p $d; cd $d
  try() {  # exe conf-lines(| separated) switch-line
    local exe=$1 lines=$2 l=$3 st
    rm -rf c x; mkdir c x
    { conf 20020 100 "PHASED 0"; printf '%s\n' "$lines" | tr '|' '\n'; } > c/r.conf
    { cat c/r.conf; echo "$l"; } > x/r.conf
    (cd c && $exe run r.conf > o.txt 2> e.txt); st=$?
    [ $st = 0 ] && [ -s c/popdy001.dat ] || { v=FAIL; say "  CONTROL FAILED: $(basename $exe) $lines (exit $st): $(tail -n 2 c/e.txt c/o.txt | tr '\n' ' ')"; return; }
    (cd x && $exe run r.conf > o.txt 2> e.txt); st=$?
    if [ $st != 0 ] && grep -q "do not go with" x/o.txt x/e.txt && [ ! -e x/popdy001.dat ]; then n=$((n + 1)); else
      v=FAIL; say "  NOT REFUSED: $(basename $exe) $l with $lines (exit $st)"; fi
  }
  for l in "L_COPY 0" "L_COPY 2" "L_ARGS 1" "L_LABEL 0" "L_LABEL 2" "L_ORDER 1"; do
    for other in "STRANDCOPY 1" "STRANDCOPY 1|TRANSLATE 1" "TWOSIDED 1" "DISPLACE 1" "QSEARCH 1"; do try $CPU "$other" "$l"; done
    try $GPU "VESICLES 1" "$l"
  done
  say "  refused with the language error: $n of 36 cases (6 switch levels x smol: STRANDCOPY, TRANSLATE, TWOSIDED, DISPLACE, QSEARCH; smol-gpu: VESICLES 1); each control ran"
  say "L0 rejections: $v"
  cd $O
fi

if run_gate unit; then
  (cd $LDIR && ~/.cargo/bin/cargo test --release --workspace --exclude smol-gpu > $O/unit.txt 2>&1); st=$?
  grep -E "^test result" $O/unit.txt | sed 's/^/  /' | tee -a $R
  say "L0 unit tests: $( [ $st = 0 ] && echo PASS || echo FAIL)"
fi

if run_gate refs; then
  $LANGC --refs > $O/refs36.txt
  $LDIR/target/release/smol-screen $O/refs36.txt $O/refs --refs-only 2> $O/refs.err
  awk -F'\t' 'NR > 1 { n[$2]++; v[$2] += $3; L[$1] += $3 } END { for (r in n) printf "  %s viable in %d of %d languages\n", r, v[r], n[r]; z = 0; for (l in L) if (L[l] == 0) z++; printf "  languages with no viable reference: %d\n", z }' $O/refs/refs.tsv | sort | tee -a $R
  say "L0 compiler and viability: $(tail -n 1 $O/refs.err)"
fi
date -u +%F' '%T > $O/done
