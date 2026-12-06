#!/bin/bash
# Gate V0 (docs/b2_vesicles.md section 5): default settings unchanged. With VESICLES off the
# branch's smol-gpu writes byte-identical output to main's (every file, and the progress lines
# with steps/s masked), for base.conf and a B1 config, one world and a batch; the branch's smol
# writes the same as main's smol (PHASED 0 and 1, and the B1 config).
#   GPU: (a) base.conf seed 20020 to 100k; (b) the B1 small world (base.conf + B1 settings,
#        OFFSPRINGLOG) seed 21021 to 100k; (c) a batch of 8 base.conf worlds (Part B seeds
#        k = 0..7) and (d) of 4 B1 worlds, to 100k. Main's build on card 0, the branch's on card 1.
#   CPU: base.conf seed 20020 to 100k, PHASED 0 and PHASED 1 (THREADS 2); the B1 world, PHASED 1.
# Logging: GZIPLOGS, SPECIESFORGET, COPYEVERY 1000, LIVEEVERY 1000, CKPTEVERY 50k.
# Usage on aida: v0.sh OUTDIR (ONLY="gpu cpu" runs a subset). Results: OUTDIR/v0.txt.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/v0.txt; [ -n "${ONLY:-}" ] || : > $R
LOGS=("CKPTEVERY 50000" "GZIPLOGS 1" "SPECIESFORGET 1" "COPYEVERY 1000" "LIVEEVERY 1000")
say "V0 $(date -u +%F' '%T) branch $GPU vs main $MGPU"

# mk DIR SEED KIND [extra lines]: a run directory with its config (KIND base or b1)
mk() {
  local d=$1 s=$2 k=$3; shift 3; rm -rf $d; mkdir -p $d
  if [ $k = b1 ]; then conf $s 100000 "${LOGS[@]}" "OFFSPRINGLOG 1" "${B1SET[@]}" "$@" > $d/run.conf
  else conf $s 100000 "${LOGS[@]}" "$@" > $d/run.conf; fi; }
if run_gate gpu; then
  for side in main branch; do
    mk $O/a/$side 20020 base "PHASED 1"; mk $O/b/$side 21021 b1 "PHASED 1"
    for k in $(seq 0 7); do mk $O/c/$side/w$k $(seed $k) base "PHASED 1"; done
    for k in $(seq 0 3); do mk $O/d/$side/w$k $(seed $k) b1 "PHASED 1"; done
  done
  gpu_side() {  # side exe device
    local x=$1 exe=$2 dev=$3
    for g in a b; do (cd $O/$g/$x && $exe run run.conf --device $dev > out.txt 2> err.txt; echo $? > status); done
    for g in c d; do
      (cd $O/$g/$x && $exe run --device $dev */run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done)
    done; }
  gpu_side main $MGPU 0 & gpu_side branch $GPU 1 & wait
  v=PASS
  for g in a b; do r=$(same $O/$g/main $O/$g/branch $O/$g/main/out.txt $O/$g/branch/out.txt) || v=FAIL; say "V0 GPU ($g) one world: $r"; done
  for g in c d; do
    for w in $(cd $O/$g/main && ls -d w*); do
      r=$(same $O/$g/main/$w $O/$g/branch/$w $O/$g/main/$w/log.txt $O/$g/branch/$w/log.txt) || v=FAIL; say "V0 GPU ($g) batch, $w: $r"
    done
  done
  say "V0 smol-gpu, VESICLES off, branch == main: $v"
fi
if run_gate cpu; then
  for side in main branch; do
    mk $O/cpu/p0/$side 20020 base "PHASED 0"; mk $O/cpu/p1/$side 20020 base "PHASED 1" "THREADS 2"
    mk $O/cpu/b1/$side 21021 b1 "PHASED 1" "THREADS 2"
  done
  for g in p0 p1 b1; do for side in main branch; do
    exe=$MCPU; [ $side = branch ] && exe=$CPU
    (cd $O/cpu/$g/$side && $exe run run.conf > out.txt 2>&1; echo $? > status) &
  done; done
  wait
  v=PASS
  for g in p0 p1 b1; do r=$(same $O/cpu/$g/main $O/cpu/$g/branch $O/cpu/$g/main/out.txt $O/cpu/$g/branch/out.txt) || v=FAIL; say "V0 CPU ($g): $r"; done
  say "V0 smol, branch == main: $v"
fi
