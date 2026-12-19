#!/bin/bash
# Code review 19 Dec 2026, smol-gpu side (aida). Ends with "done".
#  1. resume_gate.sh on smol-gpu, PHASED 1: SPECIESFORGET (stopped on and off a checkpoint
#     step) and default resumes match straight runs;
#  2. default output byte-identical to the validated build: the same PHASED 1 run with OLD and
#     NEW smol-gpu, every output file (checkpoints unzipped; log.txt without timings);
#  3. SPECIESFORGET under --check (CPU and GPU in step, each step, both sweeping).
# Usage: gpu_gate.sh NEW_SMOL_GPU OLD_SMOL_GPU OUTDIR
set -u
NEW=$1; OLD=$2; O=$3; SRC=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$O"
echo "1. resume (smol-gpu)"
CASES="sf sfo def" EXTRA='PHASED 1\n' "$SRC/experiments/review/resume_gate.sh" "$NEW" "$O/resume"
echo "2. default byte-identical, old vs new"
for v in old new; do
  B=$OLD; [ $v = new ] && B=$NEW
  d=$O/md5/$v; rm -rf "$d"; mkdir -p "$d"
  { grep -v -E '^(NSTEPS|RANDSEED|CKPTEVERY)[[:space:]]' "$SRC/designs/base.conf"
    printf 'RANDSEED 18018\nCKPTEVERY 10000\nNSTEPS 50000\nPHASED 1\n'; } > "$d/run.conf"
  (cd "$d" && timeout 1200 "$B" run run.conf > out.txt 2> err.txt)
done
r=""
for f in $(cd "$O/md5/old" && ls); do
  case $f in
    out.txt|err.txt) continue ;;
    log.txt) cmp -s <(sed -E 's#, [0-9.]+ steps/s##' "$O/md5/old/$f") <(sed -E 's#, [0-9.]+ steps/s##' "$O/md5/new/$f") || r="$r $f" ;;
    *.gz) cmp -s <(zcat "$O/md5/old/$f") <(zcat "$O/md5/new/$f") || r="$r $f" ;;
    *) cmp -s "$O/md5/old/$f" "$O/md5/new/$f" || r="$r $f" ;;
  esac
done
echo "default: $( [ -z "$r" ] && echo "all $(ls "$O/md5/old" | wc -l) files identical" || echo "DIFFER:$r")"
echo "3. SPECIESFORGET --check"
d=$O/check; rm -rf "$d"; mkdir -p "$d"
{ grep -v -E '^(NSTEPS|RANDSEED|CKPTEVERY)[[:space:]]' "$SRC/designs/base.conf"
  printf 'RANDSEED 18018\nCKPTEVERY 2000\nNSTEPS 12000\nPHASED 1\nSPECIESFORGET 1\n'; } > "$d/run.conf"
(cd "$d" && timeout 1800 "$NEW" run --check run.conf > out.txt 2> err.txt; echo "check exit $?")
tail -n 2 "$d/err.txt"
echo done
