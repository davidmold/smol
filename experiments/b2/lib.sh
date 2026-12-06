# Helpers for the B2a stage 0 gates (docs/b2_vesicles.md section 5); sourced by v*.sh.
# Binaries: B2 (this branch, built in its own checkout on aida) and MAIN (the validated build of
# main); base.conf from the branch.
B2DIR=${B2DIR:-~/smol-b2}
GPU=${GPU:-$B2DIR/target/release/smol-gpu}; CPU=${CPU:-$B2DIR/target/release/smol}
MGPU=${MGPU:-~/smol-gpu/target/release/smol-gpu}; MCPU=${MCPU:-~/smol-gpu/target/release/smol}
BASE=${BASE:-$B2DIR/designs/base.conf}
TRIM=${TRIM:-"$HOME/smenv/bin/python $B2DIR/tools/trim_logs.py"}
B1SET=("CELL_ENERGY 1" "LYSIS 2" "E_INIT 80" "E_MAX 80" "E_INFLUX 0.015" "E_DIFFUSE 0.05" "E_RETURN 0.85" "E_LYSIS 0.85" "E_MOL_MAX 80")

say() { echo "$@" | tee -a $R; }
run_gate() { [ -z "${ONLY:-}" ] || [[ " $ONLY " == *" $1 "* ]]; }
# checkpoint structure: header, STEP, RNG, a MOLS block with as many molecule lines as it declares
# (and an ENERGY block with as many values, with CELL_ENERGY)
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
# progress lines with the steps/s figure masked
mask() { sed -E 's/, [0-9]+ steps\/s \|/, X steps\/s |/' $1; }
# the run's output files (not the harness's)
outfiles() { (cd $1 && ls | grep -v -E '^(status|out\.txt|err\.txt|log\.txt|run\.conf|start|pid|crash\.txt|out_res\.txt)$|\.trimmed_tail$'); }
# same DIR_A DIR_B STDOUT_A STDOUT_B [decompressed]: every output file identical (bytes; with
# "decompressed", gzip contents) and the progress lines (steps/s masked)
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
      *.gz) cmp -s <(zcat $a/$f) <(zcat $b/$f) || { echo "DIFF $f (decompressed)"; return 1; } ;;
      *) cmp -s $a/$f $b/$f || { echo "DIFF $f"; return 1; } ;;
    esac; fi
  done
  [ -s $sa ] && [ -s $sb ] || { echo "EMPTY progress lines ($sa, $sb)"; return 1; }
  cmp -s <(mask $sa) <(mask $sb) || { echo "DIFF progress lines ($sa, $sb)"; return 1; }
  echo "identical: $n files ($mode) and progress lines ($(wc -l < $sb) lines)"; }
# conf SEED NSTEPS LINES...: base.conf with these settings
conf() { local s=$1 n=$2; shift 2; grep -v -E "^(NSTEPS|CKPTEVERY|RANDSEED)" $BASE; printf 'RANDSEED %s\nNSTEPS %s\n' $s $n; printf '%s\n' "$@"; }
# vconf SEED NSTEPS LINES...: the same as a vesicle world (B2a defaults unless given)
vconf() { local s=$1 n=$2; shift 2; conf $s $n "VESICLES 1" "$@"; }
# the Part B seeds: 18018 + 1001 k
seed() { echo $((18018 + 1001 * $1)); }
