# Helpers for the language-search L0 gates (docs/language_search.md section 7); sourced by l0*.sh.
# This branch's build: LDIR (default ~/smol-lang); main's: MAINDIR (default ~/smol-langref, a
# `git archive main` build). B2a's helpers (experiments/b2/lib.sh: conf, same, seed, say, ...).
LDIR=${LDIR:-$HOME/smol-lang}
MAINDIR=${MAINDIR:-$HOME/smol-langref}
B2DIR=$LDIR
GPU=${GPU:-$LDIR/target/release/smol-gpu}; CPU=${CPU:-$LDIR/target/release/smol}
MGPU=${MGPU:-$MAINDIR/target/release/smol-gpu}; MCPU=${MCPU:-$MAINDIR/target/release/smol}
. $LDIR/experiments/b2/lib.sh
LANGC="python3 $LDIR/tools/langc.py"
# the non-classic level of each axis, then the two combinations of section 7
LANGS=${LANGS:-"0010 2010 1110 1000 1020 1011 0101 2121"}
# lang_lines CODE: the switches of language CODE (four digits L_COPY L_ARGS L_LABEL L_ORDER)
lang_lines() { printf 'L_COPY %s\nL_ARGS %s\nL_LABEL %s\nL_ORDER %s\n' ${1:0:1} ${1:1:1} ${1:2:1} ${1:3:1}; }
# lconf CODE SEED NSTEPS LINES...: base.conf in language CODE, its AGENT the seed compiled by langc.py
lconf() {
  local code=$1; shift
  local seed=$(grep '^AGENT' $BASE | awk '{print $2}')
  local cs=$($LANGC $code "$seed")
  conf "$@" "$(lang_lines $code)" | awk -v s="$seed" -v c="$cs" '/^AGENT/ { i = index($0, s); $0 = substr($0, 1, i - 1) c substr($0, i + length(s)) } { print }'
}
