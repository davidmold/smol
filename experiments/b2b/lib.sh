# Helpers for the B2b gates (docs/b2b_durability.md section 3); sourced by g*.sh. B2a's helpers
# (experiments/b2/lib.sh: conf, vconf, same, seed, ...), with this branch's build as B2DIR (default
# ~/smol-b2b) and main's validated build as MAIN (default ~/smol-mainref, `git archive main`).
B2DIR=${B2DIR:-$HOME/smol-b2b}
MAINDIR=${MAINDIR:-$HOME/smol-mainref}
MGPU=${MGPU:-$MAINDIR/target/release/smol-gpu}; MCPU=${MCPU:-$MAINDIR/target/release/smol}
. $B2DIR/experiments/b2/lib.sh
PY=${PY:-$HOME/smenv/bin/python}
# B2b settings: V_DECAY_CHEM S (default 10), table seed, coupled (0) or decoupled (1)
chem() { echo "V_DECAY_CHEM ${S:-10}"; echo "V_DECAY_CHEM_SEED ${1:-1}"; echo "V_DECAY_CHEM_DECOUPLE ${2:-0}"; }
