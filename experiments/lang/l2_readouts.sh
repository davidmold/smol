#!/bin/bash
# L2 readouts (LANG_PLAN.md): per language and mode (gen = matched generations, primary; steps =
# matched steps, secondary): windows, then per scored world the neutral null for (a)
# (neutral_null.py --placed --lang CODE --decay DECAY, 1 replicate, seed 1, from the window before
# the late window to its end, r calibrated over one window, popdy rows at the windows' 100 samples
# each), then `lang_readouts.py ab`: (a) and (b), each for all species and for viable/heritable
# species, each against its drift null, plus regime and exact-copy share per world (11 Dec 2026).
# Sampling: 100 per window (lang_readouts.sample_steps). All worlds of a language directory are
# scored, extra seed batches (w60..) included; survival.py uses k = 0..59 only.
# Usage on aida: [MODES="gen steps"] [JOBS=6] l2_readouts.sh L2DIR OUTDIR [CODES]. Needs ~/smenv
# (numpy, rapidfuzz). NULLR=point: the (a) null mutates a copy of a length-L molecule with probability
# 2 x MUTATE x L (neutral_null.py --rpoint; David, 13 Dec 2026) instead of the calibrated r (default).
set -u
L2=$(cd "$1" && pwd); O=$2; mkdir -p "$O"; O=$(cd "$O" && pwd)
CODES=${3:-"1010 2010 2000 2100 2001 1111 1021 1120"}
P=${PY:-$HOME/smenv/bin/python}; T=${TOOLS:-$HOME/smol-lang/tools}; S=${SCREEN:-$HOME/smol-lang/target/release/smol-screen}
J=${JOBS:-6}
export LR_CACHE=${LR_CACHE:-$O/curves}   # per-world G curves (shared with the windows check)
for mode in ${MODES:-gen steps}; do
  for code in $CODES; do
    d=$O/$mode/$code; mkdir -p $d/nulls
    $P $T/lang_readouts.py windows $L2/$code $L2/1010 $d/windows.tsv --mode $mode --horizon 2000000 --n 20 2> $d/windows.log
    dec=$(grep '^DECAY' $L2/$code/w0/run.conf | awk '{print $2}')
    rp=""; [ "${NULLR:-}" = point ] && rp="--rpoint $(grep '^MUTATE' $L2/$code/w0/run.conf | awk '{print $2}')"
    # one null per scored world
    awk -F'\t' 'NR > 1 && $2 == "ok" { split($3, b, ","); print $1, b[15], b[21], b[15] - b[14], $3 }' $d/windows.tsv |
      xargs -P $J -L 1 sh -c 'nice '"$P $T"'/neutral_null.py '"$L2/$code"'/$0 '"$d"'/nulls/$0 --start $1 --end $2 --calib $3 --bounds $4 --placed --lang '"$code"' --decay '"$dec $rp"' > '"$d"'/nulls/$0.log 2>&1'
    $P $T/lang_readouts.py ab $L2/$code $d/windows.tsv $d/ab --null $d/nulls --screen $S > $d/ab.log 2>&1
    echo "$mode $code: $(cut -f2 $d/windows.tsv | tail -n +2 | sort | uniq -c | tr -s ' ' | tr '\n' ' ')" >> $O/readouts.txt
  done
done
date -u +%F' '%T > $O/done
