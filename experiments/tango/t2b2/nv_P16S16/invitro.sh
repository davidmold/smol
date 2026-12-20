#!/bin/bash
# P16 / S16 T1-non-viable conditions (20 Dec 2026): in-vitro tests of what sustains the arena worlds.
#   A. T1's self-reaction (20000-step cap, --final --self, seeds 1-20) for the point mutants that
#      take over in the worlds where the founder makes nothing (H->^ at 28 or at 7), in their
#      condition; one --steptrace (seed 1) each.
#   B. founder with its dimer (the self-reaction's attached product) and with the truncation, as
#      the pi1_nv check: smol-react --compat --final (each molecule initiating; MT19937 reseeded per
#      reaction), 1001 steps, and --steptrace into OUT.
#   invitro.sh OUT     (ends with "done")
set -u
X=~/smol-main-6bfeaaf/target/release/smol-react; OUT=$1; mkdir -p $OUT
P='WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO^B>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB'
S='WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB'
mut28() { echo "${1:0:28}^${1:29}"; }
mut7() { echo "${1:0:7}^${1:8}"; }
selftest() {  # name seq cond
  local m=$OUT/self_$1_$3.txt pass=0 s o
  echo "R $1 $2" > $m
  p=${3:1:1}${3:3:1}${3:5:1}${3:7:1}
  for s in $(seq 1 20); do
    o=$(timeout 300 $X $m 20000 --final --self --seed $s --pointers $p)
    ex=$(echo "$o" | grep -- '-> product' | awk '{print $NF}' | grep -c -x -F "$2")
    h=$(echo "$o" | grep 'P(bind)=' | head -1)
    fa=$(echo "$o" | grep -o 'final act=[^ ]*' | sed 's/^final act=//'); fp=$(echo "$o" | grep -o ' pas=[^ ]*' | tail -1 | sed 's/^ pas=//')
    tot=$(( ex + $([ "$fa" = "$2" ] && echo 1 || echo 0) + $([ "$fp" = "$2" ] && echo 1 || echo 0) ))
    ok=0; echo "$h" | grep -q "ran out" || { [ $ex -gt 0 ] && [ $tot -gt 2 ] && ok=1; }
    pass=$((pass + ok))
    [ $s -le 2 ] && echo "  $1 $3 seed $s: $(echo "$h" | grep -o 'P(bind)=[0-9.]*') $(echo "$h" | grep -o 'steps=[0-9]*') exact $ex, out $tot, $(echo "$h" | sed 's/.*steps=[0-9]* *//')"
  done
  echo "A $1 in $3: T1 passes $pass/20 ($([ $pass -ge 15 ] && echo viable || echo non-viable))"
  timeout 300 $X $m 20000 --self --seed 1 --steptrace --pointers $p > $OUT/trace_self_$1_$3.txt 2>&1
}
pairs() {  # tag cond name1 seq1 name2 seq2
  local m=$OUT/pair_$1_$2.txt; printf 'R %s %s\nR %s %s\n' $3 "$4" $5 "$6" > $m
  p=${2:1:1}${2:3:1}${2:5:1}${2:7:1}
  echo "B $1 in $2:"
  timeout 300 $X $m 1001 --compat --final --pointers $p | awk -v a="$4" -v b="$6" -v na=$3 -v nb=$5 '
    / initiates with / { gsub(/ +/, " "); print "  " $0 }
    /-> product/ { q=$NF; print "    -> product len " length(q) (q==a ? " = " na : (q==b ? " = " nb : "")) }
    /-> no product/ { print "    -> no product" }
    /final act=/ { split($0, f, " pas="); x=substr(f[1], index(f[1], "=") + 1); y=f[2]; print "    final act len " length(x) (x==a ? " = " na : (x==b ? " = " nb : "")) ", pas len " length(y) (y==a ? " = " na : (y==b ? " = " nb : "")) }'
  timeout 300 $X $m 1001 --compat --steptrace --pointers $p > $OUT/trace_pair_$1_$2.txt 2>&1
}
# A. point mutants
selftest P16m28 "$(mut28 $P)" I0R0W0F2
selftest P16m28 "$(mut28 $P)" I0R0W2F2
selftest S16m28 "$(mut28 $S)" I0R2W0F2
selftest S16m7 "$(mut7 $S)" I0R2W0F2
selftest P16 "$P" I0R0W0F2
# B. dimers and truncation
pairs P16dimer I0R0W2F2 P16 "$P" D "$P$P"
pairs S16dimer I0R0W2F2 S16 "$S" D "$S$S"
pairs S16dimer I0R1W2F2 S16 "$S" D "$S$S"
pairs S16dimer I0R2W1F2 S16 "$S" D "$S$S"
pairs P16trunc I0R2W0F0 P16 "$P" T "${P:16}"
pairs P16trunc I0R2W2F0 P16 "$P" T "${P:16}"
selftest P16trunc "${P:16}" I0R2W0F0
echo done
