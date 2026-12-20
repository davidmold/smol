#!/bin/bash
# P16 / S16: T1's self-reaction rerun in the T1-non-viable conditions that have arena survivors
# (20 Dec 2026). As minmod.py / screen.py: smol-react FILE 20000 --final --self --seed S --pointers
# COND, seeds 1-20 (T1's rule: a pass = ends, an exact copy among the products, more than 2 exact
# molecules out). Prints per condition and seed: P(bind), steps, end, product lengths, exact copies,
# final strands' lengths; then one --steptrace (seed 1) per condition into OUT/trace_<f>_<cond>.txt.
#   selfcheck.sh OUT        (ends with "done")
set -u
X=~/smol-main-6bfeaaf/target/release/smol-react; OUT=$1; mkdir -p $OUT
declare -A SEQ=([P16]='WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO^B>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB'
  [S16]='WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB')
declare -A NV=([P16]="I0R0W0F2 I0R0W2F2 I0R2W0F0 I0R2W2F0" [S16]="I0R0W1F2 I0R0W2F2 I0R1W2F2 I0R2W0F2 I0R2W1F2 I0R2W2F2")
for f in P16 S16; do
  m=$OUT/mol_$f.txt; echo "R $f ${SEQ[$f]}" > $m; L=${#SEQ[$f]}
  for c in ${NV[$f]}; do
    p=${c:1:1}${c:3:1}${c:5:1}${c:7:1}
    for s in $(seq 1 20); do
      o=$(timeout 300 $X $m 20000 --final --self --seed $s --pointers $p)
      h=$(echo "$o" | grep 'P(bind)=' | head -1)
      pb=$(echo "$h" | grep -o 'P(bind)=[0-9.]*'); st=$(echo "$h" | grep -o 'steps=[0-9]*')
      end=$(echo "$h" | sed 's/.*steps=[0-9]* *//')
      prods=$(echo "$o" | grep -- '-> product' | awk '{print $NF}')
      np=$(echo "$prods" | grep -c .); ex=$(echo "$prods" | grep -c -x -F "${SEQ[$f]}")
      pl=$(echo "$prods" | awk '{printf "%d ", length($0)}')
      fa=$(echo "$o" | grep -o 'final act=[^ ]*' | sed 's/^final act=//'); fp=$(echo "$o" | grep -o ' pas=[^ ]*' | tail -1 | sed 's/^ pas=//')
      echo "$f $c seed $s $pb $st | products $np (len $pl) exact $ex | final act len ${#fa}$([ "$fa" = "${SEQ[$f]}" ] && echo '=founder') pas len ${#fp}$([ "$fp" = "${SEQ[$f]}" ] && echo '=founder') | $end"
    done
    timeout 300 $X $m 20000 --self --seed 1 --steptrace --pointers $p > $OUT/trace_${f}_$c.txt 2>&1
  done
done
echo done
