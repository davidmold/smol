#!/bin/bash
# T1's self-reaction (20000-step cap, --final --self, seeds 1-20, the T1 rule) for the two top
# species at 100k of each sampled world (late100k.tsv: founder world species seq), in the world's
# condition. Prints founder world species length passes/20 and the commonest outcome.
#   late_self.sh late100k.tsv      (ends with "done")
X=~/smol-main-6bfeaaf/target/release/smol-react; T=$(mktemp -d)
while IFS=$'\t' read -r f w s q; do
  c=${w:0:8}; p=${c:1:1}${c:3:1}${c:5:1}${c:7:1}; m=$T/m.txt; echo "R x $q" > $m; pass=0; what=""
  for sd in $(seq 1 20); do
    o=$(timeout 300 $X $m 20000 --final --self --seed $sd --pointers $p)
    h=$(echo "$o" | grep 'P(bind)=' | head -1)
    ex=$(echo "$o" | grep -- '-> product' | awk '{print $NF}' | grep -c -x -F "$q")
    fa=$(echo "$o" | grep -o 'final act=[^ ]*' | sed 's/^final act=//'); fp=$(echo "$o" | grep -o ' pas=[^ ]*' | tail -1 | sed 's/^ pas=//')
    tot=$(( ex + $([ "$fa" = "$q" ] && echo 1 || echo 0) + $([ "$fp" = "$q" ] && echo 1 || echo 0) ))
    if echo "$h" | grep -q "ran out"; then what="step cap"; elif [ $ex -gt 0 ] && [ $tot -gt 2 ]; then pass=$((pass+1)); else
      np=$(echo "$o" | grep -c -- '-> product'); what="no exact copy ($np products; act len ${#fa})"; fi
    pb=$(echo "$h" | grep -o 'P(bind)=[0-9.]*')
  done
  echo -e "$f\t$w\t$s\tlen ${#q}\t$pb\tpasses $pass/20\t${what}"
done < $1
rm -rf $T; echo done
