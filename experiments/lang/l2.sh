#!/bin/bash
# Stage L2 of docs/language_search.md (section 4), as fixed in LANG_PLAN.md (10 Dec 2026):
# the 8 languages, each one batch of 60 classic small worlds (base.conf, ENERGY 0, compiled seed as
# AGENT, Part B seeds k = 0..59), PHASED 1, OFFSPRINGLOG 1, GZIPLOGS 1, DECAY scaled per language
# (0.0005 x 231 / seed steps per copy: 0.0005 classic-speed copy, 0.000224271845 fine copy).
# Classic-speed languages run to 2M; fine copy straight to 4.5M (its expected generation-matched
# horizon; identical to 2M then resume, which is gated exact). Matching is computed from the logs
# afterwards; a language still short is extended with `smol-gpu resume` (up to 6M).
# Two workers (one per card) take languages from one queue, longest first; output does not
# depend on the card (gated). Usage on aida: setsid nohup bash l2.sh OUTDIR &
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/l2.txt
L8=${L8:-"2010 2000 2100 2001 1010 1111 1021 1120"}
lang_decay() { local spc=231; [ ${1:0:1} = 2 ] && spc=515; awk -v s=$spc 'BEGIN { printf "%.9g\n", 0.0005 * 231 / s }'; }
lang_steps() { [ ${1:0:1} = 2 ] && echo 4500000 || echo 2000000; }
for code in $L8; do
  [ -e $O/$code/status ] && continue   # finished earlier: keep it
  for k in $(seq 0 59); do
    d=$O/$code/w$k; [ -e $d/run.conf ] && continue
    mkdir -p $d
    lconf $code $(seed $k) $(lang_steps $code) "PHASED 1" "OFFSPRINGLOG 1" "GZIPLOGS 1" "CKPTEVERY 250000" "COPYEVERY 1000" |
      awk -v d=$(lang_decay $code) '/^DECAY[ \t]/ { $0 = "DECAY\t\t" d } { print }' > $d/run.conf
  done
done
echo "L2 $(date -u +%F' '%T) $GPU; languages $L8" >> $R
md5sum $GPU >> $R
# a worker takes the next language not yet claimed (mkdir is atomic)
worker() {
  for code in $L8; do
    mkdir $O/$code/.claimed 2>/dev/null || continue
    [ -e $O/$code/status ] && continue
    s=$(date +%s)
    (cd $O/$code && $GPU run --device $dev w*/run.conf > out.txt 2> err.txt; echo $? > status)
    echo "$code card $dev status $(cat $O/$code/status) wall $(( $(date +%s) - s )) s" >> $R
  done
}
dev=0 worker & dev=1 worker & wait
date -u +%F' '%T > $O/done
