#!/bin/bash
# L2 additions (David, 11 Dec 2026), run after the generation measure was fixed:
#  - extensions: worlds alive at their run's end, resumed from their final checkpoint to the
#    language's matched horizon (smol-gpu resume; resume is gated exact);
#  - extra seed batches for the languages below 19 survivors, sized in advance for an 80% chance
#    of >= 19 survivors at the matched horizon (no optional stopping: every extra world counts):
#    Part B seeds k = FIRST .. FIRST+COUNT-1, same configs as l2.sh (DECAY scaled), NSTEPS = the
#    horizon; in batches of at most 70 worlds.
# Jobs from JOBS (lines "ext CODE FROM_STEPS TO_STEPS" or "seeds CODE FIRST COUNT NSTEPS"); two
# workers (one per card) take them in order. Usage on aida: setsid nohup bash l2x.sh L2DIR JOBS &
set -u
HERE=$(cd "$(dirname "$0")" && pwd); . $HERE/lib.sh
L2=$(cd "$1" && pwd); JOBS=$(cd "$(dirname "$2")" && pwd)/$(basename "$2"); R=$L2/l2x.txt; Q=$L2/.l2x_queue
lang_decay() { local spc=231; [ ${1:0:1} = 2 ] && spc=515; awk -v s=$spc 'BEGIN { printf "%.9g\n", 0.0005 * 231 / s }'; }
mkdir -p $Q
echo "L2x $(date -u +%F' '%T) $GPU $(md5sum < $GPU | cut -c1-32); jobs $JOBS" >> $R
# expand the jobs into units (one GPU batch each)
units=(); i=0
while read -r kind code a b c; do
  [ -z "$kind" ] && continue; [ "${kind:0:1}" = "#" ] && continue
  if [ $kind = ext ]; then
    ck=$(cd $L2/$code && ls w*/checkpoint_$a.txt.gz 2>/dev/null | tr '\n' ' ')
    [ -n "$ck" ] && units+=("ext $code $b $ck")
  else
    first=$a; count=$b; ns=$c; k=$first; end=$((first + count))
    while [ $k -lt $end ]; do
      hi=$((k + 70)); [ $hi -gt $end ] && hi=$end
      list=""
      for j in $(seq $k $((hi - 1))); do
        d=$L2/$code/w$j
        if [ ! -e $d/run.conf ]; then
          mkdir -p $d
          lconf $code $(seed $j) $ns "PHASED 1" "OFFSPRINGLOG 1" "GZIPLOGS 1" "CKPTEVERY 250000" "COPYEVERY 1000" |
            awk -v d=$(lang_decay $code) '/^DECAY[ \t]/ { $0 = "DECAY\t\t" d } { print }' > $d/run.conf
        fi
        list="$list w$j/run.conf"
      done
      units+=("seeds $code x$k $list"); k=$hi
    done
  fi
done < $JOBS
printf '%s\n' "${units[@]}" | awk '{print $1, $2, $3, NF - 3, "worlds"}' >> $R
worker() {
  local i=0
  for u in "${units[@]}"; do
    i=$((i + 1)); mkdir $Q/$i 2>/dev/null || continue
    set -- $u; kind=$1; code=$2; tag=$3; shift 3
    s=$(date +%s); cd $L2/$code
    if [ $kind = ext ]; then
      $GPU resume "$@" --nsteps $tag --device $dev > ext_$tag.out 2> ext_$tag.err; st=$?
    else
      $GPU run --device $dev "$@" > batch_$tag.out 2> batch_$tag.err; st=$?
    fi
    echo "$kind $code $tag ($#) card $dev status $st wall $(( $(date +%s) - s )) s" >> $R
  done
}
dev=0 worker & dev=1 worker & wait
date -u +%F' '%T > $L2/l2x.done
