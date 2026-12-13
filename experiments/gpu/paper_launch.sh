#!/bin/bash
# Bulk runs of the 2021 paper's layouts on smol-gpu (docs/gpu_paper.md, stage 4).
#
#   paper_launch.sh LAYOUT COND NWORLDS STEPS [options]
#
#   LAYOUT   box | rand | slot (the observe base configs, $PB/LAYOUT.conf: old rules, DECAY 0.0005,
#            MUTATE 0.0002); pf is refused (PARASITEFREE runs on the CPU)
#   COND     condition name: worlds go to $RUNS/COND/seed<N>/ (run.conf, log.txt, popdy001.dat,
#            species.tsv, copies.tsv, lives.tsv, grid.snap, checkpoints: the per-world layout
#            the CPU runs use, so replicators.py, experiments/parasites/classify.py and
#            build_package.py read them unchanged)
#   NWORLDS  number of worlds; seeds SEED0 + SEEDSTEP * k for k = K0 .. K0 + NWORLDS - 1
#   STEPS    NSTEPS of every world
# options:
#   --k0 K           first k (default 0)
#   --seed0 S        default 18018;   --seedstep D   default 1001 (the project's seed list)
#   --devices LIST   cards to use, comma-separated (default 0,1); one worker per card
#   --batch B        at most B worlds per GPU batch (default 240)
#   --set KEY=VAL    extra config line (repeatable; e.g. --set CKPTEVERY=250000)
#   --desc TEXT      conditions.json description (required for a new COND)
#   --dry            write the configs and print the batches; run nothing
#
# Every config gets PHASED 1 (the GPU runs PHASED only). A world with a `done` file is skipped.
# smol appends to its logs even on a fresh run, so a world left half-run by an interrupted batch
# has its files moved into seed<N>/interrupted_<time>/ (kept, not deleted) and runs again from
# the start (deterministic: the same output). Each batch's status, wall time and the binary's md5
# go to $RUNS/COND/launch.txt. ulimit -n is raised for the batch (a world keeps ~6 files open).
#
# Run on aida with setsid nohup ... & (David's OK needed before using a GPU: see CLAUDE.md).
set -u
GPU=${GPU:-~/smol-gpu-paper/target/release/smol-gpu}; PB=${PB:-~/smol/runs/observe/base}
# --drain 100: the per-drain logs are sized for the steps between drains; at the default (1000,
# POPDYEVERY) 240 box worlds need ~20 GB; at 100 about 11 GB, at the same speed (gate P6: output
# unchanged)
DRAIN=${DRAIN:-100}
RUNS=${RUNS:-~/smol/runs}; CONDS=${CONDS:-$RUNS/conditions.json}
die() { echo "paper_launch: $*" >&2; exit 2; }
[ $# -ge 4 ] || die "usage: paper_launch.sh LAYOUT COND NWORLDS STEPS [--k0 K] [--seed0 S] [--seedstep D] [--devices 0,1] [--batch 240] [--set KEY=VAL]... [--desc TEXT] [--dry]"
L=$1; COND=$2; N=$3; NS=$4; shift 4
K0=0; S0=18018; SD=1001; DEVS=0,1; B=240; SETS=(); DESC=""; DRY=0
while [ $# -gt 0 ]; do
  case $1 in
    --k0) K0=$2; shift 2 ;; --seed0) S0=$2; shift 2 ;; --seedstep) SD=$2; shift 2 ;;
    --devices) DEVS=$2; shift 2 ;; --batch) B=$2; shift 2 ;; --set) SETS+=("$2"); shift 2 ;;
    --desc) DESC=$2; shift 2 ;; --dry) DRY=1; shift ;; *) die "unknown option $1" ;;
  esac
done
case $L in box|rand|slot) ;; pf) die "pf (PARASITEFREE 1) is not on the GPU; run it on the CPU" ;; *) die "unknown layout $L" ;; esac
[ -f $PB/$L.conf ] || die "no $PB/$L.conf"
[[ $COND =~ ^[A-Za-z0-9._-]+$ ]] || die "COND must be a plain name"
for v in $N $NS $K0 $S0 $SD $B; do [[ $v =~ ^[0-9]+$ ]] || die "not a number: $v"; done
[ -x $GPU ] || die "no smol-gpu at $GPU"
D=$RUNS/$COND; mkdir -p $D || die "cannot create $D"
D=$(cd $D && pwd); R=$D/launch.txt

# conditions.json: add COND if missing (a description is then required)
python3 - "$CONDS" "$COND" "$DESC" <<'EOF' || die "conditions.json not updated"
import json, os, sys
p, cond, desc = sys.argv[1:]
d = json.load(open(p))
if cond not in d:
    if not desc:
        sys.exit("a new condition needs --desc")
    d[cond] = desc
    t = p + ".tmp"
    with open(t, "w") as f:
        json.dump(d, f, indent=1, ensure_ascii=False)
        f.write("\n")
    os.replace(t, p)
    print(f"conditions.json: added {cond}")
EOF

# the configs
seeds=()
for k in $(seq $K0 $((K0 + N - 1))); do
  s=$((S0 + SD * k)); seeds+=($s); w=$D/seed$s; mkdir -p $w
  c=$( { grep -v -E "^(NSTEPS|RANDSEED|PHASED|THREADS)[[:space:]]" $PB/$L.conf
         printf 'RANDSEED %s\nNSTEPS %s\nPHASED 1\n' $s $NS
         for kv in "${SETS[@]}"; do echo "${kv%%=*} ${kv#*=}"; done; } )
  if [ -e $w/run.conf ]; then
    [ "$c" = "$(cat $w/run.conf)" ] || die "$w/run.conf exists and differs (a different launch?)"
  else echo "$c" > $w/run.conf; fi
done
# the worlds still to run, in batches of at most B, spread evenly over the cards
todo=(); for s in "${seeds[@]}"; do [ -e $D/seed$s/done ] || todo+=($s); done
IFS=, read -ra cards <<< "$DEVS"; nc=${#cards[@]}
nb=$(( (${#todo[@]} + B - 1) / B )); [ $nb -lt $nc ] && [ ${#todo[@]} -ge $nc ] && nb=$nc
[ ${#todo[@]} -lt $nc ] && nb=${#todo[@]}
echo "$(date -u +%F' '%T) $L $COND: ${#seeds[@]} worlds, ${#todo[@]} to run, $nb batch(es) on card(s) $DEVS; $GPU $(md5sum < $GPU | cut -c1-32)" | tee -a $R
[ $nb -gt 0 ] || exit 0
batches=()
for i in $(seq 0 $((nb - 1))); do
  lst=""; for j in $(seq $i $nb $((${#todo[@]} - 1))); do lst="$lst ${todo[$j]}"; done
  batches+=("$lst"); echo "  batch $i:$lst" >> $R
done
if [ $DRY = 1 ]; then printf 'batch:%s\n' "${batches[@]}"; exit 0; fi

# one batch, from the start; partial output of an interrupted run is moved aside first
run_batch() {  # card seeds...
  local dev=$1 s f ins=() t0=$(date +%s) st ts=$(date -u +%Y%m%dT%H%M%S); shift
  cd $D
  for s in "$@"; do
    f=$(cd seed$s && ls | grep -v -E '^(run\.conf|interrupted_.*)$')
    if [ -n "$f" ]; then
      mkdir seed$s/interrupted_$ts && (cd seed$s && mv $f interrupted_$ts/)
      echo "  seed$s: partial output moved to interrupted_$ts" >> $R
    fi
    ins+=(seed$s/run.conf)
  done
  ulimit -n 65536
  $GPU run --device $dev --drain $DRAIN "${ins[@]}" > batch_$1.out 2> batch_$1.err; st=$?
  [ $st = 0 ] && for s in "$@"; do date -u +%F' '%T > seed$s/done; done
  echo "$(date -u +%F' '%T) batch of $# (first seed $1) card $dev status $st wall $(( $(date +%s) - t0 )) s" >> $R
}
Q=$D/.queue.$$; mkdir -p $Q
worker() {  # card
  local i=0 b
  for b in "${batches[@]}"; do
    i=$((i + 1)); mkdir $Q/$i 2>/dev/null || continue
    run_batch $1 $b
  done
}
for c in "${cards[@]}"; do worker $c & done
wait
rm -rf $Q
echo "$(date -u +%F' '%T) $COND: finished; $(ls $D/seed*/done 2>/dev/null | wc -l) of ${#seeds[@]} done" >> $R
