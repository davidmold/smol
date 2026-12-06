#!/bin/bash
# Gates for the Stage 1 tools (experiments/b2/B2_PLAN.md, Order step 1): V_DIVLOG, smol-gpu
# knockout (World::knock_out), smol-selfcopy, census.py and knockout.py. New build: $KO
# (default ~/smol-b2ko); the gated build that Stage 1 runs with: $GATED (default ~/smol-b2mix).
#   k1 default unchanged: 5 D2-like worlds (V_MIGRATE 100, V_MIGRATE_FRAC 0.001, V_DECAY 0.0005,
#      Part B seeds k = 0..4), batch, 100k: new build == gated build, every file; CPU smol:
#      base.conf 50k, new == main (~/smol-gpu's smol).
#   k2 V_DIVLOG 1 changes nothing else: the same batch with V_DIVLOG 1, every file identical to
#      k1's but for divlog.tsv.gz and the checkpoints' CONFIG block.
#   k3 V_DIVLOG is right: 3 worlds, 8 x 8, V_DEBUG 1 and V_DIVLOG 1, 5k steps: divlog.tsv.gz ==
#      the V_DEBUG death and division records, in order (ko_check.py divlog).
#   k4 knockout edit: on a D2 world's 500k checkpoint ($D2W), (i) an empty cell list leaves the
#      checkpoint text unchanged, and resumed 2k steps with --reseed 7 gives output identical to
#      the original checkpoint resumed the same way; (ii) knocking out the commonest species:
#      exactly its molecules gone, partners freed, nothing else changed (ko_check.py knock).
#   k5 lineage replay on hand-made logs (ko_check.py lineage).
# Usage on aida: ko_gates.sh OUTDIR. Results: OUTDIR/ko.txt.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
KO=${KO:-$HOME/smol-b2ko}; GATED=${GATED:-$HOME/smol-b2mix}
B2DIR=$KO; . $HERE/lib.sh
NEW=$KO/target/release/smol-gpu; OLD=$GATED/target/release/smol-gpu
D2W=${D2W:-$HOME/smol/runs/b2/d2/m0/w0}
PY=$HOME/smenv/bin/python
O=$1; mkdir -p -- "$O" && cd -- "$O" || exit 2; O=$(pwd); R=$O/ko.txt; : > $R
LOGS=("CKPTEVERY 50000" "KEEPCKPT 1000" "GZIPLOGS 1" "SPECIESFORGET 1" "COPYEVERY 1000")
D2SET=("V_CAP 40" "V_DECAY 0.0005" "V_MIGRATE 100" "V_MIGRATE_FRAC 0.001")
say "KO $(date -u +%F' '%T) new $NEW, gated $OLD"
v=PASS
batch() { (cd $1 && $2 run --device $3 w*/run.conf > out.txt 2> err.txt; st=$?; for w in w*; do echo $st > $w/status; done); }
for side in new old div; do for k in 0 1 2 3 4; do
  d=$O/k1/$side/w$k; rm -rf $d; mkdir -p $d
  if [ $side = div ]; then vconf $(seed $k) 100000 "${LOGS[@]}" "${D2SET[@]}" "V_DIVLOG 1" > $d/run.conf
  else vconf $(seed $k) 100000 "${LOGS[@]}" "${D2SET[@]}" > $d/run.conf; fi
done; done
for k in 0 1 2; do
  d=$O/k3/w$k; rm -rf $d; mkdir -p $d
  vconf $(seed $k) 5000 "CKPTEVERY 5000" "COPYEVERY 1000" "VGRIDX 8" "VGRIDY 8" "${D2SET[@]}" "V_DEBUG 1" "V_DIVLOG 1" > $d/run.conf
done
mkdir -p $O/cpu/new $O/cpu/main
for s in new main; do conf 20020 50000 "CKPTEVERY 50000" "GZIPLOGS 1" > $O/cpu/$s/run.conf; done
(batch $O/k1/new $NEW 0; batch $O/k1/div $NEW 0) &
(batch $O/k1/old $OLD 1; batch $O/k3 $NEW 1) &
(cd $O/cpu/new && $KO/target/release/smol run run.conf > out.txt 2>&1; echo $? > status) &
(cd $O/cpu/main && $HOME/smol-gpu/target/release/smol run run.conf > out.txt 2>&1; echo $? > status) &
wait
# k1
n=0
for k in 0 1 2 3 4; do
  r=$(same $O/k1/old/w$k $O/k1/new/w$k $O/k1/old/w$k/log.txt $O/k1/new/w$k/log.txt) && n=$((n + 1)) || { v=FAIL; say "k1 w$k: $r"; }
done
say "k1 default unchanged: $n of 5 D2-like worlds identical, new build vs gated build (100k, batch)"
r=$(same $O/cpu/main $O/cpu/new $O/cpu/main/out.txt $O/cpu/new/out.txt) || v=FAIL
say "k1 CPU smol base.conf 50k, new vs main: $r"
# k2
n=0
for k in 0 1 2 3 4; do
  a=$O/k1/new/w$k; b=$O/k1/div/w$k; bad=
  [ "$(cat $b/status)" = 0 ] || bad="run failed"
  [ "$(outfiles $a)" = "$(outfiles $b | grep -v '^divlog.tsv.gz$')" ] || bad="$bad file sets"
  for f in $(outfiles $a); do
    case $f in
      checkpoint_*) cmp -s <(zcat $a/$f | awk '/^CONFIG /{n=$2; next} n>0{n--; next} 1') <(zcat $b/$f | awk '/^CONFIG /{n=$2; next} n>0{n--; next} 1') || bad="$bad $f" ;;
      *) cmp -s $a/$f $b/$f || bad="$bad $f" ;;
    esac
  done
  cmp -s <(mask $a/log.txt) <(mask $b/log.txt) || bad="$bad progress"
  [ -s $b/divlog.tsv.gz ] || bad="$bad no-divlog"
  [ -z "$bad" ] && n=$((n + 1)) || { v=FAIL; say "k2 w$k: DIFF$bad"; }
done
say "k2 V_DIVLOG 1 changes nothing else: $n of 5 worlds identical but for divlog.tsv.gz (w0: $(zcat $O/k1/div/w0/divlog.tsv.gz | wc -l) records)"
# k3
$PY $HERE/ko_check.py divlog $O/k3/w0 $O/k3/w1 $O/k3/w2 > $O/k3/check.txt 2>&1 || v=FAIL
sed 's/^/k3 /' $O/k3/check.txt | tee -a $R
# k4
K=$O/k4; rm -rf $K; mkdir -p $K/orig $K/empty
cp $D2W/checkpoint_500000.txt.gz $K/orig/
: > $K/empty.txt
$NEW knockout $D2W/checkpoint_500000.txt.gz $K/empty $K/empty.txt 2> $K/empty.err
cmp -s <(zcat $D2W/checkpoint_500000.txt.gz) <(zcat $K/empty/checkpoint_500000.txt.gz) && say "k4 (i) empty knockout: checkpoint text unchanged" || { v=FAIL; say "k4 (i) empty knockout: checkpoint text CHANGED"; }
for d in orig empty; do (cd $K/$d && $NEW resume checkpoint_500000.txt.gz --steps 2000 --reseed 7 --log log.txt > out.txt 2> err.txt; echo $? > status); done
r=$(same $K/orig $K/empty $K/orig/log.txt $K/empty/log.txt) || v=FAIL
say "k4 (i) both resumed 2k steps with --reseed 7: $r"
sp=$(zcat $D2W/checkpoint_500000.txt.gz | awk '/^MOLS /{m=1; next} m && NF>5 {c[$4]++} END {for (s in c) print c[s], s}' | sort -nr | head -1 | cut -d" " -f2)
zcat $D2W/checkpoint_500000.txt.gz | awk -v s=$sp '/^MOLS /{m=1; next} m && NF>5 && $4==s {print $2, $3}' > $K/sp.txt
$NEW knockout $D2W/checkpoint_500000.txt.gz $K/sp $K/sp.txt 2> $K/sp.err
say "k4 (ii) species $sp: $(cat $K/sp.err)"
$PY $HERE/ko_check.py knock $D2W/checkpoint_500000.txt.gz $K/sp/checkpoint_500000.txt.gz $K/sp.txt > $K/check.txt 2>&1 || v=FAIL
sed 's/^/k4 (ii) /' $K/check.txt | tee -a $R
# k5
$PY $HERE/ko_check.py lineage > $O/k5.txt 2>&1 || v=FAIL
sed 's/^/k5 /' $O/k5.txt | tee -a $R
say "KO tool gates: $v"
