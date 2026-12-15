#!/bin/bash
# Byte-for-byte rerun check (TANGO_PLAN, batch-2 launch anomaly of 14 Dec 2026): two sr4 batch-0
# worlds (the first and the last of the batch) rerun alone with the same build and run.conf, their
# logs compared with the batch's (decompressed if stored gzipped: the batch's logs were compressed
# in place on 15 Dec). Runs on card CARD (default 1) beside the chain: GPU work is deterministic.
#
#   t2b2_bytecheck.sh DIR      (DIR = ~/gpuruns/tango; output DIR/t2b2_bytecheck; ends with "done")
set -u
D=$(cd "$1" && pwd); CARD=${CARD:-1}
GPU=~/smol-main-6bfeaaf/target/release/smol-gpu; B=$D/t2b2_bytecheck; mkdir -p $B
log() { echo "$(date -u +%F' '%T) $*"; }
rd() { if [ -e "$1" ]; then cat "$1"; elif [ -e "$1.gz" ]; then gzip -dc "$1.gz"; else return 1; fi; }
ws="I0R0W0F0_WORLD1_RND01 I0R1W2F2_WORLD1_RND04"
confs=()
for w in $ws; do mkdir -p $B/$w; cp $D/t2b2_sr4/$w/run.conf $B/$w/; confs+=($B/$w/run.conf); done
(ulimit -n 65536; $GPU run --device $CARD --drain 100 "${confs[@]}" > $B/gpu.out 2> $B/gpu.err); st=$?
log "bytecheck gpu status $st"
for w in $ws; do
  for f in popdy001.dat species.tsv copies.tsv lives.tsv grid.snap; do
    if ! rd $B/$w/$f > /dev/null 2>&1 || ! rd $D/t2b2_sr4/$w/$f > /dev/null 2>&1; then log "bytecheck $w $f MISSING"
    elif cmp -s <(rd $B/$w/$f) <(rd $D/t2b2_sr4/$w/$f); then log "bytecheck $w $f SAME"
    else log "bytecheck $w $f DIFFERENT"; fi
  done
done
echo done
