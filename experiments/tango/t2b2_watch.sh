#!/bin/bash
# Local side of the T2 batch 2 watcher: runs t2b2_events.sh on aida and prints only events not seen
# before (state in ~/.cache/t2b2_watch.seen). Prints "UNREACHABLE" if aida cannot be reached.
#   t2b2_watch.sh          new events only
#   t2b2_watch.sh status   new events, then a one-line progress summary per arm
S=~/.cache/t2b2_watch.seen; mkdir -p ~/.cache; touch $S
ev=$(timeout 60 ssh aida 'bash ~/gpuruns/tango/t2b2_events.sh' 2>/dev/null) || { echo UNREACHABLE; exit 0; }
while IFS= read -r l; do
  [ -z "$l" ] && continue
  grep -qxF -- "$l" $S || { echo "$l"; echo "$l" >> $S; }
done <<< "$ev"
if [ "${1:-}" = status ]; then
  timeout 60 ssh aida 'cd ~/gpuruns/tango; for d in t2b2_sr4 t2b2_P16 t2b2_S16 t2b2_padsr4 t2b2_pi1; do
    [ -d $d ] || { echo "$d: not started"; continue; }
    n=$(ls -d $d/*_WORLD*/ | wc -l); k=$(ls $d/*/done 2>/dev/null | wc -l)
    echo "$d: $k of $n worlds done; last: $(grep "^20.*status" $d/launch.txt | tail -n 1)"; done
    nvidia-smi --query-gpu=index,utilization.gpu --format=csv,noheader | tr "\n" " "; echo' 2>/dev/null || echo UNREACHABLE
fi
