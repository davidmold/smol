#!/bin/bash
# Tango long runs: survival and disk only (no QNN; docs/tango_long.md "No interim look").
# Per arm: worlds whose last progress line in log.txt reports > 0 molecules, and the step reached
# (min / max); disk free and the run folder's size; batch status from launch.txt.
#   watch.sh [ROOT]     (default ~/gpuruns/tango/t2long/sr4)
ROOT=${1:-~/gpuruns/tango/t2long/sr4}
echo "$(date -u +%F' '%T) disk free $(df -BG --output=avail $ROOT | tail -n 1 | tr -d ' '), t2long/sr4 $(du -sh $ROOT | cut -f1)"
for c in I2R0W2F2 I2R1W2F2 I2R2W2F2; do
  tail -q -n 1 $ROOT/${c}_*/log.txt 2>/dev/null | awk -v c=$c '
    /^Step / { n++; s = $2 + 0; m = $8 + 0; if (m > 0) a++; if (!lo || s < lo) lo = s; if (s > hi) hi = s }
    END { printf "%s: %d worlds, %d with molecules at their last line, steps %d .. %d\n", c, n, a, lo, hi }'
done
grep -E "status|ERROR" $ROOT/launch.txt 2>/dev/null
