#!/bin/bash
# Compress finished T2 arms' logs in place (David, 15 Dec 2026, after aida's root filled): every
# copies.tsv, species.tsv, lives.tsv and popdy001.dat under each ROOT -> .gz (pigz; the original is
# removed only after its .gz is written). Smallest files first, so free space grows from the start.
# The analysis tools read either form with identical results (checked on sr4 WORLD1 RND01, 81
# worlds; TANGO_PLAN). Refuses a ROOT with a running smol-gpu inside it.
#
#   t2_compress.sh ROOT...      (log on stdout: per root, files and free space; ends with "done")
set -u
for R in "$@"; do
  R=$(cd "$R" && pwd -P) || continue
  for p in $(pgrep -x smol-gpu); do
    case "$(readlink /proc/$p/cwd)" in "$R"|"$R"/*) echo "$R: smol-gpu running inside, skipped"; continue 2;; esac
    grep -q "$R/" /proc/$p/cmdline 2>/dev/null && { echo "$R: smol-gpu running on it, skipped"; continue 2; }
  done
  n=$(find "$R" \( -name copies.tsv -o -name species.tsv -o -name lives.tsv -o -name popdy001.dat \) -type f | wc -l)
  echo "$(date -u +%F' '%T) $R: $n logs to compress; free $(df -Pm "$R" | awk 'NR == 2 {print int($4 / 1024)}') GB"
  find "$R" \( -name copies.tsv -o -name species.tsv -o -name lives.tsv -o -name popdy001.dat \) -type f -printf '%s\t%p\n' |
    sort -n | cut -f2- | xargs -d '\n' -r -n 200 pigz -p 12
  left=$(find "$R" \( -name copies.tsv -o -name species.tsv -o -name lives.tsv -o -name popdy001.dat \) -type f | wc -l)
  echo "$(date -u +%F' '%T) $R: done, $left uncompressed left; free $(df -Pm "$R" | awk 'NR == 2 {print int($4 / 1024)}') GB"
done
echo done
