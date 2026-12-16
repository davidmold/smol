#!/bin/bash
# re-run the on-vs-off comparison on finished gate dirs: checkpoints without x= tokens, the
# EXECLOG config line and the CONFIG count line (the only places a config change shows)
norm() { (cd $1 && for f in $(ls | grep -v -E '^(run.conf|log|exec.tsv|gpu.*)$' | sort); do
  case $f in checkpoint*) printf '%s  %s\n' "$(zcat $f | sed -E 's/ x=[0-9a-f]+//' | grep -v -E '^(EXECLOG |CONFIG )' | md5sum | cut -c1-32)" "$f";; *) md5sum $f;; esac; done); }
for t in "$@"; do
  a=$t/new; [ -d $a ] || continue
  if diff <(norm $a) <(norm $t/on) > /dev/null; then echo "$t on-vs-off other output SAME ($(norm $a | wc -l) files)"; else echo "$t on-vs-off DIFFERENT"; diff <(norm $a) <(norm $t/on) | head -4; fi
done
