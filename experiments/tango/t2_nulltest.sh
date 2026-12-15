#!/bin/bash
# nulls gzip test: 8 alive sr4 worlds, new t2_analysis.py copy, compared with the existing plain nulls
set -u
#   t2_nulltest.sh            make the nulls, then compare;  t2_nulltest.sh compare   compare only
D=~/gpuruns/tango; T=$D/nulltest
if [ "${1:-}" != compare ]; then
rm -rf $T; mkdir -p $T/root $T/code
cp $D/t2_analysis.py.new $T/code/t2_analysis.py
for w in $(ls -d $D/t2b2_sr4_an/nulls/*/ | head -400 | awk 'NR%50==1' | xargs -n1 basename); do
  ln -s $D/t2b2_sr4/$w $T/root/$w; done
fi
ls $T/root
cd $T/code
if [ "${1:-}" != compare ]; then
  VIABLE=$D/viable_sr4.txt JOBS=8 ~/smenv/bin/python t2_analysis.py nulls $T/root $T/out | tail -n 3
fi
for w in $(ls $T/root); do
  for f in popdy001.dat species.tsv; do
    cmp <(zcat $T/out/nulls/$w/$f.gz) $D/t2b2_sr4_an/nulls/$w/$f >/dev/null && r=same || r=DIFF
    echo "$w $f $r $(stat -c %s $T/out/nulls/$w/$f.gz) vs $(stat -c %s $D/t2b2_sr4_an/nulls/$w/$f)"; done
  cmp -s $T/out/nulls/$w/exact.tsv $D/t2b2_sr4_an/nulls/$w/exact.tsv && echo "$w exact.tsv same" || echo "$w exact.tsv DIFF"
  ls $T/out/nulls/$w
done
VIABLE=$D/viable_sr4.txt ~/smenv/bin/python - <<PY
import json, sys
sys.argv=["x"]; sys.path.insert(0, "$D"); sys.path.insert(0, "$T/code")
import t2_analysis as t
import os
R="$T/root"
for n in sorted(os.listdir(R)):
    a=t.extract_alive(R, n, "$D/t2b2_sr4_an/nulls"); b=t.extract_alive(R, n, "$T/out/nulls")
    print(n, "a_null", a["a_null"], "identical" if json.dumps(a, sort_keys=True)==json.dumps(b, sort_keys=True) else "EXTRACT DIFF")
# guard: free space faked (a list the stub reads); waits while low, releases when raised
import threading, time
free = [50.0]
t.free_gb = lambda p: free[0]
t.MINFREE_GB = 100; t.SPACE_POLL = 1
th = threading.Thread(target=t.space_wait, args=("$T", 1, "test"), daemon=True); th.start(); time.sleep(3)
print("guard waiting while low:", th.is_alive())
free[0] = 200.0; th.join(10); print("guard released when raised:", not th.is_alive())
t.space_wait("$T", 1, "no wait needed"); print("no wait when enough: ok")
PY
echo done
