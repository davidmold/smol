#!/usr/bin/env python3
"""Two to Tango T2: survival by condition and world from the per-world log.txt files.

    t2_survival.py ROOT     (writes ROOT/survival.tsv and prints a summary; ends with "done")

A world is alive if its log has no "EXTINCT at step" line; the last "Step N done" gives where it
stopped (2M for a finished live world). T1_viable marks the 16 conditions where the T1 screen found
the seed viable with the plain start (I in {1,2}, R in {0,2}, W in {1,2}, F in {1,2}).
"""
import collections
import os
import re
import statistics
import sys

ROOT = sys.argv[1]
R = collections.defaultdict(lambda: {1: [], 3: []})
for d in sorted(os.listdir(ROOT)):
    m = re.match(r"(I.R.W.F.)_WORLD(\d)_RND(\d\d)$", d)
    if not m:
        continue
    with open(os.path.join(ROOT, d, "log.txt"), "rb") as f:
        f.seek(0, 2)
        f.seek(max(0, f.tell() - 4000))
        t = f.read().decode(errors="replace")
    e = re.search(r"EXTINCT at step (\d+)", t)
    steps = re.findall(r"Step (\d+) done, number of molecules is (\d+)", t)
    if e:
        R[m.group(1)][int(m.group(2))].append(("ext", int(e.group(1))))
    else:
        R[m.group(1)][int(m.group(2))].append(("alive", int(steps[-1][0]), int(steps[-1][1])))


def viable(c):
    return c[1] != "0" and c[3] != "1" and c[5] != "0" and c[7] != "0"


rows = ["condition\tT1_viable\tW1_alive\tW3_alive\tW1_median_ext\tW3_median_ext\tW1_max_ext\tW3_max_ext\t"
        "alive_last_step\talive_median_molecules"]
tot = collections.Counter()
for c in sorted(R):
    r = [c, "yes" if viable(c) else "no"]
    med, mx = [], []
    for w in (1, 3):
        L = R[c][w]
        a = [x for x in L if x[0] == "alive"]
        ex = [x[1] for x in L if x[0] == "ext"]
        r.append(f"{len(a)}/{len(L)}")
        tot[(viable(c), w, "alive")] += len(a)
        tot[(viable(c), w, "n")] += len(L)
        med.append(str(int(statistics.median(ex))) if ex else "-")
        mx.append(str(max(ex)) if ex else "-")
    al = [x for w in (1, 3) for x in R[c][w] if x[0] == "alive"]
    last = sorted({x[1] for x in al})
    mol = int(statistics.median(x[2] for x in al)) if al else None
    rows.append("\t".join(r + med + mx + [",".join(map(str, last)) or "-", str(mol) if al else "-"]))
with open(os.path.join(ROOT, "survival.tsv"), "w") as f:
    f.write("\n".join(rows) + "\n")
for v in (True, False):
    print(("T1 viable (16 conditions)" if v else "T1 not viable (65 conditions)") + ": alive at end: "
          + ", ".join(f"WORLD{w} {tot[(v, w, 'alive')]}/{tot[(v, w, 'n')]}" for w in (1, 3)))
print("\n".join(rows))
print("done")
