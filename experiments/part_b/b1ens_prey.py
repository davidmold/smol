#!/usr/bin/env python3
"""b1ens_prey.py REPLAYDIR -> amendment test (1) of B1_PLAN.md (2 Dec): share of dissolved symbols
whose victim is not the eater's family (neither sequence contains the other, and normalised edit
distance >= 0.5; distance / length of the longer sequence)."""
import sys, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import b1_census as C
d = sys.argv[1]; pair = collections.Counter()
with open(os.path.join(d, "lysis.tsv")) as f:
    next(f)
    for l in f:
        st, se, sc, cut, lb, dis = l.split()
        if dis == "1": pair[(int(se), int(sc))] += int(cut)
seqs = C.species_seqs(d, {s for p in pair for s in p})
def lev(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i] + [0] * len(b)
        for j, cb in enumerate(b, 1): cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb))
        prev = cur
    return prev[-1]
tot = diff = unk = 0
for (e, v), n in pair.items():
    tot += n; a, b = seqs.get(e), seqs.get(v)
    if a is None or b is None: unk += n; continue
    if a in b or b in a: continue
    if lev(a, b) / max(len(a), len(b)) >= 0.5: diff += n
share = diff / max(tot, 1)
print(f"{os.path.basename(d.rstrip('/'))}: {tot} symbols dissolved; from victims outside the eater's family {share:.3f}"
      f" (unknown sequences {unk / max(tot, 1):.3f}) -> test (1) {'PASS' if share >= 0.5 else 'FAIL'}")
