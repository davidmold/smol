#!/usr/bin/env python3
"""What happens just before a network forms? 10k bins over [T0, T1] of one world. Per bin:
population (molecules at bin end), abundant species (>= 1% and >= 20 molecules at bin end); copies
of abundant species placed during the bin, absolute, by copier: self / same family / other family
(abundant copier, normalized edit distance > 0.25) / rare; molecules at bin end of "self-copied"
species (abundant, >= 50% of their copies in the bin made by themselves) and of "cross-copied"
species (abundant, >= 50% made by an abundant species of another family); other abundant molecules.
    preonset.py CODE WORLD T0 T1   (ends with "done")"""
import sys, os, collections
sys.path.insert(0, os.path.expanduser("~/smol-lang/tools"))
import lang_readouts as lr
from rapidfuzz.distance import Levenshtein

L2 = os.path.expanduser("~/gpuruns/lang/l2"); BIN = 10000
c, k, T0, T1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); d = f"{L2}/{c}/{k}"
pop = collections.defaultdict(dict)
for l in lr.op(d, "popdy001.dat"):
    p = l.split(",")
    if len(p) < 3:
        continue
    t = int(p[0])
    if T0 <= t <= T1 and t % BIN == 0:
        pop[t][int(p[1])] = int(p[2])
ab = {}
for t, sp in pop.items():
    tot = sum(sp.values()); lim = max(20, 0.01 * tot)
    ab[t] = {s: n for s, n in sp.items() if n >= lim}
need = set().union(*ab.values()) if ab else set()
seq = {}
for l in lr.op(d, "species.tsv"):
    f = l.rstrip("\n").split("\t")
    if int(f[0]) in need:
        seq[int(f[0])] = f[4]
cnt = collections.defaultdict(collections.Counter); per = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
dist = {}
for l in lr.op(d, "copies.tsv"):
    f = l.rstrip("\n").split("\t")
    if len(f) < 7 or not f[0].isdigit():
        continue
    t = int(f[0])
    if t <= T0 - BIN:
        continue
    if t > T1:
        break
    a, x, k_ = int(f[1]), int(f[3]), int(f[6])
    be = -(-t // BIN) * BIN
    A = ab.get(be)
    if k_ <= 0 or not A or x not in A:
        continue
    if a == x:
        r = "self"
    elif a not in A:
        r = "rare"
    else:
        if (a, x) not in dist:
            dist[(a, x)] = Levenshtein.normalized_distance(seq[a], seq[x])
        r = "same" if dist[(a, x)] <= lr.THRESH else "cross"
    cnt[be][r] += k_; per[be][x][r] += k_
print("bin_end\tpop\tabundant\tc_self\tc_same\tc_cross\tc_rare\tmol_selfcopied\tmol_crosscopied\tmol_other_abundant", flush=True)
for t in sorted(ab):
    A = ab[t]; cc = cnt[t]; ms = mc = mo = 0
    for s, nmol in A.items():
        pc = per[t].get(s); tt = sum(pc.values()) if pc else 0
        if tt and pc["self"] >= 0.5 * tt:
            ms += nmol
        elif tt and pc["cross"] >= 0.5 * tt:
            mc += nmol
        else:
            mo += nmol
    print(f"{t}\t{sum(pop[t].values())}\t{len(A)}\t{cc['self']}\t{cc['same']}\t{cc['cross']}\t{cc['rare']}\t{ms}\t{mc}\t{mo}", flush=True)
print("done", flush=True)
