#!/usr/bin/env python3
"""When does the two-family structure form, and does it persist? Per 50k bin of one world:
abundant species at the bin's end (>= 1% and 20 molecules, popdy sample), families among them
(single-linkage at 0.25, families.cluster), share of abundant molecules in the top two families,
and the copies of abundant species placed during the bin by copier: self / same family / other
family / rare. Also, per bin, the top two families' leading member (id, length, first 12 symbols).
"Two-family structure" in a bin: top two families hold >= 50% of abundant molecules and >= 50% of
copies are cross-family.
    track.py CODE WORLD   (ends with "done")"""
import sys, os, collections
sys.path.insert(0, os.path.expanduser("~/smol-lang/tools"))
import lang_readouts as lr
from families import cluster
from rapidfuzz.distance import Levenshtein

L2 = os.path.expanduser("~/gpuruns/lang/l2"); BIN = 50000
c, k = sys.argv[1], sys.argv[2]; d = f"{L2}/{c}/{k}"
# abundance at each bin end
pop = collections.defaultdict(dict)
for l in lr.op(d, "popdy001.dat"):
    p = l.split(",")
    if len(p) < 3:
        continue
    t = int(p[0])
    if t % BIN == 0:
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
# copies per bin, credited by copier
cnt = collections.defaultdict(collections.Counter); dist = {}
for l in lr.op(d, "copies.tsv"):
    f = l.rstrip("\n").split("\t")
    if len(f) < 7 or not f[0].isdigit():
        continue
    t = int(f[0]); a, x, k_ = int(f[1]), int(f[3]), int(f[6])
    be = -(-t // BIN) * BIN
    A = ab.get(be)
    if k_ <= 0 or not A or x not in A:
        continue
    if a == x:
        cnt[be]["self"] += k_
    elif a not in A:
        cnt[be]["rare"] += k_
    else:
        if (a, x) not in dist:
            dist[(a, x)] = Levenshtein.normalized_distance(seq[a], seq[x])
        cnt[be]["same" if dist[(a, x)] <= lr.THRESH else "cross"] += k_
print("bin_end\tabundant\tfamilies\ttop2_share\tself\tsame\tcross\trare\ttwo_family\tfam1\tfam2", flush=True)
for t in sorted(ab):
    A = ab[t]
    if not A:
        print(f"{t}\t0\t0\t0\t\t\t\t\t0\t\t", flush=True); continue
    fam = cluster(sorted(A), seq, lr.THRESH)
    fsum = collections.Counter(); lead = {}
    for s, g in fam.items():
        fsum[g] += A[s]
        if g not in lead or A[s] > A[lead[g]]:
            lead[g] = s
    tot = sum(A.values()); top = fsum.most_common(2)
    t2 = sum(v for _, v in top) / tot
    cc = cnt[t]; ct = sum(cc.values()) or 1
    two = int(t2 >= 0.5 and cc["cross"] / ct >= 0.5)
    lab = [f"s{lead[g]}/{len(seq[lead[g]])}/{seq[lead[g]][:12]}" for g, _ in top] + [""] * 2
    print(f"{t}\t{len(A)}\t{len(fsum)}\t{t2:.2f}\t{cc['self'] / ct:.2f}\t{cc['same'] / ct:.2f}\t{cc['cross'] / ct:.2f}\t{cc['rare'] / ct:.2f}\t{two}\t{lab[0]}\t{lab[1]}", flush=True)
print("done", flush=True)
