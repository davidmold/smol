#!/usr/bin/env python3
"""Per no-replicator world: classify placed copies of abundant species by copier: self, same family
(abundant copier within normalized edit distance 0.25 of the copied), other family (abundant copier
further than 0.25), non-abundant copier. World kind: fragmented (no abundant species), small
(< 200 abundant species), network (>= 200).
    xfam.py CODE"""
import sys, os, csv, collections, statistics as st
sys.path.insert(0, os.path.expanduser("~/smol-lang/tools"))
import lang_readouts as lr
from rapidfuzz.distance import Levenshtein

G = os.path.expanduser("~/gpuruns/lang/l2r3/gen"); L2 = os.path.expanduser("~/gpuruns/lang/l2")
c = sys.argv[1]


class All:
    def __contains__(self, x):
        return True


W = lr.read_windows(f"{G}/{c}/windows.tsv")
for r in csv.DictReader(open(f"{G}/{c}/ab/ab.tsv"), delimiter="\t"):
    if r["status"] != "ok" or r["regime"] != "no-replicator":
        continue
    k = r["world"]; b = W[k][1]; n = len(b) - 1; t0, t1 = b[n - 5], b[n]; d = f"{L2}/{c}/{k}"
    A, live, _ = lr.abundant_sets(d, b, seq=All())
    abund = set().union(*A[n - 5:n])
    if not abund:
        print(f"{c}\t{k}\tfragmented\t0\t-\t-\t-\t-\t{r['exact_share']}", flush=True); continue
    seq = {}
    for l in lr.op(d, "species.tsv"):
        f = l.rstrip("\n").split("\t")
        if int(f[0]) in abund:
            seq[int(f[0])] = f[4]
    cnt = collections.Counter(); dist = {}
    for l in lr.op(d, "copies.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) < 7 or not f[0].isdigit():
            continue
        t = int(f[0])
        if t <= t0:
            continue
        if t > t1:
            break
        a, x, k_ = int(f[1]), int(f[3]), int(f[6])
        if k_ <= 0 or x not in abund:
            continue
        if a == x:
            cnt["self"] += k_
        elif a not in abund:
            cnt["rare"] += k_
        else:
            if (a, x) not in dist:
                dist[(a, x)] = Levenshtein.normalized_distance(seq[a], seq[x])
            cnt["same" if dist[(a, x)] <= lr.THRESH else "cross"] += k_
    tot = sum(cnt.values()) or 1
    kind = "network" if len(abund) >= 200 else "small"
    print(f"{c}\t{k}\t{kind}\t{len(abund)}\t{cnt['self'] / tot:.3f}\t{cnt['same'] / tot:.3f}\t{cnt['cross'] / tot:.3f}\t{cnt['rare'] / tot:.3f}\t{r['exact_share']}", flush=True)
print("done", flush=True)
