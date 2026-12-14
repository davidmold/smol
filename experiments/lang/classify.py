#!/usr/bin/env python3
"""Regime classification of every surviving world (matched generations, late window), with the
copy-role counts behind it. Copies of abundant (late A_w) species are credited to the active
species that made them: self, same family (normalized edit distance <= 0.25), other family,
non-abundant (rare) copier. Copy graph: Y -> X if Y made >= 5% of X's copies; largest strongly
connected component and reciprocal pairs.
Regimes (David, 13 Dec 2026: network is a third regime; thresholds mine, fixed before (a)/(b)):
  replicator  the most abundant late species is viable (as before);
  network     not replicator, exact-copy share of births >= 0.5, and >= 50% of the copies of
              abundant species made by an abundant species of another family;
  collapsed   every other world (inexact copying, or no species reaching the A_w threshold).
    classify.py CODE   (writes rows to stdout; ends with "done")"""
import sys, os, csv, collections
sys.path.insert(0, os.path.expanduser("~/smol-lang/tools"))
import lang_readouts as lr
from rapidfuzz.distance import Levenshtein

G = os.path.expanduser("~/gpuruns/lang/l2r3/gen"); L2 = os.path.expanduser("~/gpuruns/lang/l2")
c = sys.argv[1]; EDGE = 0.05


class All:
    def __contains__(self, x):
        return True


def scc_sizes(nodes, adj):
    index = {}; low = {}; on = set(); stack = []; out = []; i = 0
    for v in nodes:
        if v in index:
            continue
        work = [(v, iter(adj.get(v, ())))]; index[v] = low[v] = i; i += 1; stack.append(v); on.add(v)
        while work:
            u, it = work[-1]; nxt = next(it, None)
            if nxt is not None:
                if nxt not in index:
                    index[nxt] = low[nxt] = i; i += 1; stack.append(nxt); on.add(nxt); work.append((nxt, iter(adj.get(nxt, ()))))
                elif nxt in on:
                    low[u] = min(low[u], index[nxt])
            else:
                work.pop()
                if work:
                    low[work[-1][0]] = min(low[work[-1][0]], low[u])
                if low[u] == index[u]:
                    n = 0
                    while True:
                        w = stack.pop(); on.discard(w); n += 1
                        if w == u:
                            break
                    out.append(n)
    return out


W = lr.read_windows(f"{G}/{c}/windows.tsv")
print("lang\tworld\told_regime\tregime\tabundant\tself\tsame\tcross\trare\texact_share\tlargest_scc\trecip", flush=True)
for r in csv.DictReader(open(f"{G}/{c}/ab/ab.tsv"), delimiter="\t"):
    if r["status"] != "ok":
        continue
    k = r["world"]; b = W[k][1]; n = len(b) - 1; t0, t1 = b[n - 5], b[n]; d = f"{L2}/{c}/{k}"
    A, live, _ = lr.abundant_sets(d, b, seq=All())
    abund = set().union(*A[n - 5:n])
    ex = float(r["exact_share"])
    sh = dict(self=0.0, same=0.0, cross=0.0, rare=0.0); big = 0; recip = 0
    if abund:
        seq = {}
        for l in lr.op(d, "species.tsv"):
            f = l.rstrip("\n").split("\t")
            if int(f[0]) in abund:
                seq[int(f[0])] = f[4]
        cnt = collections.Counter(); by = collections.defaultdict(collections.Counter); dist = {}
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
            by[x][a] += k_
            if a == x:
                cnt["self"] += k_
            elif a not in abund:
                cnt["rare"] += k_
            else:
                if (a, x) not in dist:
                    dist[(a, x)] = Levenshtein.normalized_distance(seq[a], seq[x])
                cnt["same" if dist[(a, x)] <= lr.THRESH else "cross"] += k_
        tot = sum(cnt.values())
        if tot:
            sh = {kk: cnt[kk] / tot for kk in sh}
        adj = collections.defaultdict(set)
        for x, cc in by.items():
            s = sum(cc.values())
            for y, v in cc.items():
                if y in abund and v >= EDGE * s:
                    adj[y].add(x)
        recip = sum(1 for y in adj for x in adj[y] if x != y and y in adj.get(x, ()) and y < x)
        sz = [z for z in scc_sizes(list(abund), adj) if z >= 2]
        big = max(sz) if sz else 0
    if r["regime"] == "replicator":
        reg = "replicator"
    elif ex >= 0.5 and sh["cross"] >= 0.5:
        reg = "network"
    else:
        reg = "collapsed"
    print(f"{c}\t{k}\t{r['regime']}\t{reg}\t{len(abund)}\t{sh['self']:.3f}\t{sh['same']:.3f}\t{sh['cross']:.3f}\t{sh['rare']:.3f}\t{ex:.3f}\t{big}\t{recip}", flush=True)
print("done", flush=True)
