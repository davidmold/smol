#!/usr/bin/env python3
"""Per world, over the null's calibration window (t0, t1] = [b_{n-7}, b_{n-6}] of the gen windows:
  - point-mutation check: placed copy products (copies.tsv, placed column) 1-2 edits from the nearer
    parent, per placed product (observed), against 2 x MUTATE x L of the nearer parent (expected);
  - born in place: new species born in the window with no product row from their parent pair in their
    birth block (World::release re-reading a changed reactant); share of all new species born in the
    window, and the fraction of them later placed as a product (copied), by the end of the run.
    mutcheck.py CODE NWORLDS"""
import sys, os, csv, collections, statistics as st
sys.path.insert(0, os.path.expanduser("~/smol-lang/tools"))
import lang_readouts as lr
from rapidfuzz.distance import Levenshtein

G = os.path.expanduser("~/gpuruns/lang/l2r2/gen"); L2 = os.path.expanduser("~/gpuruns/lang/l2")
c, nw = sys.argv[1], int(sys.argv[2])
W = lr.read_windows(f"{G}/{c}/windows.tsv")
oks = [r["world"] for r in csv.DictReader(open(f"{G}/{c}/ab/ab.tsv"), delimiter="\t") if r["status"] == "ok"][:nw]
for k in oks:
    b = W[k][1]; n = len(b) - 1; t0, t1 = b[n - 7], b[n - 6]; d = f"{L2}/{c}/{k}"
    mut = float(lr.conf(d)["MUTATE"])
    sp = {}
    for l in lr.op(d, "species.tsv"):
        f = l.rstrip("\n").split("\t"); sp[int(f[0])] = (int(f[1]), int(f[2]), int(f[3]), f[4])
    born = {s for s, v in sp.items() if t0 < v[0] <= t1}
    birthrow = set(); copied_later = set()
    P = M12 = E0 = M3 = 0; expect = 0.0; dist = {}
    for l in lr.op(d, "copies.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) < 7 or not f[0].isdigit():
            continue
        t = int(f[0]); a, q, p, placed = int(f[1]), int(f[2]), int(f[3]), int(f[6])
        if p in born:
            v = sp[p]
            if t == (v[0] + 999) // 1000 * 1000 and (a, q) == (v[1], v[2]):
                birthrow.add(p)
            elif placed > 0 and t > v[0]:
                copied_later.add(p)
        if t0 < t <= t1 and placed > 0:
            key = (a, q, p)
            if key not in dist:
                sa, sq, s = sp[a][3], sp[q][3], sp[p][3]
                da, dq = Levenshtein.distance(s, sa), Levenshtein.distance(s, sq)
                dist[key] = (min(da, dq), len(sa) if da <= dq else len(sq))
            e, L = dist[key]
            P += placed; expect += placed * 2 * mut * L
            if e == 0: E0 += placed
            elif e <= 2: M12 += placed
            else: M3 += placed
    inplace = [s for s in born if s not in birthrow]
    cl = sum(s in copied_later for s in inplace)
    print(f"{c}\t{k}\tplaced {P}\texact {E0 / P:.4f}\tedits1-2 {M12 / P:.4f}\tedits3+ {M3 / P:.4f}\texpected {expect / P:.4f}"
          f"\tratio {M12 / expect if expect else float('nan'):.2f}\tnew_species {len(born)}\tin_place {len(inplace) / max(1, len(born)):.3f}"
          f"\tin_place_copied {cl / max(1, len(inplace)):.3f}\tproduct_born_copied_again {sum(s in copied_later for s in birthrow) / max(1, len(birthrow)):.3f}", flush=True)
