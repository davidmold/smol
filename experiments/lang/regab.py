#!/usr/bin/env python3
"""(a) and (b) by the three regimes (replicator / network / collapsed; classify.py) at matched
generations (l2r3, point-mutation null for (a)). Per language and regime: n, medians of real, null
and per-world real minus null, worlds above the null, Wilcoxon real vs null.
    regab.py REGIME_DIR L2R3_DIR"""
import csv, os, sys, glob, statistics as st
from scipy.stats import wilcoxon

RD, AB = sys.argv[1:3]
CODES = ["1010", "1111", "2010", "1021", "1120", "2000", "2100", "2001"]
reg = {}
for p in glob.glob(os.path.join(RD, "*.tsv")):
    for l in open(p):
        f = l.rstrip("\n").split("\t")
        if len(f) > 4 and f[0] != "lang":
            reg[(f[0], f[1])] = f[3]


def f(x):
    return float(x) if x not in ("", None) else None


def wx(a, b):
    try:
        return wilcoxon(a, b).pvalue if len(a) >= 5 else float("nan")
    except ValueError:
        return float("nan")


print("regime split (surviving worlds): replicator / network / collapsed")
for c in CODES:
    rows = [r for r in csv.DictReader(open(os.path.join(AB, "gen", c, "ab", "ab.tsv")), delimiter="\t") if r["status"] == "ok"]
    cnt = {g: sum(reg.get((c, r["world"])) == g for r in rows) for g in ("replicator", "network", "collapsed")}
    miss = sum((c, r["world"]) not in reg for r in rows)
    print(f"  {c}: {cnt['replicator']}/{cnt['network']}/{cnt['collapsed']}" + (f" (unclassified {miss})" if miss else ""))
for g in ("network", "replicator", "collapsed"):
    print(f"\n=== {g} worlds: median real / null / diff, worlds above null, Wilcoxon real vs null ===")
    for c in CODES:
        rows = [r for r in csv.DictReader(open(os.path.join(AB, "gen", c, "ab", "ab.tsv")), delimiter="\t")
                if r["status"] == "ok" and reg.get((c, r["world"])) == g]
        if not rows:
            continue
        out = []
        for key in ("a_all", "a_her", "b_all", "b_her"):
            pr = [(f(r[key]), f(r[key + "_null"])) for r in rows if f(r[key]) is not None and f(r[key + "_null"]) is not None]
            if not pr:
                out.append(f"{key} -"); continue
            dd = [a - b for a, b in pr]
            out.append(f"{key} {st.median(a for a, _ in pr):.1f}/{st.median(b for _, b in pr):.1f}/{st.median(dd):+.1f} "
                       f"{sum(x > 0 for x in dd)}/{len(dd)} p{wx([a for a, _ in pr], [b for _, b in pr]):.2g}")
        print(f"  {c} n={len(rows):2} | " + " | ".join(out))
