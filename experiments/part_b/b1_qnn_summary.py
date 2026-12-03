#!/usr/bin/env python3
"""b1_qnn_summary.py STAGE1DIR -> QNN by arm: over 0.1-2M for runs alive at 2M, and over 2-10M for
the 10M subset alive at 10M (the first 100k window is left out: every species starts from 0, so it
scores the seeding, not evolution). Medians, ranges, and Mann-Whitney U tests between arms."""
import sys, os, glob, statistics as st
from scipy.stats import mannwhitneyu
O = sys.argv[1]
def total(run, a, b):
    rows = [l.split("\t") for l in open(f"{run}/qnn.tsv") if l[0].isdigit()]
    return sum(float(r[1]) for r in rows if a < int(r[0]) <= b), max(int(r[0]) for r in rows)
def alive(run, until):
    out = open(f"{run}/out.txt").read()
    ext = [int(l.split()[-1]) for l in out.splitlines() if l.startswith("EXTINCT at step")]
    return not ext or ext[0] > until
long_ = {l.strip().split("/")[-2] + "/" + l.strip().split("/")[-1] for l in open(f"{O}/long_jobs.txt")}
for label, a, b, sel in (("0.1-2M, runs alive at 2M", 100000, 2000000, lambda r: alive(r, 2000000)),
                         ("2-10M, 10M subset alive at 10M", 2000000, 10000000,
                          lambda r: "/".join(r.split("/")[-2:]) in long_ and alive(r, 10000000))):
    print(f"== QNN {label} (sampled every 1000 steps)")
    vals = {}
    for arm in ("base", "energy", "b1"):
        v = []
        for r in sorted(glob.glob(f"{O}/{arm}/s*")):
            if os.path.exists(f"{r}/qnn.tsv") and sel(r):
                q, last = total(r, a, b)
                if last >= b:
                    v.append(q)
        vals[arm] = v
        if v:
            print(f"   {arm:<7} n={len(v):<3} median {st.median(v):.3f}  range {min(v):.3f}-{max(v):.3f}")
    for x, y in (("energy", "base"), ("b1", "base"), ("b1", "energy")):
        if len(vals[x]) >= 3 and len(vals[y]) >= 3:
            p = mannwhitneyu(vals[x], vals[y], alternative="two-sided").pvalue
            print(f"   {x} vs {y}: Mann-Whitney p = {p:.3g}")
