#!/usr/bin/env python3
"""switchconf_summary.py TRACE_FLOW.tsv -> runs that switch per arm, and the plan's Fisher test."""
import sys, csv, collections
from scipy.stats import fisher_exact
per = collections.defaultdict(list)
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    per[(r["q"], r["run"])].append((int(r["step"]), float(r["switches"]) > 0))
def count(lo):
    out = {}
    for arm in ("q000", "q100"):
        runs = {k[1]: [sw for st, sw in v if lo <= st <= 2000000] for k, v in per.items() if k[0] == arm}
        traced = {k: v for k, v in runs.items() if v}
        out[arm] = (sum(1 for v in traced.values() if any(v)), len(traced), 25 - len(traced),
                    sum(sum(v) for v in traced.values()), sum(len(v) for v in traced.values()))
    return out
for lo, tag in ((200000, "200k-2M (the test)"), (1000000, "1M-2M (reported)")):
    c = count(lo); a, b = c["q000"], c["q100"]
    p = fisher_exact([[a[0], a[1] - a[0]], [b[0], b[1] - b[0]]], alternative="greater")[1]
    print(f"{tag}: q0 {a[0]}/{a[1]} runs switch ({a[2]} untraced), q1 {b[0]}/{b[1]} ({b[2]} untraced); "
          f"one-sided Fisher p = {p:.4f}; switching checkpoints q0 {a[3]}/{a[4]}, q1 {b[3]}/{b[4]}")
