#!/usr/bin/env python3
"""Why the self-reaction and pair-based measures differ (step 1 of docs/mechanism_drift_null.md). usage: selfmech_diag.py REAL NEWMECH_RES

1. New abundant copying mechanisms per group by each measure at several thresholds (new = below the threshold in 0-500k).
2. For those at 1% found by pairs only: the highest self-reaction share they reach, and how many peak below 3% by pairs."""
import collections, glob, gzip, json, sys
import newmech as N
from selfmech_check import ev_at, spearman
A, B = sys.argv[1:3]
ctr = collections.Counter
load = lambda f: json.load(gzip.open(f, "rt"))
W = []
for f in sorted(glob.glob(A + "/*.json.gz")):
    r = load(f)
    b = [{k: x for k, x in s.items() if "nocopy" not in k} for s in N.shares(load(f"{B}/{r['name']}.json.gz"), N.merged, 5)]
    W.append((r["name"].split("_WORLD")[0], r["shares"], b, sum(r["copier_part"]) / len(r["copier_part"])))
G = sorted({w[0] for w in W})
new = lambda sh, th: {k for k, e in ev_at(sh, th).items() if e[1]}
print("worlds", len(W))
for th in (.01, .03, .05, .1):
    c, x, y, per = ctr(), ctr(), ctr(), []
    for g, a, b, _ in W:
        p, q = new(a, th), new(b, th)
        c["both"] += len(p & q)
        c["self only"] += len(p - q)
        c["pairs only"] += len(q - p)
        x[g] += len(p)
        y[g] += len(q)
        per.append((g, len(p), len(q)))
    n = ctr(w[0] for w in W)
    gr = lambda gs: round(spearman([x[g] / n[g] for g in gs], [y[g] / n[g] for g in gs]), 2)
    two = [g for g in G if "I2R1" in g or "I2R2" in g]
    print(f"\nthreshold {th:.0%}", dict(c), "rank correlation: worlds", round(spearman([p[1] for p in per], [p[2] for p in per]), 2), "groups", gr(G), "I2R1/I2R2 groups", gr(two))
    for name, gs in (("I2R1/I2R2", two), ("other", [g for g in G if g not in two])):
        s = [p for p in per if p[0] in gs]
        print(" ", name, "self", sum(p[1] for p in s), "pairs", sum(p[2] for p in s), "rank correlation over worlds", round(spearman([p[1] for p in s], [p[2] for p in s]), 2))
    print("  " + "; ".join(f"{g} {x[g]}/{y[g]}" for g in G), "(self/pairs)")
print("\npairs only at 1%: highest share by self-reaction")
for g in G:
    c, m = ctr(), ctr()
    for h, a, b, _ in W:
        if h == g:
            for k in new(b, .01) - new(a, .01):
                t = max(s.get(k, 0) for s in a)
                c["never" if not t else "<0.1%" if t < .001 else "0.1-1%" if t < .01 else ">=1% from the start"] += 1
                c["(peak by pairs < 3%)"] += max(s.get(k, 0) for s in b) < .03
                m[k] += 1
    cp = [w[3] for w in W if w[0] == g]
    print(g, f"copiers {sum(cp) / len(cp):.0%} of molecules", dict(c), m.most_common(3), sep=" | ")
