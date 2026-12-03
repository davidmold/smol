#!/usr/bin/env python3
"""cycle.py BIOPAPERDATA OUT.tsv : parasite share vs replicator complexity over time (CYCLE_PLAN.md)."""
import sys, rdata, numpy as np, random
from scipy.stats import spearmanr
base, out = sys.argv[1], sys.argv[2]
def series(rr):
    d = rdata.read_rda(f"{base}/rdata/run{rr}/rprops{rr:02d}.RData")["rundata"]
    rows = []
    for i, df in enumerate(d):
        t = 20000 * (i + 1)
        n = df["nobs"].astype(float).to_numpy()
        par = df["np_Parasite"].astype(bool).to_numpy(); hyp = df["np_Hypercycle"].astype(bool).to_numpy()
        sr = df["pp_SelfReplicator"].astype(bool).to_numpy()
        tot = n.sum()
        P = n[par].sum() / tot if tot else np.nan; H = n[hyp].sum() / tot if tot else np.nan
        ns = n[sr]
        L = (ns * df["actlen"].astype(float).to_numpy()[sr]).sum() / ns.sum() if ns.sum() else np.nan
        T = (ns * df["nsteps"].astype(float).to_numpy()[sr]).sum() / ns.sum() if ns.sum() else np.nan
        rows.append((t, P, H, L, T, tot, ns.sum()))
    return rows
def lagr(P, X, k):
    a = [P[t] - P[t - k] for t in range(k, len(P) - k)]; b = [X[t + k] - X[t] for t in range(k, len(P) - k)]
    m = [i for i in range(len(a)) if not (np.isnan(a[i]) or np.isnan(b[i]))]
    if len(m) < 8: return np.nan
    return spearmanr([a[i] for i in m], [b[i] for i in m]).correlation
S = {rr: series(rr) for rr in range(1, 9)}
with open(out, "w") as f:
    f.write("run\tstep\tP\tH\tL\tT\tnobs\tnobs_selfrep\n")
    for rr, rows in S.items():
        for r in rows: f.write(f"{rr}\t" + "\t".join(f"{v:.4g}" for v in r) + "\n")
rng = random.Random(1)
for name, col in (("L (replicator length)", 3), ("T (replicator reaction steps)", 4)):
    for k in (5, 2, 10):
        rs, null = [], []
        for rr, rows in S.items():
            P = [r[1] for r in rows]; X = [r[col] for r in rows]
            rs.append(lagr(P, X, k))
        nulls = []
        for _ in range(999):
            v = []
            for rr, rows in S.items():
                P = [r[1] for r in rows]; X = [r[col] for r in rows]; s = rng.randrange(1, len(X)); Xs = X[s:] + X[:s]
                v.append(lagr(P, Xs, k))
            nulls.append(np.nanmean(v))
        obs = np.nanmean(rs); pos = sum(1 for r in rs if r > 0)
        pg = (1 + sum(1 for x in nulls if x >= obs)) / 1000; pl = (1 + sum(1 for x in nulls if x <= obs)) / 1000
        tag = "" if k == 5 else "  (sensitivity)"
        print(f"{name}, lag {k*20}k: mean r = {obs:+.3f}  positive in {pos}/8  p(>)= {pg:.3f}  p(<)= {pl:.3f}  per run: " + " ".join(f"{r:+.2f}" for r in rs) + tag)
print()
for rr, rows in S.items():
    P = [r[1] for r in rows]; H = [r[2] for r in rows]
    low = [rows[i][0] for i in range(len(rows)) if P[i] < 0.05]
    print(f"run {rr}: parasitic share median {np.nanmedian(P):.2f} (min {np.nanmin(P):.2f}); snapshots with P < 5%: {len(low)}/100 {('first ' + str(low[0])) if low else ''}; hypercycle share median {np.nanmedian(H):.3f}, max {np.nanmax(H):.3f}")
