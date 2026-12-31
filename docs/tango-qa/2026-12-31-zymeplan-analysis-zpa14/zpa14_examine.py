#!/usr/bin/env python3
"""ZPA Step 14 (exploratory, post hoc): what the few separating partitions distinguish. From data/zpa14_joint.pkl.
  - Hellinger PERMANOVA contributions per class (between-group squared difference of mean sqrt-shares) at the
    checkpoint where a partition separates best;
  - for selected levels, per-class medians in survivors and doomed runs, AUC and MW p, and the last-bin-before-
    extinction percentile among the survivors in the same bin (as ZPA 13).
Writes data/zpa14_examine.json.  Usage: zpa14_examine.py  (ends with "done")"""
import json, os, pickle, sys
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, ttest_1samp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa14_pool as Z  # noqa: E402
import zpa9_text as TX  # noqa: E402
import zpa14_m3 as M3  # noqa: E402

C = pickle.load(open(os.path.join(HERE, "data", "zpa14_joint.pkl"), "rb"))
runs, keys, J = C["runs"], C["keys"], C["M"]
ru = pd.read_csv(os.path.join(HERE, "data", "zpa5", "orig_runs.tsv"), sep="\t")
ext = {r.run: (None if pd.isna(r.extinct) or int(r.extinct) >= 2000000 else int(r.extinct)) for r in ru.itertuples()}
uni = lambda pj: " | ".join(" ; ".join(TX.render(json.loads(p), "uni")[0]) for p in pj.split(" | "))  # noqa: E731
LEVELS = {
    "where Î goes": lambda k: k[2],
    "copy or release (M1 L2)": lambda k: Z.joined(k[0], lambda s: Z.M1(s, 2)),
    "fate of A (M2 L2)": lambda k: Z.joined(k[0], lambda s: Z.M2(s, 2)),
    "fate of A and B (M2 L3)": lambda k: Z.joined(k[0], lambda s: Z.M2(s, 3)),
    "property signature": lambda k: uni(k[0]),
    "copy and scan L4 (M3)": lambda k: M3.joined(k[0], 4),
}


def table(name, f, T):
    lab = [f(k) for k in keys]
    Mk, cl = Z.aggregate(J, lab)
    tot = Mk.sum(axis=2)
    b = T // 50000 - 1
    alive = [i for i, r in enumerate(runs) if ext[r] is None or ext[r] > T]
    y = np.array([ext[runs[i]] is not None for i in alive])
    X = Mk[alive, b, :] / tot[alive, b, None].clip(min=1)
    H = np.sqrt(X)
    contrib = (H[~y].mean(0) - H[y].mean(0)) ** 2
    rows = []
    surv = [j for j, r in enumerate(runs) if ext[r] is None]
    for k in np.argsort(-contrib)[:12]:
        v = X[:, k]
        u = mannwhitneyu(v[~y], v[y], method="asymptotic") if v.std() > 0 else None
        q = []
        for r, e in ext.items():
            if e is None or e // 50000 - 1 < 0:
                continue
            bb, i = e // 50000 - 1, runs.index(r)
            x = Mk[i, bb, k] / max(tot[i, bb], 1)
            s = Mk[surv, bb, k] / tot[surv, bb].clip(min=1)
            q.append(((s < x).sum() + 0.5 * (s == x).sum()) / len(s))
        t = ttest_1samp(q, 0.5)
        rows.append(dict(cls=cl[k], contrib=float(contrib[k] / contrib.sum()), surv_median=float(np.median(v[~y])),
                         doom_median=float(np.median(v[y])), surv_mean=float(v[~y].mean()), doom_mean=float(v[y].mean()),
                         surv_with=int((v[~y] > 0).sum()), doom_with=int((v[y] > 0).sum()),
                         auc=float(u.statistic / ((~y).sum() * y.sum())) if u else 0.5, p=float(u.pvalue) if u else 1.0,
                         last_pct=float(np.mean(q)), last_p=float(t.pvalue)))
    return dict(level=name, T=T, alive=len(alive), doomed=int(y.sum()), survivors=int((~y).sum()), rows=rows)


out = []
for name, T in [("where Î goes", 50000), ("copy or release (M1 L2)", 300000), ("copy or release (M1 L2)", 50000),
                ("fate of A (M2 L2)", 300000), ("fate of A and B (M2 L3)", 300000), ("property signature", 300000), ("copy and scan L4 (M3)", 300000)]:
    t = table(name, LEVELS[name], T)
    out.append(t)
    print(f"== {name} at {T // 1000}k ({t['alive']} alive: {t['survivors']} survivors, {t['doomed']} doomed)")
    for r in t["rows"][:8]:
        print(f"   {r['contrib']:.0%} {r['cls'][:70]:70s} surv mean {r['surv_mean']:.4f} ({r['surv_with']}) doom mean "
              f"{r['doom_mean']:.4f} ({r['doom_with']}) AUC {r['auc']:.2f} p {r['p']:.2g} | last-bin pct {r['last_pct']:.2f} "
              f"p {r['last_p']:.2g}")
json.dump(out, open(os.path.join(HERE, "data", "zpa14_examine.json"), "w"), ensure_ascii=False, indent=1)
print("done")
