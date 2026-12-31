#!/usr/bin/env python3
"""ZPA Step 13 follow-up (Susan Stepney, 31 Dec 2026; exploratory, post hoc): from the cached class counts of
zpa13_warning.py (data/zpa13_counts.pkl).

(a) Events, with a fairer test than ZPA 5's difference from the pooled share: for each event and class, the
    percentile of the event run's class share (over the event window's bins) among all runs with products in the same
    bins (ties count half). Under no association the mean percentile is 0.5; one-sample t-test over the events of a
    kind. Classes tested: with products in >= 5 event windows of that kind.
(b) The copy-off variants that ZPA 5 lumps into one family "copyoff": share per run at each checkpoint, and in the
    last 50k bin before extinction against the survivors in the same bin.
(c) Î leaving strand 1 by 50k; regrow and retail ever made (ZPA 5: only in survivors).
Writes data/zpa13_followup.json.  Usage: zpa13_followup.py  (ends with "done")"""
import json, os, pickle, sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, ttest_1samp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
D = os.path.join(HERE, "data", "zpa5")
BIN, NB = 50000, 40
TS = [50000, 100000, 200000, 300000, 500000]
VARIANTS = {   # property signature -> short name (all in ZPA 5's family "copyoff" except where shown)
    "A , B ; A¹ , B , B¹": "copy-off after scanning all of A",
    "A , B ; A , B , B¹": "plain copy-off",
    "A₁+A₂+A₃ , B ; A₁+A₂¹+A₃ , B , B¹": "copy-off after scanning part of A",
    "A₁+A₂ , B ; A₁¹+A₂ , B , B¹": "copy-off after scanning the front of A",
    "A₁+A₂ , B ; A₁+A₂¹ , B , B¹": "copy-off after scanning the back of A",
}


def pct(x, others):
    if not len(others):
        return None
    return float(((others < x).sum() + 0.5 * (others == x).sum()) / len(others))


if __name__ == "__main__":
    C = pickle.load(open(os.path.join(HERE, "data", "zpa13_counts.pkl"), "rb"))
    runs, M, lab = C["runs"], C["M"], C["labels"]
    ru = pd.read_csv(os.path.join(D, "orig_runs.tsv"), sep="\t")
    ext = {r.run: (None if pd.isna(r.extinct) or int(r.extinct) >= 2000000 else int(r.extinct)) for r in ru.itertuples()}
    ev = pd.read_csv(os.path.join(D, "orig_events.tsv"), sep="\t")
    out = dict(events={}, variants={}, other={})
    # (a)
    for L in ("fam5", "prop", "imark"):
        out["events"][L] = {}
        for kind in ("bloom", "die-off", "takeover", "extinction"):
            E = ev[ev.kind == kind]
            per = {}
            for e in E.itertuples():
                b0, b1 = e.w0 // BIN, min(e.w1 // BIN, NB - 1)
                W = M[L][:, b0:b1 + 1, :].sum(axis=1)          # runs x classes
                tot = W.sum(axis=1)
                ok = tot > 0
                i = runs.index(e.run)
                if not ok[i]:
                    continue
                S = W[ok] / tot[ok, None]
                me = W[i] / tot[i]
                oth = [j for j in range(ok.sum()) if np.nonzero(ok)[0][j] != i]
                for k in range(W.shape[1]):
                    if W[:, k].sum() == 0:
                        continue
                    per.setdefault(k, []).append((pct(me[k], S[oth, k]), me[k] > 0))
            rows = []
            for k, v in per.items():
                if sum(h for _, h in v) < 5:
                    continue
                q = np.array([p for p, _ in v if p is not None])
                t = ttest_1samp(q, 0.5)
                rows.append(dict(cls=lab[L][k], mean_pct=float(q.mean()), n=len(q), with_class=int(sum(h for _, h in v)),
                                 p=float(t.pvalue)))
            rows.sort(key=lambda r: r["p"])
            out["events"][L][kind] = dict(tested=len(rows), signif=sum(r["p"] < 0.05 for r in rows), top=rows[:10])
            print(f"events {L:5s} {kind:10s}: {sum(r['p'] < 0.05 for r in rows)}/{len(rows)} classes p<0.05 | "
                  + "; ".join(f"{r['cls'][:45]} pct {r['mean_pct']:.2f} p {r['p']:.2g}" for r in rows[:4]), flush=True)
    # (b)
    idx = {name: lab["prop"].index(s) for s, name in VARIANTS.items() if s in lab["prop"]}
    tot = M["prop"].sum(axis=2)
    for name, k in idx.items():
        rec = dict(signature=[s for s, n in VARIANTS.items() if n == name][0],
                   overall_share=float(M["prop"][:, :, k].sum() / tot.sum()), checkpoints=[], last_bin=None)
        for T in TS:
            b = T // BIN - 1
            alive = [i for i, r in enumerate(runs) if ext[r] is None or ext[r] > T]
            y = np.array([ext[runs[i]] is not None for i in alive])
            v = np.array([M["prop"][i, b, k] / max(tot[i, b], 1) for i in alive])
            u = mannwhitneyu(v[~y], v[y], method="asymptotic")
            rec["checkpoints"].append(dict(T=T, alive=len(alive), doomed=int(y.sum()),
                                           auc=float(u.statistic / ((~y).sum() * y.sum())), p=float(u.pvalue),
                                           surv_median=float(np.median(v[~y])), doom_median=float(np.median(v[y]))))
        # the last full bin before extinction, against the survivors in the same bin
        q = []
        for r, e in ext.items():
            if e is None:
                continue
            b = e // BIN - 1
            if b < 0:
                continue
            i = runs.index(r)
            x = M["prop"][i, b, k] / max(tot[i, b], 1)
            s = np.array([M["prop"][j, b, k] / max(tot[j, b], 1) for j, rr in enumerate(runs) if ext[rr] is None])
            q.append(pct(x, s))
        t = ttest_1samp(q, 0.5)
        rec["last_bin"] = dict(n=len(q), mean_pct=float(np.mean(q)), p=float(t.pvalue))
        out["variants"][name] = rec
        print(f"{name:40s} overall {rec['overall_share']:.1%} | " + " ".join(
            f"T{c['T'] // 1000}k AUC {c['auc']:.2f} p {c['p']:.2g} (s {c['surv_median']:.3f} d {c['doom_median']:.3f})"
            for c in rec["checkpoints"]) + f" | last bin pct {rec['last_bin']['mean_pct']:.2f} p {rec['last_bin']['p']:.2g}",
              flush=True)
    # (c)
    b = 0
    alive = [i for i, r in enumerate(runs) if ext[r] is None or ext[r] > 50000]
    iout = [lab["imark"].index(c) for c in lab["imark"] if c != "stays"]
    S50 = M["imark"][:, :1, :].sum(axis=1)
    has = {runs[i]: bool(S50[i, iout].sum() > 0) for i in alive}
    a = sum(has[r] and ext[r] is None for r in has); bb = sum(ext[r] is None for r in has)
    c = sum(has[r] and ext[r] is not None for r in has); d = sum(ext[r] is not None for r in has)
    out["other"]["i_out_by_50k"] = dict(survivors=f"{a}/{bb}", doomed=f"{c}/{d}",
                                        fisher_p=float(fisher_exact([[a, bb - a], [c, d - c]])[1]))
    print("Î out of strand 1 by 50k:", out["other"]["i_out_by_50k"], flush=True)
    for fam in ("regrow", "retail"):
        ks = [j for j, c in enumerate(lab["fam5"]) if fam in c]
        ever = {r: bool(M["fam5"][i][:, ks].sum() > 0) for i, r in enumerate(runs)}
        first = {r: int(np.nonzero(M["fam5"][i][:, ks].sum(axis=1))[0][0]) for i, r in enumerate(runs) if ever[r]}
        out["other"][fam] = dict(survivors=sum(ever[r] for r in runs if ext[r] is None),
                                 doomed=sum(ever[r] for r in runs if ext[r] is not None),
                                 first_bins={r: first[r] for r in first})
        print(fam, "ever made: survivors", out["other"][fam]["survivors"], "/12, doomed", out["other"][fam]["doomed"],
              "/28; first bins", first, flush=True)
    json.dump(out, open(os.path.join(HERE, "data", "zpa13_followup.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
