#!/usr/bin/env python3
"""ZPA Step 13 (Susan Stepney, 31 Dec 2026; exploratory): early warning of extinction from reaction signatures.

Redo of ZPA Step 5's extinction analysis (zpa5_predict.py, zpa5_designs_dist.py) on the orig founder's 40 POINTERS
2222 runs (t2b1), using reaction signatures instead of ZPA 5's hand-built design families, and ALL reactions.

Every triple (run, strand 1 species, strand 2 species, product) with an in vivo product is classified by the in vitro
re-run of its pair (zpa9_signatures.py, cache data/zpa9_invitro.pkl; both initiations; the class joins the
initiations that make the product, as in ZPA 10). Four classifications of the same reactions:
  fam5   ZPA 5's design family of the reaction's ZPA 5 action signature (zpa5_signature.family), now for all pairs
         (ZPA 5 itself classified only pairs with >= 100 products: 89.6% of products)
  prop   property signature (first and last schema)
  full   full signature (every schema)
  imark  where Î goes: "stays" (never leaves strand 1), "out" (ends on strand 2), "out-back" (leaves and returns)
Features at checkpoints T = 50k, 100k, 200k, 300k, 500k (the 50k product bin ending at T), for runs alive at T;
outcome = extinct by 2M:
  per classification: number of distinct classes in the bin; classes seen so far; Shannon diversity of the product
  mix; top class share; the product share of each class (classes with products in >= 3 alive runs at T); whether
  each class has been seen by T (classes seen in >= 3 and <= alive - 3 runs)
  plus ZPA 5's population features (data/zpa5_features.tsv: N, bound, richness, Shannon, dominant share, ...).
Tests as ZPA 5: AUC (P a random survivor's value exceeds a random doomed run's) and two-sided Mann-Whitney p, no
correction; zero-error threshold rules. A "warning marker" is a feature with p < 0.05 (asymptotic MW, for speed and
for the permutation null). Because there are many features, the count of markers is compared with a permutation null:
the survived/doomed labels of the runs alive at T are shuffled 1000 times and the markers counted each time.
Events (ZPA 5's bloom, die-off, takeover, extinction windows): class shares in the event window minus the pooled
shares of all runs in the same bins (time-matched baseline), per class: mean difference, events above baseline.
Writes data/zpa13_counts.pkl (cache), data/zpa13_warning.json.  Usage: zpa13_warning.py  (ends with "done")"""
import csv, json, os, pickle, sys
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy.stats import binomtest, mannwhitneyu

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa5_signature as G  # noqa: E402
import zpa9_text as TX  # noqa: E402

D = os.path.join(HERE, "data", "zpa5")
NB, BIN = 40, 50000
TS = [50000, 100000, 200000, 300000, 500000]
LEVELS = ["fam5", "prop", "full", "imark"]
NPERM = 1000


def imark_of(v):
    it = json.loads(v["itrail"]) if v.get("itrail") not in (None, "", "?") else []
    if not it:
        return "stays"
    return "out" if it[-1][1] == 0 else "out-back"


def counts():
    cache = os.path.join(HERE, "data", "zpa13_counts.pkl")
    if os.path.exists(cache):
        return pickle.load(open(cache, "rb"))
    seq = {(r["run"], r["id"]): r["seq"] for r in csv.DictReader(open(os.path.join(D, "orig_species.tsv")),
                                                                     delimiter="\t")}
    res = pickle.load(open(os.path.join(HERE, "data", "zpa9_invitro.pkl"), "rb"))
    print(f"{len(res)} pairs loaded", flush=True)
    fam = {}
    keys = {L: {} for L in LEVELS}
    per = {L: defaultdict(lambda: np.zeros((NB, 0))) for L in LEVELS}
    acc = {L: defaultdict(Counter) for L in LEVELS}              # (run, bin) -> class index -> products
    unsigned = defaultdict(Counter)
    total = Counter()
    for n, t in enumerate(csv.DictReader(open(os.path.join(D, "orig_triples.tsv")), delimiter="\t")):
        run = t["run"]
        bins = [tuple(map(int, x.split(":"))) for x in t["bins"].split(",") if x]
        A, B, P = seq[(run, t["side1"])], seq[(run, t["side0"])], seq[(run, t["product"])]
        out = res.get((A, B), {})
        hit = [v for ini, v in sorted(out.items()) if ini in ("A", "B") and P in v["prods"] and v["full"]]
        for b, c in bins:
            total[(run, b)] += c
        if not hit:
            for b, c in bins:
                unsigned[run][b] += c
            continue
        cls = {}
        for v in hit:
            if v["sig"] not in fam:
                fam[v["sig"]] = G.family(v["sig"])
        cls["fam5"] = " | ".join(sorted({fam[v["sig"]] for v in hit}))
        cls["prop"] = " | ".join(sorted({v["prop"] for v in hit}))
        cls["full"] = " | ".join(sorted({v["full"] for v in hit}))
        cls["imark"] = " | ".join(sorted({imark_of(v) for v in hit}))
        for L in LEVELS:
            k = keys[L].setdefault(cls[L], len(keys[L]))
            for b, c in bins:
                acc[L][(run, b)][k] += c
        if n % 200000 == 0:
            print(f"  triple {n}", flush=True)
    del res
    runs = sorted({r for r, _ in total})
    M = {}
    for L in LEVELS:
        a = np.zeros((len(runs), NB, len(keys[L])))
        for (r, b), c in acc[L].items():
            for k, v in c.items():
                a[runs.index(r), b, k] = v
        M[L] = a
    lab = {}
    for L in LEVELS:
        names = [None] * len(keys[L])
        for k, i in keys[L].items():
            if L in ("prop", "full"):
                names[i] = " | ".join(" ; ".join(TX.render(json.loads(p), "uni")[0]) for p in k.split(" | "))
            else:
                names[i] = k
        lab[L] = names
    data = dict(runs=runs, M=M, labels=lab,
                unsigned=np.array([[unsigned[r][b] for b in range(NB)] for r in runs]),
                total=np.array([[total[(r, b)] for b in range(NB)] for r in runs]))
    pickle.dump(data, open(cache, "wb"))
    return data


def shannon(x):
    s = x.sum()
    if s <= 0:
        return 0.0
    p = x[x > 0] / s
    return float(-(p * np.log(p)).sum())


def feature_table(C, ext):
    runs, M = C["runs"], C["M"]
    pop = pd.read_csv(os.path.join(HERE, "data", "zpa5_features.tsv"), sep="\t")
    popcols = ["N", "bound", "richness", "shannon", "dominant_share", "cv_N", "dieoffs", "prod_per_mol",
               "prod_per_pair"]
    out = {}
    for T in TS:
        b = T // BIN - 1
        alive = [i for i, r in enumerate(runs) if ext[r] is None or ext[r] > T]
        y = np.array([ext[runs[i]] is not None for i in alive])
        cols = {}
        for L in LEVELS:
            X = M[L][alive, b, :]                         # alive runs x classes, products in the bin
            S = M[L][alive, :b + 1, :].sum(axis=1)        # products so far
            tot = X.sum(axis=1, keepdims=True).clip(min=1)
            cols[f"{L}: distinct classes in bin"] = (X > 0).sum(axis=1)
            cols[f"{L}: classes seen so far"] = (S > 0).sum(axis=1)
            cols[f"{L}: Shannon of class mix"] = np.array([shannon(x) for x in X])
            cols[f"{L}: top class share"] = X.max(axis=1) / tot[:, 0]
            sh = X / tot
            for k in range(X.shape[1]):
                if (X[:, k] > 0).sum() >= 3:
                    cols[f"{L} share: {C['labels'][L][k]}"] = sh[:, k]
                seen = (S[:, k] > 0)
                if 3 <= seen.sum() <= len(alive) - 3:
                    cols[f"{L} seen by T: {C['labels'][L][k]}"] = seen.astype(float)
        un = C["unsigned"][alive, b] / C["total"][alive, b].clip(min=1)
        cols["unsigned share"] = un
        P = pop[pop["T"] == T].set_index("run")
        for c in popcols:
            if c in P:
                cols[f"population: {c}"] = np.array([P.loc[runs[i], c] for i in alive], dtype=float)
        df = pd.DataFrame(cols)
        df = df.loc[:, df.std() > 0]
        out[T] = (df, y, [runs[i] for i in alive])
    return out


def group(name):
    return name.split(":")[0].split(" ")[0]


def tests(df, y, rng):
    X = df.values.astype(float)
    s, d = X[~y], X[y]
    u = mannwhitneyu(s, d, axis=0, method="asymptotic")
    auc = u.statistic / (len(s) * len(d))
    groups = sorted({group(c) for c in df.columns})
    gi = {g: np.array([group(c) == g for c in df.columns]) for g in groups}
    obs = {g: int((u.pvalue[gi[g]] < 0.05).sum()) for g in groups}
    null = {g: [] for g in groups}
    for _ in range(NPERM):
        yp = rng.permutation(y)
        up = mannwhitneyu(X[~yp], X[yp], axis=0, method="asymptotic")
        for g in groups:
            null[g].append(int((up.pvalue[gi[g]] < 0.05).sum()))
    marks = {g: dict(features=int(gi[g].sum()), markers=obs[g], null_mean=float(np.mean(null[g])),
                     p_count=float(np.mean([n >= obs[g] for n in null[g]]))) for g in groups}
    feats = []
    for j, c in enumerate(df.columns):
        v = X[:, j]
        ex = mannwhitneyu(v[~y], v[y], method="exact" if len(np.unique(v)) == len(v) else "asymptotic")
        lo, hi = v[~y].min(), v[~y].max()
        nec = max(((">=", lo, int((v[y] < lo).sum())), ("<=", hi, int((v[y] > hi).sum()))), key=lambda t: t[2])
        feats.append(dict(feature=c, group=group(c), auc=float(auc[j]), p=float(ex.pvalue),
                          surv_median=float(np.median(v[~y])), doom_median=float(np.median(v[y])),
                          necessary=[nec[0], float(nec[1]), nec[2]]))
    feats.sort(key=lambda f: f["p"])
    return marks, feats


def events(C, ext):
    runs, M = C["runs"], C["M"]
    ev = pd.read_csv(os.path.join(D, "orig_events.tsv"), sep="\t")
    res = {}
    for L in LEVELS:
        diffs = defaultdict(lambda: defaultdict(list))
        for e in ev.itertuples():
            if e.run not in runs:
                continue
            b0, b1 = e.w0 // BIN, min(e.w1 // BIN, NB - 1)
            pool = M[L][:, b0:b1 + 1, :].sum(axis=(0, 1))
            win = M[L][runs.index(e.run), b0:b1 + 1, :].sum(axis=0)
            if win.sum() == 0 or pool.sum() == 0:
                continue
            dd = win / win.sum() - pool / pool.sum()
            for k in np.nonzero((win > 0) | (pool > 0))[0]:
                diffs[e.kind][int(k)].append(float(dd[k]))
        out = {}
        for kind, ks in diffs.items():
            n = max(len(v) for v in ks.values())
            rows = []
            for k, v in ks.items():
                v = v + [0.0] * (n - len(v))
                pos = sum(x > 0 for x in v)
                neg = sum(x < 0 for x in v)
                p = binomtest(pos, pos + neg).pvalue if pos + neg else 1.0
                rows.append(dict(cls=C["labels"][L][k], mean=float(np.mean(v)), above=pos, below=neg, n=n, p=float(p)))
            rows.sort(key=lambda r: -abs(r["mean"]))
            out[kind] = dict(n=n, top=rows[:12], signif=sum(r["p"] < 0.05 for r in rows), classes=len(rows))
        res[L] = out
    return res


if __name__ == "__main__":
    C = counts()
    ru = pd.read_csv(os.path.join(D, "orig_runs.tsv"), sep="\t")
    ext = {r.run: (None if pd.isna(r.extinct) or int(r.extinct) >= 2000000 else int(r.extinct)) for r in ru.itertuples()}
    print(f"{len(C['runs'])} runs, {sum(v is not None for v in ext.values())} extinct; classes:",
          {L: C["M"][L].shape[2] for L in LEVELS}, f"; unsigned share {C['unsigned'].sum() / C['total'].sum():.4%}",
          flush=True)
    rng = np.random.default_rng(13)
    F = feature_table(C, ext)
    res = dict(checkpoints=[], events=None,
               classes={L: C["M"][L].shape[2] for L in LEVELS},
               unsigned_share=float(C["unsigned"].sum() / C["total"].sum()))
    for T, (df, y, alive) in F.items():
        marks, feats = tests(df, y, rng)
        res["checkpoints"].append(dict(T=T, alive=len(alive), doomed=int(y.sum()), marks=marks, feats=feats[:60],
                                       all_feats=len(feats)))
        print(f"T={T}: alive {len(alive)}, doomed {int(y.sum())}, features {len(feats)}", flush=True)
        for g, m in marks.items():
            print(f"   {g:12s} {m['features']:5d} features, {m['markers']:3d} markers (null mean {m['null_mean']:.1f}, "
                  f"P(>= obs) {m['p_count']:.3f})", flush=True)
        for f in feats[:10]:
            print(f"     p {f['p']:.2g} AUC {f['auc']:.2f} {f['feature'][:110]} | surv {f['surv_median']:.3g} "
                  f"doom {f['doom_median']:.3g} | nec {f['necessary'][0]}{f['necessary'][1]:.3g} excl "
                  f"{f['necessary'][2]}", flush=True)
    res["events"] = events(C, ext)
    for L, ks in res["events"].items():
        for kind, q in ks.items():
            print(f"  events {L:6s} {kind:10s} n {q['n']:3d}: {q['signif']}/{q['classes']} classes p<0.05; top "
                  + "; ".join(f"{r['cls'][:50]} {r['mean']:+.3f} ({r['above']}/{r['n']})" for r in q["top"][:3]),
                  flush=True)
    json.dump(res, open(os.path.join(HERE, "data", "zpa13_warning.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
