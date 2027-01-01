#!/usr/bin/env python3
"""ZPA Step 17 (Susan Stepney, 1 Jan 2027; exploratory): five metrics on reactions, and on 4-tuples of reactions
(A ⋗ B, B ⋗ A, A ⋗ A, B ⋗ B), evaluated for spread, discreteness, class structure at every M3 level, and metric
properties; with a 2-D projection (SMACOF MDS) of the classes at every level in every metric.

Metrics, each on one representation, each scaled to [0, 1]:
  D1 structure   Gower distance on the structural features of the signature (M3's fates of A and B, scan extent,
                 copy or release; Jaccard on the set of product kinds; range-scaled log counts of products, copy
                 generation, schemas, subunits of A and B, copies, cleaves, execution steps)
  D2 signature   normalised edit distance between full signatures, as token sequences (subunit with index and copy
                 path, strand and schema separators)
  D3 plan        normalised edit distance between the ZymePlan action stages, as atomic actions with places
                 abstracted to strand, copy generation and edge (W->A0.end, R->B0.start, copy->B0.end, F->B1.start,
                 cleave)
  D4 trace       normalised edit distance between the executed opcode sequences (smol-react step trace, capped at
                 3000 steps)
  D5 strings     normalised compression distance (zlib) between the reactions' strings, before and after
Normalised edit distance = edit distance / length of the longer sequence.
4-tuples: the mean of the four component distances; a reaction that does not happen ("none") is at distance 0 from
another "none" and 1 from anything else.
Criteria: spread (CV, IQR, pairs near the median), discreteness (distinct values, commonest value's share, entropy),
classes (AUC: the chance that a random within-class pair is closer than a random between-class pair; and the mean
between / within ratio) at L2-L6, property and full; triangle-inequality violations on 200,000 random triples;
distinct full signatures at distance 0; Spearman correlation between metrics; time.
Writes data/zpa17_metrics.json and zpa17/*.png.  Usage: zpa17_metrics.py  (ends with "done")"""
import json, os, pickle, sys, time, zlib
from collections import Counter
from multiprocessing import Pool, get_context

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from rapidfuzz.distance import Levenshtein as LV  # noqa: E402
from rapidfuzz.process import cdist  # noqa: E402
from scipy.stats import rankdata, spearmanr  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from zpa15_classes import LEVELS  # noqa: E402

OUT = os.path.join(HERE, "zpa17")
METRICS = ["D1 structure", "D2 signature", "D3 plan", "D4 trace", "D5 strings"]
LVS = [lv for lv, _ in LEVELS if lv != "L1"]
LVNAME = dict(LEVELS)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
OTHER, INK, INK2, GRID = "#b5b5b5", "#191919", "#666666", "#e6e6e6"
rng = np.random.default_rng(17)


# ------------------------------------------------------------------ representations -> strings
def encode(seqs):
    """Token sequences -> strings over private-use characters (one character per distinct token)."""
    tab = {}
    out = []
    for s in seqs:
        out.append("".join(chr(0xE000 + tab.setdefault(t, len(tab))) if len(tab) < 6000 else "?" for t in s))
    return out


def sig_tokens(path):
    t = []
    for k, row in enumerate(path):
        if k:
            t.append("/")
        for j, strand in enumerate(row):
            if j:
                t.append(",")
            t.extend(f"{a[0]}:{a[1]}:{'.'.join(map(str, a[2]))}" for a in strand) if strand else t.append("⊥")
    return t


def edit_matrix(strs):
    D = cdist(strs, strs, scorer=LV.normalized_distance, dtype=np.float64, workers=10)
    np.fill_diagonal(D, 0)
    return D


def gower(feats):
    n = len(feats)
    parts = []
    for c in ("out", "fA", "fB", "scan"):
        v = np.array([f[c] for f in feats])
        parts.append((v[:, None] != v[None, :]).astype(float))
    ks = [frozenset(map(tuple, f["kinds"])) for f in feats]
    allk = sorted(set().union(*ks))
    X = np.array([[k in s for k in allk] for s in ks], dtype=float)
    inter = X @ X.T
    uni = X.sum(1)[:, None] + X.sum(1)[None, :] - inter
    parts.append(np.where(uni > 0, 1 - inter / np.maximum(uni, 1), 0.0))
    for c in ("nprod", "gen", "nsch", "nA", "nB", "nwr", "ncut", "steps"):
        v = np.log1p(np.array([f[c] for f in feats], dtype=float))
        r = v.max() - v.min()
        parts.append(np.abs(v[:, None] - v[None, :]) / (r if r > 0 else 1))
    return np.mean(parts, axis=0)


_TX, _CS = [], []


def _ncd_row(i):
    x = _TX[i]
    row = np.zeros(len(_TX))
    for j in range(i + 1, len(_TX)):
        cxy = len(zlib.compress((x + "\n" + _TX[j]).encode(), 9))
        row[j] = (cxy - min(_CS[i], _CS[j])) / max(_CS[i], _CS[j])
    return i, row


def _init(tx, cs):
    global _TX, _CS
    _TX, _CS = tx, cs


def ncd_matrix(texts):
    cs = [len(zlib.compress(t.encode(), 9)) for t in texts]
    D = np.zeros((len(texts), len(texts)))
    # spawned workers get only the strings: forked ones would each end up copying the parent's whole heap
    with get_context("spawn").Pool(10, initializer=_init, initargs=(texts, cs)) as pool:
        for i, row in pool.imap_unordered(_ncd_row, range(len(texts)), chunksize=8):
            D[i] = row
    D = np.triu(D, 1)
    return np.clip(D + D.T, 0, None)


def matrices(reps):
    """reps: list of reaction dicts -> {metric: (N x N matrix, seconds)}."""
    out = {}
    t = time.time()
    out["D1 structure"] = (gower([r["feat"] for r in reps]), time.time() - t)
    t = time.time()
    out["D2 signature"] = (edit_matrix(encode([sig_tokens(r["path"]) for r in reps])), time.time() - t)
    t = time.time()
    out["D3 plan"] = (edit_matrix(encode([r["plan"] for r in reps])), time.time() - t)
    t = time.time()
    out["D4 trace"] = (edit_matrix([r["ops"] for r in reps]), time.time() - t)
    t = time.time()
    out["D5 strings"] = (ncd_matrix([r["text"] for r in reps]), time.time() - t)
    return out


def tuple_matrices(tuples):
    n = len(tuples)
    acc = {m: np.zeros((n, n)) for m in METRICS}
    secs = Counter()
    for j in range(4):
        el = [t["elems"][j] for t in tuples]
        have = [i for i, e in enumerate(el) if e is not None]
        sub = matrices([el[i] for i in have])
        mask = np.array([e is not None for e in el])
        for m in METRICS:
            D = np.where(mask[:, None] & mask[None, :], 0.0, np.where(~mask[:, None] & ~mask[None, :], 0.0, 1.0))
            D[np.ix_(have, have)] = sub[m][0]
            acc[m] += D / 4
            secs[m] += sub[m][1]
        print(f"  tuple element {j + 1}/4: {len(have)} reactions", flush=True)
    return {m: (acc[m], secs[m]) for m in METRICS}


# ------------------------------------------------------------------ evaluation
def evaluate(D, labels, fulls):
    n = len(D)
    iu = np.triu_indices(n, 1)
    v = D[iu]
    q = np.percentile(v, [5, 25, 50, 75, 95])
    vals, cnt = np.unique(np.round(v, 9), return_counts=True)
    p = cnt / cnt.sum()
    res = dict(pairs=int(len(v)), mean=float(v.mean()), sd=float(v.std()), cv=float(v.std() / v.mean()) if v.mean() else 0,
               q=[float(x) for x in q], iqr=float(q[3] - q[1]),
               near_median=float(np.mean(np.abs(v - q[2]) <= 0.05)),
               distinct=int(len(vals)), top_value=float(vals[cnt.argmax()]), top_share=float(p.max()),
               entropy_bits=float(-(p * np.log2(p)).sum()), zero_share=float(np.mean(v == 0)))
    r = rankdata(v)
    res["classes"] = {}
    for lv in LVS:
        ids = {}
        lab = np.array([ids.setdefault(str(l[lv]), len(ids)) for l in labels])   # ids: a label can be megabytes
        same = lab[iu[0]] == lab[iu[1]]
        nw, nb = int(same.sum()), int((~same).sum())
        if nw == 0 or nb == 0:
            res["classes"][lv] = dict(within=nw, between=nb)
            continue
        auc = (r[~same].sum() - nb * (nb + 1) / 2) / (nb * nw)      # P(between > within), ties half
        res["classes"][lv] = dict(within=nw, between=nb, auc=float(auc),
                                  ratio=float(v[~same].mean() / v[same].mean()) if v[same].mean() > 0 else None,
                                  within_mean=float(v[same].mean()), between_mean=float(v[~same].mean()))
    i, j, k = (rng.integers(0, n, 200000) for _ in range(3))
    ok = (i != j) & (j != k) & (i != k)
    i, j, k = i[ok], j[ok], k[ok]
    res["triangle_violations"] = float(np.mean(D[i, k] > D[i, j] + D[j, k] + 1e-9))
    ids = {}
    fu = np.array([ids.setdefault(f, len(ids)) for f in fulls])
    diff = fu[iu[0]] != fu[iu[1]]
    res["zero_distinct"] = float(np.mean(v[diff] == 0)) if diff.any() else 0.0
    return res, v


def smacof(Dc, iters=300, seed=0):
    n = len(Dc)
    if n < 3:
        return np.zeros((n, 2)), 0.0
    J = np.eye(n) - 1 / n
    B = -0.5 * J @ (Dc ** 2) @ J
    w, V = np.linalg.eigh(B)
    X = V[:, -2:] * np.sqrt(np.maximum(w[-2:], 1e-12))
    for _ in range(iters):
        d = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
        with np.errstate(divide="ignore", invalid="ignore"):
            Bm = np.where(d > 0, -Dc / d, 0.0)
        np.fill_diagonal(Bm, 0)
        np.fill_diagonal(Bm, -Bm.sum(1))
        X = Bm @ X / n
    d = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
    iu = np.triu_indices(n, 1)
    stress = float(np.sqrt(((d[iu] - Dc[iu]) ** 2).sum() / max((Dc[iu] ** 2).sum(), 1e-12)))
    return X, stress


def class_matrix(D, lab):
    cl = sorted(set(lab))
    ix = {c: i for i, c in enumerate(cl)}
    P = np.zeros((len(lab), len(cl)))
    for j, c in enumerate(lab):
        P[j, ix[c]] = 1
    S = P.T @ D @ P
    nn = P.sum(0)
    W = np.outer(nn, nn) - np.diag(nn)                         # pairs between classes, and distinct pairs within
    Dc = S / np.maximum(W, 1)
    np.fill_diagonal(Dc, 0)
    return cl, Dc, nn


def projection_figure(name, Ms, labels, weight, colour_of, legend, fname, title):
    stresses = {}
    fig, axes = plt.subplots(2, 4, figsize=(17, 8.6))
    for ax, lv in zip(axes.flat, LVS):
        lab = [str(l[lv]) for l in labels]
        cl, Dc, nn = class_matrix(Ms, lab)
        X, st = smacof(Dc)
        stresses[lv] = st
        first = {}
        for j, c in enumerate(lab):
            first.setdefault(c, j)
        wt = np.array([sum(weight[j] for j, c2 in enumerate(lab) if c2 == c) for c in cl]) if lv in ("L2", "L3") else \
            np.array([weight[first[c]] * nn[k] for k, c in enumerate(cl)])
        sz = 8 + 220 * np.sqrt(wt / wt.max())
        cols = [colour_of(labels[first[c]]) for c in cl]
        order = np.argsort(-sz)
        ax.scatter(X[order, 0], X[order, 1], s=sz[order], c=[cols[o] for o in order], alpha=0.75, edgecolors="white",
                   linewidths=0.4)
        ax.set_title(f"{lv} {LVNAME[lv]} ({len(cl)} classes; stress {st:.2f})", fontsize=8.5, loc="left", color=INK)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color("#cccccc")
        ax.set_aspect("equal", adjustable="datalim")
    ax = axes.flat[-1]
    ax.axis("off")
    ax.legend(handles=[plt.Line2D([], [], lw=0, marker="o", ms=8, color=c) for c, _ in legend],
              labels=[t for _, t in legend], loc="center left", frameon=False, fontsize=7.5)
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, color=INK)
    fig.text(0.01, 0.005, "Exploratory. Classes placed by SMACOF MDS on the mean distance between their members; area ∝ "
             "weight; stress-1 under each title (0 = exact). zpa17_metrics.py", fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    fig.savefig(os.path.join(OUT, fname), dpi=120)
    plt.close(fig)
    return stresses


def hist_figure(vals, fname, title):
    fig, axes = plt.subplots(1, 5, figsize=(17, 3.4))
    for ax, m in zip(axes, METRICS):
        ax.hist(vals[m], bins=100, range=(0, max(1.0, vals[m].max())), color=SERIES[0])
        ax.set_title(m, fontsize=9, loc="left", color=INK)
        ax.set_yscale("log")
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlabel("distance", fontsize=8)
    axes[0].set_ylabel("pairs (log scale)", fontsize=8)
    fig.suptitle(title, x=0.01, ha="left", fontsize=10.5, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(os.path.join(OUT, fname), dpi=120)
    plt.close(fig)


def auc_figure(res, fname, title):
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for k, m in enumerate(METRICS):
        ys = [res[m]["classes"][lv].get("auc", np.nan) for lv in LVS]
        ax.plot(range(len(LVS)), ys, "o-", color=SERIES[k], label=m, lw=1.6)
    ax.axhline(0.5, color=INK2, lw=0.8, ls=":")
    ax.set_xticks(range(len(LVS)), LVS)
    ax.set_ylabel("AUC: within-class pair closer than between-class")
    ax.set_ylim(0.3, 1.0)
    ax.grid(axis="y", color=GRID)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, ncol=2)
    ax.set_title(title, loc="left", fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, fname), dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    Dd = pickle.load(open(os.path.join(HERE, "data", "zpa17_data.pkl"), "rb"))
    S, T = Dd["singles"], Dd["tuples"]
    result = {}
    for kind, items in (("reactions", S), ("tuples", T)):
        print(f"== {kind}: {len(items)}", flush=True)
        mats = matrices(items) if kind == "reactions" else tuple_matrices(items)
        if kind == "reactions":
            labels = [r["labels"] for r in items]
            fulls = [json.dumps(r["path"]) for r in items]
            weight = [r["share"] for r in items]
        else:
            labels = [{lv: tuple(str(e["labels"][lv]) if e else "none" for e in t["elems"]) for lv in LVS} for t in items]
            fulls = [str(l["F"]) for l in labels]
            weight = [1.0] * len(items)
        res, vals = {}, {}
        for m in METRICS:
            res[m], vals[m] = evaluate(mats[m][0], labels, fulls)
            res[m]["seconds"] = mats[m][1]
            print(f"  {m}: cv {res[m]['cv']:.2f} distinct {res[m]['distinct']} "
                  f"AUC {[round(res[m]['classes'][lv].get('auc', float('nan')), 2) for lv in LVS]}", flush=True)
        sub = rng.choice(len(vals[METRICS[0]]), size=min(200000, len(vals[METRICS[0]])), replace=False)
        corr = {f"{a} ~ {b}": float(spearmanr(vals[a][sub], vals[b][sub]).statistic)
                for i, a in enumerate(METRICS) for b in METRICS[i + 1:]}
        # colours: by L3 class (reactions) or by the tuple's L2 pattern
        if kind == "reactions":
            key = lambda l: l["L3"]  # noqa: E731
        else:
            key = lambda l: " / ".join(l["L2"])  # noqa: E731
        tally = Counter()
        for l, w in zip(labels, weight):
            tally[key(l)] += w
        top = [c for c, _ in tally.most_common(len(SERIES))]
        colour_of = lambda l: SERIES[top.index(key(l))] if key(l) in top else OTHER  # noqa: E731
        legend = [(SERIES[k], (c if kind == "reactions" else "A⋗B / B⋗A / A⋗A / B⋗B: " + c)[:70]) for k, c in enumerate(top)] + \
                 [(OTHER, "other")]
        stress = {}
        for m in METRICS:
            stress[m] = projection_figure(m, mats[m][0], labels, weight, colour_of, legend,
                                          f"{kind}_{m.split()[0]}.png",
                                          f"orig 2222 {kind}: classes at each M3 level in metric {m}"
                                          + (" (colour: L3 class; area: share of in vivo products)" if kind == "reactions"
                                             else " (colour: the tuple's L2 pattern; area: number of tuples)"))
        hist_figure(vals, f"{kind}_hist.png", f"orig 2222 {kind}: distribution of pairwise distances, each metric "
                    f"({len(items)} {kind}; {len(vals[METRICS[0]]):,} pairs)")
        auc_figure(res, f"{kind}_auc.png", f"orig 2222 {kind}: class structure at each M3 level")
        result[kind] = dict(n=len(items), metrics=res, correlation=corr, stress=stress,
                            hist={m: np.histogram(vals[m], bins=50, range=(0, 1))[0].tolist() for m in METRICS})
    json.dump(result, open(os.path.join(HERE, "data", "zpa17_metrics.json"), "w"), indent=1)
    print("done")
