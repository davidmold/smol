#!/usr/bin/env python3
"""ZPA Step 16 (Susan Stepney, 1 Jan 2027; exploratory): histogram of the number of schemas in a full signature, over
all 679 full-signature classes of the orig 2222 reactions (ZPA 14 joint keys, data/zpa14_joint.pkl). A full signature
has one schema per state: the initial one plus one after each copy or cleave. A joined class (its two initiations make
the product differently) has two full signatures; it is counted once, by its longer form, and shown in its own colour.
Right panel: the same, weighted by the class's share of in vivo products.
Writes zpa16/schemas_hist.png and data/zpa16_hist.json.  Usage: zpa16_hist.py  (ends with "done")"""
import json, os, pickle
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "zpa16")
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
C1, C2 = "#257de0", "#f47230"

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    C = pickle.load(open(os.path.join(HERE, "data", "zpa14_joint.pkl"), "rb"))
    share = C["M"].sum(axis=(0, 1))
    share = share / share.sum()
    cls = {}
    for k, s in zip(C["keys"], share):            # full-signature class = k[1]; several keys (Î) may share it
        cls[k[1]] = cls.get(k[1], 0.0) + s
    rows = []
    for f, s in cls.items():
        forms = [len(json.loads(p)) for p in f.split(" | ")]
        rows.append(dict(n=max(forms), forms=forms, joined=len(forms) > 1, share=float(s)))
    n_single = Counter(r["n"] for r in rows if not r["joined"])
    n_joined = Counter(r["n"] for r in rows if r["joined"])
    w_single = Counter()
    w_joined = Counter()
    for r in rows:
        (w_joined if r["joined"] else w_single)[r["n"]] += r["share"]
    xs = np.arange(min(r["n"] for r in rows), max(r["n"] for r in rows) + 1)
    # bins: one per count up to 8, then roughly log-spaced (the tail reaches two thousand schemas)
    edges = [2, 3, 4, 5, 6, 7, 8, 9, 13, 21, 41, 101, 201, 501, 1001, 2501]
    names = [str(e) if b - e == 1 else f"{e}–{b - 1}" for e, b in zip(edges, edges[1:])]
    def binned(cn):
        return np.array([sum(v for x, v in cn.items() if e <= x < b) for e, b in zip(edges, edges[1:])], float)
    pos = np.arange(len(names))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5))
    for ax, s1, s2, yl, scale in ((a1, n_single, n_joined, "full-signature classes", 1),
                                  (a2, w_single, w_joined, "share of in vivo products (%), log scale", 100)):
        y1, y2 = binned(s1) * scale, binned(s2) * scale
        ax.bar(pos, y1, color=C1, width=0.85, label="one full signature")
        ax.bar(pos, y2, bottom=y1, color=C2, width=0.85, label="joined (two initiations; longer form)")
        ax.set_xticks(pos, names, rotation=45, ha="right", fontsize=8)
        ax.set_xlabel("schemas in the full signature")
        ax.set_ylabel(yl)
        ax.grid(axis="y", color=GRID, lw=0.7)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        if scale == 1:
            for x, t in zip(pos, y1 + y2):
                if t:
                    ax.text(x, t, f"{int(t)}", ha="center", va="bottom", fontsize=7.5, color=INK2)
        else:
            ax.set_yscale("log")
            ax.set_ylim(1e-6, 200)
    a1.set_title(f"orig 2222: schemas per full signature ({len(rows)} classes)", loc="left", color=INK, fontsize=10)
    a2.set_title("the same, weighted by products", loc="left", color=INK, fontsize=10)
    a1.legend(frameon=False, fontsize=8.5)
    fig.text(0.01, 0.01, "Exploratory. A full signature has one schema for the initial state and one after each copy "
             "or cleave. zpa16_hist.py", fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(OUT, "schemas_hist.png"), dpi=150)
    ns = np.array([r["n"] for r in rows])
    wsum = sum(r["share"] for r in rows)
    summ = dict(classes=len(rows), joined=sum(r["joined"] for r in rows),
                counts={int(x): int(n_single[x] + n_joined[x]) for x in xs},
                product_share={int(x): float(w_single[x] + w_joined[x]) for x in xs},
                median=float(np.median(ns)), mean=float(ns.mean()), max=int(ns.max()),
                mean_weighted=float(sum(r["n"] * r["share"] for r in rows) / wsum))
    json.dump(summ, open(os.path.join(HERE, "data", "zpa16_hist.json"), "w"), indent=1)
    print(json.dumps(summ))
    print("done")
