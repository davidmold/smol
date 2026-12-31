#!/usr/bin/env python3
"""ZPA Step 10 (Susan Stepney, 31 Dec 2026; exploratory): property-signature plots of all orig 2222 reactions.
  1. unique property signatures per 50k-step bin, one line per run (40 runs);
  2. 40 small stacked plots, one per run: products per bin made by reactions of each property signature (the
     analogue of Stepney & Hickinbotham 2024, Artificial Life 30(3), figure 5, with property signatures in place of
     species and products in place of individuals).
Signatures are those of zpa9_signatures.py (every pair with an in vivo product re-run in vitro, both initiations;
a triple's class joins the initiations that make its product). Time resolution is the 50k-step bin of the extracted
orig data (data/zpa5/orig_triples.tsv), 40 bins over 2M steps.
Writes data/zpa10_counts.json, zpa10/unique_per_run.png, zpa10/stacked_runs.png.  Usage: zpa10_plots.py  (ends "done")"""
import csv, json, os, pickle, sys
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa9_text as TX  # noqa: E402

D = os.path.join(HERE, "data", "zpa5")
NB, BIN = 40, 50000
OUT = os.path.join(HERE, "zpa10")
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
OTHER = "#c9c9c9"


def counts():
    cache = os.path.join(HERE, "data", "zpa10_counts.json")
    if os.path.exists(cache):
        return json.load(open(cache))
    seq = {(r["run"], r["id"]): r["seq"] for r in csv.DictReader(open(os.path.join(D, "orig_species.tsv")),
                                                                     delimiter="\t")}
    res = pickle.load(open(os.path.join(HERE, "data", "zpa9_invitro.pkl"), "rb"))
    print(f"{len(res)} pairs loaded", flush=True)
    keys, idx = [], {}
    per = defaultdict(lambda: defaultdict(Counter))      # run -> bin -> key index -> products
    unsigned = defaultdict(Counter)
    for t in csv.DictReader(open(os.path.join(D, "orig_triples.tsv")), delimiter="\t"):
        run = t["run"]
        bins = [tuple(map(int, x.split(":"))) for x in t["bins"].split(",") if x]
        A, B, P = seq[(run, t["side1"])], seq[(run, t["side0"])], seq[(run, t["product"])]
        out = res.get((A, B), {})
        hit = [v for ini, v in sorted(out.items()) if ini in ("A", "B") and P in v["prods"] and v["full"]]
        if not hit:
            for b, c in bins:
                unsigned[run][b] += c
            continue
        k = " | ".join(sorted({v["prop"] for v in hit}))
        if k not in idx:
            idx[k] = len(keys)
            keys.append(k)
        for b, c in bins:
            per[run][b][idx[k]] += c
    labels = [" | ".join(TX.render(json.loads(p), "uni")[1] for p in k.split(" | ")) for k in keys]
    data = dict(labels=labels, runs={r: {str(b): dict(c) for b, c in bd.items()} for r, bd in per.items()},
                unsigned={r: dict(c) for r, c in unsigned.items()})
    json.dump(data, open(cache, "w"), ensure_ascii=False)
    return json.load(open(cache))


def style(ax):
    ax.grid(axis="y", color=GRID, lw=0.7)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#bbbbbb")
    ax.tick_params(colors=INK2, labelsize=7)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    d = counts()
    labels, R = d["labels"], d["runs"]
    runs = sorted(R)
    x = [(b * BIN + BIN / 2) / 1e6 for b in range(NB)]
    # ---- plot 1
    plt.rcParams.update({"font.size": 10})
    fig, ax = plt.subplots(figsize=(9, 5.2))
    col = {"W1": SERIES[0], "W3": SERIES[1]}
    summary = {}
    for r in runs:
        ys = [sum(1 for v in R[r].get(str(b), {}).values() if v > 0) for b in range(NB)]
        last = max([b for b in range(NB) if ys[b] > 0], default=-1)
        xs, ys2 = x[:last + 1], ys[:last + 1]
        ax.plot(xs, ys2, color=col[r[:2]], lw=1.1, alpha=0.75)
        if last < NB - 1:
            ax.plot(xs[-1:], ys2[-1:], "o", ms=3.5, color=col[r[:2]], mec="white", mew=0.6)
        summary[r] = dict(unique=ys, last_bin=last)
    ax.set_xlabel("time step (millions); bins of 50k steps")
    ax.set_ylabel("unique property signatures in the bin")
    ax.set_title("orig 2222: unique property signatures per run (40 runs)", loc="left", color=INK)
    ax.set_ylim(0, None)
    ax.legend(handles=[plt.Line2D([], [], color=col["W1"], lw=2), plt.Line2D([], [], color=col["W3"], lw=2),
                       plt.Line2D([], [], color=INK2, lw=0, marker="o", ms=4)],
              labels=["WORLD1 runs (W1_01–20)", "WORLD3 runs (W3_01–20)", "last bin before extinction"],
              frameon=False, loc="upper right", fontsize=8.5)
    style(ax)
    ax.tick_params(labelsize=9)
    fig.text(0.01, 0.01, "Exploratory. All reactions with an in vivo product, re-run in vitro (zpa9_signatures.py); "
             "zpa10_plots.py", fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(OUT, "unique_per_run.png"), dpi=150)
    plt.close(fig)
    # ---- plot 2
    tot = Counter()
    for r in runs:
        for bd in R[r].values():
            for k, v in bd.items():
                tot[int(k)] += v
    top = [k for k, _ in tot.most_common(len(SERIES))]
    fig, axes = plt.subplots(8, 5, figsize=(13, 15.5), sharex=True)
    for i, r in enumerate(runs):
        ax = axes[i % 8][i // 8] if False else axes.flat[i]
        keys = sorted({int(k) for bd in R[r].values() for k in bd}, key=lambda k: -tot[k])
        order = [k for k in top if k in keys] + [k for k in keys if k not in top]
        base = [0.0] * NB
        for k in order:
            ys = [R[r].get(str(b), {}).get(str(k), 0) / 1000 for b in range(NB)]
            if not any(ys):
                continue
            top_ = [a + y for a, y in zip(base, ys)]
            c = SERIES[top.index(k)] if k in top else OTHER
            ax.fill_between(x, base, top_, step="mid", color=c, lw=0.25 if k not in top else 0,
                            edgecolor="white" if k not in top else None)
            base = top_
        ax.set_title(f"{r}  ({len(keys)} signatures)", fontsize=8, color=INK, loc="left")
        ax.set_ylim(0, None)
        style(ax)
    for ax in axes[-1]:
        ax.set_xlabel("time step (M)", fontsize=8, color=INK2)
    for row in axes:
        row[0].set_ylabel("products (thousands)", fontsize=7.5, color=INK2)
    handles = [Patch(fc=SERIES[j], ec="none") for j in range(len(top))] + [Patch(fc=OTHER, ec="white")]
    import re
    sup = lambda t: re.sub(r"\^\{([\d,]+)\}", lambda m: "˒".join(x.translate(TX.SUP) for x in m[1].split(",")), t)  # noqa: E731
    names = [sup(labels[k]) for k in top] + ["all other property signatures (thin bands, one per signature)"]
    fig.legend(handles, names, loc="upper center", ncol=2, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.995))
    fig.suptitle("orig 2222: products per 50k-step bin by property signature, one panel per run "
                 "(colours: the 8 commonest signatures overall)", y=0.935, fontsize=11, color=INK, x=0.02, ha="left")
    fig.text(0.01, 0.004, "Exploratory. Analogue of Stepney & Hickinbotham 2024 (Artificial Life 30(3)) fig. 5, with property "
             "signatures for species and products for individuals; y-scales differ between panels. zpa10_plots.py",
             fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.01, 1, 0.925))
    fig.savefig(os.path.join(OUT, "stacked_runs.png"), dpi=130)
    plt.close(fig)
    json.dump(dict(top=[dict(label=labels[k], products=tot[k]) for k in top], runs=summary,
                   signatures_per_run={r: len({k for bd in R[r].values() for k in bd}) for r in runs},
                   unsigned=sum(sum(c.values()) for c in d["unsigned"].values())),
              open(os.path.join(HERE, "data", "zpa10_summary.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
