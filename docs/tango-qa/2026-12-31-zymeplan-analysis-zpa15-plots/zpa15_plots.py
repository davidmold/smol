#!/usr/bin/env python3
"""ZPA Step 15, more plots (Susan Stepney, 31 Dec 2026, 21:02 UTC; exploratory): the ZPA 10 plots redone for every
level of the M3 pooling ("level N signatures": L1 binds ... L6 + number of products, property, full signature).
For each level:
  1. unique level-N signatures per 50k-step bin, one line per run (40 orig 2222 runs);
  2. 40 small stacked plots, one per run: products per bin made by reactions of each level-N signature.
Counts: data/zpa14_joint.pkl (every triple with an in vivo product; joined over the initiations that make it), summed
over the level's classes. Writes zpa15p/unique_<lv>.png, zpa15p/stacked_<lv>.png, data/zpa15_plots.json.
Usage: zpa15_plots.py  (ends with "done")"""
import json, os, pickle, re, sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa9_text as TX  # noqa: E402
from zpa15_classes import LEVELS, label  # noqa: E402
from zpa10_plots import style, INK, INK2, SERIES, OTHER, NB, BIN  # noqa: E402

OUT = os.path.join(HERE, "zpa15p")
sup = lambda t: re.sub(r"\^\{([\d,]+)\}", lambda m: "˒".join(x.translate(TX.SUP) for x in m[1].split(",")), t)  # noqa: E731


def nice(lv, lab):
    if lv == "P":
        return sup(" | ".join(TX.render(json.loads(p), "uni")[1] for p in lab.split(" | ")))
    if lv == "F":
        return sup(" | ".join(" ; ".join(TX.render(json.loads(p), "uni")[0]) for p in lab.split(" | ")))
    return lab


def short(s, n=95):
    return s if len(s) <= n else s[:n - 1] + "…"


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    C = pickle.load(open(os.path.join(HERE, "data", "zpa14_joint.pkl"), "rb"))
    runs, keys, J = C["runs"], C["keys"], C["M"]
    x = [(b * BIN + BIN / 2) / 1e6 for b in range(NB)]
    col = {"W1": SERIES[0], "W3": SERIES[1]}
    summ = {}
    for lv, lname in LEVELS:
        labs = [label(lv, k) for k in keys]
        cl = sorted(set(labs))
        ix = {c: i for i, c in enumerate(cl)}
        P = np.zeros((len(keys), len(cl)))
        for j, c in enumerate(labs):
            P[j, ix[c]] = 1
        M = J @ P                                    # runs x bins x classes
        title = f"level {lv[1]} signatures ({lname})" if lv.startswith("L") else f"{lname}s"
        # ---- plot 1
        fig, ax = plt.subplots(figsize=(9, 5.2))
        uniq = (M > 0).sum(axis=2)
        rs = {}
        for i, r in enumerate(runs):
            ys = uniq[i]
            last = max([b for b in range(NB) if ys[b] > 0], default=-1)
            ax.plot(x[:last + 1], ys[:last + 1], color=col[r[:2]], lw=1.1, alpha=0.75)
            if last < NB - 1:
                ax.plot(x[last:last + 1], ys[last:last + 1], "o", ms=3.5, color=col[r[:2]], mec="white", mew=0.6)
            rs[r] = dict(unique=[int(v) for v in ys], last_bin=last, total=int((M[i].sum(axis=0) > 0).sum()))
        ax.set_xlabel("time step (millions); bins of 50k steps")
        ax.set_ylabel(f"unique {'level ' + lv[1] if lv.startswith('L') else lname} signatures in the bin")
        ax.set_title(f"orig 2222: unique {title} per run (40 runs; {len(cl)} classes in all)", loc="left",
                     color=INK, fontsize=10)
        ax.set_ylim(0, max(1.5, uniq.max() * 1.08))
        ax.legend(handles=[plt.Line2D([], [], color=col["W1"], lw=2), plt.Line2D([], [], color=col["W3"], lw=2),
                           plt.Line2D([], [], color=INK2, lw=0, marker="o", ms=4)],
                  labels=["WORLD1 runs (W1_01–20)", "WORLD3 runs (W3_01–20)", "last bin before extinction"],
                  frameon=False, loc="upper right", fontsize=8.5)
        style(ax)
        ax.tick_params(labelsize=9)
        fig.text(0.01, 0.01, "Exploratory. M3 copy-and-scan pooling (zpa14_m3.py) of all reactions with an in vivo "
                 "product; zpa15_plots.py", fontsize=7.5, color=INK2)
        fig.tight_layout(rect=(0, 0.03, 1, 1))
        fig.savefig(os.path.join(OUT, f"unique_{lv}.png"), dpi=150)
        plt.close(fig)
        # ---- plot 2
        tot = M.sum(axis=(0, 1))
        top = [int(k) for k in np.argsort(-tot)[:len(SERIES)] if tot[k] > 0]
        fig, axes = plt.subplots(8, 5, figsize=(13, 15.5), sharex=True)
        for i, r in enumerate(runs):
            ax = axes.flat[i]
            present = [k for k in np.argsort(-tot) if M[i, :, k].sum() > 0]
            base = np.zeros(NB)
            for k in present:
                ys = M[i, :, k] / 1000
                topv = base + ys
                c = SERIES[top.index(k)] if k in top else OTHER
                ax.fill_between(x, base, topv, step="mid", color=c, lw=0.25 if k not in top else 0,
                                edgecolor="white" if k not in top else None)
                base = topv
            ax.set_title(f"{r}  ({len(present)} signature{'s' if len(present) != 1 else ''})", fontsize=8,
                         color=INK, loc="left")
            ax.set_ylim(0, None)
            style(ax)
        for ax in axes[-1]:
            ax.set_xlabel("time step (M)", fontsize=8, color=INK2)
        for row in axes:
            row[0].set_ylabel("products (thousands)", fontsize=7.5, color=INK2)
        handles = [Patch(fc=SERIES[j], ec="none") for j in range(len(top))]
        names = [short(nice(lv, cl[k])) for k in top]
        if len(cl) > len(top):
            handles.append(Patch(fc=OTHER, ec="white"))
            names.append(f"all other {title} (thin bands, one each)")
        fig.legend(handles, names, loc="upper center", ncol=2, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 0.995))
        fig.suptitle(f"orig 2222: products per 50k-step bin by {title}, one panel per run"
                     + (f" (colours: the {len(top)} commonest overall)" if len(cl) > len(top) else ""),
                     y=0.935, fontsize=11, color=INK, x=0.02, ha="left")
        fig.text(0.01, 0.004, "Exploratory. As ZPA 10 (zpa10_plots.py), with M3 pooling levels for property "
                 "signatures; y-scales differ between panels. zpa15_plots.py", fontsize=7.5, color=INK2)
        fig.tight_layout(rect=(0, 0.01, 0.925 if False else 1, 0.925))
        fig.savefig(os.path.join(OUT, f"stacked_{lv}.png"), dpi=130)
        plt.close(fig)
        summ[lv] = dict(name=lname, classes=len(cl), runs=rs,
                        top=[dict(label=nice(lv, cl[k]), products=float(tot[k])) for k in top])
        print(f"{lv}: {len(cl)} classes", flush=True)
    json.dump(summ, open(os.path.join(HERE, "data", "zpa15_plots.json"), "w"), ensure_ascii=False)
    print("done")
