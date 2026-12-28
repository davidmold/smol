#!/usr/bin/env python3
"""ZPA Step 5 (Susan Stepney, 27 Dec 2026; exploratory). Design families across the arenas (runs) and over time.
Top: for each of the six POINTERS 2222 founders, each run's product shares by design family (data/zpa5_dist_FD.json,
zpa5_designs_dist.py); orig runs sorted by extinction step (survivors last), the others by run. Bottom: orig, family
shares per 50k bin, pooled over the runs alive, with the number of runs alive.
Writes zpa5_arenas.png into the ZPA5 page folder.   Usage: zpa5_arenas_fig.py   (ends with "done")
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa5_designs_dist as Dd  # noqa: E402

OUT = os.path.join(HERE, "..", "smol-pages", "docs", "tango-qa", "2026-12-27-zymeplan-analysis-zpa5")
FDS = ["orig", "sr4", "pi1", "P16", "S16", "padsr4"]
SHOW = ["copyoff", "autocopyoff", "regrow", "retail", "release A", "release B", "copyoffpart", "selfcopy", "shed",
        "other", "unmatched"]
COL = {"copyoff": "#4f9fd1", "autocopyoff": "#38a169", "regrow": "#dd6b20", "retail": "#d69e2e",
       "release A": "#805ad5", "release B": "#d53f8c", "copyoffpart": "#90cdf4", "selfcopy": "#2c5282",
       "shed": "#9c4221", "other": "#a0aec0", "unmatched": "#e2e8f0"}


def group(f):
    return f if f in SHOW else "other"


fig = plt.figure(figsize=(13, 9))
gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 1.1], hspace=0.55, wspace=0.12, left=0.06, right=0.955, top=0.9,
                      bottom=0.1)
for i, fd in enumerate(FDS):
    d = json.load(open(os.path.join(HERE, "data", f"zpa5_dist_{fd}.json")))
    runs = sorted(d["runs"], key=lambda r: ((d["runs"][r]["ext"] or 9e9), r) if fd == "orig" else r)
    ax = fig.add_subplot(gs[i // 3, i % 3])
    bot = np.zeros(len(runs))
    for f in SHOW:
        v = np.array([sum(s for g, s in d["runs"][r]["fams"].items() if group(g) == f) for r in runs])
        ax.bar(range(len(runs)), v, bottom=bot, color=COL[f], width=0.9, lw=0)
        bot += v
    ax.set_xlim(-0.6, len(runs) - 0.4); ax.set_ylim(0, 1)
    ax.set_xticks(range(len(runs)))
    ax.set_xticklabels([r.replace("_", "") for r in runs], rotation=90, fontsize=4.8)
    ax.tick_params(axis="y", labelsize=7)
    n_ext = sum(1 for r in runs if d["runs"][r]["ext"])
    ax.set_title(f"{fd}: {n_ext}/40 extinct; {d['classified_products'] / 1e6:.0f}M products classified"
                 + ("" if fd == "orig" else " (sample)"), fontsize=8.5)
    if fd == "orig":
        k = n_ext - 0.5
        ax.axvline(k, color="k", lw=0.8)
        bb = dict(fc="white", ec="none", pad=0.5, alpha=0.85)
        ax.text(k - 0.5, 0.06, "← extinct, by step", ha="right", fontsize=6.5, bbox=bb)
        ax.text(k + 0.5, 0.06, "survived →", ha="left", fontsize=6.5, bbox=bb)
    if i % 3 == 0:
        ax.set_ylabel("share of products", fontsize=8)
ax = fig.add_subplot(gs[2, :])
ts = Dd.load("orig")
B = Dd.binarr(ts)
tot = np.zeros(40)
acc = {f: np.zeros(40) for f in SHOW}
for run in B:
    for f, v in B[run].items():
        acc[group(f)] += v
        tot += v
bot = np.zeros(40)
for f in SHOW:
    v = np.divide(acc[f], tot, out=np.zeros(40), where=tot > 0)
    ax.bar(np.arange(40) * 50 + 25, v, bottom=bot, width=48, color=COL[f], lw=0)
    bot += v
d = json.load(open(os.path.join(HERE, "data", "zpa5_dist_orig.json")))
alive = [sum(1 for r in d["runs"].values() if not r["ext"] or r["ext"] > b * 50000) for b in range(40)]
ax2 = ax.twinx()
ax2.step(np.arange(41) * 50, alive + alive[-1:], where="post", color="k", lw=1.2)
ax2.set_ylim(0, 42); ax2.set_ylabel("runs alive", fontsize=8); ax2.tick_params(labelsize=7)
ax.set_xlim(0, 2000); ax.set_ylim(0, 1)
ax.set_xlabel("step (thousands); 50k bins", fontsize=8)
ax.set_ylabel("share of products", fontsize=8); ax.tick_params(labelsize=7)
ax.set_title("orig: family shares over time, pooled over the runs alive (black line: runs alive)", fontsize=8.5)
fig.legend([Patch(color=COL[f]) for f in SHOW], SHOW, loc="lower center", ncol=11, frameon=False, fontsize=8)
fig.text(0.06, 0.955, "Design families of in vivo reactions across the 40 arenas of each POINTERS 2222 founder. "
         "Exploratory.", fontsize=12, weight="bold")
fig.text(0.06, 0.928, "Each bar is one run (W1/W3 = world seed set, then run number). Families from each pair's "
         "in vitro action signature (zpa5_signature.py); \"unmatched\" = product not made in vitro (mutants, other "
         "seeds' branches).", fontsize=8, color="#444")
fig.savefig(os.path.join(OUT, "zpa5_arenas.png"), dpi=130)
print("done")
