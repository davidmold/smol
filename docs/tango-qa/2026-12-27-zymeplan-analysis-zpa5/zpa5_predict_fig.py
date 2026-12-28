#!/usr/bin/env python3
"""ZPA Step 5 (Susan Stepney, 27 Dec 2026; exploratory). Figure for the early-warning analysis of zpa5_predict.py:
orig founder, POINTERS 2222, 40 runs. Left: Shannon diversity and dominant-species share over the first 150k steps,
survivors and runs that later go extinct (x = extinction). Right: each run's mean over (T-50k, T] at T = 40k, i.e.
over the first 40k steps (zpa5_predict's window), with the rule "dominant share <= 0.41 and Shannon >= 2.73" that every survivor
satisfies. Writes zpa5_predict.png into the ZPA5 page folder.   Usage: zpa5_predict_fig.py   (ends with "done")
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "smol-pages", "docs", "tango-qa", "2026-12-27-zymeplan-analysis-zpa5")
S = pd.read_csv(os.path.join(HERE, "data", "zpa5", "orig_series.tsv"), sep="\t")
RU = pd.read_csv(os.path.join(HERE, "data", "zpa5", "orig_runs.tsv"), sep="\t")
ext = {r.run: (None if pd.isna(r.extinct) else int(r.extinct)) for r in RU.itertuples()}
F = pd.read_csv(os.path.join(HERE, "data", "zpa5_features.tsv"), sep="\t")
SURV, DOOM = "#2b6cb0", "#c53030"

fig = plt.figure(figsize=(12, 7.2))
gs = fig.add_gridspec(2, 2, width_ratios=[1.5, 1], hspace=0.32, wspace=0.22, left=0.07, right=0.98, top=0.86,
                      bottom=0.08)
for i, (col, lab) in enumerate((("shannon", "Shannon diversity of species (nats)"),
                                 ("dominant", "share of the commonest species"))):
    ax = fig.add_subplot(gs[i, 0])
    for run, g in S[S.t <= 150000].groupby("run"):
        e = ext[run]
        y = g.shannon if col == "shannon" else g.share
        ax.plot(g.t / 1000, y, color=DOOM if e else SURV, lw=0.7, alpha=0.55)
        if e and e <= 150000:
            ax.plot(g.t.iloc[-1] / 1000, y.iloc[-1], "x", color=DOOM, ms=4)
    ax.axvspan(0, 40, color="#eee", zorder=0)
    ax.axvline(40, color="#555", lw=0.8, ls="--")
    ax.set_xlim(0, 150); ax.set_ylabel(lab, fontsize=9)
    ax.set_xlabel("step (thousands)" if i else "", fontsize=9)
    ax.tick_params(labelsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
ax = fig.add_subplot(gs[:, 1])
f = F[F["T"] == 40000]
for _, r in f.iterrows():
    e = ext[r.run]
    ax.plot(r.dominant_share, r.shannon, "o" if not e else "s", ms=6, mfc=SURV if not e else DOOM, mec="white",
            alpha=0.9)
    if e:
        ax.annotate(f"{e // 1000}k", (r.dominant_share, r.shannon), xytext=(4, 2), textcoords="offset points",
                    fontsize=6, color="#7b2020")
ax.axvline(0.41, color="#555", lw=0.8, ls="--"); ax.axhline(2.73, color="#555", lw=0.8, ls="--")
ax.fill_between([0, 0.41], 2.73, 5, color="#2b6cb0", alpha=0.07)
ax.text(0.02, 0.98, "every survivor is in the shaded box\n(dominant ≤ 0.41 and Shannon ≥ 2.73)", transform=ax.transAxes,
        fontsize=8, va="top", color="#1a3a63")
ax.set_xlim(0.1, 0.9); ax.set_ylim(1.2, 4.2)
ax.set_xlabel("share of the commonest species, (0, 40k]", fontsize=9)
ax.set_ylabel("Shannon diversity, (0, 40k]", fontsize=9)
ax.tick_params(labelsize=8)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.plot([], [], "o", color=SURV, label="survived to 2M (12)"); ax.plot([], [], "s", color=DOOM,
                                                                        label="went extinct later (28; label = step)")
ax.legend(fontsize=8, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.9))
fig.text(0.07, 0.95, "Early warning of extinction, orig founder, POINTERS 2222 (40 runs). Exploratory.",
         fontsize=12, weight="bold")
fig.text(0.07, 0.915, "Left: per-run time series (blue = survived to 2M, red = went extinct; x = extinction). "
         "Grey: the window used for the 40k features. Right: each run's mean over that window.",
         fontsize=8.5, color="#444")
fig.savefig(os.path.join(OUT, "zpa5_predict.png"), dpi=130)
print("done")
