#!/usr/bin/env python3
"""ZPA Step 2 (Susan Stepney, 27 Dec 2026; exploratory). Figure: number of molecules over time for the runs whose
phase changes carry the strangest reactions, with the detected events (zpa2_phases_aida.py) marked, and the steps
of the chosen reactions' strongest windows (data/zpa2_picks.tsv) as numbered ticks.
Writes data/zpa2_series.png.   Usage: zpa2_figure.py
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = ["W1_04", "W1_14", "W1_20", "W3_07", "W1_03", "W3_12"]
KIND = {"bloom": ("#257de0", "^"), "die-off": ("#f47230", "v"), "takeover": ("#00b894", "D"),
        "extinction": ("#f2a600", "X")}
INK, INK2 = "#1f1f1f", "#6b6b6b"

s = pd.read_csv(os.path.join(HERE, "data", "zpa2", "zpa2_series.tsv"), sep="\t", dtype={"dominant": str})
ev = pd.read_csv(os.path.join(HERE, "data", "zpa2", "zpa2_events.tsv"), sep="\t")
pk = pd.read_csv(os.path.join(HERE, "data", "zpa2_picks.tsv"), sep="\t")
pk["num"] = range(1, len(pk) + 1)
fig, axs = plt.subplots(len(RUNS), 1, figsize=(10, 2.0 * len(RUNS)), sharex=True)
for ax, run in zip(axs, RUNS):
    d = s[s.run == run]
    ax.plot(d.t / 1e6, d.N, color=INK2, lw=1.0)
    top = d.N.max() * 1.25
    for _, e in ev[ev.run == run].iterrows():
        c, m = KIND[e.kind]
        y = d.N[d.t <= e.t].iloc[-1] if (d.t <= e.t).any() else 0
        ax.plot(e.t / 1e6, y, m, color=c, ms=8, mec="white", mew=1.5, zorder=3)
    for j, (t, g) in enumerate(pk[pk.run == run].groupby("t")):
        ax.annotate("#" + ",".join(map(str, g.num)), (t / 1e6, top * (0.95 if j % 2 == 0 else 0.86)), ha="center", va="center", fontsize=7,
                    color=INK)
    ax.set_ylim(0, top)
    ax.set_ylabel("molecules", color=INK2, fontsize=8)
    ax.set_title(run, loc="left", fontsize=10, color=INK, weight="bold", pad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color("#c8c8c8")
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(axis="y", color="#ececec", lw=0.6)
axs[-1].set_xlabel("step (millions)", color=INK2, fontsize=9)
hs = [plt.Line2D([], [], ls="", marker=m, color=c, ms=8, mec="white", label=k) for k, (c, m) in KIND.items()]
fig.legend(handles=hs, loc="upper center", ncol=4, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 1.0))
fig.suptitle("Number of molecules, detected events, and the chosen reactions (numbers = pick #, at its event)",
             y=1.025, fontsize=10, color=INK)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "data", "zpa2_series.png"), dpi=130, bbox_inches="tight")
print("done")
