#!/usr/bin/env python3
"""ZPA Step 14 (exploratory): separation of doomed and surviving runs at each pooling level (data/zpa14_pool.json).
Three panels (50k, 300k, last bin before extinction); x = number of classes at the level (log); y = -log10 of the
PERMANOVA permutation p (panels 1-2) or of the late-test p (panel 3); one line per method, dashed = split by Î.
Writes zpa14/separation.png.  Usage: zpa14_fig.py  (ends with "done")"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "data", "zpa14_pool.json")))
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
COL = {"M1 what is made": "#257de0", "M2 what happens to the reactants": "#f47230", "M3 copy and scan": "#00b894"}
fig, axes = plt.subplots(1, 3, figsize=(13, 4.4), sharey=True)
for ax, (title, get) in zip(axes, [("50k: product mix of runs alive at 50k (38: 26 doomed)", lambda s: s["T"][0]["p"]),
                                   ("300k: runs alive at 300k (19: 7 doomed)", lambda s: s["T"][3]["p"]),
                                   ("last 50k bin before extinction vs survivors", lambda s: s["late"]["p"])]):
    for m, recs in R["methods"].items():
        for withI in (False, True):
            pts = [(r["classes"], -np.log10(get(r["score"]))) for r in recs
                   if r["with_I"] == withI and r["classes"] > 1 and not np.isnan(get(r["score"]))]
            xs, ys = zip(*pts)
            ax.plot(xs, ys, color=COL[m], lw=2, ls="--" if withI else "-", marker="o", ms=5, mec="white", mew=1.2,
                    label=f"{m}{' + Î' if withI else ''}")
    ax.axhline(-np.log10(0.05), color=INK2, lw=1, ls=(0, (3, 3)))
    ax.text(0.99, -np.log10(0.05) + 0.04, "p = 0.05", fontsize=8, color=INK2, ha="right", transform=ax.get_yaxis_transform())
    ax.set_xscale("log")
    ax.set_title(title, loc="left", fontsize=9.5, color=INK)
    ax.set_xlabel("classes at the pooling level (log scale)", fontsize=8.5, color=INK2)
    ax.grid(color=GRID, lw=0.7)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#bbbbbb")
    ax.tick_params(colors=INK2, labelsize=8)
axes[0].set_ylabel("separation: −log₁₀ p (higher = better)", fontsize=9, color=INK2)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=3, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 1.0))
fig.text(0.01, 0.01, "Exploratory. orig 2222, 40 runs, all reactions. The rightmost points are the property (668) and "
         "full (679) signatures; the 6-class point on the dashed lines is Î alone. zpa14_pool.py, zpa14_m3.py, zpa14_fig.py",
         fontsize=7.5, color=INK2)
fig.tight_layout(rect=(0, 0.04, 1, 0.9))
fig.savefig(os.path.join(HERE, "zpa14", "separation.png"), dpi=150)
print("done")
