#!/usr/bin/env python3
"""ZPA Step 8, item 6 (Susan Stepney, 31 Dec 2026; exploratory): unique property and full signatures per 50k-step
bin in the orig 2222 runs, from data/zpa8_signatures.json (zpa8_signatures.py). Writes zpa8/signatures.png."""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "data", "zpa8_signatures.json")))
B = d["bins"]
x = [(b["start"] + 25000) / 1e6 for b in B]
BLUE, ORANGE, AQUA, INK, INK2 = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2})
fig, ax = plt.subplots(3, 1, figsize=(8, 8.2), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.6, 1.2]))
a = ax[0]
a.plot(x, [b["full"] for b in B], color=ORANGE, lw=2, label="full signatures")
a.plot(x, [b["prop"] for b in B], color=BLUE, lw=2, ls=(0, (4, 2)), label="property signatures")
a.plot(x, [b["zpa5"] for b in B], color=AQUA, lw=2, label="ZPA5 action signatures (for reference)")
a.set_ylabel("unique signatures\n(pooled over runs alive)")
a.legend(frameon=False, loc="lower right")
a.set_ylim(0, None)
a.set_title("orig 2222 (40 runs): unique reaction signatures per 50k-step bin", loc="left", color=INK)
a.text(0.02, 6, f"over the whole run: {d['prop_forms']} property, {d['full_forms']} full,\n"
       f"{d['zpa5_sigs']} ZPA5 action signatures; full and property\ndiffer by ≤ 1 in every bin",
       color=INK2, fontsize=9)
a = ax[1]
a.plot(x, [b["full_run_median"] for b in B], color=ORANGE, lw=2)
a.plot(x, [b["prop_run_median"] for b in B], color=BLUE, lw=2, ls=(0, (4, 2)))
a.set_ylabel("median per run")
a.set_ylim(0, None)
a.text(0.02, 0.1, "property (dashed) and full (solid) medians are identical in every bin", color=INK2,
       fontsize=9, transform=a.transAxes)
a = ax[2]
a.step(x, [b["runs"] for b in B], where="mid", color=INK2, lw=2)
a.set_ylabel("runs alive")
a.set_ylim(0, 42)
a.set_xlabel("time step (millions); bins of 50k steps")
for a in ax:
    a.grid(axis="y", color="#e6e6e6", lw=0.8)
    a.spines[["top", "right"]].set_visible(False)
fig.text(0.01, 0.005, "Signatures of pairs with ≥ 100 products (84–94% of each bin's products), re-run in vitro. "
         "Exploratory. zpa8_signatures.py, zpa8_chart.py", fontsize=8, color=INK2)
fig.tight_layout(rect=(0, 0.02, 1, 1))
os.makedirs(os.path.join(HERE, "zpa8"), exist_ok=True)
fig.savefig(os.path.join(HERE, "zpa8", "signatures.png"), dpi=150)
print("done")
