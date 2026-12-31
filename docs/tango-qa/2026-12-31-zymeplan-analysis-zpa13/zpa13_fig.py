#!/usr/bin/env python3
"""ZPA Step 13 (exploratory, post hoc): figure of the last 50k bin before extinction. For each copy-off class, the
mean percentile of the dying run's product share among the survivors' shares in the same bin (0.5 = no difference),
with a 95% interval over the 28 extinct runs. Data: data/zpa13_counts.pkl.  Writes zpa13/last_bin.png  (ends "done")"""
import os, pickle
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.stats import t as tdist  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE = "#257de0", "#f47230"
C = pickle.load(open(os.path.join(HERE, "data", "zpa13_counts.pkl"), "rb"))
runs, M, lab = C["runs"], C["M"], C["labels"]
ru = pd.read_csv(os.path.join(HERE, "data", "zpa5", "orig_runs.tsv"), sep="\t")
ext = {r.run: (None if pd.isna(r.extinct) or int(r.extinct) >= 2000000 else int(r.extinct)) for r in ru.itertuples()}
ROWS = [("prop", "A , B ; A¹ , B , B¹", "scan all of A, then copy off", BLUE),
        ("prop", "A₁+A₂ , B ; A₁¹+A₂ , B , B¹", "scan the front of A, then copy off", BLUE),
        ("prop", "A₁+A₂ , B ; A₁+A₂¹ , B , B¹", "scan the back of A, then copy off", BLUE),
        ("prop", "A₁+A₂+A₃ , B ; A₁+A₂¹+A₃ , B , B¹", "scan part of A, then copy off", BLUE),
        ("prop", "A , B ; A , B , B¹", "plain copy-off (no scan)", ORANGE),
        ("fam5", "copyoff", "ZPA 5 family “copyoff” (all of the above)", INK2)]


def pcts(L, k):
    tot = M[L].sum(axis=2)
    q = []
    for r, e in ext.items():
        if e is None or e // 50000 - 1 < 0:
            continue
        b, i = e // 50000 - 1, runs.index(r)
        x = M[L][i, b, k] / max(tot[i, b], 1)
        s = np.array([M[L][j, b, k] / max(tot[j, b], 1) for j, rr in enumerate(runs) if ext[rr] is None])
        q.append(((s < x).sum() + 0.5 * (s == x).sum()) / len(s))
    return np.array(q)


fig, ax = plt.subplots(figsize=(8.6, 3.9))
for y, (L, s, name, col) in enumerate(ROWS[::-1]):
    q = pcts(L, lab[L].index(s))
    m, h = q.mean(), tdist.ppf(0.975, len(q) - 1) * q.std(ddof=1) / np.sqrt(len(q))
    ax.plot([m - h, m + h], [y, y], color=col, lw=2, solid_capstyle="round")
    ax.plot(m, y, "o", ms=8, color=col, mec="white", mew=2)
    ax.text(m + h + 0.015, y, f"{m:.2f}", va="center", fontsize=8.5, color=INK2)
ax.axvline(0.5, color=INK2, lw=1, ls=(0, (3, 3)))
ax.set_yticks(range(len(ROWS)))
ax.set_yticklabels([r[2] for r in ROWS[::-1]], fontsize=9, color=INK)
ax.set_xlim(0.1, 0.9)
ax.set_xlabel("mean percentile of the dying run's share among the survivors' shares (0.5 = no difference)",
              fontsize=8.5, color=INK2)
ax.set_title("Last 50k bin before extinction (28 runs): product share of each copy-off class", loc="left",
             fontsize=10.5, color=INK)
ax.grid(axis="x", color=GRID, lw=0.7)
ax.spines[["top", "right", "left"]].set_visible(False)
ax.spines["bottom"].set_color("#bbbbbb")
ax.tick_params(colors=INK2, labelsize=8.5, length=0)
fig.text(0.01, 0.01, "Exploratory, post hoc. Bars: 95% t-interval over runs. orig 2222, all reactions; zpa13_fig.py",
         fontsize=7.5, color=INK2)
fig.tight_layout(rect=(0, 0.04, 1, 1))
os.makedirs(os.path.join(HERE, "zpa13"), exist_ok=True)
fig.savefig(os.path.join(HERE, "zpa13", "last_bin.png"), dpi=150)
print("done")
