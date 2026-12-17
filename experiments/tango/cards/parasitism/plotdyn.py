#!/usr/bin/env python3
"""Parasitism card, dynamics figure and table from dynamics.py classify output.

    plotdyn.py CLASSES.tsv OUTBASE [png]

Writes OUTBASE_late.tsv (shares over the late windows, steps > 1.5M, per run) and
OUTBASE_series.tsv (share of each label per 100k window), and with `png` the small-multiple
stacked-area figure OUTBASE.png (rows founder, columns condition).
Shares are of placed exact copies (product identical to a reactant) in the window.
"""
import collections, sys

LABELS = ["machinery", "catalytic", "par_mixed", "mutual", "notrepl", "selfpair", "untested"]
NAMES = {"machinery": "machinery parasitism", "catalytic": "catalytic self-copy",
         "par_mixed": "parasitic, executor mixed", "mutual": "mutual (repl both ways)",
         "notrepl": "not reproduced in vitro", "selfpair": "self-pair (same species)",
         "untested": "untested (beyond 95% cap)"}
COL = {"machinery": "#257de0", "catalytic": "#f47230", "par_mixed": "#00b894", "mutual": "#f2a600",
       "notrepl": "#ee7fac", "selfpair": "#008a17", "untested": "#c2c2c2"}
FOUNDERS = ["P16", "S16", "orig", "sr4"]
CONDS = ["I0R1W2F2", "I2R0W2F2", "I2R1W2F2", "I2R2W2F2"]
LATE = 1_500_000
# share of parasitic copies in each (2021 branch, executor) cell
XT = [f"{b}_{e}" for b in ("para1", "para2") for e in ("catalytic", "machinery", "par_mixed")]

D = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
for l in list(open(sys.argv[1]))[1:]:
    f, w, c, win, lab, v = l.split()
    D[(f, c, w)][int(win)][lab] += int(v)
out = sys.argv[2]

with open(out + "_series.tsv", "w") as fo:
    fo.write("founder\tcond\tworld\twindow\texact\tall_placed\t" + "\t".join(LABELS) + "\tpara1\tpara2\n")
    for k in sorted(D):
        for win in sorted(D[k]):
            C = D[k][win]; e = C["exact"]
            fo.write("\t".join(k) + f"\t{win}\t{e}\t{C['all_placed']}\t"
                     + "\t".join(f"{C[x]/e:.4f}" if e else "NA" for x in LABELS)
                     + "\t" + "\t".join(f"{C[x]/e:.4f}" if e else "NA" for x in ("para1", "para2")) + "\n")
with open(out + "_late.tsv", "w") as fo:
    fo.write("founder\tcond\tworld\texact\tall_placed\t" + "\t".join(LABELS)
             + "\tpara1_of_parasitic\tpara2_of_parasitic" + "".join(f"\t{x}" for x in XT) + "\n")
    for k in sorted(D, key=lambda k: (FOUNDERS.index(k[0]), CONDS.index(k[1]))):
        C = collections.Counter()
        for win, c in D[k].items():
            if win > LATE:
                C.update(c)
        e = C["exact"]; par = C["para1"] + C["para2"]
        fo.write("\t".join(k) + f"\t{e}\t{C['all_placed']}\t" + "\t".join(f"{C[x]/e:.3f}" for x in LABELS)
                 + (f"\t{C['para1']/par:.3f}\t{C['para2']/par:.3f}" if par else "\tNA\tNA")
                 + "".join(f"\t{C[x]/par:.3f}" if par else "\tNA" for x in XT) + "\n")

if len(sys.argv) > 3 and sys.argv[3] == "png":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": "#666666",
                         "xtick.color": "#666666", "ytick.color": "#666666", "text.color": "#191919"})
    fig, axs = plt.subplots(len(FOUNDERS), len(CONDS), figsize=(12, 8.6), sharex=True, sharey=True)
    for i, f in enumerate(FOUNDERS):
        for j, c in enumerate(CONDS):
            ax = axs[i][j]
            ks = [k for k in D if k[0] == f and k[1] == c]
            for s in ax.spines.values():
                s.set_visible(False)
            ax.grid(axis="y", color="#e7e7e7", linewidth=0.5); ax.set_axisbelow(True)
            if not ks:
                ax.text(1.0, 0.5, "no run in t2c", ha="center", va="center", color="#666666")
                ax.set_yticks([0, 0.5, 1])
            else:
                k = ks[0]
                wins = sorted(w for w in D[k] if D[k][w]["exact"])
                x = [w / 1e6 for w in wins]
                ys = [[D[k][w][lab] / D[k][w]["exact"] for w in wins] for lab in LABELS]
                ax.stackplot(x, ys, colors=[COL[l] for l in LABELS], edgecolor="white", linewidth=0.6,
                             step="pre")
                ax.set_title(f"{f}  {c}  {k[2].split('_')[-1]}", fontsize=8, loc="left", color="#191919")
            if i == len(FOUNDERS) - 1:
                ax.set_xlabel("step (millions; 100k windows)")
            if j == 0:
                ax.set_ylabel("share of exact copies")
            ax.set_xlim(0, 2.0); ax.set_ylim(0, 1)
    handles = [plt.Rectangle((0, 0), 1, 1, color=COL[l]) for l in LABELS]
    fig.legend(handles, [NAMES[l] for l in LABELS], loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 0.995))
    fig.suptitle("")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(out + ".png", dpi=150, facecolor="white")
print("done")
