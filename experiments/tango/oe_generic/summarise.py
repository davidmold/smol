#!/usr/bin/env python3
"""Exploratory (17 Dec 2026): summary tables and figures for the generic OE measures on the 560
Tango confirmatory worlds (popdy_oe.py, classes.py), with the 2021 published runs as reference
(popdy_oe.py on their converted archive; experiments/published/scan_pub.tsv for the classes).

    summarise.py OUTDIR T2C_WORLDS.tsv T2C_SERIES.tsv.gz PUB_WORLDS.tsv PUB_SERIES.tsv.gz CLASSES.tsv SCAN_PUB.tsv
Writes OUTDIR/summary.md and OUTDIR/*.png. Groups: founder x condition x layout; survivors and
all worlds. Values: median [IQR] over worlds.
"""
import collections, csv, gzip, os, statistics, sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

out = sys.argv[1]
W = list(csv.DictReader(open(sys.argv[2]), delimiter="\t"))
PW = list(csv.DictReader(open(sys.argv[4]), delimiter="\t"))
# 20 Dec: published runs 5-6 (box-rand: 100x125, 51 founders in random pairs) are left out of the
# comparison because their founder layout differs from runs 1-4 (125x100) and 7-8 (250x50), both
# 121 founders in a block. They remain in out_pub/ (and in the QNN reproduction check).
PUB_RUNS = ("run1", "run2", "run3", "run4", "run7", "run8")
PW = [r for r in PW if r["world"] in PUB_RUNS]
assert len(PW) == 6
FOUND = ["orig", "sr4", "P16", "S16"]


def series(path):
    S = collections.defaultdict(list)
    for r in csv.DictReader(gzip.open(path, "rt"), delimiter="\t"):
        S[r["world"] + "|" + r["founder"]].append((int(r["step"]), int(r["pop"]), int(r["species"]), int(r["new"]), float(r["qnn"])))
    return S


S, PS = series(sys.argv[3]), series(sys.argv[5])
C = list(csv.DictReader(open(sys.argv[6]), delimiter="\t"))
SP = [r for r in csv.DictReader(open(sys.argv[7]), delimiter="\t") if r["source"][len("pub/"):] in PUB_RUNS]


def q(v):
    v = sorted(x for x in v if x is not None)
    if not v:
        return "–"
    if len(v) < 4:
        return f"{statistics.median(v):.3g}"
    qs = statistics.quantiles(v, n=4)
    return f"{statistics.median(v):.3g} [{qs[0]:.3g}–{qs[2]:.3g}]"


def f(x):
    return None if x in ("", None) else float(x)


# per-world class shares over checkpoints (pooled nobs)
CW = collections.defaultdict(collections.Counter)
for r in C:
    for k in ("nobs", "repl", "parasitic", "mutual", "hypercycle", "conversion", "togg_obs", "togg_obs_n"):
        CW[r["world"] + "|" + r["founder"]][k] += int(r[k])


def cshares(c):
    n = c["nobs"]
    if not n:
        return dict(repl=None, par=None, mut=None, hyp=None, tog=None, nobs=0)
    return dict(repl=c["repl"] / n, par=c["parasitic"] / n, mut=c["mutual"] / n, hyp=c["hypercycle"] / n,
                tog=c["togg_obs"] / c["togg_obs_n"] if c["togg_obs_n"] else None, nobs=n)


lines = []
P = lines.append
P("# Generic OE measures (Stepney & Hickinbotham 2024) on the Tango confirmatory worlds: tables\n")
P("Exploratory. Median [IQR] over worlds. Record points every 20k (popdy measures); checkpoints every "
  "100k (reaction classes: shares of observed reactions pooled over a world's checkpoints, 20 points "
  "per run against their 100). Published runs: their runs 1–4 and 7–8 (2021 archive; runs 5–6 left out: different founder layout), same code.\n")
for scope in ("survivors", "all worlds"):
    P(f"\n## popdy measures, {scope}\n")
    P("| founder | condition | layout | n | QNN total | QNN 1st half | QNN 2nd half | pop min/max (2nd half) | species min/max (2nd half) | total unique | new / record point | top-1 peak | long-lived species (n) | lifespan med | rho(length, lifespan) |")
    P("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    G = collections.defaultdict(list)
    for r in W:
        if scope == "survivors" and r["alive"] != "1":
            continue
        G[(r["founder"], r["cond"], r["layout"])].append(r)
    for k in sorted(G, key=lambda k: (FOUND.index(k[0]), k[1], k[2])):
        g = G[k]
        P(f"| {k[0]} | {k[1]} | {k[2]} | {len(g)} | {q([f(r['qnn_total']) for r in g])} | {q([f(r['qnn_h1']) for r in g])} | "
          f"{q([f(r['qnn_h2']) for r in g])} | {q([f(r['pop_min2']) for r in g])} / {q([f(r['pop_max2']) for r in g])} | "
          f"{q([f(r['sp_min2']) for r in g])} / {q([f(r['sp_max2']) for r in g])} | {q([f(r['unique']) for r in g])} | "
          f"{q([f(r['new_mean']) for r in g])} | {q([f(r['top1_peak']) for r in g])} | {q([f(r['ll_n']) for r in g])} | "
          f"{q([f(r['ll_life_med']) for r in g])} | {q([f(r['ll_rho']) for r in g])} |")
    if scope == "survivors":
        P(f"| published runs 1–4, 7–8 | (2021) | – | {len(PW)} | {q([f(r['qnn_total']) for r in PW])} | {q([f(r['qnn_h1']) for r in PW])} | "
          f"{q([f(r['qnn_h2']) for r in PW])} | {q([f(r['pop_min2']) for r in PW])} / {q([f(r['pop_max2']) for r in PW])} | "
          f"{q([f(r['sp_min2']) for r in PW])} / {q([f(r['sp_max2']) for r in PW])} | {q([f(r['unique']) for r in PW])} | "
          f"{q([f(r['new_mean']) for r in PW])} | {q([f(r['top1_peak']) for r in PW])} | {q([f(r['ll_n']) for r in PW])} | "
          f"{q([f(r['ll_life_med']) for r in PW])} | {q([f(r['ll_rho']) for r in PW])} |")
    P(f"\n## Reaction classes at the 100k checkpoints, {scope} (shares of observed reactions)\n")
    P("| founder | condition | layout | n with reactions | replicating | parasitic | mutual | hypercycle | toggles per reaction |")
    P("|---|---|---|---|---|---|---|---|---|")
    G = collections.defaultdict(list)
    for r in W:
        if scope == "survivors" and r["alive"] != "1":
            continue
        cs = cshares(CW[r["world"] + "|" + r["founder"]])
        if cs["nobs"]:
            G[(r["founder"], r["cond"], r["layout"])].append(cs)
    for k in sorted(G, key=lambda k: (FOUND.index(k[0]), k[1], k[2])):
        g = G[k]
        P(f"| {k[0]} | {k[1]} | {k[2]} | {len(g)} | {q([x['repl'] for x in g])} | {q([x['par'] for x in g])} | "
          f"{q([x['mut'] for x in g])} | {q([x['hyp'] for x in g])} | {q([x['tog'] for x in g])} |")
    if scope == "survivors":
        pc = collections.defaultdict(collections.Counter)
        for r in SP:
            if int(r["step"]) % 100000 == 0:
                for kk in ("nobs", "repl", "parasitic", "mutual", "hypercycle"):
                    pc[r["source"]][kk] += int(r[kk])
        g = [cshares(c) for c in pc.values() if c["nobs"]]
        P(f"| published runs 1–4, 7–8 (100k points) | (2021) | – | {len(g)} | {q([x['repl'] for x in g])} | {q([x['par'] for x in g])} | "
          f"{q([x['mut'] for x in g])} | {q([x['hyp'] for x in g])} | – |")
open(os.path.join(out, "summary.md"), "w").write("\n".join(lines) + "\n")

# figures: orig I2R2W2F2 survivors vs the published runs
def med_series(worlds, src, idx):
    by = collections.defaultdict(list)
    for w in worlds:
        cum = 0.0
        for row in sorted(src[w]):
            v = row[idx]
            if idx == 4:
                cum += v; v = cum
            by[row[0]].append(v)
    xs = sorted(by)
    return xs, [statistics.median(by[x]) for x in xs], [statistics.quantiles(by[x], n=4)[0] if len(by[x]) > 1 else by[x][0] for x in xs], [statistics.quantiles(by[x], n=4)[2] if len(by[x]) > 1 else by[x][0] for x in xs]


surv = lambda fo, co: [r["world"] + "|" + fo for r in W if r["founder"] == fo and r["cond"] == co and r["alive"] == "1"]
pubw = [r["world"] + "|pub" for r in PW]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
for i, (idx, name) in enumerate(((4, "cumulative QNN"), (1, "population (molecules)"), (2, "species present"))):
    for label, worlds, src, col in (("Tango orig I2R2W2F2 survivors", surv("orig", "I2R2W2F2"), S, "#2a6fdb"),
                                    ("published runs 1–4, 7–8 (2021)", pubw, PS, "#d9822b")):
        xs, m, lo, hi = med_series(worlds, src, idx)
        ax[i].plot([x / 1e6 for x in xs], m, color=col, lw=2, label=f"{label} (n={len(worlds)})")
        ax[i].fill_between([x / 1e6 for x in xs], lo, hi, color=col, alpha=0.18, lw=0)
    ax[i].set_title(name + " (median, IQR)"); ax[i].set_xlabel("step (millions)"); ax[i].grid(alpha=0.25)
ax[0].legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(out, "sanity_orig_vs_published.png"), dpi=130)

fig, ax = plt.subplots(1, 4, figsize=(17, 4), sharey=True)
cols = {"I2R2W2F2": "#555555", "I2R0W2F2": "#2a6fdb", "I2R1W2F2": "#d9822b", "I0R1W2F2": "#3a9d5d"}
for i, fo in enumerate(FOUND):
    for co in ("I2R2W2F2", "I2R0W2F2", "I2R1W2F2", "I0R1W2F2"):
        ws = surv(fo, co)
        if len(ws) < 3:
            continue
        xs, m, lo, hi = med_series(ws, S, 4)
        ax[i].plot([x / 1e6 for x in xs], m, color=cols[co], lw=2, label=f"{co} (n={len(ws)})")
    ax[i].set_title(f"{fo}: cumulative QNN, survivors"); ax[i].set_xlabel("step (millions)"); ax[i].grid(alpha=0.25)
    ax[i].legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(out, "qnn_by_condition.png"), dpi=130)

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
cl = collections.defaultdict(lambda: collections.defaultdict(list))
alive = {r["world"] + "|" + r["founder"]: r["alive"] == "1" for r in W}
for r in C:
    if r["founder"] == "orig" and r["cond"] == "I2R2W2F2" and alive[r["world"] + "|orig"] and int(r["nobs"]):
        n = int(r["nobs"]); cl["Tango"][int(r["step"])].append((int(r["parasitic"]) / n, int(r["mutual"]) / n))
for r in SP:
    if int(r["step"]) % 100000 == 0 and int(r["nobs"]):
        n = int(r["nobs"]); cl["published"][int(r["step"])].append((int(r["parasitic"]) / n, int(r["mutual"]) / n))
for j, nm in enumerate(("parasitic", "mutual")):
    for lab, col in (("Tango", "#2a6fdb"), ("published", "#d9822b")):
        xs = sorted(cl[lab])
        ax[j].plot([x / 1e6 for x in xs], [statistics.median(v[j] for v in cl[lab][x]) for x in xs], color=col, lw=2,
                   marker="o", ms=3, label="Tango orig I2R2W2F2 survivors" if lab == "Tango" else "published runs 1–4, 7–8 (our oe_scan)")
    ax[j].set_title(f"{nm} share of observed reactions (median)"); ax[j].set_xlabel("step (millions)"); ax[j].grid(alpha=0.25)
ax[0].legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(out, "classes_orig_vs_published.png"), dpi=130)
print("done")
