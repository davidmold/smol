#!/usr/bin/env python3
"""ZPA Step 5 (Susan Stepney, 27 Dec 2026; exploratory). The six founders under POINTERS 2222 compared: dynamics,
phase-change events and product classes, from data/zpa5/FD_{series,events,bins,runs}.tsv (zpa5_aida.py).
Per founder (40 runs each): extinctions; N, bound fraction, richness, Shannon and dominant share (medians over runs
of the run mean over 1-2M, alive runs only); events per run by kind (the Step 2 thresholds); product shares by class
over the whole run and in four periods; self-reaction share. Writes data/zpa5_founders.json and
data/zpa5_founders.png (N over time, median and 10-90% band across runs, per founder).
Usage: zpa5_founders.py   (ends with "done")
"""
import json, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data", "zpa5")
FDS = ["orig", "P16", "S16", "padsr4", "pi1", "sr4"]
CL = ["eqA", "eqB", "mutA", "mutB", "AA", "BB", "AB", "BA", "supA", "supB", "subA", "subB", "other"]
PER = [(0, 4, "0-0.2M"), (4, 10, "0.2-0.5M"), (10, 20, "0.5-1M"), (20, 40, "1-2M")]


def summary(fd):
    se = pd.read_csv(os.path.join(D, f"{fd}_series.tsv"), sep="\t", dtype={"dominant": str})
    ev = pd.read_csv(os.path.join(D, f"{fd}_events.tsv"), sep="\t")
    bi = pd.read_csv(os.path.join(D, f"{fd}_bins.tsv"), sep="\t")
    ru = pd.read_csv(os.path.join(D, f"{fd}_runs.tsv"), sep="\t")
    late = se[(se.t > 1000000)]
    g = late.groupby("run")
    m = pd.DataFrame(dict(N=g.N.mean(), bound=(late.nbound / late.N.clip(lower=1)).groupby(late.run).mean(),
                          richness=g.richness.mean(), shannon=g.shannon.mean(), share=g.share.mean()))
    out = dict(founder=fd, runs=len(ru), extinct=int(ru.extinct.notna().sum()),
               ext_steps=sorted(int(x) for x in ru.extinct.dropna()),
               late_alive=len(m), late={k: float(m[k].median()) for k in m.columns} if len(m) else {},
               events_per_run={k: float((ev.kind == k).sum() / len(ru)) for k in ("bloom", "die-off", "takeover",
                                                                                   "extinction")})
    tot = bi[CL].sum()
    out["classes"] = {k: float(tot[k] / tot.sum()) for k in CL}
    out["self"] = float(bi.self.sum() / bi.products.sum())
    out["periods"] = {}
    for a, b, lab in PER:
        x = bi[(bi.bin >= a) & (bi.bin < b)]
        s = x[CL].sum()
        out["periods"][lab] = {k: float(s[k] / max(s.sum(), 1)) for k in CL} | {
            "self": float(x.self.sum() / max(x.products.sum(), 1)),
            "prod_per_bin_run": float(x.products.sum() / max(len(x[x.products > 0]), 1))}
    piv = se.pivot_table(index="t", columns="run", values="N")
    piv = piv.reindex(range(1000, 2000001, 1000)).fillna(0)
    out["_curve"] = (piv.index.values, np.percentile(piv.values, [10, 50, 90], axis=1))
    return out


if __name__ == "__main__":
    res = [summary(fd) for fd in FDS]
    fig, axs = plt.subplots(2, 3, figsize=(11, 5.6), sharex=True, sharey=True)
    for ax, r in zip(axs.flat, res):
        t, (lo, me, hi) = r["_curve"]
        ax.fill_between(t / 1e6, lo, hi, color="#9ecae1", lw=0)
        ax.plot(t / 1e6, me, color="#1f4e79", lw=1.2)
        ax.set_title(f"{r['founder']}: {r['extinct']}/{r['runs']} extinct", fontsize=9.5, loc="left")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(labelsize=8)
        ax.grid(axis="y", color="#ececec", lw=0.6)
    for ax in axs[1]:
        ax.set_xlabel("step (millions)", fontsize=8.5)
    for ax in axs[:, 0]:
        ax.set_ylabel("molecules", fontsize=8.5)
    fig.suptitle("POINTERS 2222, 40 runs per founder: number of molecules, median (line) and 10-90% of runs (band; "
                 "an extinct run counts 0). Exploratory.", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "data", "zpa5_founders.png"), dpi=130)
    for r in res:
        r.pop("_curve")
        print(r["founder"], "extinct", r["extinct"], "| late", {k: round(v, 3) for k, v in r["late"].items()},
              "| events/run", {k: round(v, 2) for k, v in r["events_per_run"].items()},
              "| self", round(r["self"], 3))
        print("    classes", {k: round(v, 4) for k, v in r["classes"].items() if v > 0.0005})
        for lab, p in r["periods"].items():
            print("    ", lab, "copies", round(p["eqA"] + p["eqB"], 3), "eqA", round(p["eqA"], 3), "self",
                  round(p["self"], 3), "sub", round(p["subA"] + p["subB"], 4), "mut", round(p["mutA"] + p["mutB"], 4))
    json.dump(res, open(os.path.join(HERE, "data", "zpa5_founders.json"), "w"), indent=1)
    print("done")
