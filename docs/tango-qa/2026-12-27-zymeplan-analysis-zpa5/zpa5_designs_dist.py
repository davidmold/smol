#!/usr/bin/env python3
"""ZPA Step 5 (Susan Stepney, 27 Dec 2026; exploratory). Design families of in vivo reactions: what they are, over
time, across the 40 runs (arenas), and around phase changes.

Input: data/zpa5/FD_triplesig.tsv (zpa5_classify.py), FD_triples.tsv, FD_events.tsv, FD_runs.tsv (zpa5_aida.py).
Each classified triple's products are given its signature (zpa5_signature.signature) and design family
(zpa5_signature.family: by pattern, so a signature not seen in ZPA Steps 1-2 still gets a family; "new" marks a
signature not among the 49 calibrated ZPA1-2 reactions). Shares are of products, over the classified triples.
  signatures   product share of each signature, with the ZPA1-2 design(s) it matches
  periods      family shares in 0-0.2M, 0.2-0.5M, 0.5-1M, 1-2M
  runs         family shares per run (with world, and for orig survived / extinct step)
  events       family shares in the 50k bins overlapping each event window, minus the shares in the same bins over
               all runs of the founder pooled (a time-matched baseline), averaged over events of each kind; n of
               events, and how many are above the baseline
Writes data/zpa5_dist_FD.json, and for orig data/zpa5_runs_orig.png (family shares per run).
Usage: zpa5_designs_dist.py FD [FD ...]   (ends with "done")
"""
import json, os, sys
from collections import defaultdict
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa5_signature as G  # noqa: E402

D = os.path.join(HERE, "data", "zpa5")
FAMS = ["copyoff", "autocopyoff", "selfcopy", "regrow", "retail", "shed", "copyoffpart", "graft", "pinch", "donateshed",
        "release A", "release B", "copy, no cut", "other", "inert", "ambiguous", "unmatched", "maxlen", "error"]
PER = [(0, 4, "0-0.2M"), (4, 10, "0.2-0.5M"), (10, 20, "0.5-1M"), (20, 40, "1-2M")]


def load(fd):
    ts = pd.read_csv(os.path.join(D, f"{fd}_triplesig.tsv"), sep="\t", dtype=str, keep_default_na=False)
    tri = pd.read_csv(os.path.join(D, f"{fd}_triples.tsv"), sep="\t", dtype=str, keep_default_na=False,
                      usecols=["run", "side1", "side0", "product", "bins"])
    ts = ts.merge(tri, on=["run", "side1", "side0", "product"], how="left")
    ts["n"] = ts.n.astype(int)
    fam = {s: G.family(s) for s in ts.signature.unique()}
    ts["fam"] = ts.signature.map(fam)
    return ts


def binarr(ts):
    """run -> family -> 40-bin product counts."""
    out = defaultdict(lambda: defaultdict(lambda: np.zeros(40)))
    for r in ts.itertuples():
        a = out[r.run][r.fam]
        for kv in r.bins.split(","):
            if kv:
                i, v = kv.split(":")
                a[int(i)] += int(v)
    return out


def shares(d):
    tot = sum(d.values())
    return {k: float(v / tot) for k, v in sorted(d.items(), key=lambda kv: -kv[1])} if tot else {}


def main(fd):
    cal = G.calibrate()
    ts = load(fd)
    tot = ts.n.sum()
    sg = ts.groupby("signature").n.sum().sort_values(ascending=False)
    sigs = []
    for s, n in sg.head(40).items():
        sigs.append(dict(signature=s, share=float(n / tot), family=G.family(s),
                         designs=" | ".join(", ".join(cal.get(x, ["NEW"])) for x in s.split(" | "))
                         if s not in ("unmatched", "no reaction") else ""))
    B = binarr(ts)
    ru = pd.read_csv(os.path.join(D, f"{fd}_runs.tsv"), sep="\t")
    ext = {r.run: (None if pd.isna(r.extinct) else int(r.extinct)) for r in ru.itertuples()}
    per = {}
    for a, b, lab in PER:
        acc = defaultdict(float)
        for run in B:
            for f, v in B[run].items():
                acc[f] += v[a:b].sum()
        per[lab] = shares(acc)
    runs = {}
    for run in sorted(B):
        runs[run] = dict(ext=ext.get(run), world=run[:2], fams=shares({f: v.sum() for f, v in B[run].items()}))
    ev = pd.read_csv(os.path.join(D, f"{fd}_events.tsv"), sep="\t")
    diffs = defaultdict(lambda: defaultdict(list))
    for e in ev.itertuples():
        if e.run not in B:
            continue
        b0, b1 = e.w0 // 50000, min(e.w1 // 50000, 39)
        pool = defaultdict(float)                  # time-matched baseline: the same bins, all runs pooled
        for rr in B:
            for f, v in B[rr].items():
                pool[f] += v[b0:b1 + 1].sum()
        base = shares(pool)
        win = shares({f: v[b0:b1 + 1].sum() for f, v in B[e.run].items()})
        if not win:
            continue
        for f in set(base) | set(win):
            diffs[e.kind][f].append(win.get(f, 0) - base.get(f, 0))
    events = {k: {f: dict(mean=float(np.mean(v)), n=len(v), pos=int(sum(x > 0 for x in v))) for f, v in fs.items()}
              for k, fs in diffs.items()}
    res = dict(founder=fd, classified_products=int(tot), signatures=sigs, overall=shares(ts.groupby("fam").n.sum()
                                                                                          .to_dict()),
               periods=per, runs=runs, events=events,
               new_signature_share=float(sum(n for s, n in sg.items() if s not in ("unmatched", "no reaction")
                                             and any(x not in cal for x in s.split(" | "))) / tot))
    json.dump(res, open(os.path.join(HERE, "data", f"zpa5_dist_{fd}.json"), "w"), indent=1)
    print(f"== {fd}: {tot:,} classified products; new-signature share {res['new_signature_share']:.1%}")
    print("   overall", {k: round(v, 3) for k, v in res["overall"].items() if v > 0.002})
    for s in sigs[:22]:
        print(f"   {s['share']:6.1%} {s['family']:12s} {s['designs'][:30]:30s} {s['signature']}")
    for lab, p in per.items():
        print("  ", lab, {k: round(v, 3) for k, v in p.items() if v > 0.01})
    for k, fs in events.items():
        print("   event", k, {f: (round(q['mean'], 3), f"{q['pos']}/{q['n']}") for f, q in
                               sorted(fs.items(), key=lambda kv: -abs(kv[1]['mean']))[:5]})
    return res


if __name__ == "__main__":
    for fd in sys.argv[1:]:
        main(fd)
    print("done")
