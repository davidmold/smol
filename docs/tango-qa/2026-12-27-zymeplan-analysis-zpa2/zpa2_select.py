#!/usr/bin/env python3
"""ZPA Step 2 (Susan Stepney, 27 Dec 2026; exploratory). Choose rare and strange reactions around phase changes.

Input: data/zpa2/zpa2_reactions.tsv from zpa2_phases_aida.py (every species triple with >= 3 products in an event
window). A triple is (side-1 species, side-0 species, product species) in one run. Rules (by hand, from looking at
the data, so the choice is exploratory):
  rare classes   for BA, AA, AB, BB, subB_in, subB_pre, supA, supB, other: the two triples with most products in any
                 window, from different runs where possible
  high-n odd     for mutA, mutB, subA_in, subA_suf: the triple with most products in any window (a "mutant" made
                 thousands of times is not a mutation)
  sinks          products made by >= 5 different (side-1, side-0) pairs in one window, with >= 1000 products in it:
                 the two pairs making most of the top sink in each such run (at most 3 runs)
Each chosen triple keeps its strongest window (event kind, step, n_window, n_run, first seen).
Writes data/zpa2_picks.tsv.   Usage: zpa2_select.py   (ends with "done")
"""
import os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
COLS = ["run", "event", "kind", "t", "side1", "side0", "product", "n_window", "n_run", "first", "rel",
        "seq1", "seq0", "seqp"]


def top(g, k, spread=True):
    g = g.sort_values("n_window", ascending=False)
    out, runs = [], set()
    for _, r in g.iterrows():
        if spread and r.run in runs:
            continue
        out.append(r)
        runs.add(r.run)
        if len(out) == k:
            break
    return out


if __name__ == "__main__":
    r = pd.read_csv(os.path.join(HERE, "data", "zpa2", "zpa2_reactions.tsv"), sep="\t", dtype=str, usecols=COLS)
    for c in ("event", "t", "n_window", "n_run", "first"):
        r[c] = r[c].astype(int)
    best = r.sort_values("n_window", ascending=False).drop_duplicates(["run", "side1", "side0", "product"])
    picks = []
    for c in ("BA", "AA", "AB", "BB", "subB_in", "subB_pre", "supA", "supB", "other"):
        picks += [(f"rare {c}", x) for x in top(best[best.rel == c], 2)]
    for c in ("mutA", "mutB", "subA_in", "subA_suf"):
        picks += [(f"high-n {c}", x) for x in top(best[best.rel == c], 1)]
    nc = r[~r.rel.isin(["eqA", "eqB"])]
    sk = nc.groupby(["run", "event", "product"]).agg(pairs=("side1", "size"), n=("n_window", "sum")).reset_index()
    sk = sk[(sk.pairs >= 5) & (sk.n >= 1000)].sort_values("n", ascending=False).drop_duplicates("run").head(3)
    for _, s in sk.iterrows():
        g = nc[(nc.run == s.run) & (nc.event == s.event) & (nc["product"] == s["product"])]
        picks += [(f"sink {s['product']} ({s.pairs} pairs, {s.n} products)", x) for x in top(g, 2, spread=False)]
    seen, rows = set(), []
    for why, x in picks:
        k = (x.run, x.side1, x.side0, x["product"])
        if k not in seen:
            seen.add(k)
            rows.append(dict(why=why, **{c: x[c] for c in COLS}))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(HERE, "data", "zpa2_picks.tsv"), sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(out[["why", "run", "kind", "t", "side1", "side0", "product", "rel", "n_window", "n_run"]].to_string())
    print("done")
