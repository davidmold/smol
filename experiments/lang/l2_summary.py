#!/usr/bin/env python3
"""Summarise lang_readouts ab.tsv per language (L2): survivors scored, regime split, exact share,
and for each readout (a_all, a_her, b_all, b_her): median real, median null, median real-null,
share of worlds with real > null, Wilcoxon signed-rank real vs null, and one-sided unpaired
Mann-Whitney (language > classic 1010) on real-minus-null over surviving worlds (spec section 5).
    l2sum.py READOUTS_DIR [mode]"""
import csv, os, sys, statistics as st
from scipy.stats import mannwhitneyu, wilcoxon

R = sys.argv[1]; mode = sys.argv[2] if len(sys.argv) > 2 else "gen"
CODES = ["1010", "1111", "2010", "1021", "1120", "2000", "2100", "2001"]
KEYS = ["a_all", "a_her", "b_all", "b_her"]


def load(code):
    p = os.path.join(R, mode, code, "ab", "ab.tsv")
    if not os.path.exists(p):
        return None
    return list(csv.DictReader(open(p), delimiter="\t"))


def f(x):
    return float(x) if x not in ("", "nan", None) else None


def med(v):
    return f"{st.median(v):.2f}" if v else "-"


data = {c: load(c) for c in CODES}
cls = [r for r in (data["1010"] or []) if r["status"] == "ok"]
for regime in (None, "replicator", "no-replicator"):
    print(f"\n=== {mode}, regime: {regime or 'all survivors'} ===")
    print("lang  worlds ok  repl/norepl  exact_share  viable_share | " +
          " | ".join(f"{k}: real null diff >0 Wp MWp" for k in KEYS))
    for c in CODES:
        rows = data[c]
        if rows is None:
            print(f"{c}  (not yet)"); continue
        ok = [r for r in rows if r["status"] == "ok"]
        sel = [r for r in ok if regime is None or r["regime"] == regime]
        ref = [r for r in cls if regime is None or r["regime"] == regime]
        nrep = sum(r["regime"] == "replicator" for r in ok)
        line = (f"{c}  {len(rows):4} {len(ok):3}  {nrep:3}/{len(ok) - nrep:<3}  "
                f"{med([f(r['exact_share']) for r in sel if f(r['exact_share']) is not None]):>6}  "
                f"{med([f(r['viable_share']) for r in sel if f(r['viable_share']) is not None]):>6} |")
        for k in KEYS:
            re = [f(r[k]) for r in sel]; nu = [f(r[k + "_null"]) for r in sel]
            d = [f(r[k + "_diff"]) for r in sel]
            pr = [(a, b) for a, b in zip(re, nu) if a is not None and b is not None]
            dd = [x for x in d if x is not None]
            try:
                wp = wilcoxon([a for a, _ in pr], [b for _, b in pr]).pvalue if len(pr) >= 5 else float("nan")
            except ValueError:
                wp = float("nan")
            cd = [f(r[k + "_diff"]) for r in ref if f(r[k + "_diff"]) is not None]
            mw = (mannwhitneyu(dd, cd, alternative="greater").pvalue
                  if c != "1010" and len(dd) >= 3 and len(cd) >= 3 else float("nan"))
            pos = sum(x > 0 for x in dd)
            line += (f" {med([a for a, _ in pr]):>6} {med([b for _, b in pr]):>6} {med(dd):>6} "
                     f"{pos}/{len(dd)} {wp:.2g} {mw:.2g} |")
        print(line)
