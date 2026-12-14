#!/usr/bin/env python3
"""(a) rescored with the point-mutation null (l2r3) next to raw (a) and the calibrated-r null (l2r2).
Per language, surviving worlds: median raw; median null and real-minus-null per world, worlds above
the null, Wilcoxon real vs null; one-sided Mann-Whitney vs classic 1010 on raw and on each diff.
Also checks that the (b), regime and share columns are identical in both runs (b does not use r).
    rescore.py OLD_DIR NEW_DIR MODE [regime]"""
import csv, os, sys, statistics as st
from scipy.stats import mannwhitneyu, wilcoxon

OLD, NEW, MODE = sys.argv[1:4]; REG = sys.argv[4] if len(sys.argv) > 4 else None
CODES = ["1010", "1111", "2010", "1021", "1120", "2000", "2100", "2001"]
SAME = ["regime", "viable_share", "exact_share", "b_all", "b_all_null", "b_her", "b_her_null", "late_A", "late_heritable"]


def load(root, c):
    p = os.path.join(root, MODE, c, "ab", "ab.tsv")
    return {r["world"]: r for r in csv.DictReader(open(p), delimiter="\t")} if os.path.exists(p) else None


def f(x):
    return float(x) if x not in ("", None) else None


def mw(x, y):
    return mannwhitneyu(x, y, alternative="greater").pvalue if len(x) >= 3 and len(y) >= 3 else float("nan")


def wx(x, y):
    try:
        return wilcoxon(x, y).pvalue if len(x) >= 5 else float("nan")
    except ValueError:
        return float("nan")


old = {c: load(OLD, c) for c in CODES}; new = {c: load(NEW, c) for c in CODES}
for c in CODES:
    if old[c] and new[c]:
        bad = [(w, k) for w in new[c] for k in SAME if old[c].get(w, {}).get(k) != new[c][w].get(k)]
        print(f"{c}: (b)/regime/share columns {'identical' if not bad else 'DIFFER ' + str(bad[:3])}")
ok = lambda rows: [r for r in rows.values() if r["status"] == "ok" and (REG is None or r["regime"] == REG)]
cls_n = ok(new["1010"]); cls_o = {r["world"]: r for r in ok(old["1010"])}
print(f"\n=== {MODE}, {REG or 'all survivors'} ===")
for key in ("a_all", "a_her"):
    print(f"\n{key}: raw med (MW raw) | calibrated-r null: null med, diff med, >0, MW diff | point null: null med, diff med, >0, Wilcoxon, MW diff")
    craw = [f(r[key]) for r in cls_n if f(r[key]) is not None]
    cdo = [f(cls_o[r["world"]][key + "_diff"]) for r in cls_n if f(cls_o[r["world"]][key + "_diff"]) is not None]
    cdn = [f(r[key + "_diff"]) for r in cls_n if f(r[key + "_diff"]) is not None]
    for c in CODES:
        if not new[c]:
            print(f"  {c} (not yet)"); continue
        S = ok(new[c]); O = {r["world"]: r for r in ok(old[c])}
        raw = [f(r[key]) for r in S if f(r[key]) is not None]
        n0 = [f(O[r["world"]][key + "_null"]) for r in S if f(O[r["world"]][key + "_null"]) is not None]
        d0 = [f(O[r["world"]][key + "_diff"]) for r in S if f(O[r["world"]][key + "_diff"]) is not None]
        pr = [(f(r[key]), f(r[key + "_null"])) for r in S if f(r[key]) is not None and f(r[key + "_null"]) is not None]
        d1 = [a - b for a, b in pr]
        me = lambda v: f"{st.median(v):6.1f}" if v else "     -"
        isc = c == "1010"
        print(f"  {c} n={len(S):3} raw {me(raw)} ({'  ref ' if isc else f'{mw(raw, craw):.3f}'}) |"
              f" {me(n0)} {me(d0)} {sum(x > 0 for x in d0):2}/{len(d0):<2} {'  ref ' if isc else f'{mw(d0, cdo):.3f}'} |"
              f" {me([b for _, b in pr])} {me(d1)} {sum(x > 0 for x in d1):2}/{len(d1):<2} {wx([a for a, _ in pr], [b for _, b in pr]):.2g}"
              f" {'  ref ' if isc else f'{mw(d1, cdn):.3f}'}")
