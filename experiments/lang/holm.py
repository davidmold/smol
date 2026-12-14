#!/usr/bin/env python3
"""Main comparison (David, 13 Dec 2026): within the replicator regime only, each language vs classic
1010 on (a) (real minus the point-mutation null, l2r3) and (b) (real minus its null), one-sided
Mann-Whitney, Holm-corrected across the 7 comparisons of each readout. Raw (a) also tested. Then the
regime split per language, and the no-replicator worlds described (not ranked).
    holm.py ROOT MODE     (env RULE=vshare: replicator by viable share >= 0.5, as T2)"""
import csv, os, sys, statistics as st
from scipy.stats import mannwhitneyu

ROOT, MODE = sys.argv[1:3]
CODES = ["1010", "1111", "2010", "1021", "1120", "2000", "2100", "2001"]
OTHERS = CODES[1:]
READ = [("a_all", "a_all_diff"), ("a_her", "a_her_diff"), ("b_all", "b_all_diff"), ("b_her", "b_her_diff"),
        ("a_all raw", "a_all"), ("a_her raw", "a_her")]


def f(x):
    return float(x) if x not in ("", None) else None


def load(c):
    return [r for r in csv.DictReader(open(os.path.join(ROOT, MODE, c, "ab", "ab.tsv")), delimiter="\t") if r["status"] == "ok"]


def holm(ps):
    """Holm step-down adjusted p-values (same order as ps; nan kept as nan)"""
    idx = sorted((p, i) for i, p in enumerate(ps) if p == p)
    m = len(idx); adj = [float("nan")] * len(ps); run = 0.0
    for k, (p, i) in enumerate(idx):
        run = max(run, min(1.0, (m - k) * p)); adj[i] = run
    return adj


D = {c: load(c) for c in CODES}
# RULE=vshare (14 Dec 2026, same rule as T2): replicator if >= 50% of the late A_w molecules are
# viable (ab.tsv viable_share); default (unset): the most abundant late species is viable
RULE = os.environ.get("RULE", "top")
if RULE == "vshare":
    for c in CODES:
        for r in D[c]:
            r["regime"] = "replicator" if float(r["viable_share"]) >= 0.5 else "no-replicator"
    print("regime rule: viable share of late A_w molecules >= 0.5")
rep = {c: [r for r in D[c] if r["regime"] == "replicator"] for c in CODES}
print(f"=== {MODE}: replicator regime only; one-sided MW vs 1010, Holm across 7 languages per readout ===")
print("cells: median (n) | p raw -> p Holm")
for name, col in READ:
    ref = [f(r[col]) for r in rep["1010"] if f(r[col]) is not None]
    vals = {c: [f(r[col]) for r in rep[c] if f(r[col]) is not None] for c in OTHERS}
    ps = [mannwhitneyu(vals[c], ref, alternative="greater").pvalue if len(vals[c]) >= 3 else float("nan") for c in OTHERS]
    ad = holm(ps)
    cells = [f"1010 {st.median(ref):.1f} ({len(ref)})"] + [
        f"{c} {st.median(vals[c]) if vals[c] else float('nan'):.1f} ({len(vals[c])}) {p:.3f}->{q:.3f}{'*' if q < 0.05 else ''}"
        for c, p, q in zip(OTHERS, ps, ad)]
    print(f"{name:10} " + " | ".join(cells))
print(f"\nregime split per language (surviving worlds): replicator / no-replicator (share replicator)")
print("  " + "  ".join(f"{c} {len(rep[c])}/{len(D[c]) - len(rep[c])} ({len(rep[c]) / len(D[c]):.2f})" for c in CODES))
print(f"\nno-replicator worlds, described (medians; not ranked): n, exact share, viable share, a_all real/point null, b_all real/null, b_her real/null, late A_w species")
for c in CODES:
    S = [r for r in D[c] if r["regime"] != "replicator"]
    if not S:
        print(f"  {c} none"); continue
    m = lambda k: st.median(f(r[k]) for r in S if f(r[k]) is not None)
    print(f"  {c} n={len(S):2} exact {m('exact_share'):.2f} viable {m('viable_share'):.2f} a_all {m('a_all'):.1f}/{m('a_all_null'):.1f}"
          f" b_all {m('b_all'):.1f}/{m('b_all_null'):.1f} b_her {m('b_her'):.1f}/{m('b_her_null'):.1f} late_A {m('late_A'):.0f}")
