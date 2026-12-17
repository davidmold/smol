#!/usr/bin/env python3
"""Exploratory (17 Dec 2026): C3 effect sizes from c3cut.py shares output, with and without cut
releases. Effect as t2_confirm.py's surv_stat: per-layout difference of survivor means (A - B),
averaged with weights n_A + n_B of the layout. A = I2R0W2F2 (sr4: I2R0W2F2 + I0R1W2F2), B =
I2R2W2F2. No tests. Also checks the 'old' shares against t2c/results/worlds.tsv (m_self, m_hyper).

    c3effects.py shares.tsv WORLDS.tsv
"""
import collections, sys

A0, AP, STD = "I2R0W2F2", "I0R1W2F2", "I2R2W2F2"
rows = [dict(zip(h, l.rstrip("\n").split("\t"))) for h in [None] for l in []]
L = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])]
H = L[0]; rows = [dict(zip(H, r)) for r in L[1:]]
ref = {}
for i, l in enumerate(open(sys.argv[2])):
    p = l.rstrip("\n").split("\t")
    if i == 0:
        h = p; continue
    r = dict(zip(h, p)); ref[(r["founder"], r["world"])] = r

bad = 0
for r in rows:
    w = ref[(r["founder"], r["world"])]
    for a, b in (("old_self", "m_self"), ("old_hyper", "m_hyper")):
        x, y = r[a], w[b]
        if (x == "") != (y == "") or (x and abs(float(x) - float(y)) > 1e-4):
            bad += 1; print("MISMATCH", r["founder"], r["world"], a, x, y)
print(f"check vs worlds.tsv: {len(rows)} worlds, {bad} mismatches")


def eff(f, key):
    A = [A0, AP] if f == "sr4" else [A0]
    g = collections.defaultdict(lambda: ([], []))
    for r in rows:
        if r["founder"] != f or r[key] == "":
            continue
        if r["cond"] in A or r["cond"] == STD:
            g[r["world"].split("_")[1]][0 if r["cond"] in A else 1].append(float(r[key]))
    num = den = 0.0
    for a, b in g.values():
        if a and b:
            w = len(a) + len(b); num += w * (sum(a) / len(a) - sum(b) / len(b)); den += w
    return num / den if den else None


print("\nper arm: survivors with a value, mean self / hyper old -> new, copies, dropped")
for f in ("orig", "sr4", "P16"):
    for cond in ([A0, AP, STD] if f == "sr4" else [A0, STD]):
        R = [r for r in rows if r["founder"] == f and r["cond"] == cond]
        m = lambda k: (lambda v: sum(v) / len(v) if v else float("nan"))([float(r[k]) for r in R if r[k] != ""])
        n = sum(1 for r in R if r["old_self"] != "")
        on = sum(int(r["old_n"]) for r in R); dr = sum(int(r["dropped"]) for r in R)
        print(f"  {f:4} {cond}: n {n:2}  self {m('old_self'):.4f} -> {m('new_self'):.4f}  hyper "
              f"{m('old_hyper'):.4f} -> {m('new_hyper'):.4f}  copies {on}  dropped {dr} ({dr / on:.4f})")
print("\nC3 effects (A - B), old -> new:")
for f in ("orig", "sr4", "P16"):
    for e in ("self", "hyper"):
        print(f"  C3-{f}-{e}: {eff(f, 'old_' + e):+.4f} -> {eff(f, 'new_' + e):+.4f}")
