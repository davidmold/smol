#!/usr/bin/env python3
"""rmix death probe, time-matched comparison (exploratory, 18 Dec 2026).

The primary comparison (summary.py) measures survivors in (1.99M, 2M] and extinct worlds just before
extinction, so it compares late populations with early ones. Here each survivor is measured again in
every window used for an extinct world (survey_t.py, the same executor rule), and each extinct world
is compared with the survivors in its own window.

    matched.py worlds80.txt survey_primary.tsv survey_matched.tsv firstpass.tsv [firstpass2.tsv ...]

World rule as summary.py: R-mixed if executors of class 'firstpass' make >= half of the listed
executors' exact copies (CLASS=noFP etc. in the environment applies the same rule to another class;
the output still says "R-mixed"). Stratified by window: exact conditional test of the total count of R-mixed
extinct worlds given each window's margins (sum of independent hypergeometrics; two-sided, sum of
outcomes no more probable than the observed), and the Mantel-Haenszel common odds ratio.
Caveat printed with the result: the same 35 survivors enter every window, so the strata are not
independent samples.
"""
import collections, math, os, sys

CLASS = os.environ.get("CLASS", "firstpass")  # world rule: this class makes >= half the listed copies

worlds = {}
for l in open(sys.argv[1]):
    f = l.split()
    worlds[f[1]] = dict(fate="S" if f[0] == "S" else "D", t_ext=f[2])
cls = {}
for p in sys.argv[4:]:
    for l in list(open(p))[1:]:
        f = l.rstrip("\n").split("\t")
        cls[f[0]] = f[2]


def status(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    h = {k: i for i, k in enumerate(rows[0])}
    acc = collections.defaultdict(lambda: collections.Counter())
    for r in rows[1:]:
        acc[(r[h["world"]], r[h["window"]])][cls[r[h["seq"]]]] += int(r[h["k"]])
    return {k: (c[CLASS] >= 0.5 * sum(c.values())) for k, c in acc.items() if sum(c.values())}


prim = status(sys.argv[2])
dead = {w: (win, v) for (w, win), v in prim.items() if worlds[w]["fate"] == "D"}
surv = status(sys.argv[3])
S = sorted(w for w in worlds if worlds[w]["fate"] == "S")
assert len(dead) == 45 and len(S) == 35, (len(dead), len(S))

wins = sorted({win for win, _ in dead.values()}, key=lambda s: int(s.split("-")[0]))
print("window\tdead_n\tdead_Rmixed\tsurvivors_measured\tsurvivors_Rmixed\tsurvivor_share")
strata = []
for win in wins:
    d = [v for (ww, v) in dead.values() if ww == win]
    s = [surv[(w, win)] for w in S if (w, win) in surv]
    strata.append((sum(d), len(d) - sum(d), sum(s), len(s) - sum(s)))
    print(f"{win}\t{len(d)}\t{sum(d)}\t{len(s)}\t{sum(s)}\t{sum(s) / len(s):.3f}" if s else f"{win}\t{len(d)}\t{sum(d)}\t0\t-\t-")


def hyper(n_dead, m_yes, N):
    """P(x of the n_dead extinct worlds are R-mixed | m_yes R-mixed among N in the stratum)"""
    lc = lambda n, k: math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
    lo, hi = max(0, n_dead - (N - m_yes)), min(n_dead, m_yes)
    return {x: math.exp(lc(m_yes, x) + lc(N - m_yes, n_dead - x) - lc(N, n_dead)) for x in range(lo, hi + 1)}


dist = {0: 1.0}
obs = 0; expd = 0.0; num = den = 0.0
for a, b, c, d in strata:  # a,b dead yes/no; c,d survivors yes/no
    n = a + b + c + d
    if not (c + d):
        continue
    h = hyper(a + b, a + c, n)
    new = collections.defaultdict(float)
    for x, px in dist.items():
        for y, py in h.items():
            new[x + y] += px * py
    dist = new
    obs += a; expd += sum(x * p for x, p in h.items())
    num += a * d / n; den += b * c / n
p0 = dist[obs]
p = min(1.0, sum(v for v in dist.values() if v <= p0 * (1 + 1e-9)))
print()
print(f"extinct worlds R-mixed: observed {obs} of 45; expected from the survivors measured in the same windows {expd:.1f}")
print(f"stratified exact test (window strata), two-sided p {p:.3g}; Mantel-Haenszel OR (extinct vs survivors) "
      f"{(num / den if den else float('inf')):.3g}")
print("caveat: the same 35 survivors are measured in every window, so the window strata are not independent samples")
print()
print("survivors' R-mixed share by window (35 survivors):")
for win in wins:
    s = [surv[(w, win)] for w in S if (w, win) in surv]
    print(f"  {win}: {sum(s)}/{len(s)}")
print(f"  1990000-2000000 (primary): {sum(prim[(w, '1990000-2000000')] for w in S)}/35")
