#!/usr/bin/env python3
"""Generations per world (docs/language_search.md section 4: generation matching).

    gen.py RUN_DIR... [--from S] [--to T]

G(t) = sum over 1000-step rows of (exact copies placed in the row) / (population at the row's
step). An exact copy is a product of the template's species (copies.tsv: product == template, or
== maker), placed (OFFSPRINGLOG's 7th column). Prints per world: G at the last row, and the rate
of generations per 1000 steps between --from and --to.
"""
import argparse, gzip, os, statistics
ap = argparse.ArgumentParser(); ap.add_argument("runs", nargs="+")
ap.add_argument("--from", dest="t0", type=int, default=0); ap.add_argument("--to", dest="t1", type=int, default=10**12)
a = ap.parse_args()
op = lambda d, f: gzip.open(os.path.join(d, f + ".gz"), "rt") if os.path.exists(os.path.join(d, f + ".gz")) else open(os.path.join(d, f))
rates = []
for d in a.runs:
    pop = {}
    for l in op(d, "popdy001.dat"):
        t, s, n = l.strip().split(",")
        t = int(t)
        if t % 1000 == 0:
            pop[t] = pop.get(t, 0) + int(n)
    ex = {}
    for l in op(d, "copies.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) < 7 or not f[0].isdigit():
            continue
        t, mk, tp, pr, placed = int(f[0]), f[1], f[2], f[3], int(f[6])
        if pr == tp or pr == mk:
            ex[t] = ex.get(t, 0) + placed
    G = 0.0; g0 = g1 = None; last = 0
    for t in sorted(ex):
        n = pop.get(t) or pop.get(t - 1000)
        if n:
            G += ex[t] / n
        last = t
        if t <= a.t0: g0 = G
        if t <= a.t1: g1 = (t, G)
    r = None
    if g0 is not None and g1 and g1[0] > a.t0:
        r = (g1[1] - g0) / ((g1[0] - a.t0) / 1000)
        rates.append(r)
    print(f"{d}\tG={G:.2f}\tlast={last}\tgen_per_1000={r if r is None else round(r, 4)}")
if rates:
    print(f"# median generations per 1000 steps {statistics.median(rates):.4f} over {len(rates)} worlds")
