#!/usr/bin/env python3
"""Exploratory (17 Dec 2026): Stepney & Hickinbotham's (2024) popdy-based measures (Rstringmol
python/figures.py and qnnhelpers.R qa2) on Tango worlds. Read-only on the runs.

Record points every 20k steps from step 0 to 2M (their TSTEP 20000, T = 101). Step 0 is the seed
population: popdy001.dat has no step 0 in smol runs, so the seed is taken as species 1 at 100%
(every Tango seed is one founder sequence); a converted 2021 run with a step-0 sample uses it.
An extinct world has population 0 at the record points after it died.

Measures, as their code:
- QNN (qa2, figures.qnn_plot): p(i,t) = share of species i at record point t; D = (p(i,t) -
  p(i,t-1))^2 where it rose; row t=0 is 0. Total = sum over all; also per half (t <= 1M, > 1M).
- population (figures.pop_size): molecules per record point; min and max over indices 2..50
  (40k-1M) and 51..100 (1.02M-2M), as their table.
- species count (figures.species_count): species present per record point (count > 0); new = first
  record point at which a species is present; total unique = species present at any record point.
  min/max per half as population.
- top 12 (figures.species_12abundance): species by peak abundance over record points; peak, start,
  time of the peak, end (record-point indices), sequence.
- length vs lifespan (figures.length_lifetime): species with lifespan (end - start, record points)
  > 1 and length 3..150; n species, median lifespan, median length, Spearman rho(length, lifespan).

    popdy_oe.py OUTDIR WORLDLIST     (lines: founder TAB dir; writes OUTDIR/worlds.tsv,
                                     OUTDIR/series.tsv.gz, OUTDIR/top12.tsv.gz; 'done' per world)
"""
import collections, gzip, os, statistics, sys
from multiprocessing import Pool

TSTEP, T = 20000, 101
PTS = [i * TSTEP for i in range(T)]


def op(d, f):
    p = os.path.join(d, f)
    return gzip.open(p + ".gz", "rt") if os.path.exists(p + ".gz") else open(p)


def spearman(x, y):
    def rk(v):
        o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                j += 1
            for k in range(i, j + 1):
                r[o[k]] = (i + j) / 2
            i = j + 1
        return r
    if len(x) < 3:
        return None
    a, b = rk(x), rk(y); ma, mb = statistics.mean(a), statistics.mean(b)
    num = sum((p - ma) * (q - mb) for p, q in zip(a, b))
    den = (sum((p - ma) ** 2 for p in a) * sum((q - mb) ** 2 for q in b)) ** 0.5
    return num / den if den else None


def world(arg):
    f, d = arg
    want = set(PTS)
    rec = {t: {} for t in PTS}
    for l in op(d, "popdy001.dat"):
        p = l.split(",")
        if len(p) < 3:
            continue
        s = int(p[0])
        if s in want:
            rec[s][int(p[1])] = rec[s].get(int(p[1]), 0) + int(p[2])
    if not rec[0]:
        rec[0] = {1: 1}
    seq = {}
    ids = set().union(*[set(v) for v in rec.values()])
    for l in op(d, "species.tsv"):
        t = l.rstrip("\n").split("\t")
        if len(t) >= 5 and t[0].isdigit() and int(t[0]) in ids:
            seq[int(t[0])] = t[4]
    pop = [sum(rec[t].values()) for t in PTS]
    nsp = [sum(1 for c in rec[t].values() if c > 0) for t in PTS]
    first = {}; last = {}; peak = {}; tpeak = {}
    for i, t in enumerate(PTS):
        for s, c in rec[t].items():
            if c > 0:
                first.setdefault(s, i); last[s] = i
                if c > peak.get(s, 0):
                    peak[s] = c; tpeak[s] = i
    new = [0] * T
    for s, i in first.items():
        new[i] += 1
    q = [0.0] * T; prev = None
    for i, t in enumerate(PTS):
        n = pop[i]
        cur = {s: c / n for s, c in rec[t].items()} if n else {}
        if prev is not None:
            q[i] = sum((v - prev.get(s, 0.0)) ** 2 for s, v in cur.items() if v > prev.get(s, 0.0))
        prev = cur
    h1, h2 = slice(2, 51), slice(51, 101)
    top = sorted(peak, key=lambda s: -peak[s])[:12]
    life, ln = [], []
    for s in first:
        L = last[s] - first[s]; sl = len(seq.get(s, ""))
        if L > 1 and 3 <= sl <= 150:
            life.append(L); ln.append(sl)
    alive = pop[-1] > 0
    nm = os.path.basename(d); tango = nm.startswith("I") and "_WORLD" in nm
    row = dict(founder=f, world=nm, cond=nm[:8] if tango else "-",
               layout=nm.split("_")[1] if tango else "-", alive=int(alive),
               qnn_total=sum(q), qnn_h1=sum(q[1:51]), qnn_h2=sum(q[51:]),
               pop_min1=min(pop[h1]), pop_max1=max(pop[h1]), pop_min2=min(pop[h2]), pop_max2=max(pop[h2]),
               sp_min1=min(nsp[h1]), sp_max1=max(nsp[h1]), sp_min2=min(nsp[h2]), sp_max2=max(nsp[h2]),
               unique=len(first), new_mean=statistics.mean(new[1:]),
               top1_peak=peak[top[0]] if top else 0, top12_peak_sum=sum(peak[s] for s in top),
               top1_len=len(seq.get(top[0], "")) if top else 0,
               ll_n=len(life), ll_life_med=statistics.median(life) if life else None,
               ll_len_med=statistics.median(ln) if ln else None, ll_rho=spearman(ln, life))
    series = [f"{row['world']}\t{f}\t{PTS[i]}\t{pop[i]}\t{nsp[i]}\t{new[i]}\t{q[i]:.6f}" for i in range(T)]
    tops = [f"{row['world']}\t{f}\t{k + 1}\t{peak[s]}\t{first[s]}\t{tpeak[s]}\t{last[s]}\t{seq.get(s, '')}"
            for k, s in enumerate(top)]
    return d, row, series, tops


if __name__ == "__main__":
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    W = [l.rstrip("\n").split("\t") for l in open(sys.argv[2]) if l.strip()]
    rows = []
    with gzip.open(os.path.join(out, "series.tsv.gz"), "wt") as fs, gzip.open(os.path.join(out, "top12.tsv.gz"), "wt") as ft:
        fs.write("world\tfounder\tstep\tpop\tspecies\tnew\tqnn\n")
        ft.write("world\tfounder\trank\tpeak\tstart\ttpeak\tend\tseq\n")
        with Pool(int(os.environ.get("JOBS", "4"))) as pool:
            for d, row, series, tops in pool.imap(world, W):
                rows.append(row); fs.write("\n".join(series) + "\n"); ft.write("\n".join(tops) + "\n" if tops else "")
                print("done", d, flush=True)
    keys = list(rows[0])
    with open(os.path.join(out, "worlds.tsv"), "w") as fw:
        fw.write("\t".join(keys) + "\n")
        for r in rows:
            fw.write("\t".join("" if r[k] is None else (f"{r[k]:.6f}" if isinstance(r[k], float) else str(r[k])) for k in keys) + "\n")
    print("done all", flush=True)
