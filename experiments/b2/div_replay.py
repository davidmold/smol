#!/usr/bin/env python3
"""Replay a V_DEBUG run's division draws from RANDSEED, independently of the simulator (the
V3s (b) follow-up): vesicle v's division stream is seeded by mix64(key ^ mix64(4 << 56 ^ v));
V_CAP f64 draws send each sub-slot's molecule to B (< 0.5), then below(m) picks among the m
empty Moore neighbours in neighbour order (dy -1, 0, 1 outer; dx -1, 0, 1 inner), or below(8)
the neighbour to replace. Checks every logged division against that, and prints the chosen
index's distribution per m.

    div_replay.py RUN_DIR [RUN_DIR ...]
"""
import gzip, os, sys
from collections import defaultdict
from death_replay import X, mix64, conf, ncolours

def moore(v, gx, gy):
    x, y = v % gx, v // gx
    return [((y + dy) % gy) * gx + (x + dx) % gx for dy in (-1, 0, 1) for dx in (-1, 0, 1) if dx or dy]

hist = defaultdict(lambda: defaultdict(int))
for run in sys.argv[1:]:
    c = conf(run)
    g = lambda k, d: type(d)(float(c[k])) if k in c else d
    seed, gx, gy, cap = g("RANDSEED", 1), g("VGRIDX", 20), g("VGRIDY", 20), g("V_CAP", 40)
    shuf, mig, mf = g("V_SHUFFLE", 0), g("V_MIGRATE", 0), g("V_MIGRATE_FRAC", 1.0)
    ncol = ncolours(gx, gy)
    divs, mem = defaultdict(list), defaultdict(dict)
    with gzip.open(os.path.join(run, "vdebug.tsv.gz"), "rt") as f:
        for l in f:
            if not l.startswith("R\t"):
                continue
            p = l.rstrip("\n").split("\t")[1:]
            if p[1] in ("4", "5"):
                p = [int(x) for x in p]
                if p[1] == 4: divs[p[0]].append(p[2:])
                else: mem[(p[0], p[2])][p[3]] = p[5]
    last = max(divs) if divs else 0
    r = X(seed); bad = n = 0
    for t in range(1, last + 1):
        key = r.u64()
        for i in range(ncol - 1, 0, -1):
            r.below(i + 1)
        if (shuf and t % shuf == 0) or (mig and mf > 0 and t % mig == 0):
            r.u64()
        for d in divs.get(t, ()):
            v, u, over, nB, m, emp = d[0], d[3], d[4], d[5], d[6], d[7:7 + max(d[6], 0)]
            q = X(mix64(key ^ mix64((4 << 56) ^ v)))
            toB = [q.f64() < 0.5 for _ in range(cap)]
            ok = toB == [bool(mem[(t, v)].get(k)) for k in range(cap)] and sum(toB) == nB
            nb = moore(v, gx, gy)
            if nB > 0:
                if m > 0:
                    empo = [x for x in nb if x in set(emp)]
                    j = q.below(m); ok &= empo[j] == u and over == 0
                    hist[m][j] += 1
                else:
                    ok &= nb[q.below(8)] == u and over == 1
            n += 1; bad += not ok
            if not ok and bad <= 3: print(f"  {run} step {t} vesicle {v}: replay differs")
    print(f"{run}: {n} divisions replayed, {bad} differ")
print("chosen index (neighbour order) per m:")
for m in sorted(hist):
    print(f"  m {m}: " + " ".join(str(hist[m][j]) for j in range(m)))
