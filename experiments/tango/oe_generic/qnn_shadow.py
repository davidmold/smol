#!/usr/bin/env python3
"""EXPLORATORY, OUR OWN CONSTRUCTION (17 Dec 2026): a Bedau-style neutral shadow for QNN, per world.
Stepney & Hickinbotham (2024) use no shadow for QNN (their section 3.1: QNN is for when no neutral
shadow is available). This shadow is ours, built from popdy001.dat and species.tsv only (no new runs).

Popdy is read on a grid of R steps (R = 20000 by default: the only resolution common to all 8
published runs (runs 1-4 sampled every 20k, 5-8 every 10k), so Tango and published runs count
turnover the same way; R = 1000 is Tango's own resolution). For each transition
k-1 -> k on the grid, from the real counts c(k-1), c(k):
  - species births: species first seen at k (never before on the grid) enter the shadow as the same
    new species with their real count c_i(k);
  - every other species: births B = sum of rises max(c_i(k) - c_i(k-1), 0), deaths D = sum of falls.
The shadow (counts s, total = real N(k-1)) then loses D molecules chosen at random with respect to
species (multivariate hypergeometric), gains B molecules whose parent species is chosen at random in
proportion to abundance after the deaths (multinomial), and gains the new species. So the shadow
keeps the real population N(k) and the real species births (identity, time and size) at every grid
point; which species lose and gain molecules is neutral. Births and deaths are net changes per grid
interval (the turnover visible at resolution R, a lower bound on the real turnover).

Start: the shadow equals the real composition at the first grid sample (Tango: step R, as popdy has
no step 0; published: step 0). QNN uses popdy_oe.py's formula (copied unchanged; record point 0 is
the seed at 100% for Tango, as there) on record points every 20k, total and per half.
10 shadow replicates per world, seeded from (world name, founder, replicate): deterministic.

    qnn_shadow.py OUT.tsv WORLDLIST [--res R] [--reps N] [--validate VAL.tsv]
OUT rows: founder world cond layout alive res obs_total obs_h1 obs_h2 obs_entry rep sh_total sh_h1 sh_h2 sh_entry
    (*_entry: the part of the total from species absent at the previous record point)
VAL (with --validate): per grid point: world rep step N_real N_shadow newsp_real newsp_shadow
    births_real births_applied deaths_real deaths_applied species_real species_shadow
    sptsv_born (species.tsv births in the interval)
"""
import collections, gzip, os, sys, zlib
from multiprocessing import Pool

import numpy as np

TSTEP, T = 20000, 101
PTS = [i * TSTEP for i in range(T)]


def opt(k, d):
    return sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d


RES = int(opt("--res", "20000")); REPS = int(opt("--reps", "10")); VAL = opt("--validate", None)


def op(d, f):
    p = os.path.join(d, f)
    return gzip.open(p + ".gz", "rt") if os.path.exists(p + ".gz") else open(p)


def qnn(rec):
    """popdy_oe.py's QNN, unchanged: rec = {record step: {species: count}}"""
    pop = [sum(rec[t].values()) for t in PTS]
    q = [0.0] * T; prev = None
    for i, t in enumerate(PTS):
        n = pop[i]
        cur = {s: c / n for s, c in rec[t].items()} if n else {}
        if prev is not None:
            q[i] = sum((v - prev.get(s, 0.0)) ** 2 for s, v in cur.items() if v > prev.get(s, 0.0))
        prev = cur
    return sum(q), sum(q[1:51]), sum(q[51:])


def qnn_entry(rec):
    """the part of qnn()'s total from species absent at the previous record point (first entries and
    re-entries); not in their code, added to show how much of QNN the shadow shares by construction"""
    q = 0.0; prev = None
    for t in PTS:
        n = sum(rec[t].values())
        cur = {s: c / n for s, c in rec[t].items()} if n else {}
        if prev is not None:
            q += sum(v * v for s, v in cur.items() if v > 0 and prev.get(s, 0.0) == 0)
        prev = cur
    return q


def world(arg):
    f, d = arg
    grid = {}; present = set()
    for l in op(d, "popdy001.dat"):
        p = l.split(",")
        if len(p) < 3:
            continue
        s = int(p[0]); present.add(s)
        if s % RES == 0 and s <= PTS[-1]:
            g = grid.setdefault(s, {}); g[int(p[1])] = g.get(int(p[1]), 0) + int(p[2])
    steps = list(range(0, PTS[-1] + 1, RES))
    gaps = [s for s in steps if s and s not in present and any(x > s for x in present)]
    if gaps:
        raise RuntimeError(f"{d}: popdy has no sample at grid step {gaps[0]} (grid {RES} finer than its sampling)")
    for s in steps:
        grid.setdefault(s, {})
    has0 = bool(grid[0])
    born = collections.Counter()
    if VAL:
        for l in op(d, "species.tsv"):
            t = l.rstrip("\n").split("\t")
            if len(t) >= 2 and t[0].isdigit():
                born[(int(t[1]) + RES - 1) // RES * RES] += 1
    # observed QNN, as popdy_oe.py
    obs = {t: dict(grid[t]) for t in PTS}
    if not obs[0]:
        obs[0] = {1: 1}
    o = qnn(obs) + (qnn_entry(obs),)
    start = 0 if has0 else RES
    # transitions on the grid
    seen = set(grid[start]); trans = []
    for a, b in zip(steps, steps[1:]):
        if b <= start:
            continue
        ca, cb = grid[a], grid[b]
        new = {s: c for s, c in cb.items() if c > 0 and s not in seen}
        seen |= set(new)
        B = D = 0
        for s in set(ca) | set(cb):
            if s in new:
                continue
            dlt = cb.get(s, 0) - ca.get(s, 0)
            if dlt > 0:
                B += dlt
            else:
                D -= dlt
        trans.append((b, new, B, D))
    nm = os.path.basename(d); tango = nm.startswith("I") and "_WORLD" in nm
    alive = int(sum(grid[PTS[-1]].values()) > 0)
    rows, val = [], []
    for rep in range(REPS):
        rng = np.random.default_rng([rep, zlib.crc32(f"{f}|{nm}".encode())])
        ids = list(grid[start]); cnt = np.array([grid[start][s] for s in ids], dtype=np.int64)
        srec = {t: {} for t in PTS}; sseen = set(ids)
        if start in srec:
            srec[start] = dict(grid[start])
        if 0 in srec and not srec[0]:
            srec[0] = {1: 1}
        for b, new, B, D in trans:
            pre = cnt.copy()
            if D:
                cnt = cnt - rng.multivariate_hypergeometric(cnt, D, method="marginals")
            Da = int(pre.sum() - cnt.sum()); Ba = 0
            if B:
                base = cnt if cnt.sum() > 0 else pre
                add = rng.multinomial(B, base / base.sum()); cnt = cnt + add; Ba = int(add.sum())
            if new:
                ids += list(new); cnt = np.concatenate([cnt, np.array(list(new.values()), dtype=np.int64)])
            keep = cnt > 0
            if not keep.all():
                ids = [s for s, k in zip(ids, keep) if k]; cnt = cnt[keep]
            snew = sum(1 for s in ids if s not in sseen); sseen.update(ids)
            if b in srec:
                srec[b] = dict(zip(ids, cnt.tolist()))
            if VAL and rep < 2:
                val.append(f"{f}\t{nm}\t{rep}\t{b}\t{sum(grid[b].values())}\t{int(cnt.sum())}\t{len(new)}\t{snew}\t"
                           f"{B}\t{Ba}\t{D}\t{Da}\t{sum(1 for c in grid[b].values() if c > 0)}\t{len(ids)}\t{born[b]}")
        sh = qnn(srec) + (qnn_entry(srec),)
        rows.append(f"{f}\t{nm}\t{nm[:8] if tango else '-'}\t{nm.split('_')[1] if tango else '-'}\t{alive}\t{RES}\t"
                    f"{o[0]:.6f}\t{o[1]:.6f}\t{o[2]:.6f}\t{o[3]:.6f}\t{rep}\t{sh[0]:.6f}\t{sh[1]:.6f}\t{sh[2]:.6f}\t{sh[3]:.6f}")
    return d, rows, val


if __name__ == "__main__":
    out, wl = sys.argv[1], sys.argv[2]
    W = [l.rstrip("\n").split("\t") for l in open(wl) if l.strip()]
    with open(out, "w") as fo, Pool(int(os.environ.get("JOBS", "4"))) as pool:
        fv = open(VAL, "w") if VAL else None
        fo.write("founder\tworld\tcond\tlayout\talive\tres\tobs_total\tobs_h1\tobs_h2\tobs_entry\trep\tsh_total\tsh_h1\tsh_h2\tsh_entry\n")
        if fv:
            fv.write("founder\tworld\trep\tstep\tN_real\tN_shadow\tnewsp_real\tnewsp_shadow\tbirths_real\tbirths_applied\t"
                     "deaths_real\tdeaths_applied\tspecies_real\tspecies_shadow\tsptsv_born\n")
        for i, (d, rows, val) in enumerate(pool.imap(world, W), 1):
            fo.write("\n".join(rows) + "\n"); fo.flush()
            if fv:
                fv.write("\n".join(val) + "\n")
            print(f"world {i}/{len(W)} {d}", flush=True)
        if fv:
            fv.close()
    print("done", flush=True)
