#!/usr/bin/env python3
"""Novelty measured window to window, so it isn't biased by a growing archive.

    window_novelty.py RUNS_DIR [--window 100000] [--thresh 0.25]

For each window, A_w = species that reach 1% (and 20 molecules) at a sampled step in it.
"New" = members of A_w further than --thresh from every member of A_{w-1}; these are
clustered single-linkage and counted as new families. Pooled over runs alive in the window.
"""
import argparse, glob, os, sys, statistics
import numpy as np
from rapidfuzz.distance import Levenshtein
from rapidfuzz.process import cdist

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from families import load_species, read_popdy, cluster

ap = argparse.ArgumentParser()
ap.add_argument("runs"); ap.add_argument("--window", type=int, default=100000)
ap.add_argument("--thresh", type=float, default=0.25); ap.add_argument("--glob", default="seed*")
a = ap.parse_args()
W = a.window; nwin = 1000000 // W
newf = [[] for _ in range(nwin)]; size = [[] for _ in range(nwin)]
for d in sorted(glob.glob(os.path.join(a.runs, a.glob))):
    seq, birth = load_species(d)
    pop = read_popdy(d, 1000)
    A = [set() for _ in range(nwin)]; live = [False] * nwin
    for t, sp in pop.items():
        w = min(t // W, nwin - 1); tot = sum(sp.values())
        if tot > 2:
            live[w] = True
        lim = max(20, 0.01 * tot)
        A[w].update(s for s, c in sp.items() if c >= lim and s in seq)
    row = []
    for w in range(1, nwin):
        if not live[w]:
            break
        cur = sorted(A[w]); prev = sorted(A[w - 1])
        if not cur or not prev:
            continue
        dmin = cdist([seq[s] for s in cur], [seq[s] for s in prev],
                     scorer=Levenshtein.normalized_distance, dtype=np.float32, workers=-1).min(axis=1)
        new = [s for s, dm in zip(cur, dmin) if dm > a.thresh]
        nf = len(set(cluster(new, seq, a.thresh).values())) if new else 0
        newf[w].append(nf); size[w].append(len(set(cluster(cur, seq, a.thresh).values())))
        row.append(nf)
    print(f"{os.path.basename(d):<10} new families per window: {row}")

print("\nwindow(k)  runs  families_present/run  new_vs_previous_window/run")
for w in range(1, nwin):
    if newf[w]:
        print(f"{w*W//1000:>4}-{(w+1)*W//1000:<5} {len(newf[w]):>4} {statistics.mean(size[w]):>21.1f} {statistics.mean(newf[w]):>27.1f}")
