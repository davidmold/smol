#!/usr/bin/env python3
"""Exploratory (21 Dec 2026), read-only: the 5 most abundant species of each surviving sr4 confirmatory world in
the window ending at 2M. Abundance = mean count over the popdy samples with 1.99M < step <= 2M (every 1000 steps;
the late window of the rmix survey), absent = 0. Survivor = popdy sample at 2M present.

    extract.py T2C_SR4_DIR > top5.tsv
"""
import collections, gzip, os, sys
from multiprocessing import Pool
CONDS = ("I2R0W2F2", "I2R1W2F2", "I2R2W2F2", "I0R1W2F2")
LO, HI = 1990000, 2000000


def world(d):
    n = collections.Counter(); steps = set()
    for l in gzip.open(os.path.join(d, "popdy001.dat.gz"), "rt"):
        p = l.split(",")
        if len(p) == 3 and LO < int(p[0]) <= HI:
            n[int(p[1])] += int(p[2]); steps.add(int(p[0]))
    if HI not in steps:
        return []
    top = sorted(n, key=lambda s: (-n[s], s))[:5]
    seq = {}
    for l in gzip.open(os.path.join(d, "species.tsv.gz"), "rt"):
        p = l.rstrip("\n").split("\t")
        if p[0].isdigit() and int(p[0]) in top:
            seq[int(p[0])] = (p[1], p[4])
    tot = sum(n.values()); w = os.path.basename(d)
    return [[w, w.split("_")[0], r + 1, s, len(steps), f"{n[s] / len(steps):.1f}", f"{n[s] / tot:.4f}", f"{tot / len(steps):.0f}",
             seq[s][0], seq[s][1]] for r, s in enumerate(top)]


if __name__ == "__main__":
    D = sys.argv[1]
    ds = [os.path.join(D, w) for w in sorted(os.listdir(D)) if w.split("_")[0] in CONDS and os.path.isfile(os.path.join(D, w, "popdy001.dat.gz"))]
    print("world\tcond\trank\tspecies\tsamples\tmean_count\tshare\tmean_pop\tfirst_step\tseq")
    with Pool(12) as p:
        for i, rows in enumerate(p.imap(world, ds)):
            for r in rows:
                print("\t".join(map(str, r)))
    print(f"done {len(ds)} worlds", file=sys.stderr)
