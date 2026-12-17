#!/usr/bin/env python3
"""Read-only: for a world's executor E (I on E's strand), its placed copies with R mixed in the
window (1.99M, 2M], split by which reactant the product equals.

    who.py WORLD_DIR E [WORLD_DIR E ...]
"""
import collections, gzip, os, sys

T0, T1 = 1990000, 2000000
for d, E in zip(sys.argv[1::2], sys.argv[2::2]):
    E = int(E); c = collections.Counter()
    p = os.path.join(d, "exec.tsv")
    fh = gzip.open(p + ".gz", "rt") if os.path.exists(p + ".gz") else open(p)
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if len(f) < 10 or not f[0].isdigit():
            continue
        s = int(f[0])
        if s <= T0:
            continue
        if s > T1:
            break
        a, pz, x, I, R, k = int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[9])
        if k <= 0 or R != "m" or (a if I == "a" else pz if I == "p" else None) != E:
            continue
        c["E with itself" if a == pz else "product = passive" if x == pz else "product = active" if x == a else "neither"] += k
    print(os.path.basename(d), E, dict(c), sep="\t")
