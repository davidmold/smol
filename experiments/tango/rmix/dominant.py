#!/usr/bin/env python3
"""Read-only: the dominant executor of each world in the window (1.99M, 2M] (most placed exact
copies; exec.tsv's I strand; exact = product equals the molecule on R's strand, either reactant
if R was mixed, as net_family.copy_rows) and its sequence from species.tsv.

    dominant.py WORLD_DIR ...      prints: world, executor id, its exact copies / all exact
                                   copies, R codes of its copies, sequence
"""
import collections, gzip, os, sys

T0, T1 = 1990000, 2000000


def op(d, f):
    p = os.path.join(d, f)
    return gzip.open(p + ".gz", "rt") if os.path.exists(p + ".gz") else open(p)


for d in sys.argv[1:]:
    by = collections.Counter(); rc = collections.defaultdict(collections.Counter); tot = 0
    for l in op(d, "exec.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) < 10 or not f[0].isdigit():
            continue
        s = int(f[0])
        if s <= T0:
            continue
        if s > T1:
            break
        a, pz, x, I, R, k = int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[9])
        tp = a if R == "a" else (pz if R == "p" else None)
        if k <= 0 or not (x == tp if tp is not None else x in (a, pz)):
            continue
        tot += k
        c = a if I == "a" else (pz if I == "p" else None)
        if c is not None:
            by[c] += k; rc[c][R] += k
    e, k = by.most_common(1)[0]
    seq = next(l.split("\t")[4].strip() for l in op(d, "species.tsv") if l.split("\t")[0] == str(e))
    print(os.path.basename(d), e, f"{k}/{tot}", dict(rc[e]), seq, sep="\t")
