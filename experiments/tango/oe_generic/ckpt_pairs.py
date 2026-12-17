#!/usr/bin/env python3
"""Exploratory (17 Dec 2026): observed reactions at each 100k checkpoint of Tango worlds, as
experiments/published/oe_scan.py's pairs_ckpt (bound pairs: a MOLS line with role A gives the
(active, passive) species; counted per pair = nobs). Read-only on the runs.

    ckpt_pairs.py OUT.tsv.gz WORLDLIST     (lines: founder TAB dir) -> world, founder, cond,
                                           step, act seq, pas seq, nobs; 'done' per world
"""
import collections, glob, gzip, os, re, sys
from multiprocessing import Pool


def world(arg):
    f, d = arg
    sp = {}
    for name in ("species.tsv.gz", "species.tsv"):
        p = os.path.join(d, name)
        if os.path.exists(p):
            for l in (gzip.open(p, "rt") if name.endswith(".gz") else open(p)):
                t = l.rstrip("\n").split("\t")
                if t and t[0].isdigit():
                    sp[int(t[0])] = t[4]
            break
    w = os.path.basename(d); rows = []
    for c in sorted(glob.glob(os.path.join(d, "checkpoint_*.txt.gz")), key=lambda x: int(re.search(r"_(\d+)\.txt", x).group(1))):
        step = int(re.search(r"_(\d+)\.txt", c).group(1))
        P = collections.Counter(); inm = False
        with gzip.open(c, "rt") as fh:
            for l in fh:
                x = l.split()
                if not inm:
                    inm = bool(x) and x[0] == "MOLS"
                    continue
                if not x or not x[0].isdigit():
                    break
                if x[5] == "A":
                    P[(sp[int(x[7])], sp[int(x[8])])] += 1
        rows.append(f"{w}\t{f}\t{w[:8]}\t{step}\t-\t-\t0")  # marks the checkpoint even if empty
        rows += [f"{w}\t{f}\t{w[:8]}\t{step}\t{a}\t{b}\t{n}" for (a, b), n in P.items()]
    return d, rows


if __name__ == "__main__":
    W = [l.rstrip("\n").split("\t") for l in open(sys.argv[2]) if l.strip()]
    with gzip.open(sys.argv[1], "wt") as fo, Pool(int(os.environ.get("JOBS", "4"))) as pool:
        fo.write("world\tfounder\tcond\tstep\tact\tpas\tnobs\n")
        for d, rows in pool.imap(world, W):
            fo.write("\n".join(rows) + "\n" if rows else "")
            print("done", d, flush=True)
    print("done all", flush=True)
