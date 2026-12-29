#!/usr/bin/env python3
"""Seed stability of the key's parts, and soft searching, over a --split --det run (exploratory; README.md here).

usage: soft.py DIR OUT.tsv [PROCS]      (DIR holds the v2 files; one row per world, then a table per founder and condition)

Shares of products, each pair weighted by the products it made in the world:
- full: the same whole key on all 5 seeds; how: the same first four parts (path, copy modes, symbols per pass, toggles)
- path, copy, pass, tog: each of those parts alone
- nosoft: no uncertain draw; soft$ / soft?: at least one uncertain `$` search / `?` test
- best, exact: seeds whose products and end equal the deterministic replay's (`$` always takes its best match / only
  certain `$` matches succeed)
"""
import collections, glob, gzip, os, sys
from multiprocessing import Pool
COLS = "full how path copy pass tog nosoft soft$ soft? best exact".split()


def world(pre):
    n = collections.Counter()
    with gzip.open(pre + ".counts.tsv.gz", "rt") as f:
        next(f)
        for ln in f:
            _, a, b, k, _ = ln.split("\t", 4)
            n[a + " " + b] += int(k)
    t, N, memo = [0.0] * len(COLS), 0, {}
    with gzip.open(pre + ".mech.tsv.gz", "rt") as f:
        next(f)
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            x = n[c[0] + " " + c[1]]
            N += x
            s = memo.get(c[7])
            if s is None:
                ks = [k.rsplit("=", 1)[0].split("|") for k in c[7].split(";")]
                one = lambda i, j: len({tuple(k[i:j]) for k in ks}) == 1
                s = memo[c[7]] = (len(ks) == 1, one(0, 4), one(0, 1), one(1, 2), one(2, 3), one(3, 4))
            sd, _, sq, _ = c[12].split(",") if c[12] != "-" else "0000"
            for i, v in enumerate((*s, sd == sq == "0", sd != "0", sq != "0", int(c[10]) / 5, int(c[11]) / 5)):
                if v:
                    t[i] += x * v
    return os.path.basename(pre), N, sum(n.values()), t


if __name__ == "__main__":
    ps = [f[:-len(".windows.tsv")] for f in glob.glob(os.path.join(sys.argv[1], "*.windows.tsv"))]
    ps.sort(key=lambda p: -os.path.getsize(p + ".mech.tsv.gz"))
    agg = collections.defaultdict(lambda: [0, 0, [0.0] * len(COLS), []])
    with Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 8) as pool, open(sys.argv[2], "w") as out:
        out.write("world\tproducts\t" + "\t".join(COLS) + "\n")
        for k, (w, N, M, t) in enumerate(pool.imap_unordered(world, ps, chunksize=1), 1):
            assert N == M, w
            out.write(f"{w}\t{N}\t" + "\t".join(f"{x / max(N, 1):.5f}" for x in t) + "\n")
            g = agg[tuple(w.split("_WORLD")[0].split("__"))]
            g[0] += 1
            g[1] += N
            g[2] = [x + y for x, y in zip(g[2], t)]
            g[3].append(t[-1] / max(N, 1))
            if k % 80 == 0:
                print(f"{k}/{len(ps)}", flush=True)
    print("founder\tcond\tworlds\t" + "\t".join(COLS) + "\texact, by world: lowest median highest")
    for (fo, co), (w, N, t, e) in sorted(agg.items()):
        e.sort()
        print(f"{fo}\t{co}\t{w}\t" + "\t".join(f"{x / N:.3f}" for x in t) + f"\t{e[0]:.3f} {e[len(e) // 2]:.3f} {e[-1]:.3f}")
    print("done")
