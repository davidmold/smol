#!/usr/bin/env python3
"""The mechanism table for review, from a --split run (exploratory; README.md here).

usage: keytable.py DIR T2C_DIR OUT_PREFIX [PROCS]

Mechanism = the first four key parts (code path | copy modes | symbols per pass | toggles that matter); its outcomes are the
last two (product, end), by seed. A pair's products are split over its keys by their share of seeds. A copy of side 1 (A) and
of side 0 (P) is one outcome, `copy`, for the reason in the README. Per founder and condition, every world weighs the same.
OUT_PREFIX.tsv: every mechanism with its mean share, worlds where it is >= 1% of a 500k window, outcomes and an example pair.
"""
import collections, glob, gzip, os, sys
from multiprocessing import Pool
D, T2C, OUT = sys.argv[1:4]


def out_name(p, e):
    p = "+".join(sorted({"copy" if x in ("A", "P") else x for x in p.replace("frag", "f").replace("long", "l")}))
    p = "+".join({"f": "fragment", "l": "longer", "-": "nothing"}.get(x, x) for x in p.split("+"))
    return p + {"done": "", "actx": " (side 1 destroyed)", "pasx": " (side 0 destroyed)", "max": " (step limit)"}[e]


def world(w):
    pre = os.path.join(D, w)
    n, by = collections.Counter(), collections.defaultdict(dict)
    tot = collections.Counter()
    with gzip.open(pre + ".counts.tsv.gz", "rt") as f:
        next(f)
        for ln in f:
            v, a, b, k, _ = ln.split("\t", 4)
            v, k = int(v) // 5, int(k)
            tot[v] += k
            d = by[a + " " + b]
            d[v] = d.get(v, 0) + k
    share, oc, ex, memo = collections.defaultdict(collections.Counter), collections.defaultdict(collections.Counter), {}, {}
    with gzip.open(pre + ".mech.tsv.gz", "rt") as f:
        next(f)
        for ln in f:
            a, b, _, _, _, _, _, kd, _ = ln.split("\t", 8)
            m = memo.get(kd)
            if m is None:
                m = []
                for x in kd.split(";"):
                    k, c = x.rsplit("=", 1)
                    p = k.split("|")
                    m.append(("|".join(p[:4]), out_name(p[4], p[5]), int(c) / 5) if len(p) == 6 else (k, "-", int(c) / 5))
                memo[kd] = m
            d = by[a + " " + b]
            s = sum(d.values())
            for h, o, x in m:
                for v, c in d.items():
                    share[h][v] += c * x
                oc[h][o] += s * x
                if h not in ex or s * x > ex[h][0]:
                    ex[h] = (s * x, a, b)
    N = sum(tot.values())
    top = {h: max(c[v] / tot[v] for v in c) for h, c in share.items()}
    fo, run = w.split("__")
    need = {x for h, e in ex.items() for x in e[1:]}
    sq = {}
    with gzip.open(os.path.join(T2C, fo, run, "species.tsv.gz"), "rt") as f:
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if c[0] in need:
                sq[c[0]] = c[4]
    return w, {h: (sum(c.values()) / N, top[h], {o: x / N for o, x in oc[h].items()}, ex[h][0] / N, sq[ex[h][1]], sq[ex[h][2]]) for h, c in share.items()}


if __name__ == "__main__":
    ws = [os.path.basename(f)[:-len(".windows.tsv")] for f in glob.glob(os.path.join(D, "*.windows.tsv"))]
    ws.sort(key=lambda w: -os.path.getsize(os.path.join(D, w + ".mech.tsv.gz")))
    cell = collections.defaultdict(dict)
    with Pool(int(sys.argv[4]) if len(sys.argv) > 4 else 6, maxtasksperchild=8) as pool:
        for i, (w, r) in enumerate(pool.imap_unordered(world, ws, chunksize=1), 1):
            cell[tuple(w.split("_WORLD")[0].split("__"))][w] = r
            if i % 80 == 0:
                print(f"{i}/{len(ws)}", flush=True)
    with open(OUT + ".tsv", "w") as f:
        f.write("condition\tfounder\tworlds\tmechanism\tmean_share\tworlds_seen\tworlds_ge_1pct\toutcomes\texample_world\texample_side1\texample_side0\n")
        for (fo, co), rs in sorted(cell.items(), key=lambda x: (x[0][1], x[0][0])):
            for h in sorted({h for r in rs.values() for h in r}, key=lambda h: -sum(r[h][0] for r in rs.values() if h in r)):
                L = [(w, r[h]) for w, r in rs.items() if h in r]
                m = sum(x[0] for _, x in L) / len(rs)
                o = collections.Counter()
                for _, x in L:
                    o.update({k: v / len(rs) for k, v in x[2].items()})
                w, x = max(L, key=lambda q: q[1][3])
                f.write(f"{co}\t{fo}\t{len(rs)}\t{h}\t{m:.6f}\t{len(L)}\t{sum(x[1] >= .01 for _, x in L)}\t"
                        + "; ".join(f"{k} {100 * v / m:.0f}%" for k, v in o.most_common(4)) + f"\t{w}\t{x[4]}\t{x[5]}\n")
    print("done")
