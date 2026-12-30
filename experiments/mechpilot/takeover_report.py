#!/usr/bin/env python3
"""Results of the takeover test (README.md here). usage: takeover_report.py RUNS SMOL_MECH OUT.tsv [--procs 5]

Per run: share of products per 10k steps made of the added molecule's descendants (>= 80% of its length), and, for every group, the
share in the last 50k steps of species whose own self-reaction has the mechanism (Iapa|pa+aa), among the 40 commonest products."""
import collections, glob, gzip, json, os, sys
from multiprocessing import Pool
import lineage
from lineage import lev, replay
RUNS, EXE, OUT = sys.argv[1:4]
ctr = collections.Counter


def descends(sa, sp, ia, ip, s):
    """Does a new species s come from the added line, given its parents' sequences and whether they do?"""
    if ia == ip:
        return ia
    da, dp = lev(sa, s), lev(sp, s)
    return (da < dp) if ia else (dp < da)


def lines(d, f):
    for p in (f"{d}/{f}", f"{d}/{f}.gz"):
        if os.path.exists(p):
            yield from (gzip.open(p, "rt") if p.endswith(".gz") else open(p))


def one(d):
    lineage.EXE = EXE                      # lineage.py reads its own from argv
    m = json.load(open(d + "/meta.json"))
    S, line = {}, set()
    for ln in lines(d, "species.tsv"):
        i, born, a, p, s = ln.rstrip("\n").split("\t")
        i, a, p = int(i), int(a), int(p)
        if m["seq"] and s == m["seq"]:
            line.add(i)
        elif int(born) > m["ckpt"] and a > 0 and (a in line or p in line) and descends(S[a], S[p], a in line, p in line, s):
            line.add(i)
        assert i not in S, (d, i)
        S[i] = s
    w, tot, last = ctr(), ctr(), ctr()
    n = m["steps"] // 10000
    for ln in lines(d, "copies.tsv"):
        c = ln.split("\t")
        t, x, k = int(c[0]), int(c[3]), int(c[4])
        v = (t - m["ckpt"] - 1) // 10000
        tot[v] += k
        if x in line and len(S[x]) >= .8 * len(m["seq"]):
            w[v] += k
        if v >= n - 5:
            last[x] += k
    m["share"] = [w[v] / tot[v] if tot[v] else 0 for v in range(n)]
    N = sum(tot[v] for v in range(n - 5, n))
    m["final"] = sum(w[v] for v in range(n - 5, n)) / N if N else 0
    top = [x for x, _ in last.most_common(40) if len(S[x]) >= 10]
    r = replay(d, [(str(x), S[x], S[x]) for x in top]) if top else {}
    m["mechanism"] = sum(last[x] for x in top if r[str(x)].most_common(1)[0][0].startswith("Iapa|pa+aa|")) / N if N else 0
    m["products_last"] = N
    m["top"] = S[last.most_common(1)[0][0]] if last else ""
    return m


if __name__ == "__main__":
    assert descends("AAAA", "BBBB", True, False, "AAAB") and not descends("AAAA", "BBBB", True, False, "BBBA") and not descends("AA", "AA", True, False, "AB")
    ds = sorted(os.path.dirname(f) for f in glob.glob(RUNS + "/*/*/meta.json"))
    for d in ds:                                            # replay() reads run.conf: take it from the checkpoint
        L = gzip.open(glob.glob(d + "/checkpoint_*.txt.gz")[0], "rt").read().split("\n")
        i = next(k for k, x in enumerate(L) if x.startswith("CONFIG "))
        open(d + "/run.conf", "w").write("\n".join(L[i + 1:i + 1 + int(L[i].split()[1])]) + "\n")
    with Pool(int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else 5) as p:
        R = p.map(one, ds, chunksize=2)
    with open(OUT, "w") as f:
        f.write("world\tgroup\treplicate\tfinal_share\tmechanism_share\tproducts_last_50k\tcommonest_product\tshare_per_10k\n")
        for m in R:
            f.write(f"{m['world']}\t{m['group']}\t{m['rep']}\t{m['final']:.4f}\t{m['mechanism']:.4f}\t{m['products_last']}\t{m['top']}\t{','.join(f'{x:.4f}' for x in m['share'])}\n")
    g = collections.defaultdict(list)
    for m in R:
        g[m["world"], m["group"]].append(m)
    for k, v in sorted(g.items()):
        q = sorted(m["final"] for m in v)
        z = sorted(m["mechanism"] for m in v)
        print(*k, "n", len(v), "| takeovers", sum(x >= .1 for x in q), "| descendants gone", sum(m["share"][-1] == 0 for m in v), "| median, range", [round(x, 3) for x in (q[len(q) // 2], q[0], q[-1])],
              "| mechanism >= 10% in", sum(x >= .1 for x in z), "median", round(z[len(z) // 2], 3), "| products", sum(m["products_last"] for m in v) // len(v))
    print("done")
