#!/usr/bin/env python3
"""Takeover test 3: do the added molecule's descendants copy themselves or their partner? usage: takeover3_follow.py RUNS SMOL_MECH OUT.tsv [--procs 11]
Per 10k steps: share of all products that are descendants (20+ symbols) which, reacting with themselves (5 seeds), copy side 1 only
(itself), side 0 only (partner), both, or don't copy (the 40 commonest descendants of each window; `rest` = the others)."""
import collections, glob, json, os, sys
from multiprocessing import Pool
import lineage
from takeover_report import descends, lines
ctr = collections.Counter
RUNS, EXE, OUT = sys.argv[1:4]
KIND = ("itself", "partner", "both", "none", "rest")


def one(d):
    lineage.EXE = EXE
    m = json.load(open(d + "/meta.json"))
    S, line = {}, set()
    for ln in lines(d, "species.tsv"):
        i, born, a, p, s = ln.rstrip("\n").split("\t")
        i, a, p = int(i), int(a), int(p)
        if s == m["seq"] or int(born) > m["ckpt"] and a > 0 and (a in line or p in line) and descends(S[a], S[p], a in line, p in line, s):
            line.add(i)
        S[i] = s
    n = m["steps"] // 10000
    tot, w = ctr(), [ctr() for _ in range(n)]
    for ln in lines(d, "copies.tsv"):
        c = ln.split("\t")
        v, x, k = (int(c[0]) - m["ckpt"] - 1) // 10000, int(c[3]), int(c[4])
        tot[v] += k
        if x in line and len(S[x]) >= 20:
            w[v][x] += k
    top = {x for c in w for x, _ in c.most_common(40)}
    r = lineage.replay(d, [(str(x), S[x], S[x]) for x in top]) if top else {}
    kd = {}
    for x in top:
        q = ctr()
        for k, z in r[str(x)].items():
            f = k.split("|")
            rd = {y[0] for y in f[1].split("+")} if len(f) > 4 and "A" in f[4].split(",") else None
            q["none" if rd is None else "itself" if rd == {"a"} else "partner" if rd == {"p"} else "both"] += z
        kd[x] = q.most_common(1)[0][0]
    m["w"] = []
    for v in range(n):
        c = ctr()
        for x, k in w[v].items():
            c[kd.get(x, "rest")] += k
        m["w"].append([c[k] / tot[v] if tot[v] else 0 for k in KIND])
    return m


if __name__ == "__main__":
    with Pool(int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else 11) as p:
        R = p.map(one, sorted(os.path.dirname(f) for f in glob.glob(RUNS + "/WORLD*/*/meta.json")), chunksize=1)
    with open(OUT, "w") as f:
        f.write("world\tgroup\treplicate\tkind\tshare_per_10k\n")
        for m in R:
            for i, k in enumerate(KIND):
                f.write(f"{m['world']}\t{m['group']}\t{m['rep']}\t{k}\t" + ",".join(f"{x[i]:.4f}" for x in m["w"]) + "\n")
    for g in ("copies-itself", "copies-partner"):
        v = [m for m in R if m["group"] == g]
        print(g, "mean share of products,", KIND)
        for t in (0, 1, 2, 4, 6, 9, 14, 19):
            print(f"  {t * 10}-{t * 10 + 10}k", [round(sum(m["w"][t][i] for m in v) / len(v), 3) for i in range(5)])
        big = [m for m in v if sum(sum(x) for x in m["w"][-5:]) / 5 >= .1]
        end = lambda m, i: sum(x[i] for x in m["w"][-5:]) / max(sum(sum(x) for x in m["w"][-5:]), 1e-12)
        print("  at least 10% at the end:", len(big), "| of these, most of it copies", dict(ctr(max(KIND, key=lambda k: end(m, KIND.index(k))) for m in big)))
        # partner-copying descendants on their own
        pk = [max(x[1] for x in m["w"]) for m in v]
        first = [next((t for t, x in enumerate(m["w"]) if x[0] > x[1] and x[0] >= .01), None) for m in v]
        print("  highest share of partner-copying descendants, sorted:", sorted((round(x, 2) for x in pk), reverse=True)[:12], "| 10k window in which self-copying ones lead (>= 1%):", dict(sorted(ctr(-1 if x is None else x for x in first).items())))
