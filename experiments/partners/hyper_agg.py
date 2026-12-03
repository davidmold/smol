#!/usr/bin/env python3
"""hyper_agg.py RUNS_DIR: score the hypercycle-vs-copier parasite test (HYPER_PLAN.md).

Per run (names.json gives host sequences and the parasite): alive at 200k; mean molecules of
the exact host sequences and of the exact parasite over the last 50k steps (popdy every 1k);
mean total population. Host level = host molecules / median host molecules of the same host's
parasite-free condition (same mutation rate). Primary test (mutation 0): host level of each pair
with its own parasite vs the copier with the matched parasite (trunc for s2, s3, g1; point for
s1), Mann-Whitney over runs; extinct runs count as host level 0.
"""
import collections, glob, gzip, json, os, statistics as st, sys
from scipy.stats import mannwhitneyu
runs = sys.argv[1]
def ropen(p): return open(p) if os.path.exists(p) else gzip.open(p + ".gz", "rt")
def species(d):
    seq = {}
    for q in (os.path.join(d, "species.tsv"), os.path.join(d, "species.tsv.gz")):
        if os.path.exists(q):
            for l in (gzip.open(q, "rt") if q.endswith(".gz") else open(q)):
                p = l.rstrip("\n").split("\t")
                if p[0].isdigit(): seq[int(p[0])] = p[-1]
    return seq
def one(d):
    nm = json.load(open(os.path.join(d, "names.json")))
    host = set(nm["host"].split()); par = nm["par"]
    seq = species(d)
    tot = collections.Counter(); h = collections.Counter(); pa = collections.Counter(); last = 0
    for l in ropen(os.path.join(d, "popdy001.dat")):
        t, s, c = l.split(","); t = int(t); c = int(c); last = max(last, t)
        if t <= 150000: continue
        sq = seq.get(int(s), ""); tot[t] += c
        if sq in host: h[t] += c
        elif par and sq == par: pa[t] += c
    log = open(os.path.join(d, "log.txt")).read()
    alive = "EXTINCT" not in log and last >= 200000
    ts = sorted(tot)
    m = lambda C: sum(C[t] for t in ts) / len(ts) if ts else 0.0
    return dict(alive=alive, host=m(h) if alive else 0.0, par=m(pa) if alive else 0.0, tot=m(tot) if alive else 0.0, done=last >= 200000 or "EXTINCT" in log)
conds = collections.defaultdict(list)
for d in sorted(glob.glob(os.path.join(runs, "*", "seed*"))):
    if os.path.exists(os.path.join(d, "log.txt")):
        conds[os.path.basename(os.path.dirname(d))].append(one(d))
base = {}
for c, rs in conds.items():
    if "_none_" in c: base[(c.split("_")[0], c.split("_m")[-1])] = st.median([r["host"] for r in rs]) or 1.0
lvl = {}
print(f"{'condition':<16} {'done':>5} {'alive':>5} {'host':>7} {'par':>7} {'total':>7} {'host level':>10}")
for c in sorted(conds):
    rs = conds[c]; hst, mu = c.split("_")[0], c.split("_m")[-1]
    lv = [r["host"] / base[(hst, mu)] for r in rs]; lvl[c] = lv
    al = [r for r in rs if r["alive"]]
    md = lambda k: st.median([r[k] for r in al]) if al else 0
    print(f"{c:<16} {sum(r['done'] for r in rs):>2}/{len(rs):<2} {len(al):>2}/{len(rs):<2} {md('host'):>7.0f} {md('par'):>7.0f} {md('tot'):>7.0f} {st.median(lv):>10.2f}")
for mu in ("0", "0.0002"):
    print(f"\nmutation {mu}: pair with own parasite vs copier with matched parasite (host level, runs)")
    for p, cp in (("s1", "point"), ("s2", "trunc"), ("s3", "trunc"), ("g1", "trunc")):
        a, b = lvl.get(f"{p}_own_m{mu}"), lvl.get(f"cop_{cp}_m{mu}")
        if a and b:
            u = mannwhitneyu(a, b, alternative="two-sided")
            print(f"  {p} {st.median(a):.2f} vs cop_{cp} {st.median(b):.2f}   p = {u.pvalue:.3g}")
