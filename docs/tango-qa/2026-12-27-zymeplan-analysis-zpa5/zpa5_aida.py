#!/usr/bin/env python3
"""ZPA Step 5 (Susan Stepney, 27 Dec 2026; exploratory). Runs on aida (plain python3), read-only on the run data.
All POINTERS 2222 runs of six founders: orig (t2b1) and P16, S16, padsr4, pi1, sr4 (t2b2; simon3 left out, as
agreed). Worlds 1 and 3, RND01-20, 40 runs per founder.

Per founder FD, writes into OUT/ :
  FD_series.tsv   run, t, N, nbound, richness (species with count > 0), shannon (nats), dominant, share
                  (every 1000 steps; popdy001 species counts)
  FD_events.tsv   events as in zpa2_phases_aida.py (extinction, die-off, bloom, takeover; same thresholds)
  FD_bins.tsv     run, bin (50k steps, 0..39), products, by product class (eqA eqB mutA mutB AA BB AB BA supA supB
                  subA subB other), self (side 1 = side 0 species), pairs (distinct side-1/side-0 pairs)
  FD_triples.tsv  run, side1, side0, product, n, first, last, rel, bins (sparse "bin:count,..." over the 50k bins),
                  for every triple with n >= 20 in the run
  FD_species.tsv  run, id, seq for every species in a written triple
  FD_runs.tsv     run, extinct step (or ''), last step
Usage: zpa5_aida.py OUTDIR [FOUNDER,...]   (prints a line per run; ends with "done")
"""
import glob, gzip, math, os, re, sys
from collections import defaultdict

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
FOUNDERS = [("orig", "t2b1"), ("P16", "t2b2_P16"), ("S16", "t2b2_S16"), ("padsr4", "t2b2_padsr4"),
            ("pi1", "t2b2_pi1"), ("sr4", "t2b2_sr4")]
FOUNDERS = [f for f in FOUNDERS if len(sys.argv) < 3 or f[0] in sys.argv[2].split(",")]
BASE = os.path.expanduser("~/gpuruns/tango")
NB, BIN = 40, 50000
CLASSES = ["eqA", "eqB", "mutA", "mutB", "AA", "BB", "AB", "BA", "supA", "supB", "subA", "subB", "other"]


def ed_le2(a, b):
    if a == b or abs(len(a) - len(b)) > 2:
        return False
    n, m = len(a), len(b)
    prev = list(range(m + 1))
    for i in range(1, n + 1):
        cur = [i] + [3] * m
        for j in range(max(1, i - 2), min(m, i + 2) + 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (a[i - 1] != b[j - 1]))
        prev = cur
    return prev[m] <= 2


def where(c, x):
    return "pre" if x.startswith(c) else "suf" if x.endswith(c) else "in"


def rel(a, b, c):
    if c == a:
        return "eqA"
    if c == b:
        return "eqB"
    if ed_le2(c, a):
        return "mutA"
    if ed_le2(c, b):
        return "mutB"
    for k, v in (("AA", a + a), ("BB", b + b), ("AB", a + b), ("BA", b + a)):
        if c == v:
            return k
    if a in c:
        return "supA"
    if b in c:
        return "supB"
    if c in a:
        return "subA_" + where(c, a)
    if c in b:
        return "subB_" + where(c, b)
    return "other"


LOG = re.compile(r"Step (\d+) done, number of molecules is (\d+), nbound = (\d+)")


def events(ts, N, popdy, ext):                     # as zpa2_phases_aida.py
    ev = []
    if ext is not None:
        ev.append(("extinction", ext, max(0, ext - 50000), ext, 0.0))
    for kind, test in (("die-off", lambda a, b: a >= 300 and b <= 0.5 * a),
                       ("bloom", lambda a, b: b >= 600 and b >= 2 * a)):
        found = []
        i = 0
        while i < len(ts):
            hit = None
            if not (kind == "bloom" and ts[i] < 20000):
                for j in range(i + 1, len(ts)):
                    if ts[j] - ts[i] > 50000:
                        break
                    if test(N[i], N[j]):
                        hit = j
            if hit is not None:
                k = hit
                while k + 1 < len(ts) and (N[k + 1] < N[k] if kind == "die-off" else N[k + 1] > N[k]):
                    k += 1
                mag = (N[i] / max(N[k], 1)) if kind == "die-off" else (N[k] / max(N[i], 1))
                found.append((kind, ts[i], max(0, ts[i] - 10000), ts[k] + 10000, mag))
                i = k + 1
            else:
                i += 1
        ev += sorted(found, key=lambda e: -e[4])[:4]
    dom = []
    for t in sorted(popdy):
        c = popdy[t]
        if c:
            tot = sum(c.values())
            sh = -sum(v / tot * math.log(v / tot) for v in c.values() if v > 0)
            dom.append((t, max(c, key=c.get), max(c.values()) / tot, sum(1 for v in c.values() if v > 0), sh))
    tk, cur = [], None
    for i, (t, d, sh, _, _) in enumerate(dom):
        if d != cur and all(x[1] == d for x in dom[i:i + 20]) and len(dom[i:i + 20]) == 20:
            if cur is not None:
                tk.append(("takeover", t, max(0, t - 20000), t + 20000, sh, cur, d))
            cur = d
    ev += [e[:5] + (f"{e[5]}->{e[6]}",) for e in sorted(tk, key=lambda e: -e[4])[:6]]
    return ev, dom


for fd, sub in FOUNDERS:
    f_se = open(f"{OUT}/{fd}_series.tsv", "w"); f_se.write("run\tt\tN\tnbound\trichness\tshannon\tdominant\tshare\n")
    f_ev = open(f"{OUT}/{fd}_events.tsv", "w"); f_ev.write("run\tevent\tkind\tt\tw0\tw1\tmagnitude\tnote\n")
    f_bi = open(f"{OUT}/{fd}_bins.tsv", "w")
    f_bi.write("run\tbin\tproducts\t" + "\t".join(CLASSES) + "\tself\tpairs\n")
    f_tr = open(f"{OUT}/{fd}_triples.tsv", "w")
    f_tr.write("run\tside1\tside0\tproduct\tn\tfirst\tlast\trel\tbins\n")
    f_sp = open(f"{OUT}/{fd}_species.tsv", "w"); f_sp.write("run\tid\tseq\n")
    f_ru = open(f"{OUT}/{fd}_runs.tsv", "w"); f_ru.write("run\textinct\tlast\n")
    for d in sorted(glob.glob(f"{BASE}/{sub}/I2R2W2F2_WORLD*_RND*")):
        m = re.search(r"WORLD(\d)_RND(\d+)", d)
        run = f"W{m.group(1)}_{m.group(2)}"
        ts, N, NBd, ext = [], [], [], None
        for ln in open(f"{d}/log.txt"):
            g = LOG.search(ln)
            if g:
                ts.append(int(g.group(1))); N.append(int(g.group(2))); NBd.append(int(g.group(3)))
            elif "EXTINCT" in ln:
                ext = int(ln.split()[-1])
        popdy = defaultdict(dict)
        with gzip.open(f"{d}/popdy001.dat.gz", "rt") as f:
            for ln in f:
                t, s, c = ln.strip().split(",")
                popdy[int(t)][s] = int(c)
        ev, dom = events(ts, N, popdy, ext)
        domd = {x[0]: x for x in dom}
        for t, n, nb in zip(ts, N, NBd):
            x = domd.get(t)
            f_se.write(f"{run}\t{t}\t{n}\t{nb}\t" + (f"{x[3]}\t{x[4]:.3f}\t{x[1]}\t{x[2]:.3f}\n" if x else "0\t0\t\t0\n"))
        for k, e in enumerate(ev):
            f_ev.write(f"{run}\t{k}\t{e[0]}\t{e[1]}\t{e[2]}\t{e[3]}\t{e[4]:.2f}\t{e[5] if len(e) > 5 else ''}\n")
        f_ru.write(f"{run}\t{ext if ext is not None else ''}\t{ts[-1] if ts else 0}\n")
        tri = defaultdict(lambda: [0, None, 0, [0] * NB])
        with gzip.open(f"{d}/copies.tsv.gz", "rt") as f:
            for ln in f:
                q = ln.split("\t")
                st, key, n = int(q[0]), (q[1], q[2], q[3]), int(q[4])
                r = tri[key]
                r[0] += n
                if r[1] is None:
                    r[1] = st
                r[2] = st
                r[3][min(st // BIN, NB - 1)] += n
        need = {x for k, r in tri.items() for x in k}
        seq = {}
        with gzip.open(f"{d}/species.tsv.gz", "rt") as f:
            for ln in f:
                q = ln.rstrip("\n").split("\t")
                if q[0] in need:
                    seq[q[0]] = q[4]
        bins = [defaultdict(int) for _ in range(NB)]
        pairs = [set() for _ in range(NB)]
        written = set()
        for (a, b, c), (n, first, last, bb) in tri.items():
            if not (a in seq and b in seq and c in seq):
                continue
            rl = rel(seq[a], seq[b], seq[c])
            cl = rl.split("_")[0]
            for i, v in enumerate(bb):
                if v:
                    bins[i]["products"] += v
                    bins[i][cl] += v
                    if a == b:
                        bins[i]["self"] += v
                    pairs[i].add((a, b))
            if n >= 20:
                f_tr.write(f"{run}\t{a}\t{b}\t{c}\t{n}\t{first}\t{last}\t{rl}\t"
                           + ",".join(f"{i}:{v}" for i, v in enumerate(bb) if v) + "\n")
                written.update((a, b, c))
        for i in range(NB):
            f_bi.write(f"{run}\t{i}\t{bins[i]['products']}\t" + "\t".join(str(bins[i][c]) for c in CLASSES)
                       + f"\t{bins[i]['self']}\t{len(pairs[i])}\n")
        for x in sorted(written, key=int):
            f_sp.write(f"{run}\t{x}\t{seq[x]}\n")
        print(fd, run, len(ev), "events", len(tri), "triples", flush=True)
    for f in (f_se, f_ev, f_bi, f_tr, f_sp, f_ru):
        f.close()
print("done")
