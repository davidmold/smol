#!/usr/bin/env python3
"""ZPA Step 2 (Susan Stepney, 27 Dec 2026; exploratory). Runs on aida (plain python3), read-only on the run data.
Phase changes in the 40 orig POINTERS 2222 runs (t2b1, worlds 1 and 3, RND01-20), and the reactions around them.

Per run, from log.txt (every 1000 steps: number of molecules N, number bound) and popdy001.dat.gz (species counts):
  extinction  the run's last 50k steps before EXTINCT
  die-off     N falls to half or less within 50k steps, from N >= 300 (the start of the fall)
  bloom       N doubles or more within 50k steps, to N >= 600, after step 20k
  takeover    the most abundant species changes, and the new one stays most abundant for 20 samples (20k steps)
Overlapping events of one kind are merged; at most 4 die-offs, 4 blooms and 6 takeovers per run (the largest).
Each event has a window: extinction [T-50k, T]; die-off and bloom [t1-10k, t2+10k]; takeover [t-20k, t+20k].
Then one pass over copies.tsv.gz: every (side-1, side-0, product) species triple, its products in each window and in
the whole run, and the first step it was seen. For every event window, the triples with >= 3 products in the window
are written, with their product class (orig2222_relscan.rel) and sequences.
Writes OUT_events.tsv, OUT_series.tsv, OUT_reactions.tsv.   Usage: zpa2_phases_aida.py OUT   (ends with "done")
"""
import glob, gzip, os, re, sys
from collections import defaultdict

ROOT = os.path.expanduser("~/gpuruns/tango/t2b1")
OUT = sys.argv[1]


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


def events(ts, N, popdy, ext):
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
                k = hit                                  # extend while the change continues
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
            dom.append((t, max(c, key=c.get), max(c.values()) / sum(c.values())))
    tk, cur = [], None
    for i, (t, d, sh) in enumerate(dom):
        if d != cur and all(x[1] == d for x in dom[i:i + 20]) and len(dom[i:i + 20]) == 20:
            if cur is not None:
                tk.append(("takeover", t, max(0, t - 20000), t + 20000, sh, cur, d))
            cur = d
    ev += [e[:5] + (f"{e[5]}->{e[6]}",) for e in sorted(tk, key=lambda e: -e[4])[:6]]
    return ev, dom


ef = open(OUT + "_events.tsv", "w")
ef.write("run\tevent\tkind\tt\tw0\tw1\tmagnitude\tnote\n")
sf = open(OUT + "_series.tsv", "w")
sf.write("run\tt\tN\tnbound\tdominant\tshare\n")
rf = open(OUT + "_reactions.tsv", "w")
rf.write("run\tevent\tkind\tt\tside1\tside0\tproduct\tn_window\tn_run\tfirst\trel\tseq1\tseq0\tseqp\n")
for d in sorted(glob.glob(f"{ROOT}/I2R2W2F2_WORLD*_RND*")):
    m = re.search(r"WORLD(\d)_RND(\d+)", d)
    run = f"W{m.group(1)}_{m.group(2)}"
    ts, N, NB, ext = [], [], [], None
    for ln in open(f"{d}/log.txt"):
        g = LOG.search(ln)
        if g:
            ts.append(int(g.group(1))); N.append(int(g.group(2))); NB.append(int(g.group(3)))
        elif "EXTINCT" in ln:
            ext = int(ln.split()[-1])
    popdy = defaultdict(dict)
    with gzip.open(f"{d}/popdy001.dat.gz", "rt") as f:
        for ln in f:
            t, s, c = ln.strip().split(",")
            popdy[int(t)][s] = int(c)
    ev, dom = events(ts, N, popdy, ext)
    domd = {t: (x, sh) for t, x, sh in dom}
    for t, n, nb in zip(ts, N, NB):
        x, sh = domd.get(t, ("", 0))
        sf.write(f"{run}\t{t}\t{n}\t{nb}\t{x}\t{sh:.3f}\n")
    for k, e in enumerate(ev):
        ef.write(f"{run}\t{k}\t{e[0]}\t{e[1]}\t{e[2]}\t{e[3]}\t{e[4]:.2f}\t{e[5] if len(e) > 5 else ''}\n")
    tot, first = defaultdict(int), {}
    win = [defaultdict(int) for _ in ev]
    with gzip.open(f"{d}/copies.tsv.gz", "rt") as f:
        for ln in f:
            q = ln.split("\t")
            st, key, n = int(q[0]), (q[1], q[2], q[3]), int(q[4])
            tot[key] += n
            first.setdefault(key, st)
            for k, e in enumerate(ev):
                if e[2] <= st <= e[3]:
                    win[k][key] += n
    keep = {(k, key): n for k, w in enumerate(win) for key, n in w.items() if n >= 3}
    need = {x for (_, key) in keep for x in key}
    seq = {}
    with gzip.open(f"{d}/species.tsv.gz", "rt") as f:
        for ln in f:
            q = ln.rstrip("\n").split("\t")
            if q[0] in need:
                seq[q[0]] = q[4]
    for (k, key), n in sorted(keep.items()):
        a, b, c = key
        if a in seq and b in seq and c in seq:
            rf.write(f"{run}\t{k}\t{ev[k][0]}\t{ev[k][1]}\t{a}\t{b}\t{c}\t{n}\t{tot[key]}\t{first[key]}\t"
                     f"{rel(seq[a], seq[b], seq[c])}\t{seq[a]}\t{seq[b]}\t{seq[c]}\n")
    print(run, len(ev), "events", sum(len(w) for w in win), "window triples", flush=True)
for f in (ef, sf, rf):
    f.close()
print("done")
