#!/usr/bin/env python3
"""Stage 3 of docs/gpu_paper.md: sequential (SEQ) vs phased (PH) under the 2021 paper's rules,
box layout, matched seeds. Measures and tests are fixed in that doc before the runs.

    paper_compare.py --seq DIR... --ph DIR... --cls ROOT --react SMOL_REACT [--nsteps 2000000]

Each DIR is a world (seed<N>/: log.txt, popdy001.dat, copies.tsv, species.tsv). ROOT holds the
section 18 classification windows: ROOT/{seq,ph}/seed<N>/t<T>/ (checkpoint_<T>.txt.gz and the
copies.tsv of the 20k steps after T, from a resume in that directory); missing ones are skipped.
"""
import argparse, collections, gzip, math, os, re, subprocess, sys, tempfile
import numpy as np
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--seq", nargs="+", required=True)
ap.add_argument("--ph", nargs="+", required=True)
ap.add_argument("--cls", required=True)
ap.add_argument("--react", required=True)
ap.add_argument("--nsteps", type=int, default=2000000)
ap.add_argument("--boot", type=int, default=10000)
a = ap.parse_args()
NS = a.nsteps
POP_T = [100000, 250000, 500000, 1000000, 1500000, 2000000]
REP_T = [1000000, 2000000]
WIN = 200000
rng = np.random.default_rng(1)


def seed_of(d):
    return int(re.search(r"seed(\d+)", d).group(1))


def ropen(p):
    if not os.path.exists(p) and os.path.exists(p + ".gz"):
        return gzip.open(p + ".gz", "rt")
    return open(p)


def species_seqs(d):
    seq = {}
    for q in ("species.tsv", "species.tsv.gz"):
        p = os.path.join(d, q)
        if os.path.exists(p):
            for l in (gzip.open(p, "rt") if q.endswith(".gz") else open(p)):
                f = l.rstrip("\n").split("\t")
                if len(f) >= 5:
                    seq[int(f[0])] = f[4]
    return seq


def self_copy_time(s):
    """smol-react --self, mutation 0: the reaction's steps if it makes an exact copy of itself,
    median over 5 generator seeds (None if it never does)."""
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"R top {s}\n")
        p = f.name
    out = []
    for sd in range(1, 6):
        r = subprocess.run([a.react, p, "20000", "--self", "--mutate", "0", "--seed", str(sd)],
                           capture_output=True, text=True).stdout
        m = re.search(r"copier=top\s+copied=top\s+steps=(\d+)", r)
        prod = re.search(r"-> product \S+\s+(\S+)", r)
        if m and prod and prod.group(1) == s:
            out.append(int(m.group(1)))
    os.unlink(p)
    return float(np.median(out)) if out else None


def world(d, arm):
    w = {"seed": seed_of(d), "dir": d, "arm": arm}
    ext = None
    for l in ropen(os.path.join(d, "log.txt")):
        if l.startswith("EXTINCT at step"):
            ext = int(l.split()[-1])
    pop = collections.Counter(); last = 0
    by_t = collections.defaultdict(collections.Counter)
    for l in ropen(os.path.join(d, "popdy001.dat")):
        t, s, n = l.split(",")
        t, s, n = int(t), int(s), int(n)
        pop[t] += n; last = max(last, t)
        if t % 10000 == 0:
            by_t[t][s] += n
    alive2 = ext is None and last >= NS
    if ext is None and last < NS:
        sys.exit(f"{d}: neither extinct nor complete (last popdy step {last})")
    w["ext"] = ext if ext is not None else None
    w["alive"] = alive2
    w["pop"] = {T: pop[T] for T in POP_T if pop.get(T, 0) > 0 and (ext is None or ext > T)}
    # top replicator at 1M, 2M: replicators.py's rule over (T - 200k, T]
    seqs = None
    w["rep"] = {}
    for T in REP_T:
        if ext is not None and ext <= T:
            continue
        abund = collections.Counter()
        for t, c in by_t.items():
            if T - WIN < t <= T:
                abund.update(c)
        copier = collections.Counter(); copied = collections.Counter()
        for l in ropen(os.path.join(d, "copies.tsv")):
            p = l.split("\t")
            t = int(p[0])
            if not (T - WIN < t <= T):
                continue
            act, pas, prod, n = int(p[1]), int(p[2]), int(p[3]), int(p[4])
            if prod == pas:
                copier[act] += n; copied[pas] += n
            elif prod == act:
                copier[act] += n; copied[act] += n
        reps = sorted((s for s in abund if copier[s] >= 3 and copied[s] >= 3), key=lambda s: -abund[s])
        if reps:
            seqs = seqs or species_seqs(d)
            s = seqs[reps[0]]
            w["rep"][T] = (len(s), self_copy_time(s), s)
    # section 18 parasite share at 1M, 2M
    w["pshare"] = {}
    for T in REP_T:
        cd = os.path.join(a.cls, arm, f"seed{w['seed']}", f"t{T}")
        ck = os.path.join(cd, f"checkpoint_{T}.txt.gz")
        if not (os.path.exists(ck) and os.path.exists(os.path.join(cd, "copies.tsv"))):
            continue
        mols = collections.Counter()
        with gzip.open(ck, "rt") as f:
            for l in f:
                if l.startswith("MOLS"):
                    nm = int(l.split()[1])  # MOLS n: read exactly n molecule lines
                    break
            for _, l in zip(range(nm), f):
                p = l.split()
                if not p:
                    break
                mols[int(p[3])] += 1
        copier, cop = set(), set()
        for l in open(os.path.join(cd, "copies.tsv")):
            p = l.split("\t")
            if len(p) < 5 or not p[0].isdigit():
                continue
            x, pa, c = int(p[1]), int(p[2]), int(p[3])
            if c == pa or c == x:
                copier.add(x); cop.add(c)
        tot = sum(mols.values())
        if tot:
            par = sum(n for s, n in mols.items() if s not in copier and s in cop)
            w["pshare"][T] = par / tot
    return w


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"),) * 2
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def newcombe(k1, n1, k2, n2):
    l1, u1 = wilson(k1, n1); l2, u2 = wilson(k2, n2); p1, p2 = k1 / n1, k2 / n2
    d = p1 - p2
    return d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)


def med_ci(x):
    x = np.asarray(x, float)
    if len(x) == 0:
        return float("nan"), float("nan"), float("nan")
    b = np.median(rng.choice(x, (a.boot, len(x))), axis=1)
    return float(np.median(x)), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def km(times, events, T):
    """Kaplan-Meier survival at the event times; returns [(t, S(t))] and the median (None)."""
    order = sorted(zip(times, events))
    n = len(order); s = 1.0; out = []; med = None
    i = 0
    while i < n:
        t = order[i][0]; d = 0; c = 0
        while i < n and order[i][0] == t:
            d += order[i][1]; c += 1; i += 1
        at = n - (i - c)
        if d:
            s *= 1 - d / at
            out.append((t, s))
            if med is None and s <= 0.5:
                med = t
    return out, med


def logrank(t1, e1, t2, e2):
    ts = sorted(set(t for t, e in zip(t1 + t2, e1 + e2) if e))
    o1 = ex1 = v = 0.0
    for t in ts:
        n1 = sum(1 for x in t1 if x >= t); n2 = sum(1 for x in t2 if x >= t)
        d1 = sum(1 for x, e in zip(t1, e1) if x == t and e); d2 = sum(1 for x, e in zip(t2, e2) if x == t and e)
        n = n1 + n2; d = d1 + d2
        if n < 2:
            continue
        o1 += d1; ex1 += d * n1 / n
        v += d * (n1 / n) * (n2 / n) * (n - d) / (n - 1)
    chi = (o1 - ex1) ** 2 / v if v > 0 else 0.0
    return chi, float(stats.chi2.sf(chi, 1))


def holm(ps):
    idx = sorted(range(len(ps)), key=lambda i: ps[i]); m = len(ps); out = [0.0] * m; run = 0.0
    for r, i in enumerate(idx):
        run = max(run, min(1.0, (m - r) * ps[i])); out[i] = run
    return out


S = [world(d, "seq") for d in a.seq]
P = [world(d, "ph") for d in a.ph]
ss = {w["seed"] for w in S}; ps_ = {w["seed"] for w in P}
if ss != ps_:
    sys.exit(f"seeds differ: only SEQ {sorted(ss - ps_)}, only PH {sorted(ps_ - ss)}")
n = len(S)
print(f"# Stage 3: sequential (SEQ) vs phased (PH), box layout, old rules, {n} matched seeds, to {NS}\n")
rows = []  # (name, seq text, ph text, p)

k1 = sum(w["alive"] for w in S); k2 = sum(w["alive"] for w in P)
l1, u1 = wilson(k1, n); l2, u2 = wilson(k2, n); dl, du = newcombe(k1, n, k2, n)
pf = stats.fisher_exact([[k1, n - k1], [k2, n - k2]])[1]
bySeed = {w["seed"]: w for w in P}
b = sum(1 for w in S if w["alive"] and not bySeed[w["seed"]]["alive"])
c = sum(1 for w in S if not w["alive"] and bySeed[w["seed"]]["alive"])
pmc = float(stats.binomtest(b, b + c).pvalue) if b + c else 1.0
rows.append(("alive at 2M", f"{k1}/{n} [{l1:.2f}, {u1:.2f}]", f"{k2}/{n} [{l2:.2f}, {u2:.2f}]", pf))

t1 = [w["ext"] or NS for w in S]; e1 = [w["ext"] is not None for w in S]
t2 = [w["ext"] or NS for w in P]; e2 = [w["ext"] is not None for w in P]
_, m1 = km(t1, e1, NS); _, m2 = km(t2, e2, NS)
chi, plr = logrank(t1, e1, t2, e2)
q = lambda v: [x for x, e in zip(*v) if e]
d1 = q((t1, e1)); d2 = q((t2, e2))
fmt_t = lambda v: "-" if v is None else f"{v/1e3:.0f}k"
rows.append(("extinction times (KM median; deaths' quartiles)",
             f"{fmt_t(m1)}; {len(d1)} deaths, q {np.percentile(d1, 25)/1e3:.0f}k/{np.median(d1)/1e3:.0f}k/{np.percentile(d1, 75)/1e3:.0f}k" if d1 else "no deaths",
             f"{fmt_t(m2)}; {len(d2)} deaths, q {np.percentile(d2, 25)/1e3:.0f}k/{np.median(d2)/1e3:.0f}k/{np.percentile(d2, 75)/1e3:.0f}k" if d2 else "no deaths", plr))


def cmp(name, xs, ys, f="{:.0f}"):
    m1, l1, u1 = med_ci(xs); m2, l2, u2 = med_ci(ys)
    p = float(stats.mannwhitneyu(xs, ys).pvalue) if len(xs) and len(ys) else float("nan")
    g = lambda m, l, u, k: f"{f.format(m)} [{f.format(l)}, {f.format(u)}] (n={k})"
    rows.append((name, g(m1, l1, u1, len(xs)), g(m2, l2, u2, len(ys)), p))


for T in POP_T:
    cmp(f"molecules at {T/1e6:g}M (alive)", [w["pop"][T] for w in S if T in w["pop"]], [w["pop"][T] for w in P if T in w["pop"]])
for T in REP_T:
    cmp(f"top replicator length at {T/1e6:g}M", [w["rep"][T][0] for w in S if T in w["rep"]], [w["rep"][T][0] for w in P if T in w["rep"]])
for T in REP_T:
    cmp(f"top replicator self-copy steps at {T/1e6:g}M",
        [w["rep"][T][1] for w in S if T in w["rep"] and w["rep"][T][1] is not None],
        [w["rep"][T][1] for w in P if T in w["rep"] and w["rep"][T][1] is not None])
for T in REP_T:
    cmp(f"parasite share at {T/1e6:g}M (section 18)", [w["pshare"][T] for w in S if T in w["pshare"]],
        [w["pshare"][T] for w in P if T in w["pshare"]], "{:.2f}")

# Holm over the tests that could be run (a measure with no data in an arm has p = nan)
ok = [i for i, r in enumerate(rows) if not math.isnan(r[3])]
hv = holm([rows[i][3] for i in ok])
ph = [float("nan")] * len(rows)
for i, h in zip(ok, hv):
    ph[i] = h
print("| measure | SEQ (sequential CPU) | PH (phased GPU) | p | Holm p |")
print("|---|---|---|---|---|")
for r, h in zip(rows, ph):
    print(f"| {r[0]} | {r[1]} | {r[2]} | {r[3]:.3g} | {h:.3g} |")
print(f"\nSurvival difference SEQ - PH: {(k1 - k2)/n:+.2f}, 95% CI [{dl:+.2f}, {du:+.2f}]; "
      f"matched seeds: {b} alive only in SEQ, {c} only in PH, exact McNemar p = {pmc:.3g}")
print(f"Log-rank chi2 = {chi:.2f}")
nr = {T: sum(1 for w in S + P if T in w["rep"] and w["rep"][T][1] is None) for T in REP_T}
print(f"Top replicators with no exact self-copy (left out of self-copy steps): {nr}")
sig = [r[0] for r, h in zip(rows, ph) if h < 0.05]
if len(ok) < len(rows):
    print(f"Not testable (no data in an arm): {', '.join(rows[i][0] for i in range(len(rows)) if i not in ok)}")
print("\nVerdict (rule fixed in docs/gpu_paper.md): " +
      (f"DIFFERENCE in {', '.join(sig)}" if sig else f"no detectable difference at n = {n} (not equivalence)"))
print("\n# per world: seed, arm, extinct at, molecules at 1M/2M, top replicator 1M/2M (len, self-copy steps), P share 1M/2M")
for w in sorted(S + P, key=lambda w: (w["seed"], w["arm"] == "ph")):
    arm = w["arm"].upper()
    r = lambda T: f"{w['rep'][T][0]}/{w['rep'][T][1]}" if T in w["rep"] else "-"
    s = lambda T: f"{w['pshare'][T]:.2f}" if T in w["pshare"] else "-"
    print(w["seed"], arm, w["ext"] or "-", w["pop"].get(1000000, "-"), w["pop"].get(2000000, "-"), r(1000000), r(2000000), s(1000000), s(2000000))
