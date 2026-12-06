#!/usr/bin/env python3
"""D1, diagnosis of the shuffle control's deaths (docs/b2_vesicles.md section 7).

    d1.py D1_DIR        (D1_DIR/{ves,shuf,brk,mig1}/w0..w29, made by d1v4.sh)

Survival at 100k per arm, Fisher exact tests (two-sided) and the pre-stated reading; then the
mechanism check: species classed per 5k window by classify.py's rules from the copy log (R made
an exact copy of itself or its partner in the window; P was copied exactly but made none; N
neither), applied to vesmembers.tsv.gz every 1000 steps (a snapshot at t uses the window
(5000 j, 5000 (j + 1)] holding t): per snapshot, the fraction of occupied vesicles holding any
P molecule and the P share of molecules, against the steps since the last mixing event
(t mod 1300; for VES the same phase, with no event). Means over worlds of per-world means, and
the range over worlds; living worlds only, snapshots after 5k.
"""
import gzip, math, os, sys
from collections import defaultdict

ARMS = [("ves", "VES"), ("shuf", "SHUF"), ("brk", "BREAK"), ("mig1", "MIG1")]
EVERY = 1300
WIN = 5000

def fisher(a, b, c, d):
    """Two-sided Fisher exact p for [[a, b], [c, d]] (sum of tables no more likely)."""
    n1, n2, k, n = a + b, c + d, a + c, a + b + c + d
    pr = lambda x: math.comb(n1, x) * math.comb(n2, k - x) / math.comb(n, k)
    p0 = pr(a)
    return min(1.0, sum(pr(x) for x in range(max(0, k - n2), min(k, n1) + 1) if pr(x) <= p0 * (1 + 1e-9)))

def extinct(w):
    for f in ("log.txt", "out.txt"):
        p = os.path.join(w, f)
        if os.path.exists(p):
            for l in open(p):
                if l.startswith("EXTINCT"):
                    return int(l.split()[-1])
    return None

def classes(w):
    """per window j: (copiers, copied) from copies.tsv.gz"""
    cop, cpd = defaultdict(set), defaultdict(set)
    with gzip.open(os.path.join(w, "copies.tsv.gz"), "rt") as f:
        for l in f:
            p = l.split("\t")
            if len(p) < 5 or not p[0].isdigit():
                continue
            t, a, pa, c = int(p[0]), int(p[1]), int(p[2]), int(p[3])
            if c == pa or c == a:
                j = (t - 1) // WIN
                cop[j].add(a); cpd[j].add(c)
    return cop, cpd

def snapshots(w):
    """t -> list of vesicles' species lists"""
    out = defaultdict(list)
    if not os.path.exists(os.path.join(w, "vesmembers.tsv.gz")):
        return out
    with gzip.open(os.path.join(w, "vesmembers.tsv.gz"), "rt") as f:
        for l in f:
            p = l.rstrip("\n").split("\t")
            out[int(p[0])].append([int(x) for x in p[4].split(",")])
    return out

CACHE = {}
def world_curves(w):
    if w not in CACHE:
        CACHE[w] = _world_curves(w)
    return CACHE[w]

def _world_curves(w):
    cop, cpd = classes(w)
    snaps = snapshots(w)
    per = defaultdict(lambda: [0.0, 0.0, 0])     # (phase, period) -> sum vfrac, sum share, n
    ts = {}
    for t, ves in sorted(snaps.items()):
        if t <= WIN or not ves:
            continue
        j = (t - 1) // WIN
        R, C = cop.get(j, set()), cpd.get(j, set())
        isP = lambda s: s not in R and s in C
        vp = sum(1 for v in ves if any(isP(s) for s in v)) / len(ves)
        n = sum(len(v) for v in ves)
        sh = sum(1 for v in ves for s in v if isP(s)) / n
        for period in ("all", "early"):
            if period == "early" and t > 30000:
                continue
            e = per[(t % EVERY, period)]
            e[0] += vp; e[1] += sh; e[2] += 1
        ts[t] = (vp, sh, len(ves))
    return {k: (a / n, b / n) for k, (a, b, n) in per.items()}, ts

def main():
    d1 = sys.argv[1]
    surv, ext = {}, {}
    for a, name in ARMS:
        ws = sorted((os.path.join(d1, a, x) for x in os.listdir(os.path.join(d1, a)) if x.startswith("w")), key=lambda p: int(p.rsplit("w", 1)[1]))
        es = [extinct(w) for w in ws]
        surv[name] = (sum(e is None for e in es), len(es))
        ext[name] = sorted(e for e in es if e is not None)
    print("D1 survival at 100k (Part B seeds k = 0..29, V_DECAY 0.0002, 20 x 20):")
    for name, (s, n) in surv.items():
        e = ext[name]
        med = e[len(e) // 2] if e else None
        print(f"  {name:5s} {s:2d}/{n}" + (f"   extinctions {len(e)}: first {e[0]}, median {med}, last {e[-1]}" if e else ""))
    def test(x, y):
        (a, n1), (c, n2) = surv[x], surv[y]
        return fisher(a, n1 - a, c, n2 - c)
    pairs = [("BREAK", "MIG1"), ("VES", "MIG1"), ("VES", "BREAK"), ("VES", "SHUF"), ("SHUF", "MIG1"), ("SHUF", "BREAK")]
    print("Fisher exact (two-sided) on alive/dead at 100k:")
    for x, y in pairs:
        print(f"  {x} vs {y}: {surv[x][0]}/{surv[x][1]} vs {surv[y][0]}/{surv[y][1]}, p = {test(x, y):.3g}")
    b, m, v = surv["BREAK"][0], surv["MIG1"][0], surv["VES"][0]
    print("Pre-stated reading (dies: <= 10/30; lives: >= 20/30):")
    read = []
    if b >= 20 and m <= 10 and m < b and test("BREAK", "MIG1") < 0.05:
        read.append("BREAK lives and MIG1 dies, fewer than BREAK (p < 0.05): mixing kills; H1 supported.")
    if test("VES", "MIG1") >= 0.05:
        read.append("MIG1 lives like VES (no significant difference): the shuffle's lethality was bond breaking; H1 not supported at this interval.")
    if b <= 10:
        read.append("BREAK dies: breaking every 1300 steps is lethal on its own, whatever mixing does.")
    for r in read or ["none of the pre-stated outcomes: reported as found."]:
        print("  " + r)
    # mechanism
    print("\nMechanism check: parasite (P) spread against steps since the last mixing event (t mod 1300)")
    print("  vfrac: fraction of occupied vesicles holding any P molecule; share: P share of molecules")
    for period, label in (("early", "t in (5k, 30k]"), ("all", "t in (5k, 100k]")):
        print(f"\n  {label}, living worlds; mean over worlds [min, max]")
        cols = {}
        for a, name in ARMS:
            curves = []
            for x in sorted(os.listdir(os.path.join(d1, a))):
                if x.startswith("w"):
                    c, _ = world_curves(os.path.join(d1, a, x))
                    curves.append(c)
            cols[name] = curves
        phases = sorted({ph for cs in cols.values() for c in cs for (ph, pd) in c if pd == period})
        head = "  phase " + "".join(f"| {n:^34s}" for n in cols)
        print(head)
        print("        " + "".join(f"| {'vfrac':^16s} {'share':^17s}" for n in cols))
        for ph in phases:
            row = f"  {ph:5d} "
            for name, cs in cols.items():
                xs = [c[(ph, period)] for c in cs if (ph, period) in c]
                if not xs:
                    row += f"| {'-':^34s}"
                    continue
                vf = [x[0] for x in xs]; sh = [x[1] for x in xs]
                row += f"| {sum(vf) / len(vf):.2f} [{min(vf):.2f},{max(vf):.2f}] {sum(sh) / len(sh):.3f} [{min(sh):.2f},{max(sh):.2f}]"
            print(row + f"   (worlds: " + ",".join(str(sum(1 for c in cs if (ph, period) in c)) for cs in cols.values()) + ")")
    # time course
    print("\n  time course (all worlds alive at t): mean vfrac / share / occupied vesicles, every 10k")
    tc = {}
    for a, name in ARMS:
        acc = defaultdict(list)
        for x in sorted(os.listdir(os.path.join(d1, a))):
            if x.startswith("w"):
                _, ts = world_curves(os.path.join(d1, a, x))
                for t, v in ts.items():
                    if t % 10000 == 0:
                        acc[t].append(v)
        tc[name] = acc
    print("  t      " + "".join(f"| {n:^22s}" for n in tc))
    for t in range(10000, 100001, 10000):
        row = f"  {t:6d} "
        for name, acc in tc.items():
            xs = acc.get(t, [])
            row += f"| {'-':^22s}" if not xs else f"| {sum(x[0] for x in xs) / len(xs):.2f} {sum(x[1] for x in xs) / len(xs):.3f} {sum(x[2] for x in xs) / len(xs):5.0f} n{len(xs):<3d}"
        print(row)

main()
