#!/usr/bin/env python3
"""V4, calibration (docs/b2_vesicles.md section 5).

    v4.py V4_DIR [--div RUN_DIR ...]

V4_DIR/d<V_DECAY>/w0..w9 (d1v4.sh): per V_DECAY, (a) worlds alive at 500k (>= 8 of 10), (c)
parasite share of molecules at 500k by classify.py's rules (species present at 500k, classed
from the whole copy log: R made an exact copy of itself or its partner, P was copied exactly
but made none, N neither; >= 5% in >= 5 worlds), and (b) occupied slots at 500k as a share of
the grid, reported only (criteria revised after V4, experiments/b2/B2_PLAN.md: the spec's
30-80% is no longer required; V_DECAY was then set to 0.0005 by decision, not by this script).
Also the mean steps between a vesicle's divisions over 400k-500k (occupied vesicle-steps per
division, from vesicles.tsv).

--div: V_DEBUG runs (resumed from 500k checkpoints at the chosen setting): the median steps
between a vesicle's divisions, from the division records: a vesicle starts when its slot gets a
daughter (A stays, B is placed) and its interval ends at its next division; a death or overwrite
ends it uncounted; intervals already running when the log starts are not counted.
"""
import gzip, os, sys
from collections import defaultdict

def extinct(w):
    for f in ("log.txt", "out.txt"):
        p = os.path.join(w, f)
        if os.path.exists(p):
            for l in open(p):
                if l.startswith("EXTINCT"):
                    return int(l.split()[-1])
    return None

def conf(w):
    c = {}
    for l in open(os.path.join(w, "run.conf")):
        p = l.split()
        if len(p) >= 2 and not l.startswith(("%", "#")):
            c[p[0]] = p[1]
    return c

def classify(w, step):
    mols = defaultdict(int)
    with gzip.open(os.path.join(w, f"checkpoint_{step}.txt.gz"), "rt") as f:
        n = None
        for l in f:
            if l.startswith("MOLS"):
                n = int(l.split()[1]); break
        for _ in range(n or 0):
            mols[int(next(f).split()[3])] += 1
    cop, cpd = set(), set()
    with gzip.open(os.path.join(w, "copies.tsv.gz"), "rt") as f:
        for l in f:
            p = l.split("\t")
            if len(p) < 5 or not p[0].isdigit():
                continue
            a, pa, c = int(p[1]), int(p[2]), int(p[3])
            if c == pa or c == a:
                cop.add(a); cpd.add(c)
    by = defaultdict(int)
    for s, k in mols.items():
        by["R" if s in cop else "P" if s in cpd else "N"] += k
    tot = sum(by.values())
    return {k: by[k] / tot for k in "RPN"} if tot else None

def vrows(w):
    f = os.path.join(w, "vesicles.tsv")
    rows = [l.rstrip("\n").split("\t") for l in open(f)][1:] if os.path.exists(f) else []
    return {int(r[0]): r for r in rows}

def div_intervals(run):
    """completed intervals between a vesicle's divisions, from vdebug.tsv.gz"""
    start, out = {}, []
    cur, recs = None, []
    def step(t, recs):
        deaths = {r[1] for r in recs if r[0] == 3}
        for v in deaths:
            start.pop(v, None)
        # divisions in phase order (x0)
        for r in sorted((r for r in recs if r[0] == 4), key=lambda r: r[3]):
            v, u = r[1], r[4]
            if v in start:
                out.append(t - start[v])
            start[v] = t
            if u >= 0:
                start[u] = t      # daughter B (placed or replacing a neighbour)
    with gzip.open(os.path.join(run, "vdebug.tsv.gz"), "rt") as f:
        for l in f:
            if not l.startswith("R\t"):
                continue
            p = l.rstrip("\n").split("\t")
            t = int(p[1])
            if t != cur:
                if cur is not None:
                    step(cur, recs)
                cur, recs = t, []
            recs.append([int(x) for x in p[2:]])
    if cur is not None:
        step(cur, recs)
    return out

def main():
    a = sys.argv[1:]
    div = [x for x in a[a.index("--div") + 1:] if x != "--at"] if "--div" in a else []
    v4 = a[0]
    at = int(a[a.index("--at") + 1]) if "--at" in a else 500000   # (for tests on shorter runs)
    print("V4 calibration: 10 worlds per V_DECAY (Part B seeds k = 0..9), 20 x 20, V_CAP 40, to 500k")
    passing = []
    for d in sorted((x for x in os.listdir(v4) if x.startswith("d") and os.path.isdir(os.path.join(v4, x))), key=lambda x: float(x[1:])):
        vd = float(d[1:])
        ws = sorted((os.path.join(v4, d, x) for x in os.listdir(os.path.join(v4, d)) if x.startswith("w")), key=lambda p: int(p.rsplit("w", 1)[1]))
        alive, occ, psh, dint = [], [], [], []
        for w in ws:
            e = extinct(w)
            alive.append(e is None)
            rows = vrows(w)
            nv = int(float(conf(w).get("VGRIDX", 20))) * int(float(conf(w).get("VGRIDY", 20)))
            occ.append(int(rows[at][1]) / nv if e is None and at in rows else 0.0)
            psh.append(classify(w, at)["P"] if e is None else None)
            vs = sum(int(r[1]) * 1000 for t, r in rows.items() if at - 100000 < t <= at)
            dv = sum(int(r[3]) for t, r in rows.items() if at - 100000 < t <= at)
            if e is None and dv:
                dint.append(vs / dv)
        na = sum(alive)
        lo = sorted(o for o, al in zip(occ, alive) if al)
        med_occ = lo[len(lo) // 2] if lo else 0.0
        npar = sum(1 for p in psh if p is not None and p >= 0.05)
        ok = (na >= 8, True, npar >= 5)   # (b) reported, not required (B2_PLAN.md)
        if all(ok):
            passing.append(vd)
        print(f"\nV_DECAY {vd}: (a) alive {na}/10 {'PASS' if ok[0] else 'fail'}; (b) occupied median {med_occ:.0%} (reported);"
              f" (c) parasite share >= 5% in {npar} worlds {'PASS' if ok[2] else 'fail'}")
        print("  per world (k: occupied, parasite share, R share; extinct step):")
        for k, w in enumerate(ws):
            e = extinct(w)
            if e is None:
                c = classify(w, at)
                print(f"    w{k}: {occ[k]:.0%}  P {c['P']:.3f}  R {c['R']:.3f}  N {c['N']:.3f}")
            else:
                print(f"    w{k}: extinct at {e}")
        if dint:
            dint.sort()
            print(f"  occupied vesicle-steps per division, {(at - 100000) // 1000}k-{at // 1000}k: median over worlds {dint[len(dint) // 2]:.0f} (range {dint[0]:.0f}-{dint[-1]:.0f})")
    print()
    if passing:
        print(f"V4 (revised criteria: (a) and (c)): passing V_DECAY {passing}")
    else:
        print("V4 (revised criteria: (a) and (c)): no V_DECAY passes")
    if div:
        iv = []
        for r in div:
            x = div_intervals(r)
            print(f"  {r}: {len(x)} completed division intervals")
            iv += x
        iv.sort()
        if iv:
            q = lambda f: iv[int(f * (len(iv) - 1))]
            print(f"median steps between a vesicle's divisions: {q(0.5)} (quartiles {q(0.25)}-{q(0.75)}, {len(iv)} intervals)")

main()
