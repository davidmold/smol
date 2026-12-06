#!/usr/bin/env python3
"""D2, graded mixing (docs/b2_vesicles.md section 7; settings and the m range in B2_PLAN.md).

    d2.py D2_DIR        (D2_DIR/m<m>/w0..w29, made by d2.sh)

Survival at 500k against m, with exact (Clopper-Pearson) binomial 95% intervals, and alive at
100k and 250k; the parasite measures at 100k, 250k and 500k (living worlds; species classed per
5k window by classify.py's rules from the copy log, as d1.py: R made an exact copy of itself or
its partner in the window, P was copied exactly but made none; applied to vesmembers.tsv.gz at
that step): vfrac, the fraction of occupied vesicles holding any P molecule, and share, the P
share of molecules (mean over living worlds [min, max]); and m_ctl, the largest m whose survival
at 500k is at least two thirds of the m = 0 arm's (none above 0: reported, stop for a decision).
"""
import gzip, os, sys
from collections import defaultdict
from scipy.stats import beta

WIN = 5000
STEPS = (100000, 250000, 500000)

def extinct(w):
    for f in ("log.txt", "out.txt"):
        p = os.path.join(w, f)
        if os.path.exists(p):
            for l in open(p):
                if l.startswith("EXTINCT"):
                    return int(l.split()[-1])
    return None

def cp(k, n):
    lo = beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(0.975, k + 1, n - k) if k < n else 1.0
    return lo, hi

def measures(w):
    """step -> (vfrac, share, occupied) at the STEPS the world reached"""
    want = {(t - 1) // WIN: t for t in STEPS}
    cop, cpd = defaultdict(set), defaultdict(set)
    with gzip.open(os.path.join(w, "copies.tsv.gz"), "rt") as f:
        for l in f:
            p = l.split("\t")
            if len(p) < 5 or not p[0].isdigit():
                continue
            t = int(p[0]); j = (t - 1) // WIN
            if j not in want:
                continue
            a, pa, c = int(p[1]), int(p[2]), int(p[3])
            if c == pa or c == a:
                cop[j].add(a); cpd[j].add(c)
    snaps = defaultdict(list)
    p = os.path.join(w, "vesmembers.tsv.gz")
    if os.path.exists(p):
        with gzip.open(p, "rt") as f:
            for l in f:
                q = l.rstrip("\n").split("\t")
                t = int(q[0])
                if t in STEPS:
                    snaps[t].append([int(x) for x in q[4].split(",")])
    out = {}
    for t, ves in snaps.items():
        j = (t - 1) // WIN
        isP = lambda s: s not in cop[j] and s in cpd[j]
        n = sum(len(v) for v in ves)
        out[t] = (sum(1 for v in ves if any(isP(s) for s in v)) / len(ves),
                  sum(1 for v in ves for s in v if isP(s)) / n, len(ves))
    return out

def main():
    d2 = sys.argv[1]
    arms = sorted((x for x in os.listdir(d2) if x.startswith("m") and os.path.isdir(os.path.join(d2, x))), key=lambda x: float(x[1:]))
    print("D2 graded mixing: V_MIGRATE 100, V_DECAY 0.0005, 20 x 20, V_CAP 40, 30 worlds per m (Part B seeds k = 0..29), to 500k")
    print("\nsurvival (alive at the step; 95% exact binomial interval at 500k; extinction steps of the dead)")
    res = {}
    for a in arms:
        m = float(a[1:])
        ws = sorted((os.path.join(d2, a, x) for x in os.listdir(os.path.join(d2, a)) if x.startswith("w")), key=lambda p: int(p.rsplit("w", 1)[1]))
        ex = [extinct(w) for w in ws]
        n = len(ws)
        alive = {t: sum(1 for e in ex if e is None or e > t) for t in STEPS}
        res[m] = (alive, n, ws, ex)
        lo, hi = cp(alive[500000], n)
        dead = sorted(e for e in ex if e is not None)
        med = dead[len(dead) // 2] if dead else None
        print(f"  m {m:<7g} 100k {alive[100000]:2d}/{n}  250k {alive[250000]:2d}/{n}  500k {alive[500000]:2d}/{n} [{lo:.2f}, {hi:.2f}]"
              + (f"   died: {len(dead)}, first {dead[0]}, median {med}, last {dead[-1]}" if dead else ""))
    s0 = res[0.0][0][500000] if 0.0 in res else None
    print("\nm_ctl: the largest m with survival at 500k >= 2/3 of the m = 0 arm's"
          + (f" ({s0}/{res[0.0][1]} -> >= {2 * s0 / 3:.1f})" if s0 is not None else ""))
    if s0 is not None:
        ok = [m for m, (al, n, _, _) in res.items() if m > 0 and al[500000] >= 2 * s0 / 3]
        if ok:
            print(f"  qualifying m > 0: {sorted(ok)}; m_ctl = {max(ok):g}")
        else:
            print("  no m > 0 qualifies: compartments only work unmixed at this interval; stop for a decision (spec section 7)")
    print("\nparasite measures (living worlds): vfrac = occupied vesicles holding a parasite, share = parasite share of molecules,")
    print("occ = occupied vesicles; mean over living worlds [min, max]")
    for t in STEPS:
        print(f"  at {t // 1000}k:")
        for m, (al, n, ws, ex) in res.items():
            xs = []
            for w, e in zip(ws, ex):
                if e is None or e > t:
                    v = measures(w).get(t)
                    if v:
                        xs.append(v)
            if not xs:
                print(f"    m {m:<7g} no living worlds")
                continue
            f = lambda i: (sum(x[i] for x in xs) / len(xs), min(x[i] for x in xs), max(x[i] for x in xs))
            vf, sh, oc = f(0), f(1), f(2)
            print(f"    m {m:<7g} n {len(xs):2d}  vfrac {vf[0]:.3f} [{vf[1]:.2f}, {vf[2]:.2f}]  share {sh[0]:.3f} [{sh[1]:.2f}, {sh[2]:.2f}]  occ {oc[0]:.0f} [{oc[1]:.0f}, {oc[2]:.0f}]")

CACHE = {}
_measures = measures
def measures(w):
    if w not in CACHE:
        CACHE[w] = _measures(w)
    return CACHE[w]

main()
