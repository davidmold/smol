#!/usr/bin/env python3
"""surv_summary.py -> the PHASED early-survival check (experiments/phased/PLAN_survival.md).
Run with ~/smenv/bin/python (scipy). Prints the results (save as surv_results.txt)."""
import os, math
from scipy import stats

H = os.path.expanduser("~")
END = 500_000
OLD = {"current": f"{H}/smol/runs/partb/b1/base", "phased": f"{H}/smol/runs/phased/val"}
NEW = {a: f"{H}/smol/runs/phased/surv/{a}" for a in OLD}
SEEDS_OLD = [18018 + 1001 * k for k in range(30)]
SEEDS_NEW = [18018 + 1001 * k for k in range(30, 100)]


def extinct_at(run):
    for l in open(f"{run}/out.txt"):
        if l.startswith("EXTINCT at step"):
            return int(l.split()[-1])
    return None


def ext(arm, seed):
    d = OLD[arm] if seed in SEEDS_OLD else NEW[arm]
    run = f"{d}/s{seed}"
    if seed in SEEDS_NEW:
        assert os.path.exists(f"{run}/DONE"), f"{run} not finished"
    return extinct_at(run)


def alive(e, step):
    return e is None or e > step


def wilson(k, n, z=1.959964):
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def compare(label, seeds, E):
    k = {a: sum(alive(E[a][s], END) for s in seeds) for a in E}
    n = len(seeds)
    p = stats.fisher_exact([[k["current"], n - k["current"]], [k["phased"], n - k["phased"]]]).pvalue
    p1, p2 = k["current"] / n, k["phased"] / n
    (l1, u1), (l2, u2) = wilson(k["current"], n), wilson(k["phased"], n)
    d = p1 - p2
    lo, hi = d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)
    print(f"{label}: alive at 500k  current {k['current']}/{n} ({p1:.0%})  phased {k['phased']}/{n} ({p2:.0%})")
    print(f"   difference (current - phased) {d * 100:+.0f} points, 95% CI [{lo * 100:+.0f}, {hi * 100:+.0f}]; Fisher two-sided p = {p:.3g}")
    return p, d


def main():
    seeds = SEEDS_OLD + SEEDS_NEW
    E = {a: {s: ext(a, s) for s in seeds} for a in OLD}
    print("PHASED early-survival check (PLAN_survival.md)\n")
    p, d = compare("PRIMARY, 100 seeds per arm", seeds, E)
    if p < 0.05:
        print("   VERDICT: early survival differs:", "lower" if d > 0 else "higher", "under PHASED 1")
    else:
        print("   VERDICT: no detectable difference in survival to 500k at this sample size")
    print("\nDescriptive (not part of the decision):")
    compare("70 new seeds only (replication)", SEEDS_NEW, E)
    compare("first 30 seeds (where the gap was seen)", SEEDS_OLD, E)
    for st in (100_000, 200_000, 300_000, 500_000):
        print(f"   alive at {st // 1000}k:  current {sum(alive(E['current'][s], st) for s in seeds)}/100"
              f"  phased {sum(alive(E['phased'][s], st) for s in seeds)}/100")


if __name__ == "__main__":
    main()
