#!/usr/bin/env python3
"""surv_summary.py -> the PHASED early-survival check (experiments/phased/PLAN_survival.md).
Run with ~/smenv/bin/python (scipy). Prints the results (save as surv_results.txt)."""
import os, math, gzip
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


def ckpt_ok(path, step):
    """True if `path` is a complete checkpoint of `step`: the whole gzip stream decompresses (an
    interrupted write fails here), the header and STEP are right, and the molecule block has the
    number of lines it declares, as does the ENERGY block when present."""
    try:
        with gzip.open(path, "rt") as f:
            L = f.read().split("\n")
    except (OSError, EOFError, UnicodeDecodeError):
        return False
    try:
        if L[0] != "SMOLCKPT 1" or L[1] != f"STEP {step}":
            return False
        i = next(k for k, l in enumerate(L) if l.startswith("MOLS "))
        n = int(L[i].split()[1])
        mols = L[i + 1:i + 1 + n]
        if len(mols) != n or any(len(m.split()) < 5 for m in mols):
            return False
        rest = [l for l in L[i + 1 + n:] if l]
        if rest:
            if not rest[0].startswith("ENERGY "):
                return False
            if sum(len(l.split()) for l in rest[1:]) != int(rest[0].split()[1]):
                return False
        return True
    except (StopIteration, ValueError, IndexError):
        return False


BAD = []


def ext(arm, seed):
    """Extinction step (None = alive at END). A run counts only with evidence: an EXTINCT record,
    or a readable checkpoint at END (a crash before END leaves neither)."""
    d = OLD[arm] if seed in SEEDS_OLD else NEW[arm]
    run = f"{d}/s{seed}"
    e = extinct_at(run) if os.path.exists(f"{run}/out.txt") else None
    if e is not None:
        return e
    if not ckpt_ok(f"{run}/checkpoint_{END}.txt.gz", END):
        BAD.append(run)
    return None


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


def paired(label, seeds, E):
    """Same seeds in both arms: exact McNemar test on the discordant seeds."""
    b = sum(alive(E["current"][s], END) and not alive(E["phased"][s], END) for s in seeds)
    c = sum(alive(E["phased"][s], END) and not alive(E["current"][s], END) for s in seeds)
    p = stats.binomtest(b, b + c, 0.5).pvalue if b + c else 1.0
    print(f"{label}: discordant seeds: alive only under current {b}, only under phased {c}; "
          f"paired difference {(b - c) / len(seeds) * 100:+.0f} points; exact McNemar p = {p:.3g}")


def main():
    seeds = SEEDS_OLD + SEEDS_NEW
    E = {a: {s: ext(a, s) for s in seeds} for a in OLD}
    if BAD:
        raise SystemExit("no extinction record and no complete checkpoint at 500k (failed or unfinished runs):\n  " + "\n  ".join(BAD))
    print("PHASED early-survival check (PLAN_survival.md)\n")
    p, d = compare("PRIMARY, 100 seeds per arm", seeds, E)
    if p < 0.05:
        print("   VERDICT: early survival differs:", "lower" if d > 0 else "higher", "under PHASED 1")
    else:
        print("   VERDICT: no detectable difference in survival to 500k at this sample size")
    print("\nReplication (added after the plan, before any result was seen): 500k was chosen after")
    print("seeing the first 30 seeds, so the 70 new seeds are the independent check. Paired, as each")
    print("seed was run in both arms:")
    paired("70 new seeds", SEEDS_NEW, E)
    print("\nDescriptive (not part of the decision):")
    compare("70 new seeds only, unpaired", SEEDS_NEW, E)
    paired("all 100 seeds", seeds, E)
    compare("first 30 seeds (where the gap was seen)", SEEDS_OLD, E)
    for st in (100_000, 200_000, 300_000, 500_000):
        print(f"   alive at {st // 1000}k:  current {sum(alive(E['current'][s], st) for s in seeds)}/100"
              f"  phased {sum(alive(E['phased'][s], st) for s in seeds)}/100")


if __name__ == "__main__":
    main()
