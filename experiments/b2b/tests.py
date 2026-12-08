#!/usr/bin/env python3
"""B2b Stage 1 tests from the census (experiments/b2b/B2B_PLAN.md), at one time point.

    tests.py CENSUS_DIR [--t 2000000] [--pv 0.10]

CENSUS_DIR/<arm>/w<k>/{census,candidates}.tsv for the six arms t{1,2,3}{cpl,dec} (census.py).

- Survival: worlds per arm with a census row at t.
- Primary (selection) test: worlds with at least one persistent non-copier species candidate
  (census.py, (1) (2') (3) (4'), >= 3 consecutive windows, first window <= t) with protective value
  PV >= --pv; COUPLED vs DECOUPLED pooled over tables, one-sided Fisher exact (more when
  coupled); per-table counts; also without copier-derived candidates.
- Copier weight (secondary): copier molecules' mean weight at t, COUPLED vs DECOUPLED per table,
  Mann-Whitney one-sided (lower when coupled); and its time course (arm means at 500k steps).
- Added before the 2M census (David, 8 Dec 2026): vesicle division rate (per occupied vesicle per
  step, over the window ending at t) and copier length (copier molecules' mean sequence length at
  t), COUPLED vs DECOUPLED per table, Mann-Whitney two-sided (no direction stated in advance).
- Also reported: w_v relative to w_seed, non-copier weight, copier share, vfrac, pshare, observed
  death rate, arm means.
"""
import argparse, glob, math, os
from scipy.stats import fisher_exact, mannwhitneyu

ARMS = [f"t{t}{m}" for t in (1, 2, 3) for m in ("cpl", "dec")]

def read_tsv(p):
    with open(p) as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in f]

def worlds(d, arm):
    return sorted(glob.glob(os.path.join(d, arm, "w*")), key=lambda p: int(os.path.basename(p)[1:]))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("census")
    ap.add_argument("--t", type=int, default=2000000)
    ap.add_argument("--pv", type=float, default=0.10)
    a = ap.parse_args()
    T = a.t
    cen, cand = {}, {}
    for arm in ARMS:
        for w in worlds(a.census, arm):
            k = (arm, os.path.basename(w))
            cen[k] = {int(r["step"]): r for r in read_tsv(os.path.join(w, "census.tsv"))}
            cand[k] = [r for r in read_tsv(os.path.join(w, "candidates.tsv")) if r["level"] == "species" and int(r["first"]) <= T]
    out = []
    P = out.append
    P(f"B2b Stage 1 tests at {T} (census {a.census})\n")
    P("Survival (worlds with a census row at t): " + ", ".join(f"{arm} {sum(1 for k in cen if k[0] == arm and T in cen[k])}/{sum(1 for k in cen if k[0] == arm)}" for arm in ARMS))

    P(f"\nCandidates (persistent non-copier species, first window <= {T}):")
    P("arm\tworld\tspecies\tfirst\tlast\twindows\tweight\tPV\tcopier_derived\tlength\tseq")
    for k in sorted(cand, key=lambda k: (ARMS.index(k[0]), int(k[1][1:]))):
        for r in cand[k]:
            P(f"{k[0]}\t{k[1]}\t{r['id']}\t{r['first']}\t{r['last']}\t{r['windows']}\t{float(r['weight']):.3f}\t{float(r['pv']):+.4f}\t{r['copier_derived']}\t{r['length']}\t{r['seq']}")
    ncand = {arm: sum(len(cand[k]) for k in cand if k[0] == arm) for arm in ARMS}
    P("species candidates per arm: " + ", ".join(f"{arm} {ncand[arm]}" for arm in ARMS))

    def has(k, derived_ok):
        return any(float(r["pv"]) >= a.pv and (derived_ok or r["copier_derived"] == "0") for r in cand[k])
    for derived_ok, label in ((True, "all candidates (primary)"), (False, "excluding copier-derived")):
        P(f"\nPrimary test, {label}: worlds with a candidate of PV >= {a.pv:.0%}")
        tot = {"cpl": [0, 0], "dec": [0, 0]}
        for t in (1, 2, 3):
            row = []
            for m in ("cpl", "dec"):
                ks = [k for k in cen if k[0] == f"t{t}{m}" and T in cen[k]]
                n = sum(1 for k in ks if has(k, derived_ok))
                tot[m][0] += n; tot[m][1] += len(ks)
                row.append(f"{m} {n}/{len(ks)}")
            P(f"  table {t}: " + ", ".join(row))
        c, d = tot["cpl"], tot["dec"]
        _, p = fisher_exact([[c[0], c[1] - c[0]], [d[0], d[1] - d[0]]], alternative="greater")
        P(f"  pooled: coupled {c[0]}/{c[1]}, decoupled {d[0]}/{d[1]}; one-sided Fisher p = {p:.4g}")

    def col(arm, name, t=T):
        return [float(cen[k][t][name]) for k in cen if k[0] == arm and t in cen[k]]
    def mw(name, alt, label):
        P(f"\n{label} at {T}: per table, coupled vs decoupled (Mann-Whitney, {'one-sided: lower when coupled' if alt == 'less' else 'two-sided'})")
        for t in (1, 2, 3):
            x, y = col(f"t{t}cpl", name), col(f"t{t}dec", name)
            u, p = mannwhitneyu(x, y, alternative=alt)
            md = lambda v: sorted(v)[len(v) // 2] if len(v) % 2 else (sorted(v)[len(v) // 2 - 1] + sorted(v)[len(v) // 2]) / 2
            P(f"  table {t}: coupled mean {sum(x) / len(x):.5g} (median {md(x):.5g}), decoupled mean {sum(y) / len(y):.5g} (median {md(y):.5g}); ratio of means {sum(x) / len(x) / (sum(y) / len(y)):.3f}; U {u:.0f}, p = {p:.3g}")
    mw("copier_w", "less", "Copier molecule weight (secondary)")
    mw("div_rate", "two-sided", "Vesicle division rate (per occupied vesicle per step)")
    mw("copier_len", "two-sided", "Copier length (mean sequence length of copier molecules)")

    P("\nDivision rate by window (B2B_PLAN 10M analyses): per table, coupled / decoupled arm means, ratio, two-sided Mann-Whitney p (uncorrected)")
    for tb in (1, 2, 3):
        P(f"  table {tb}:\n  step\tcoupled\tdecoupled\tratio\tp")
        for t in sorted({t for k in cen if k[0] == f"t{tb}cpl" for t in cen[k] if t <= T}):
            x, y = col(f"t{tb}cpl", "div_rate", t), col(f"t{tb}dec", "div_rate", t)
            if len(x) > 1 and len(y) > 1:
                mx, my = sum(x) / len(x), sum(y) / len(y)
                P(f"  {t}\t{mx:.6f}\t{my:.6f}\t{mx / my:.3f}\t{mannwhitneyu(x, y, alternative='two-sided')[1]:.3g}")

    steps = sorted({t for k in cen for t in cen[k] if t % 500000 == 0 and t <= T})
    for name, label in (("copier_w", "Copier weight"), ("w_rel", "Vesicle weight / w_seed"), ("noncopier_w", "Non-copier weight"),
                        ("copier_share", "Copier share of molecules"), ("div_rate", "Division rate"), ("death_rate", "Observed death rate"),
                        ("copier_len", "Copier length"), ("noncopier_len", "Non-copier length"), ("vfrac", "vfrac (vesicles with a parasite)"),
                        ("pshare", "pshare (parasite share of molecules)")):
        P(f"\n{label}, arm means:\narm\t" + "\t".join(f"{t // 1000}k" for t in steps))
        for arm in ARMS:
            vals = []
            for t in steps:
                v = col(arm, name, t)
                vals.append(f"{sum(v) / len(v):.4g}" if v else "-")
            P(arm + "\t" + "\t".join(vals))
    print("\n".join(out))

main()
