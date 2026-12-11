#!/usr/bin/env python3
"""L2 survival (David, 11 Dec 2026: survival is a primary result). Kaplan-Meier curves and log-rank
tests on the matched cohort, Part B seeds k = 0..59 (w0..w59) in every language.

    survival.py CURVES_DIR OUTDIR [--to 2000000] [--codes ...]

CURVES_DIR: lang_readouts.py's G-curve cache (LR_CACHE: <code>/w<k>.tsv, rows step, G, population
every 1000 steps). A world's extinction time is its last logged step when its log stops before
NSTEPS (to the 1000-step resolution of the cache); otherwise it is censored at the end of its run.
All languages are compared on steps, censored at --to (default 2M, the common horizon; fine copy
ran to 4.5M, and its curve beyond 2M is drawn but not tested). Tests: each language against
classic 1010 (two-sample log-rank), all 8 together (k-sample), and, as an exploratory grouping the
data suggested, L_LABEL 1 (classic labels) against L_LABEL 0/2 pooled.
Writes km.tsv (the KM table per language), logrank.txt, km.png.
"""
import argparse, os
import numpy as np
from scipy.stats import chi2

COLORS = {"1010": "#257de0", "2010": "#f47230", "2000": "#00b894", "1111": "#f2a600",
          "1021": "#ee7fac", "2100": "#008a17", "1120": "#6a4ce2", "2001": "#ec4647"}
NSTEPS = {"1": 2000000, "2": 4500000}


def times(cdir, code, k=60, nsteps=None):
    out = []
    for i in range(k):
        p = os.path.join(cdir, code, f"w{i}.v2.tsv")
        if not os.path.exists(p):
            p = os.path.join(cdir, code, f"w{i}.tsv")
        rows = [l.split("\t") for l in open(p)]
        last = int(rows[-1][0]); n = nsteps or NSTEPS[code[0]]
        out.append((last, last < n) if last < n else (n, False))
    return out


def to_classic(tt, bounds, H=2000000):
    """map a language's steps to classic-equivalent steps by its generation-matched window bounds
    (b_w <-> w x H / n, piecewise linear; beyond b_n, the last window's slope)"""
    n = len(bounds) - 1
    def f(t):
        for w in range(n):
            if t <= bounds[w + 1]:
                return w * H / n + (t - bounds[w]) / (bounds[w + 1] - bounds[w]) * H / n
        return H + (t - bounds[n]) / (bounds[n] - bounds[n - 1]) * H / n
    return [(f(t), e) for t, e in tt]


def censor(tt, to):
    return [(min(t, to), e and t <= to) for t, e in tt]


def km(tt):
    """[(t, S(t))] at each event time, starting (0, 1)"""
    ts = sorted(set(t for t, e in tt if e)); s = 1.0; out = [(0, 1.0)]
    for t in ts:
        at_risk = sum(1 for u, _ in tt if u >= t); d = sum(1 for u, e in tt if u == t and e)
        s *= 1 - d / at_risk; out.append((t, s))
    return out


def logrank(groups):
    """k-sample log-rank: (chi2, df, p)"""
    ev = sorted(set(t for g in groups for t, e in g if e)); k = len(groups)
    O = np.zeros(k); E = np.zeros(k); V = np.zeros((k, k))
    for t in ev:
        n = np.array([sum(1 for u, _ in g if u >= t) for g in groups], float)
        d = np.array([sum(1 for u, e in g if u == t and e) for g in groups], float)
        N, D = n.sum(), d.sum()
        if N < 2:
            continue
        O += d; E += D * n / N
        V += (D * (N - D) / (N - 1)) * (np.diag(n / N) - np.outer(n, n) / N ** 2) if N > 1 else 0
    x = (O - E)[:-1]; Vr = V[:-1, :-1]
    stat = float(x @ np.linalg.solve(Vr, x)); df = k - 1
    return stat, df, float(chi2.sf(stat, df)), O, E


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("curves"); ap.add_argument("out")
    ap.add_argument("--to", type=int, default=2000000)
    ap.add_argument("--codes", nargs="+", default=["1010", "1111", "2010", "1021", "1120", "2000", "2100", "2001"])
    ap.add_argument("--windows", help="directory of lang_readouts windows --mode gen outputs (CODE.tsv): "
                    "time axis = classic-equivalent steps (generation-matched), censored at classic's 2M")
    ap.add_argument("--nsteps", nargs="*", default=[], help="CODE=STEPS: a language's run end, if extended")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    ns = dict(x.split("=") for x in a.nsteps)
    full = {c: times(a.curves, c, nsteps=int(ns[c]) if c in ns else None) for c in a.codes}
    if a.windows:
        for c in a.codes:
            b = [int(x) for x in open(os.path.join(a.windows, c + ".tsv")).readlines()[1].split("\t")[2].split(",")]
            full[c] = to_classic(full[c], b)
        NSTEPS.update({"1": a.to, "2": a.to})
    cen = {c: censor(full[c], a.to) for c in a.codes}
    with open(os.path.join(a.out, "km.tsv"), "w") as f:
        f.write("lang\tstep\tsurvival\tat_risk\n")
        for c in a.codes:
            for t, s in km(full[c]):
                f.write(f"{c}\t{t}\t{s:.4f}\t{sum(1 for u, _ in full[c] if u >= t)}\n")
    lines = [f"Log-rank on the matched cohort k = 0..59 (60 worlds per language), steps, censored at {a.to}.", ""]
    lines.append("lang  alive@500k  alive@1M  alive@2M  alive@end  deaths<=2M  vs 1010: chi2   p")
    for c in a.codes:
        al = lambda T: sum(1 for t, e in full[c] if t >= T and not (e and t <= T))
        end = max(t for t, _ in full[c])
        if c == "1010":
            st = "(reference)"
        else:
            x, df, p, _, _ = logrank([cen["1010"], cen[c]]); st = f"{x:8.2f}  {p:.2g}"
        lines.append(f"{c}  {al(500000):10d}  {al(1000000):8d}  {al(2000000):8d}  {al(end):9d}  {sum(1 for _, e in cen[c] if e):10d}  {st}")
    x, df, p, O, E = logrank([cen[c] for c in a.codes])
    lines += ["", f"All {len(a.codes)} languages: chi2 {x:.2f} on {df} df, p = {p:.2g}"]
    lab1 = [c for c in a.codes if c[2] == "1"]; lab02 = [c for c in a.codes if c[2] != "1"]
    g1 = [w for c in lab1 for w in cen[c]]; g2 = [w for c in lab02 for w in cen[c]]
    x, df, p, O, E = logrank([g1, g2])
    lines += [f"Exploratory: L_LABEL 1 ({' '.join(lab1)}) vs L_LABEL 0/2 ({' '.join(lab02)}), pooled: "
              f"chi2 {x:.2f}, p = {p:.2g}; deaths observed/expected {O[0]:.0f}/{E[0]:.1f} vs {O[1]:.0f}/{E[1]:.1f}",
              "(a grouping suggested by the data after L2, not planned before it)"]
    open(os.path.join(a.out, "logrank.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))

    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    panels = [("Classic labels (L_LABEL 1)", ["1010"] + [c for c in lab1 if c != "1010"]),
              ("Strict or graded labels (L_LABEL 0/2), with classic for reference", ["1010"] + lab02)]
    for ax, (title, cs) in zip(axs, panels):
        for c in cs:
            k = km(full[c]); xs = [t / 1e6 for t, _ in k] + [NSTEPS[c[0]] / 1e6]; ys = [s for _, s in k] + [k[-1][1]]
            ax.step(xs, ys, where="post", color=COLORS[c], lw=2, label=c)
            ax.annotate(c, (xs[-1], ys[-1]), xytext=(4, 0), textcoords="offset points", va="center", fontsize=9, color="#333333")
        ax.axvline(a.to / 1e6, color="#bbbbbb", lw=1, ls=":")
        ax.set_title(title, fontsize=10, loc="left", color="#222222")
        ax.set_xlabel("steps (millions); dotted: common horizon for the tests", color="#555555")
        ax.set_xlim(0, 5.0); ax.set_ylim(0, 1.02)
        ax.grid(axis="y", color="#eeeeee"); ax.tick_params(colors="#555555")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.legend(frameon=False, fontsize=9, loc="upper right")
    axs[0].set_ylabel("fraction of the 60 worlds alive (Kaplan-Meier)", color="#555555")
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "km.png"), dpi=130)


if __name__ == "__main__":
    main()
