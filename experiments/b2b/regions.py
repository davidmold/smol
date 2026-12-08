#!/usr/bin/env python3
"""Where in the copier toughening happened (experiments/b2b/B2B_PLAN.md, "Knockouts and added
10M analyses").

    regions.py RUNS_DIR --t 2000000 [--t 10000000 ...]

RUNS_DIR/t{1,2,3}{cpl,dec}/w<k>: the Stage 1 worlds. At each t: copier molecules (species that
made an exact copy in (t - 100000, t], as census.py), each with its species sequence, weighted by
molecule count (checkpoint_t). Symbols: code = the operators $ % ^ ? } > =, letters = A-Z. Per
world: mean weight of code positions and of letter positions; of the head (positions before the
first $) and the body (from the first $ on); per-position profile counted from the first $; per
symbol share of copier positions. Per table: arm means, coupled vs decoupled, two-sided
Mann-Whitney on the per-world means (descriptive).
"""
import argparse, glob, os, sys
from collections import defaultdict
from scipy.stats import mannwhitneyu

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from census import members, copies, species_seqs, weight_table, conf_value, ckpt_members

OPS = set("$%^?}>=")
ARMS = [f"t{t}{m}" for t in (1, 2, 3) for m in ("cpl", "dec")]

def world_at(w, t):
    tab, _ = weight_table(w)
    p = os.path.join(w, f"checkpoint_{t}.txt.gz")
    if not os.path.exists(p):
        return None
    ves = ckpt_members(p, int(conf_value(w, "V_CAP", "40")), tab)
    big, _ = copies(w, [t], 100000, t)
    R = big[t][0]
    n = defaultdict(int)
    for sps, _ in ves:
        for s in sps:
            if s in R:
                n[s] += 1
    seqs = species_seqs(w, set(n))
    acc = defaultdict(lambda: [0.0, 0])   # key -> [sum of weights, positions]
    prof = defaultdict(lambda: [0.0, 0])
    sym = defaultdict(int)
    for s, c in n.items():
        q = seqs[s]
        d = q.find("$")
        d = len(q) if d < 0 else d
        for i, ch in enumerate(q):
            x = tab.get(ch, 1.0)
            for key in ("all", "code" if ch in OPS else "letters", "head" if i < d else "body"):
                acc[key][0] += c * x; acc[key][1] += c
            prof[i - d][0] += c * x; prof[i - d][1] += c
            sym[ch] += c
    m = {k: v[0] / v[1] if v[1] else float("nan") for k, v in acc.items()}
    m["code_share"] = acc["code"][1] / acc["all"][1] if acc["all"][1] else float("nan")
    return m, prof, sym, tab

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs")
    ap.add_argument("--t", type=int, action="append", required=True)
    a = ap.parse_args()
    for t in a.t:
        print(f"=== Copier toughening by region at {t}")
        res = {}
        for arm in ARMS:
            res[arm] = [r for r in (world_at(w, t) for w in sorted(glob.glob(os.path.join(a.runs, arm, "w*")))) if r]
        for tb in (1, 2, 3):
            C, D = res[f"t{tb}cpl"], res[f"t{tb}dec"]
            if not C or not D:
                continue
            tab = C[0][3]
            print(f"\n-- table {tb} (worlds: coupled {len(C)}, decoupled {len(D)}); mean table weight: code {sum(tab[c] for c in OPS) / len(OPS):.3f}, letters {sum(tab[c] for c in map(chr, range(65, 91))) / 26:.3f}")
            print("measure\tcoupled\tdecoupled\tratio\tMW p (two-sided)")
            for k in ("all", "code", "letters", "head", "body", "code_share"):
                x, y = [r[0][k] for r in C], [r[0][k] for r in D]
                mx, my = sum(x) / len(x), sum(y) / len(y)
                p = mannwhitneyu(x, y, alternative="two-sided")[1]
                print(f"{k}\t{mx:.4f}\t{my:.4f}\t{mx / my:.3f}\t{p:.3g}")
            print("position from first $\tcoupled weight (molecule-positions)\tdecoupled weight (molecule-positions)")
            pc, pd = defaultdict(lambda: [0.0, 0]), defaultdict(lambda: [0.0, 0])
            for rs, pp in ((C, pc), (D, pd)):
                for r in rs:
                    for i, (sw, n) in r[1].items():
                        pp[i][0] += sw; pp[i][1] += n
            tot = max(1, max(v[1] for v in pc.values()))
            for i in sorted(set(pc) | set(pd)):
                if max(pc[i][1], pd[i][1]) < 0.05 * tot:
                    continue
                f = lambda v: f"{v[0] / v[1]:.3f} ({v[1]})" if v[1] else "-"
                print(f"{i}\t{f(pc[i])}\t{f(pd[i])}")
            print("symbol\tweight\tshare coupled\tshare decoupled\tdifference")
            sc, sd = defaultdict(int), defaultdict(int)
            for rs, ss in ((C, sc), (D, sd)):
                for r in rs:
                    for ch, n in r[2].items():
                        ss[ch] += n
            nc, nd = sum(sc.values()), sum(sd.values())
            for ch in sorted(set(sc) | set(sd), key=lambda c: -abs(sc[c] / nc - sd[c] / nd)):
                if max(sc[ch] / nc, sd[ch] / nd) >= 0.005:
                    print(f"{ch}\t{tab.get(ch, 1.0):.3f}\t{sc[ch] / nc:.4f}\t{sd[ch] / nd:.4f}\t{sc[ch] / nc - sd[ch] / nd:+.4f}")
        print()

main()
