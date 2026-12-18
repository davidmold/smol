#!/usr/bin/env python3
"""rmix death probe summary (exploratory, 18 Dec 2026). Per world: the listed executors' exact copies
(survey_t.py) by firstpass.py class; the world has the R-mixed first pass if executors of class
'firstpass' make >= half of the listed executors' exact copies (also reported: the top executor's
class). Survivors vs dead worlds, Fisher's exact test (two-sided), dead worlds with extinction time.

    summary.py worlds80.txt survey_primary.tsv firstpass.tsv [survey_final.tsv]
"""
import collections, math, sys

worlds = {}
for l in open(sys.argv[1]):
    f = l.split()
    worlds[f[1]] = dict(fate="survived" if f[0] == "S" else "dead", t_ext=f[2], ckpt=f[3])
cls = {}
for l in list(open(sys.argv[3]))[1:]:
    f = l.rstrip("\n").split("\t")
    cls[f[0]] = f[2]
CL = ["firstpass", "noFP", "noB", "otherSw", "nocopy"]


def load(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    h = {k: i for i, k in enumerate(rows[0])}
    W = collections.defaultdict(list)
    for r in rows[1:]:
        W[r[h["world"]]].append((int(r[h["k"]]), cls[r[h["seq"]]], r[h["seq"]], r[h["window"]], float(r[h["cum"]])))
    return W


def fisher(a, b, c, d):
    """two-sided Fisher exact p for [[a, b], [c, d]]"""
    n1, n2, m = a + b, c + d, a + c; N = n1 + n2
    lp = lambda x: math.lgamma(x + 1)
    def p(x):
        return math.exp(lp(n1) + lp(n2) + lp(m) + lp(N - m) - lp(N) - lp(x) - lp(n1 - x) - lp(m - x) - lp(n2 - m + x))
    p0 = p(a); lo, hi = max(0, m - n2), min(n1, m)
    return min(1.0, sum(p(x) for x in range(lo, hi + 1) if p(x) <= p0 * (1 + 1e-9)))


def report(W, title, only_dead=False):
    print(f"=== {title}")
    print("world\tfate\tt_ext\twindow\texecutors\tcover\t" + "\t".join(CL) + "\ttop_class\tRmixed")
    tab = collections.Counter(); top = collections.Counter(); flags = []
    for w in sorted(W, key=lambda w: (worlds[w]["fate"], int(worlds[w]["t_ext"]) if worlds[w]["fate"] == "dead" else 0, w)):
        ex = W[w]; fate = worlds[w]["fate"]
        if only_dead and fate != "dead":
            continue
        tot = sum(k for k, *_ in ex); sh = collections.Counter()
        for k, c, *_ in ex:
            sh[c] += k
        has = sh["firstpass"] >= 0.5 * tot
        tc = ex[0][1]
        tab[(fate, has)] += 1; top[(fate, tc == "firstpass")] += 1
        print("\t".join([w.replace("I2R2W2F2_", ""), fate, worlds[w]["t_ext"] if fate == "dead" else "-", ex[0][3],
                         str(len(ex)), f"{ex[-1][4]:.3f}"] + [f"{sh[c] / tot:.3f}" for c in CL] + [tc, "yes" if has else "no"]))
        if fate == "dead" and (sh["noB"] or sh["noFP"] or sh["nocopy"] or sh["otherSw"]):
            flags.append((w, {c: round(sh[c] / tot, 3) for c in CL if sh[c] and c != "firstpass"}))
    for name, T in (("world rule (firstpass >= half of listed copies)", tab), ("top executor", top)):
        a, b = T[("survived", True)], T[("survived", False)]; c, d = T[("dead", True)], T[("dead", False)]
        print(f"{name}: survived {a}/{a + b} with R-mixed first pass, dead {c}/{c + d}"
              + (f"; Fisher exact two-sided p {fisher(a, b, c, d):.3g}" if not only_dead else ""))
    print("dead worlds with executors lacking the first pass (noFP), ^B (noB), or any copy (nocopy), share of listed copies:")
    for w, f in flags:
        print(f"  {w.replace('I2R2W2F2_', '')} t_ext {worlds[w]['t_ext']}: {f}")
    print()


report(load(sys.argv[2]), "primary: survivors (1.99M, 2M]; dead: 10k ending at the last 100k checkpoint before "
       "extinction (no such checkpoint: the last 10k with copies)")
if len(sys.argv) > 4:
    report(load(sys.argv[4]), "sensitivity, dead worlds only: the last 10k with copies before extinction", only_dead=True)
