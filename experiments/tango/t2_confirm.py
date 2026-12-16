#!/usr/bin/env python3
"""Two to Tango confirmatory contrasts C1-C4, exactly as docs/tango_confirmatory.md (frozen 16 Dec
2026, amendment 1). Only these tests are confirmatory; anything else is exploratory.

    t2_confirm.py extract OUT FOUNDER=ROOT ...   per-world table OUT/worlds.tsv (survival, late
                                                 parasitic share, measured self / hypercycle shares)
    t2_confirm.py tests OUT                      the 18 tests -> OUT/tests.tsv and OUT/tests.txt
    (each ends with "done")

FOUNDER is one of orig, sr4, P16, S16; ROOT holds that founder's worlds <I.R.W.F.>_WORLD<1|3>_RND<nn>.
Only the doc's conditions are read. A founder may be missing (its tests then report "no data").
Env: REACT (smol-react; default the T2 build ~/smol-main-6bfeaaf), TOOLS, JOBS (as t2_analysis.py).

Endpoints (doc, "Endpoints"):
- survival: popdy001.dat has a sample at step 2,000,000 (the world has >= 1 molecule then);
- late parasitic share (survivors): t2_analysis.py v3 (8e94df6) unchanged: for w = 15..19 the
  in-vitro class shares over the last 10k steps (AWIN) of window w (pair_windows, cap, shares with
  NSEED 5, smol-react caches in OUT); the mean of the windows that have a value (shares() gives no
  value when coverage < MINCOV 0.5); a survivor with none has no value and is counted as missing;
- measured self / hypercycle shares (survivors): net_family.copy_rows (3d696e0) in the three 10k
  windows ending at 1.5M, 1.75M, 2M: placed products of the point's abundant species that are
  exact copies (= the molecule on R's strand) with a measured executor (I a or p). Self: the
  executor is the product's species. Hypercycle: the executor is abundant, of family F != the
  product's family G, and the point's family graph has edges F -> G and G -> F (net_family's edge
  rule: F's exact copies of G's abundant species >= 5% of all exact copies of them). Pooled over
  the three windows. Without exec.tsv (earlier runs) copy_rows falls back to the starting-side
  rule; such output is exploratory only and marked "rule" in worlds.tsv.

Tests (doc, "Contrasts"): C1 exact McNemar on seed blocks (founder, layout, seed); C2/C3 unpaired
permutation stratified by layout (statistic: per-layout difference of survivor means A - B,
averaged with weights n_A + n_B of the layout; layouts where an arm has no survivor are left out);
not testable if either arm has < 10 survivors with a value (then p = 1 in Holm); C4 stratified
permutation (strata condition x layout; statistic: unweighted mean over strata of the survival-rate
difference). Bootstrap: 10,000 resamples of whole seed blocks within founder x layout (C4: each
founder separately), 95% percentile; a C2/C3 resample in which an arm loses all survivors in a
layout it had survivors in is redrawn (at most 1000 times, else the interval is not given).
Permutations 100,000. Each test's permutation and bootstrap use their own
numpy default_rng(20261216), so a test's result does not depend on the others. Holm over all 18.
"""
import collections
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import t2_analysis as T  # noqa: E402
import net_family  # noqa: E402

SEED = 20261216; NBOOT = 10000; NPERM = 100000; MINSURV = 10; ALPHA = 0.05; MAXREDRAW = 1000
FOUNDERS = ("orig", "sr4", "P16", "S16")
A0, A1, AP, STD = "I2R0W2F2", "I2R1W2F2", "I0R1W2F2", "I2R2W2F2"
CONDS = {"orig": [A0, STD], "sr4": [A0, A1, AP, STD], "P16": [A0, A1, STD], "S16": [A0, A1, STD]}
T_END = 2000000; PTS = (1500000, 1750000, 2000000)
NAME = re.compile(r"^(I.R.W.F.)_WORLD(\d)_RND(\d\d)$")

# the 18 tests, in the doc's order: (id, kind, founder(s), A conditions, B conditions, endpoint)
TESTS = (
    [(f"C1-{f}-{x}", "mcnemar", f, [A0], [b], "alive") for f, x, b in
     (("sr4", "a", A1), ("sr4", "b", AP), ("P16", "a", A1), ("S16", "a", A1))]
    + [(f"C2-{f}-{x}", "surv", f, [A0], [b], "parasitic") for f, x, b in
       (("sr4", "a", A1), ("sr4", "b", AP), ("P16", "a", A1), ("S16", "a", A1))]
    + [(f"C3-{f}-{e}", "surv", f, ([A0, AP] if f == "sr4" else [A0]), [STD], ep) for f in FOUNDERS
       for e, ep in (("self", "m_self"), ("hyper", "m_hyper"))]
    + [("C4-orig-sr4", "c4", ("orig", "sr4"), [A0, STD], None, "alive"),
       ("C4-P16-S16", "c4", ("P16", "S16"), [A0, A1, STD], None, "alive")])


# ------------------------------------------------------------------ extraction
def alive(d):
    for l in T.op(d, "popdy001.dat"):
        if l.startswith(f"{T_END},"):
            return True
    return False


def measured_shares(d, idig):
    """(self share, hypercycle share, exact copies with a measured executor) over the three points"""
    pop = {t: {} for t in PTS}
    for l in T.op(d, "popdy001.dat"):
        p = l.split(",")
        if len(p) >= 3 and int(p[0]) in pop:
            pop[int(p[0])][int(p[1])] = int(p[2])
    ab = {}
    for t, sp in pop.items():
        n = sum(sp.values()); lim = max(20, 0.01 * n)
        ab[t] = {s: c for s, c in sp.items() if c >= lim}
    need = set().union(*ab.values())
    seq = {}
    for l in T.op(d, "species.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 5 and f[0].isdigit() and int(f[0]) in need:
            seq[int(f[0])] = f[4]
    ex = {t: collections.Counter() for t in PTS}
    for s, a, pz, x, k, c, exact, code in net_family.copy_rows(d, idig, min(PTS) - net_family.WIN, max(PTS)):
        for t in PTS:
            if t - net_family.WIN < s <= t and x in ab[t] and exact and c is not None:
                ex[t][(c, x)] += k
    tot = sf = hy = 0
    for t in PTS:
        A = ab[t]
        if not A:
            continue
        F = net_family.cluster(sorted(A), seq, net_family.THRESH)
        recv = collections.Counter(); fe = collections.Counter()
        for (a, x), k in ex[t].items():
            recv[F[x]] += k
            if a in A and F[a] != F[x]:
                fe[(F[a], F[x])] += k
        edge = {e for e, k in fe.items() if k >= net_family.EDGE * recv[e[1]]}
        for (a, x), k in ex[t].items():
            tot += k
            if a == x:
                sf += k
            elif a in A and F[a] != F[x] and (F[a], F[x]) in edge and (F[x], F[a]) in edge:
                hy += k
    return (sf / tot if tot else None), (hy / tot if tot else None), tot


def extract_one(args):
    f, root, n, out = args
    p = os.path.join(out, "extract", f"{f}__{n}.json")
    if os.path.exists(p):
        return json.load(open(p))
    d = os.path.join(root, n); m = NAME.match(n)
    r = dict(founder=f, world=n, cond=m.group(1), layout="W" + m.group(2), seed=m.group(3), alive=int(alive(d)))
    if r["alive"]:
        b = [w * T.WLEN for w in range(T.NW + 1)]
        wins = [(b[w + 1] - T.AWIN, b[w + 1]) for w in range(T.NW - 5, T.NW)]
        r["pairs"] = [dict(total=tt, pairs=[[x, y, v] for (x, y), v in keep]) for keep, tt in
                      (T.cap(c) for c in T.pair_windows(d, wins))]
        # species ids -> sequences for the pairs
        ids = {i for w in r["pairs"] for x, y, _ in w["pairs"] for i in (x, y)}
        sq = T.load_species(d, ids)
        r["pairs"] = [dict(total=w["total"], pairs=[[sq[x], sq[y], v] for x, y, v in w["pairs"]]) for w in r["pairs"]]
        r["m_self"], r["m_hyper"], r["m_n"] = measured_shares(d, m.group(1)[1])
        r["executor"] = "exec" if net_family.has_exec(d) else "rule"
    with open(p + ".tmp", "w") as fh:
        json.dump(r, fh)
    os.replace(p + ".tmp", p)
    return r


def cmd_extract(out, specs):
    from concurrent.futures import ProcessPoolExecutor
    os.makedirs(os.path.join(out, "extract"), exist_ok=True)
    jobs = []
    for sp in specs:
        f, root = sp.split("=", 1)
        assert f in FOUNDERS, f
        for n in sorted(os.listdir(root)):
            m = NAME.match(n)
            if m and m.group(1) in CONDS[f]:
                jobs.append((f, root, n, out))
    print(f"extract: {len(jobs)} worlds", flush=True)
    with ProcessPoolExecutor(max_workers=min(T.JOBS, 8)) as ex:
        R = list(ex.map(extract_one, jobs, chunksize=1))
    # in-vitro classification of the survivors' late pairs (t2_analysis's caches and functions)
    SR = T.Cache(os.path.join(out, f"cache_selfrep_s{T.NSEED}.tsv")); PC = T.Cache(os.path.join(out, f"cache_pairs_s{T.NSEED}.tsv"))
    need_s = set(); need_p = set()
    for r in R:
        c = T.digits(r["cond"])
        for w in r.get("pairs", []):
            for a, b, _ in w["pairs"]:
                need_s |= {(c, a), (c, b)}
                if a != b:
                    need_p.add((c, a, b))
    sj = sorted(k for k in need_s if f"{k[0]}|{k[1]}" not in SR); pj = sorted(k for k in need_p if f"{k[0]}|{k[1]}|{k[2]}" not in PC)
    print(f"to react: selfrep {len(sj)}, pairs {len(pj)}", flush=True)
    for c, s, ok in T.pmap(T.selfrep_one, sj, "selfrep"):
        SR.put(f"{c}|{s}", ok)
    SR.flush()
    for c, a, b, v in T.pmap(T.pair_one, pj, "pairs"):
        PC.put(f"{c}|{a}|{b}", v)
    PC.flush()
    cols = ["founder", "world", "cond", "layout", "seed", "alive", "parasitic", "par_windows", "m_self", "m_hyper", "m_n", "executor"]
    with open(os.path.join(out, "worlds.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in sorted(R, key=lambda r: (FOUNDERS.index(r["founder"]), r["world"])):
            if r["alive"]:
                v = [s["parasitic"] for s in (T.shares(w, T.digits(r["cond"]), PC.d, SR.d) for w in r["pairs"]) if s]
                r["parasitic"] = sum(v) / len(v) if v else None; r["par_windows"] = len(v)
            fh.write("\t".join("" if r.get(k) is None else (f"{r[k]:.6f}" if isinstance(r[k], float) else str(r[k])) for k in cols) + "\n")
    print("done", flush=True)


# ------------------------------------------------------------------ tests
def load(out):
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(out, "worlds.tsv"))]
    h = rows[0]; W = []
    for x in rows[1:]:
        r = dict(zip(h, x))
        r["alive"] = int(r["alive"])
        for k in ("parasitic", "m_self", "m_hyper"):
            r[k] = float(r[k]) if r.get(k) not in (None, "") else None
        W.append(r)
    return W


def holm(ps):
    o = sorted(range(len(ps)), key=lambda i: ps[i]); adj = [0.0] * len(ps); run = 0.0
    for j, i in enumerate(o):
        run = max(run, min(1.0, (len(ps) - j) * ps[i])); adj[i] = run
    return adj


def blocks(W, f):
    """{(layout, seed): {cond: world row}} for founder f"""
    B = collections.defaultdict(dict)
    for r in W:
        if r["founder"] == f:
            B[(r["layout"], r["seed"])][r["cond"]] = r
    return B


def boot_ci(keys_by_layout, stat, rng):
    """resample whole blocks within each layout; stat(list of block keys) -> value or None (redraw)"""
    vals = []
    for _ in range(NBOOT):
        for _try in range(MAXREDRAW):
            ks = [k for L in sorted(keys_by_layout) for k in
                  (keys_by_layout[L][i] for i in rng.integers(0, len(keys_by_layout[L]), len(keys_by_layout[L])))]
            v = stat(ks)
            if v is not None:
                vals.append(v); break
        else:
            return None
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def t_mcnemar(W, f, A, B):
    from scipy.stats import binomtest
    Bk = blocks(W, f)
    keys = sorted(k for k, v in Bk.items() if A[0] in v and B[0] in v)
    if not keys:
        return None
    a = np.array([Bk[k][A[0]]["alive"] for k in keys]); b = np.array([Bk[k][B[0]]["alive"] for k in keys])
    n10 = int(((a == 1) & (b == 0)).sum()); n01 = int(((a == 0) & (b == 1)).sum())
    p = binomtest(n10, n10 + n01, 0.5).pvalue if n10 + n01 else 1.0
    stat = lambda ks: float(np.mean([Bk[k][A[0]]["alive"] - Bk[k][B[0]]["alive"] for k in ks]))
    byL = collections.defaultdict(list)
    for k in keys:
        byL[k[0]].append(k)
    ci = boot_ci(byL, stat, np.random.default_rng(SEED))
    return dict(n=f"{len(keys)} blocks (A {a.sum()} alive, B {b.sum()}; discordant {n10}/{n01})", effect=stat(keys), ci=ci, p=float(p))


def surv_stat(groups):
    """groups: {layout: (A values, B values)} -> weighted mean difference or None"""
    num = den = 0.0
    for a, b in groups.values():
        if len(a) and len(b):
            w = len(a) + len(b); num += w * (np.mean(a) - np.mean(b)); den += w
    return num / den if den else None


def t_surv(W, f, A, B, ep):
    Bk = blocks(W, f)
    if not Bk:
        return None
    def groups(ks):
        g = collections.defaultdict(lambda: ([], []))
        for k in ks:
            for c, r in Bk[k].items():
                if r["alive"] and r[ep] is not None and (c in A or c in B):
                    g[k[0]][0 if c in A else 1].append(r[ep])
        return g
    keys = sorted(Bk)
    g = groups(keys)
    nA = sum(len(a) for a, _ in g.values()); nB = sum(len(b) for _, b in g.values())
    n = f"survivors with a value: A {nA}, B {nB}"
    obs = surv_stat(g)
    if nA < MINSURV or nB < MINSURV or obs is None:
        return dict(n=n, effect=obs, ci=None, p=1.0, note="not testable (< 10 survivors in an arm)")
    rng = np.random.default_rng(SEED)
    use = {L: (np.array(a), np.array(b)) for L, (a, b) in g.items() if len(a) and len(b)}
    tot = {L: len(a) + len(b) for L, (a, b) in use.items()}; den = sum(tot.values())
    cnt = 0; done = 0
    while done < NPERM:
        m = min(10000, NPERM - done); acc = np.zeros(m)
        for L, (a, b) in use.items():
            allv = np.concatenate([a, b]); na = len(a)
            idx = np.argsort(rng.random((m, len(allv))), axis=1)
            pa = allv[idx[:, :na]].mean(1); pb = allv[idx[:, na:]].mean(1)
            acc += tot[L] * (pa - pb)
        cnt += int((np.abs(acc / den) >= abs(obs) - 1e-12).sum()); done += m
    p = (cnt + 1) / (NPERM + 1)
    had = {L for L in use}
    byL = collections.defaultdict(list)
    for k in keys:
        byL[k[0]].append(k)
    def bstat(ks):
        gg = groups(ks)
        if any(not (len(gg[L][0]) and len(gg[L][1])) for L in had):
            return None
        return surv_stat(gg)
    ci = boot_ci(byL, bstat, np.random.default_rng(SEED))
    return dict(n=n, effect=obs, ci=ci, p=p)


def t_c4(W, fs, conds):
    f1, f2 = fs
    strata = [(c, L) for c in conds for L in ("W1", "W3")]
    data = {}
    for s in strata:
        x = [r["alive"] for r in W if r["founder"] == f1 and (r["cond"], r["layout"]) == s]
        y = [r["alive"] for r in W if r["founder"] == f2 and (r["cond"], r["layout"]) == s]
        if x and y:
            data[s] = (np.array(x), np.array(y))
    if not data:
        return None
    obs = float(np.mean([a.mean() - b.mean() for a, b in data.values()]))
    rng = np.random.default_rng(SEED); cnt = 0; done = 0
    while done < NPERM:
        m = min(10000, NPERM - done); acc = np.zeros(m)
        for a, b in data.values():
            allv = np.concatenate([a, b]); na = len(a)
            idx = np.argsort(rng.random((m, len(allv))), axis=1)
            acc += allv[idx[:, :na]].mean(1) - allv[idx[:, na:]].mean(1)
        cnt += int((np.abs(acc / len(data)) >= abs(obs) - 1e-12).sum()); done += m
    p = (cnt + 1) / (NPERM + 1)
    B1, B2 = blocks(W, f1), blocks(W, f2)
    rng = np.random.default_rng(SEED); vals = []
    k1 = collections.defaultdict(list); k2 = collections.defaultdict(list)
    for k in sorted(B1):
        k1[k[0]].append(k)
    for k in sorted(B2):
        k2[k[0]].append(k)
    for _ in range(NBOOT):
        r1 = {L: [ks[i] for i in rng.integers(0, len(ks), len(ks))] for L, ks in sorted(k1.items())}
        r2 = {L: [ks[i] for i in rng.integers(0, len(ks), len(ks))] for L, ks in sorted(k2.items())}
        d = []
        for (c, L) in data:
            x = [B1[k][c]["alive"] for k in r1.get(L, []) if c in B1[k]]; y = [B2[k][c]["alive"] for k in r2.get(L, []) if c in B2[k]]
            d.append(np.mean(x) - np.mean(y))
        vals.append(np.mean(d))
    ci = (float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5)))
    n = "; ".join(f"{c} {L}: {a.sum()}/{len(a)} vs {b.sum()}/{len(b)}" for (c, L), (a, b) in data.items())
    return dict(n=n, effect=obs, ci=ci, p=p)


def cmd_tests(out):
    W = load(out); res = []
    for tid, kind, f, A, B, ep in TESTS:
        if kind == "mcnemar":
            r = t_mcnemar(W, f, A, B)
        elif kind == "surv":
            r = t_surv(W, f, A, B, ep)
        else:
            r = t_c4(W, f, A)
        if r is None:
            r = dict(n="no data", effect=None, ci=None, p=1.0, note="no data")
        r["id"] = tid; r["A"] = "+".join(A) if kind != "c4" else f"{f[0]} - {f[1]}"; r["B"] = "+".join(B) if B else "+".join(A)
        res.append(r)
    adj = holm([r["p"] for r in res])
    fm = lambda v: "" if v is None else f"{v:.4f}"
    with open(os.path.join(out, "tests.tsv"), "w") as fh, open(os.path.join(out, "tests.txt"), "w") as ft:
        fh.write("id\tA\tB\tn\teffect\tci_lo\tci_hi\tp\tp_holm\tconfirmed\tnote\n")
        execs = collections.Counter((r["founder"], r.get("executor", "")) for r in W if r["alive"])
        ft.write("Two to Tango confirmatory tests (docs/tango_confirmatory.md, amendment 1); Holm over 18\n")
        ft.write("executor source of survivors (exec = measured; rule = starting-side fallback, exploratory only): "
                 + ", ".join(f"{f} {e} {k}" for (f, e), k in sorted(execs.items())) + "\n\n")
        for r, pa in zip(res, adj):
            ci = r["ci"]; conf = "yes" if pa < ALPHA else "no"
            fh.write("\t".join([r["id"], r["A"], r["B"], r["n"], fm(r["effect"]), fm(ci[0] if ci else None), fm(ci[1] if ci else None),
                                f"{r['p']:.3g}", f"{pa:.3g}", conf, r.get("note", "")]) + "\n")
            ft.write(f"{r['id']:<16} A {r['A']} vs B {r['B']}: effect {fm(r['effect'])} "
                     f"[{fm(ci[0]) if ci else '-'}, {fm(ci[1]) if ci else '-'}]  p {r['p']:.3g}  Holm {pa:.3g}  {conf}"
                     f"{'  (' + r['note'] + ')' if r.get('note') else ''}\n    n: {r['n']}\n")
    print(open(os.path.join(out, "tests.txt")).read())
    print("done", flush=True)


def main():
    cmd, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    if cmd == "extract":
        cmd_extract(out, sys.argv[3:])
    elif cmd == "tests":
        cmd_tests(out)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
