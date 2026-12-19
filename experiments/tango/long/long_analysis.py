#!/usr/bin/env python3
"""Tango long runs: the frozen analysis of docs/tango_long.md (with Amendment 1). Written and
committed before any resumed world passed 4M; its md5 is recorded in the doc; run unchanged on the
final data. Read-only on the runs.

    long_analysis.py extract OUT    per world: QNN series, survival, families, strand use and the
                                    item-4 extract -> OUT/worlds/<world>.json, OUT/ex/<world>.tsv
    long_analysis.py tests OUT      T1, T2 (Holm), bootstrap and descriptive items 1, 2, 3, 5
                                    -> OUT/worlds.tsv, tests.tsv, tests.txt, survival.tsv,
                                    qnn_windows.tsv, families.tsv, strand.tsv
    long_analysis.py item4 OUT CLASSES.tsv     descriptive item 4 -> OUT/parasitism.tsv
    long_analysis.py joincheck OUT CONT_ROOT   the popdy join against continuous runs (gate)
    (each ends with "done")

Env: ORIG (the confirmatory worlds, default ~/gpuruns/tango/t2c/sr4), RES (the resumed worlds,
default ~/gpuruns/tango/t2long/sr4), END (last step, default 10,000,000; a smaller END is only for
testing the join and gives no tests), ONLY (comma-separated worlds: extract only these; testing),
JOBS (default 6), TOOLS (directory of families.py; default the
repo's tools/). Worlds: sr4 I2R0W2F2, I2R1W2F2, I2R2W2F2 x WORLD1/WORLD3 x RND01-20 (120).

The join (Amendment 1, item 4). A world's logs are its original rows with step <= 2M (ORIG/<world>)
followed by its resumed rows with step > 2M (RES/<world>, resumed from checkpoint_2000000 with a
copy of species.tsv.gz). Species ids carry over (SPECIESFORGET off), so species.tsv is read from
RES/<world> when it exists (the original's rows plus the new ones), else from ORIG/<world>. A world
alive at 2M must have RES/<world> (else an error); a world dead before 2M has none.

QNN (as experiments/tango/oe_generic/popdy_oe.py, formula copied unchanged): record points every
20k steps, 0..END. p(i,t) = species i's share of molecules at record point t (popdy sample at t);
q(t) = sum over species whose share rose of (p(i,t) - p(i,t-20k))^2; q(0) = 0 (step 0 is the founder
alone: popdy has no step-0 sample). An extinct world has no sample (population 0) at later points.
Window activity = sum of q over the record points in the window.

Primary metric (Amendment 1, item 7). Early block = record points in (2M, 4M], late = (8M, 10M].
Per world alive at 10M: delta = ln((QNN(late) + 0.01) / (QNN(early) + 0.01)).
Alive at step s = popdy has a sample at s.

Tests (doc, "Tests and decision rule"; Amendment 1, item 3). T1: I2R0W2F2 vs I2R1W2F2; T2: I2R0W2F2
vs I2R2W2F2. Effect = per-layout difference of arm means of delta (A - B), averaged over layouts with
weights n_A + n_B (worlds alive at 10M); a layout where either arm has none is left out. Unpaired
permutation test, labels permuted within layout among the worlds alive at 10M, 100,000 permutations,
two-sided. Bootstrap: 10,000 resamples of whole seed blocks (layout, seed) within layout, 95%
percentile; a resample in which an arm has no world in a layout that had both arms is redrawn (at
most 1000 times, else no interval). Each test's permutation and bootstrap use their own
numpy default_rng(20261216). Not testable: < 10 worlds alive at 10M in either arm (p = 1). Holm over
T1 and T2, alpha 0.05. Supported iff Holm p < 0.05 and effect > 0; a significant negative effect is
reported as such. The permutation, bootstrap and Holm code is t2_confirm.py's (t_surv, surv_stat,
boot_ci, holm; commit 6431777 onwards, unchanged since), copied here so that this file is the whole
frozen analysis.

Descriptive, not tested (doc, "Reported alongside"):
1. survival: worlds alive at each 500k step, per arm and layout (0 alive for worlds dead before 2M).
2. window QNN: 500k windows (a, a + 500k] over 0..END, per arm (layouts pooled, and per layout):
   among worlds alive at the window's end, and among worlds alive at 10M. n, median, quartiles, mean.
3. families (Amendment 1, item 5): at each record point t > 0, the abundant species (>= 1% of
   molecules and >= 20 molecules, net_family.py's rule) are clustered by single linkage at normalised
   Levenshtein distance <= 0.25 (tools/families.py cluster). The archive holds the founder and every
   species abundant at an earlier record point. A family at t is new if none of its species is within
   0.25 of an archive species. A new family is established if, at each of the next 4 record points
   (5 consecutive points from t, 100k steps), some abundant species is within 0.25 of one of its
   members (that is, it or a family within 0.25 of it is present). A new family whose 5 points run
   past END is censored (counted apart). Counted per world in the 500k window holding t.
4. parasitic share by mechanism: OUT/ex/<world>.tsv is dyn_extract.py's format with 500k windows
   (placed exact copies per window by active, passive, which reactant was copied, I code); it is
   classified unchanged by the parasitism card's pipeline (cards/parasitism/, its definitions):
       ~/smenv/bin/python ../cards/parasitism/dynamics.py needs OUT/ex/*.tsv > OUT/pairs.tsv
       ~/smenv/bin/python ../cards/parasitism/invitro.py SMOL_REACT OUT/pairs.tsv OUT/invitro.tsv
       ~/smenv/bin/python ../cards/parasitism/dynamics.py classify OUT/invitro.tsv OUT/classes.tsv OUT/ex/*.tsv
       long_analysis.py item4 OUT OUT/classes.tsv
   (SMOL_REACT: the T2 build ~/smol-main-6bfeaaf/target/release/smol-react.) item4 reports, per arm
   and window, each label's share of exact copies (pooled over worlds, and the median per world).
5. strand use: per arm and 500k window, placed products by exec.tsv I code and by R code (a, p, m,
   -), among exact copies (product = a reactant's species) and among all placed products; pooled
   shares and the median per-world share.
6. (the shadow driven by copies.tsv births) is not here: new, exploratory code (Amendment 1, item 5).
"""
import collections
import gzip
import json
import math
import os
import re
import statistics as st
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.expanduser(os.environ.get("TOOLS", os.path.join(HERE, "..", "..", "..", "tools"))))
from families import cluster  # noqa: E402
from rapidfuzz.distance import Levenshtein  # noqa: E402
from rapidfuzz.process import cdist  # noqa: E402

SEED = 20261216; NBOOT = 10000; NPERM = 100000; MINSURV = 10; ALPHA = 0.05; MAXREDRAW = 1000
CQ = 0.01
T0 = 2000000; TEND = 10000000; TSTEP = 20000; WIN = 500000
EARLY = (2000000, 4000000); LATE = (8000000, 10000000)
THRESH = 0.25; MINFRAC = 0.01; MINCOUNT = 20; ESTAB = 5
ARMS = ("I2R0W2F2", "I2R1W2F2", "I2R2W2F2"); LAYOUTS = ("W1", "W3"); NSEED = 20
TESTS = (("T1", "I2R0W2F2", "I2R1W2F2"), ("T2", "I2R0W2F2", "I2R2W2F2"))
CODES = ("a", "p", "m", "-")
LABELS = ("machinery", "catalytic", "par_mixed", "mutual", "notrepl", "selfpair", "untested")
FOUNDER = "$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH"
ORIG = os.path.expanduser(os.environ.get("ORIG", "~/gpuruns/tango/t2c/sr4"))
RES = os.path.expanduser(os.environ.get("RES", "~/gpuruns/tango/t2long/sr4"))
END = int(os.environ.get("END", TEND))
NAME = re.compile(r"^(I.R.W.F.)_WORLD(\d)_RND(\d\d)$")


def worlds():
    return [f"{c}_WORLD{w}_RND{k:02d}" for c in ARMS for w in (1, 3) for k in range(1, NSEED + 1)]


def op(d, f):
    p = os.path.join(d, f)
    return gzip.open(p + ".gz", "rt") if os.path.exists(p + ".gz") else open(p)


def joined(o, r, f, sep):
    """the original's rows with step <= T0, then the resumed rows with step > T0 (split on sep)"""
    for d, keep in ((o, lambda s: s <= T0), (r, lambda s: s > T0)):
        if d is None:
            continue
        for l in op(d, f):
            p = l.rstrip("\n").split(sep)
            if p[0].isdigit() and keep(int(p[0])):
                yield p


def wnd(s):
    """the 500k window (a, a + 500k] holding step s, by its end"""
    return (s + WIN - 1) // WIN * WIN


def qnn(rec, pts):
    """popdy_oe.py's QNN, unchanged: q[i] per record point"""
    q = [0.0] * len(pts); prev = None
    for i, t in enumerate(pts):
        n = sum(rec[t].values())
        cur = {s: c / n for s, c in rec[t].items()} if n else {}
        if prev is not None:
            q[i] = sum((v - prev.get(s, 0.0)) ** 2 for s, v in cur.items() if v > prev.get(s, 0.0))
        prev = cur
    return q


def near(xs, ys):
    """for each sequence in xs: is some sequence in ys within THRESH (normalised Levenshtein)"""
    if not xs or not ys:
        return [False] * len(xs)
    d = cdist(xs, ys, scorer=Levenshtein.normalized_distance, dtype=np.float32, workers=1)
    return list((d <= THRESH).any(axis=1))


def families(rec, pts, seq):
    """item 3: per 500k window, new families, established, censored"""
    ab = {}
    for t in pts[1:]:
        n = sum(rec[t].values()); lim = max(MINCOUNT, MINFRAC * n)
        ab[t] = sorted(s for s, c in rec[t].items() if n and c >= lim)
    arch_ids = set(); arch = [FOUNDER]
    out = collections.defaultdict(lambda: [0, 0, 0])
    for i, t in enumerate(pts):
        if i == 0 or not ab[t]:
            continue
        A = ab[t]; fam = cluster(A, seq, THRESH)
        fresh = [s for s in A if s not in arch_ids]
        nr = dict(zip(fresh, near([seq[s] for s in fresh], arch)))
        groups = collections.defaultdict(list)
        for s in A:
            groups[fam[s]].append(s)
        for mem in groups.values():
            if any(s in arch_ids or nr[s] for s in mem):
                continue
            w = wnd(t); out[w][0] += 1
            if i + ESTAB - 1 >= len(pts):
                out[w][2] += 1; continue
            ms = [seq[s] for s in mem]
            if all(any(near([seq[s] for s in ab[pts[i + k]]], ms)) for k in range(1, ESTAB)):
                out[w][1] += 1
        for s in A:
            if s not in arch_ids:
                arch_ids.add(s); arch.append(seq[s])
    return {str(w): v for w, v in sorted(out.items())}


def extract(arg):
    nm, OUT = arg
    o = os.path.join(ORIG, nm); r = os.path.join(RES, nm)
    pts = list(range(0, END + 1, TSTEP)); want = set(pts)
    alive2 = False
    for l in op(o, "popdy001.dat"):
        if l.startswith(f"{T0},"):
            alive2 = True; break
    if alive2 and not os.path.isdir(r):
        raise RuntimeError(f"{nm} alive at 2M but no {r}")
    if not alive2:
        r = None
    rec = {t: {} for t in pts}
    for p in joined(o, r, "popdy001.dat", ","):
        s = int(p[0])
        if s in want:
            rec[s][int(p[1])] = rec[s].get(int(p[1]), 0) + int(p[2])
    if not rec[0]:
        rec[0] = {1: 1}
    q = qnn(rec, pts)
    alive = {str(s): int(bool(rec[s])) for s in range(WIN, END + 1, WIN)}
    last = max(t for t in pts if rec[t])
    need = set()
    for t in pts[1:]:
        n = sum(rec[t].values()); lim = max(MINCOUNT, MINFRAC * n)
        need.update(s for s, c in rec[t].items() if n and c >= lim)
    # item 4 extract (dyn_extract.py's rules and format, 500k windows) and item 5 strand use
    C = collections.Counter(); ex_ids = set()
    SI = collections.Counter()   # (window, set, field, code) -> placed
    for p in joined(o, r, "exec.tsv", "\t"):
        s, a, pa, pr, I, R = p[0], p[1], p[2], p[3], p[4], p[5]; placed = int(p[9])
        if not placed:
            continue
        w = wnd(int(s))
        C[(w, "-", "-", "-", "-")] += placed
        SI[(w, "all", "I", I)] += placed; SI[(w, "all", "R", R)] += placed
        if pr == a or pr == pa:
            cp = "s" if a == pa else ("a" if pr == a else "p")
            C[(w, a, pa, cp, I)] += placed; ex_ids.update((a, pa))
            SI[(w, "exact", "I", I)] += placed; SI[(w, "exact", "R", R)] += placed
    seq = {}; sx = {}
    for l in op(r or o, "species.tsv"):
        t = l.rstrip("\n").split("\t")
        if len(t) >= 5 and t[0].isdigit():
            if int(t[0]) in need:
                seq[int(t[0])] = t[4]
            if t[0] in ex_ids:
                sx[t[0]] = t[4]
    miss = need - set(seq)
    if miss:
        raise RuntimeError(f"{nm}: {len(miss)} abundant species not in species.tsv")
    fams = families(rec, pts, seq)
    os.makedirs(os.path.join(OUT, "ex"), exist_ok=True)
    with open(os.path.join(OUT, "ex", nm + ".tsv"), "w") as fo:
        for (w, a, pa, cp, I), v in sorted(C.items()):
            fo.write(f"sr4\t{nm}\t{nm[:8]}\t{w}\t{a}\t{pa}\t{cp}\t{I}\t{v}\n")
        for i in sorted(sx, key=int):
            fo.write(f"#seq\t{i}\t{sx[i]}\n")
    m = NAME.match(nm)
    row = dict(world=nm, cond=m.group(1), layout="W" + m.group(2), seed=m.group(3), end=END,
               alive2M=int(alive2), last_point=last, alive=alive, q=q,
               pop=[sum(rec[t].values()) for t in pts], families=fams,
               strand={f"{w}|{k}|{f}|{c}": v for (w, k, f, c), v in sorted(SI.items())})
    with open(os.path.join(OUT, "worlds", nm + ".json"), "w") as fo:
        json.dump(row, fo)
    return nm


# ---- tests: t2_confirm.py's code, copied unchanged except names (rows: alive -> alive at 10M) ----

def holm(ps):
    o = sorted(range(len(ps)), key=lambda i: ps[i]); adj = [0.0] * len(ps); run = 0.0
    for j, i in enumerate(o):
        run = max(run, min(1.0, (len(ps) - j) * ps[i])); adj[i] = run
    return adj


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


def surv_stat(groups):
    """groups: {layout: (A values, B values)} -> weighted mean difference or None"""
    num = den = 0.0
    for a, b in groups.values():
        if len(a) and len(b):
            w = len(a) + len(b); num += w * (np.mean(a) - np.mean(b)); den += w
    return num / den if den else None


def t_surv(Bk, A, B, ep):
    """Bk: {(layout, seed): {cond: row}}; rows with alive (at 10M) and ep"""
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
    n = f"alive at 10M: A {nA}, B {nB}"
    obs = surv_stat(g)
    if nA < MINSURV or nB < MINSURV or obs is None:
        return dict(n=n, nA=nA, nB=nB, effect=obs, ci=None, p=1.0, note="not testable (< 10 worlds alive at 10M in an arm)")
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
    return dict(n=n, nA=nA, nB=nB, effect=obs, ci=ci, p=p)


# ---- tests stage ----

def load_rows():
    R = []
    for nm in worlds():
        f = os.path.join(OUT, "worlds", nm + ".json")
        if not os.path.exists(f):
            raise SystemExit(f"ERROR no {f}")
        R.append(json.load(open(f)))
    ends = {r["end"] for r in R}
    if len(ends) != 1:
        raise SystemExit(f"ERROR mixed END {ends}")
    return R, ends.pop()


def qs(v):
    if not v:
        return dict(n=0, median="", q1="", q3="", mean="")
    a = np.array(v, dtype=float)
    return dict(n=len(v), median=f"{np.median(a):.6g}", q1=f"{np.percentile(a, 25):.6g}",
                q3=f"{np.percentile(a, 75):.6g}", mean=f"{a.mean():.6g}")


def wtsv(path, cols, rows):
    with open(path, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def tests():
    R, end = load_rows()
    pts = list(range(0, end + 1, TSTEP))
    for r in R:
        q = r["q"]
        r["alive10"] = r["alive"].get(str(TEND), 0) if end == TEND else 0
        if end == TEND:
            r["early"] = sum(v for t, v in zip(pts, q) if EARLY[0] < t <= EARLY[1])
            r["late"] = sum(v for t, v in zip(pts, q) if LATE[0] < t <= LATE[1])
            r["delta"] = math.log((r["late"] + CQ) / (r["early"] + CQ)) if r["alive10"] else None
    wtsv(os.path.join(OUT, "worlds.tsv"),
         ["world", "cond", "layout", "seed", "alive2M", "alive10", "last_point", "early", "late", "delta"],
         [{**r, **{k: (f"{r[k]:.6f}" if isinstance(r.get(k), float) else r.get(k, ""))
                   for k in ("early", "late", "delta")}} for r in R])
    lines = []
    if end == TEND:
        Bk = collections.defaultdict(dict)
        for r in R:
            Bk[(r["layout"], r["seed"])][r["cond"]] = dict(alive=r["alive10"], delta=r["delta"])
        res = []
        for tid, A, B in TESTS:
            x = t_surv(Bk, [A], [B], "delta"); x.update(test=tid, A=A, B=B); res.append(x)
        adj = holm([x["p"] for x in res])
        for x, a in zip(res, adj):
            x["p_holm"] = a
            if x.get("note"):
                x["decision"] = "not testable"
            elif a < ALPHA and x["effect"] > 0:
                x["decision"] = "supported"
            elif a < ALPHA:
                x["decision"] = "significant, negative (not supported)"
            else:
                x["decision"] = "not supported"
            ci = x["ci"]
            x["ci_lo"] = f"{ci[0]:.6f}" if ci else ""; x["ci_hi"] = f"{ci[1]:.6f}" if ci else ""
            x["eff"] = f"{x['effect']:.6f}" if x["effect"] is not None else ""
            lines.append(f"{x['test']} {x['A']} vs {x['B']}: {x['n']}; effect (mean ln ratio A - B) {x['eff']} "
                         f"[{x['ci_lo']}, {x['ci_hi']}]; p {x['p']:.6g}, Holm {a:.6g}: {x['decision']}")
        wtsv(os.path.join(OUT, "tests.tsv"),
             ["test", "A", "B", "nA", "nB", "eff", "ci_lo", "ci_hi", "p", "p_holm", "decision"], res)
    else:
        lines.append(f"END {end} < 10M: no tests (join test only)")
    # 1. survival
    rows = []
    for c in ARMS:
        for L in LAYOUTS + ("all",):
            g = [r for r in R if r["cond"] == c and (L == "all" or r["layout"] == L)]
            for s in range(WIN, end + 1, WIN):
                rows.append(dict(cond=c, layout=L, step=s, alive=sum(r["alive"][str(s)] for r in g), n=len(g)))
    wtsv(os.path.join(OUT, "survival.tsv"), ["cond", "layout", "step", "alive", "n"], rows)
    # 2. window QNN
    rows = []
    for c in ARMS:
        for L in LAYOUTS + ("all",):
            g = [r for r in R if r["cond"] == c and (L == "all" or r["layout"] == L)]
            for s in range(WIN, end + 1, WIN):
                for sel in ("alive_at_end", "alive_at_10M"):
                    v = [sum(x for t, x in zip(pts, r["q"]) if s - WIN < t <= s) for r in g
                         if (r["alive"][str(s)] if sel == "alive_at_end" else r["alive10"])]
                    rows.append(dict(cond=c, layout=L, window_end=s, set=sel, **qs(v)))
    wtsv(os.path.join(OUT, "qnn_windows.tsv"),
         ["cond", "layout", "window_end", "set", "n", "median", "q1", "q3", "mean"], rows)
    # 3. families
    rows = []
    for c in ARMS:
        g = [r for r in R if r["cond"] == c]
        for s in range(WIN, end + 1, WIN):
            al = [r for r in g if r["alive"][str(s)]]
            f = [r["families"].get(str(s), [0, 0, 0]) for r in al]
            rows.append(dict(cond=c, window_end=s, worlds_alive=len(al),
                             new_total=sum(x[0] for x in f), established_total=sum(x[1] for x in f),
                             censored_total=sum(x[2] for x in f),
                             established_median=f"{st.median([x[1] for x in f]):.6g}" if f else "",
                             established_mean=f"{st.mean([x[1] for x in f]):.6g}" if f else ""))
    wtsv(os.path.join(OUT, "families.tsv"), ["cond", "window_end", "worlds_alive", "new_total", "established_total",
                                             "censored_total", "established_median", "established_mean"], rows)
    # 5. strand use
    rows = []
    for c in ARMS:
        g = [r for r in R if r["cond"] == c]
        for s in range(WIN, end + 1, WIN):
            for k in ("exact", "all"):
                for fld in ("I", "R"):
                    per = []; pool = collections.Counter()
                    for r in g:
                        cn = {x: r["strand"].get(f"{s}|{k}|{fld}|{x}", 0) for x in CODES}
                        tot = sum(cn.values())
                        if tot:
                            per.append({x: cn[x] / tot for x in CODES}); pool.update(cn)
                    tp = sum(pool.values())
                    row = dict(cond=c, window_end=s, set=k, field=fld, worlds=len(per), placed=tp)
                    for x in CODES:
                        row[f"pooled_{x}"] = f"{pool[x] / tp:.6g}" if tp else ""
                        row[f"median_{x}"] = f"{st.median(d[x] for d in per):.6g}" if per else ""
                    rows.append(row)
    wtsv(os.path.join(OUT, "strand.tsv"), ["cond", "window_end", "set", "field", "worlds", "placed"] +
         [f"pooled_{x}" for x in CODES] + [f"median_{x}" for x in CODES], rows)
    with open(os.path.join(OUT, "tests.txt"), "w") as fo:
        fo.write("\n".join(lines) + "\n")
    print("\n".join(lines))


def item4(path):
    V = collections.defaultdict(collections.Counter)   # (cond, world, window) -> label -> placed
    for l in open(path):
        t = l.rstrip("\n").split("\t")
        if t[0] == "founder":
            continue
        V[(t[2], t[1], int(t[3]))][t[4]] += int(t[5])
    rows = []
    for c in ARMS:
        for s in sorted({k[2] for k in V if k[0] == c}):
            g = [v for k, v in V.items() if k[0] == c and k[2] == s and v["exact"]]
            pool = collections.Counter()
            for v in g:
                pool.update(v)
            row = dict(cond=c, window_end=s, worlds=len(g), exact=pool["exact"])
            for lab in LABELS:
                row[f"pooled_{lab}"] = f"{pool[lab] / pool['exact']:.6g}" if pool["exact"] else ""
                row[f"median_{lab}"] = f"{st.median(v[lab] / v['exact'] for v in g):.6g}" if g else ""
            rows.append(row)
    wtsv(os.path.join(OUT, "parasitism.tsv"), ["cond", "window_end", "worlds", "exact"] +
         [f"pooled_{x}" for x in LABELS] + [f"median_{x}" for x in LABELS], rows)


def joincheck(cont):
    """gate: for each world with a continuous run in CONT/<world> (same seed, run straight past 2M),
    the joined QNN series and populations at every record point to END equal the continuous run's"""
    bad = 0; n = 0
    for f in sorted(os.listdir(os.path.join(OUT, "worlds"))):
        r = json.load(open(os.path.join(OUT, "worlds", f))); d = os.path.join(cont, r["world"])
        if not os.path.isdir(d):
            continue
        pts = list(range(0, r["end"] + 1, TSTEP)); want = set(pts); rec = {t: {} for t in pts}
        for l in op(d, "popdy001.dat"):
            p = l.split(",")
            if int(p[0]) in want:
                rec[int(p[0])][int(p[1])] = rec[int(p[0])].get(int(p[1]), 0) + int(p[2])
        if not rec[0]:
            rec[0] = {1: 1}
        same = qnn(rec, pts) == r["q"] and [sum(rec[t].values()) for t in pts] == r["pop"]
        n += 1; bad += not same
        print(f"{r['world']}: joined vs continuous {'SAME' if same else 'DIFFERENT'} ({len(pts)} points to {r['end']})")
    print(f"joincheck: {n} worlds, {bad} different")


if __name__ == "__main__":
    cmd, OUT = sys.argv[1], sys.argv[2]
    os.makedirs(os.path.join(OUT, "worlds"), exist_ok=True)
    if cmd == "extract":
        W = [w for w in worlds() if not os.environ.get("ONLY") or w in os.environ["ONLY"].split(",")]
        with Pool(int(os.environ.get("JOBS", "6"))) as pool:
            for nm in pool.imap_unordered(extract, [(w, OUT) for w in W]):
                print("done", nm, flush=True)
    elif cmd == "tests":
        tests()
    elif cmd == "item4":
        item4(sys.argv[3])
    elif cmd == "joincheck":
        joincheck(sys.argv[3])
    else:
        raise SystemExit(__doc__)
    print("done")
