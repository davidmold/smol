#!/usr/bin/env python3
"""L2/L3 readouts of the language search (docs/language_search.md section 4; experiments/lang/LANG_PLAN.md).

    lang_readouts.py windows LANGDIR CLASSICDIR OUT.tsv [--mode gen|steps] [--horizon 2000000] [--n 20]
    lang_readouts.py ab      LANGDIR WINDOWS.tsv OUTDIR --null NULLROOT --screen SMOL_SCREEN [--seed 1]
    lang_readouts.py check   PARTA_RUNS_DIR [--glob seed*]

windows: per world, the boundaries b_0..b_n of n windows. --mode steps: b_w = w x horizon / n
  (matched steps). --mode gen (primary, section 4's language-level matching): b_w = the first step
  at which the language's median G (over its worlds alive at the end of the run) reaches classic's
  median G at w x horizon / n (over classic worlds alive at the horizon); the same bounds for every
  world of the language. Not reached: every world "short" (extend the run). A world is "ok" if
  alive at b_n, else "extinct". G: the sum over 1000-step rows of ALL placed products / population
  (lifetimes; David, 11 Dec 2026, replacing exact copies only). The late window is windows n-5..n-1.
ab: per scored world, in the late window, each readout twice (David, 11 Dec 2026), each against its
  drift null:
  (a) Part A's window novelty (window_novelty.py's definitions, imported functions) on the given
      bounds, popdy sampled 100 times per window (sample_steps): A_w = species reaching 1% (and 20
      molecules) at a sample in [b_w, b_w+1); new = members of A_w further than 0.25 from every
      member of A_w-1, clustered single-linkage; summed over the late window. Null: the world's
      neutral_null.py run (NULLROOT/wK). a_all: all of A_w. a_her: A_w's viable or heritable species
      (passing smol-screen --viability, or placed as an exact copy of their template by the
      window's end; in the null, copied unmutated in the null or exact-copied in the real run
      before the null starts).
  (b) new executed code vs the previous window. b_all: every A_w species' self-reaction trace
      (first seed, passing or not); null: lineages from A_w-1 (by abundance), as many as A_w,
      Poisson(lambda_w) kernel mutations all kept (drift, no selection). b_her: A_w's viable or
      exact-copied species (passing trace, else the first seed's); null: lineages from those, a
      non-viable mutant discarded (purifying selection only). lambda_w = G_w x 2 MUTATE x L_w.
  Also per world: regime ("replicator" if the most abundant species over the late window, summed
  over its samples, is viable, else "no-replicator"), the viable share of the late A_w molecules,
  and the exact-copy share of births (G_exact / G over the late window).
check: windows of 100k to 1M on Part A runs; prints new families per window, which must equal
  window_novelty.py's output on the same runs (the equivalence check of this re-implementation).
"""
import argparse, bisect, collections, glob, gzip, math, os, random, statistics, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from rapidfuzz.distance import Levenshtein
from rapidfuzz.process import cdist
from families import load_species, read_popdy, cluster

THRESH = 0.25
LATE = 5


def op(d, f):
    p = os.path.join(d, f)
    return gzip.open(p + ".gz", "rt") if os.path.exists(p + ".gz") else open(p)


def worlds(d):
    return sorted(glob.glob(os.path.join(d, "w*")), key=lambda p: int(os.path.basename(p)[1:]))


def conf(d):
    c = {}
    for l in open(os.path.join(d, "run.conf")):
        f = l.split()
        if len(f) >= 2:
            c[f[0]] = f[1]
    return c


def gen_curve(d):
    """[(step, G(step), population, G_exact(step))] at every 1000-step row, G cumulative.
    G (the generation measure, David 11 Dec 2026): the sum over 1000-step rows of ALL placed
    products / population, i.e. lifetimes (turnover). G_exact: exact placed copies only (product ==
    template or maker; section 4's first measure, gen.py), kept for the exact-copy share readout.
    Cached in $LR_CACHE/<language>/<world>.v2.tsv when LR_CACHE is set, with the first step at which
    each species was placed as an exact copy (product == template) in <world>.exact.tsv."""
    cache = os.environ.get("LR_CACHE")
    if cache:
        base = os.path.join(cache, os.path.basename(os.path.dirname(os.path.abspath(d))), os.path.basename(os.path.abspath(d)))
        cp = base + ".v2.tsv"
        if os.path.exists(cp):
            return [(int(t), float(g), int(n), float(ge)) for t, g, n, ge in (l.split("\t") for l in open(cp))]
    pop = {}
    for l in op(d, "popdy001.dat"):
        f = l.strip().split(",")
        if len(f) < 3:
            continue
        t = int(f[0])
        if t % 1000 == 0:
            pop[t] = pop.get(t, 0) + int(f[2])
    ex = {}; al = {}; first = {}
    for l in op(d, "copies.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) < 7 or not f[0].isdigit():
            continue
        t = int(f[0]); placed = int(f[6])
        al[t] = al.get(t, 0) + placed
        if f[3] == f[2] or f[3] == f[1]:
            ex[t] = ex.get(t, 0) + placed
        if f[3] == f[2] and placed > 0:
            first.setdefault(int(f[3]), t)
    G = Ge = 0.0; out = []
    for t in sorted(pop):
        n = pop[t]
        if n:
            G += al.get(t, 0) / n; Ge += ex.get(t, 0) / n
        out.append((t, G, n, Ge))
    if cache:
        os.makedirs(os.path.dirname(cp), exist_ok=True)
        with open(cp + ".tmp", "w") as f:
            f.writelines(f"{t}\t{g!r}\t{n}\t{ge!r}\n" for t, g, n, ge in out)
        with open(base + ".exact.tsv.tmp", "w") as f:
            f.writelines(f"{sp}\t{t}\n" for sp, t in sorted(first.items()))
        os.replace(base + ".exact.tsv.tmp", base + ".exact.tsv")
        os.replace(cp + ".tmp", cp)
    return out


def exact_first(d):
    """{species: first step it was placed as an exact copy of its template} (from the cache)"""
    gen_curve(d)
    cache = os.environ["LR_CACHE"]
    base = os.path.join(cache, os.path.basename(os.path.dirname(os.path.abspath(d))), os.path.basename(os.path.abspath(d)))
    return {int(a): int(b) for a, b in (l.split("\t") for l in open(base + ".exact.tsv"))}


def g_at(curve, t):
    i = bisect.bisect_right([c[0] for c in curve], t) - 1
    return curve[i][1] if i >= 0 else 0.0


def alive_in(curve, t):
    """population > 0 at the last logged row at or before t, and the run reached t"""
    i = bisect.bisect_right([c[0] for c in curve], t) - 1
    return i >= 0 and curve[-1][0] >= t and curve[i][2] > 0


def curves(dirs, jobs=6):
    from multiprocessing import Pool
    with Pool(jobs) as p:
        return p.map(gen_curve, dirs)


# ---------------------------------------------------------------- windows
def cmd_windows(a):
    n, H = a.n, a.horizon
    rows = []
    ws = worlds(a.lang)
    cs = curves(ws)
    if a.mode == "steps":
        b = [w * H // n for w in range(n + 1)]
    else:
        # language-level matching (section 4): the language's median G (over its worlds alive at the
        # end of its run) against classic's median G (over classic worlds alive at H) at w x H / n;
        # one set of boundaries for all the language's worlds
        ref = [c for c in curves(worlds(a.classic)) if alive_in(c, H)]
        targets = [statistics.median(g_at(c, w * H // n) for c in ref) for w in range(n + 1)]
        # alive at the end of the run: the log reaches the language's last logged step (an extinct
        # world's log stops early, and its last row still has molecules). Not w0's NSTEPS: an
        # extension (l2x.sh) runs past it without updating run.conf, and a world that died between
        # the two ends would count as alive and cut the median curve short (fixed 12 Dec 2026)
        nsteps = max(c[-1][0] for c in cs if c)
        own = [c for c in cs if c and alive_in(c, nsteps)]
        end = nsteps
        grid = np.arange(0, end + 1, 1000)

        def on_grid(c):
            st = np.array([x[0] for x in c]); g = np.array([x[1] for x in c])
            i = np.searchsorted(st, grid, side="right") - 1
            return np.where(i >= 0, g[np.maximum(i, 0)], 0.0)
        med = np.median(np.array([on_grid(c) for c in own]), axis=0)
        grid = grid.tolist(); med = med.tolist()
        b = [0]
        for w in range(1, n + 1):
            t = next((t for t, g in zip(grid, med) if g >= targets[w]), None)
            if t is None:
                break
            b.append(t)
        print(f"classic reference: {len(ref)} worlds alive at {H}; median G there {targets[-1]:.1f}; "
              f"{a.lang}: median G over {len(own)} worlds alive at {end}: {med[-1]:.1f}; "
              f"matched horizon {b[-1] if len(b) == n + 1 else 'NOT REACHED'}", file=sys.stderr)
    for d, c in zip(ws, cs):
        if len(b) < n + 1:
            st = "short"
        else:
            st = "ok" if alive_in(c, b[-1]) else "extinct"
        rows.append((os.path.basename(d), st, b))
    with open(a.out, "w") as f:
        f.write("world\tstatus\tbounds\n")
        for w, s, b in rows:
            f.write(f"{w}\t{s}\t{','.join(map(str, b))}\n")
    print(f"{sum(s == 'ok' for _, s, _ in rows)} of {len(rows)} worlds reach the horizon", file=sys.stderr)


def read_windows(p):
    out = {}
    for l in open(p).readlines()[1:]:
        w, s, b = l.rstrip("\n").split("\t")
        out[w] = (s, [int(x) for x in b.split(",")] if b else [])
    return out


# ---------------------------------------------------------------- (a), Part A's definitions
SAMPLES = 100   # samples per window (David, 11 Dec 2026)


def sample_steps(bounds):
    """the sampled steps (David, 11 Dec 2026): in each window [b_w, b_w+1), SAMPLES samples spaced
    round(window length / SAMPLES) to the nearest 100 steps (popdy is logged every 100), from b_w;
    plus b_n, which belongs to the last window (as window_novelty.py). A 100k window is sampled
    every 1000 steps, as Part A; a generation-matched fine-copy window (~225k) every ~2300, not 1000."""
    out = set()
    for w in range(len(bounds) - 1):
        st = max(100, int(round((bounds[w + 1] - bounds[w]) / SAMPLES / 100)) * 100)
        out.update(t for t in range(bounds[w], bounds[w + 1], st))
    out.add(bounds[-1])
    return out


def read_samples(run, steps):
    """{step: {species: count}} for the steps in `steps`"""
    out = collections.defaultdict(dict)
    for l in op(run, "popdy001.dat"):
        p = l.split(",")
        if len(p) < 3:
            continue
        t = int(p[0])
        if t in steps:
            out[t][int(p[1])] = int(p[2])
    return dict(sorted(out.items()))


def abundant_sets(run, bounds, seq=None, pop=None):
    """A_w and abundance (summed over sampled steps) per window, and whether the window is live;
    window w = [b_w, b_w+1), the last window closed (as window_novelty.py's min()). Sampled per
    sample_steps(bounds); pass pop (e.g. read_popdy(run, 1000)) to use other samples (check)."""
    if seq is None:
        seq, _ = load_species(run)
    if pop is None:
        pop = read_samples(run, sample_steps(bounds))
    nw = len(bounds) - 1
    A = [dict() for _ in range(nw)]; live = [False] * nw
    for t, sp in pop.items():
        if t < bounds[0] or t > bounds[-1]:
            continue
        w = min(bisect.bisect_right(bounds, t) - 1, nw - 1)
        tot = sum(sp.values())
        if tot > 2:
            live[w] = True
        lim = max(20, 0.01 * tot)
        for s, c in sp.items():
            if c >= lim and s in seq:
                A[w][s] = A[w].get(s, 0) + c
    return A, live, seq


def new_families(A, live, seq):
    """per window w >= 1: new families vs w-1 (None where window_novelty.py skips or stops)."""
    row = []
    for w in range(1, len(A)):
        if not live[w]:
            break
        cur = sorted(A[w]); prev = sorted(A[w - 1])
        if not cur or not prev:
            row.append(None); continue
        dmin = cdist([seq[s] for s in cur], [seq[s] for s in prev],
                     scorer=Levenshtein.normalized_distance, dtype=np.float32, workers=-1).min(axis=1)
        new = [s for s, dm in zip(cur, dmin) if dm > THRESH]
        row.append(len(set(cluster(new, seq, THRESH).values())) if new else 0)
    return row


def late_sum(row, n):
    vals = row[n - LATE - 1:n - 1]   # row[w-1] is window w; late = windows n-5..n-1
    if len(vals) < LATE:
        return None
    return sum(v or 0 for v in vals)


def cmd_check(a):
    for d in sorted(glob.glob(os.path.join(a.runs, a.glob))):
        A, live, seq = abundant_sets(d, [w * 100000 for w in range(11)], pop=read_popdy(d, 1000))
        row = [v for v in new_families(A, live, seq)]
        row = [v for v in row if v is not None]
        print(f"{os.path.basename(d):<10} new families per window: {row}")


# ---------------------------------------------------------------- (b)
KEY33 = "ABC$DEF%GH^IJK?LMN}OPQ>RST=UVWXYZ"
KEY34 = "ABC$DEF%GH^IJK?LMN}OPQ>RST=UVW+XYZ"


def lang_kernel(code):
    """as neutral_null.py (symbols.rs Table::for_lang)"""
    fine = code[0] == "2"
    key = KEY34 if fine else KEY33
    order = (("$%^?}>=+" if fine else "$%^?}>=") + "ABCDEFGHIJKLMNOPQRSTUVWXYZ") if code[3] == "1" else key
    n = len(order); nb = {}
    for i, c in enumerate(order):
        x, y = order[(i - 1) % n], order[(i + 1) % n]
        nb[c] = (x, y) if key.index(x) < key.index(y) else (y, x)
    return key, nb


def mutate(x, rng, key, nb):
    """the language's kernel (neutral_null.py --lang): neighbour substitution 1/2, insertion after a
    random position 1/4, deletion 1/4"""
    if not x:
        return rng.choice(key)
    i = rng.randrange(len(x)); u = rng.random()
    if u < 0.5:
        return x[:i] + rng.choice(nb[x[i]]) + x[i + 1:]
    if u < 0.75:
        return x[:i + 1] + rng.choice(key) + x[i + 1:]
    return x[:i] + x[i + 1:] if len(x) > 1 else x


def poisson(rng, lam):
    k, p, L = 0, rng.random(), math.exp(-lam)
    acc = cum = L
    while p > cum:
        k += 1; acc *= lam / k; cum += acc
    return k


class Screen:
    """viability and executed code per sequence, via smol-screen --viability, cached."""
    def __init__(self, exe, code):
        self.exe, self.code, self.cache = exe, code, {}

    def run(self, seqs):
        todo = sorted({s for s in seqs if s not in self.cache})
        if not todo:
            return
        with tempfile.TemporaryDirectory() as td:
            inp = os.path.join(td, "in.txt")
            with open(inp, "w") as f:
                for i, s in enumerate(todo):
                    f.write(f"{self.code} {i} {s}\n")
            subprocess.run([self.exe, inp, td, "--viability"], check=True, stderr=subprocess.DEVNULL)
            for l in open(os.path.join(td, "viability.tsv")).readlines()[1:]:
                f = l.rstrip("\n").split("\t")
                self.cache[todo[int(f[1])]] = (f[2] == "1", f[5] if len(f) > 5 else "", f[6] if len(f) > 6 else "")

    def __getitem__(self, s):
        return self.cache[s]


def cmd_ab(a):
    """(a) and (b), each for all species and for viable/heritable species only, each against its
    drift null (David, 11 Dec 2026: novelty must not reward sloppy copying); per world also the regime
    (replicator-dominated or not) and the exact-copy share of births in the late window."""
    code = os.path.basename(os.path.normpath(a.lang))
    W = read_windows(a.windows)
    scr = Screen(a.screen, code)
    key, nb = lang_kernel(code)
    os.makedirs(a.out, exist_ok=True)
    INF = 1 << 62
    worlds_ok = []
    # pass 1: real and null A_w, their viability
    for d in worlds(a.lang):
        k = os.path.basename(d); st, b = W[k]
        if st != "ok":
            worlds_ok.append((k, st, None)); continue
        n = len(b) - 1
        A, live, seq = abundant_sets(d, b)
        if not all(live[n - LATE - 1:]):
            worlds_ok.append((k, "extinct", None)); continue
        ws = list(range(n - LATE - 1, n))          # window n-6 (reference) .. n-1
        nd = os.path.join(a.null, k)
        An, ln, sqn = abundant_sets(nd, b)
        nef = {int(x): int(y) for x, y in (l.split("\t") for l in open(os.path.join(nd, "exact.tsv")))}
        ef = exact_first(d)
        scr.run([seq[x] for w in ws for x in A[w]] + [sqn[x] for w in ws for x in An[w]])
        # keep only the A_w species (pass 2 reads no others): whole species tables for every world
        # at once exceeded aida's 60 GB in 2010, whose inexact copying makes millions of species
        keep = set().union(*A); keep_n = set().union(*An)
        seq = {s: seq[s] for s in keep}; sqn = {s: sqn[s] for s in keep_n}
        ef = {s: t for s, t in ef.items() if s in keep or s in keep_n}
        nef = {s: t for s, t in nef.items() if s in keep_n}
        worlds_ok.append((k, "ok", dict(b=b, n=n, A=A, live=live, seq=seq, An=An, ln=ln, sqn=sqn, nef=nef, ef=ef, ws=ws,
                                         m=float(conf(d).get("MUTATE", 0.0002)), curve=gen_curve(d))))
    # pass 2: per world, the real readouts, and the null lineages for (b)
    res = {}; her_l = []; all_l = []    # lineage: [world, window, seq, attempts left, rng]
    for k, st, x in worlds_ok:
        if st != "ok":
            continue
        b, n, A, seq, ws = x["b"], x["n"], x["A"], x["seq"], x["ws"]
        via = lambda q: scr[q][0]
        her = lambda sp, w: via(seq[sp]) or x["ef"].get(sp, INF) < b[w + 1]
        start = b[ws[0]]
        her_n = lambda sp, w: via(x["sqn"][sp]) or x["nef"].get(sp, INF) < b[w + 1] or x["ef"].get(sp, INF) < start
        # (a), all and heritable; real and null
        A_h = [{sp: c for sp, c in A[w].items() if her(sp, w)} if w in ws else A[w] for w in range(len(A))]
        An_h = [{sp: c for sp, c in x["An"][w].items() if her_n(sp, w)} if w in ws else x["An"][w] for w in range(len(x["An"]))]
        a_all = late_sum(new_families(A, x["live"], seq), n)
        a_all0 = late_sum(new_families(x["An"], x["ln"], x["sqn"]), n)
        a_her = late_sum(new_families(A_h, x["live"], seq), n)
        a_her0 = late_sum(new_families(An_h, x["ln"], x["sqn"]), n)
        # (b): codes; all = every A_w species' self-reaction trace; heritable = viable (passing trace)
        # or exact-copied (its trace, passing or not)
        code_h = lambda q: scr[q][1] if scr[q][0] else scr[q][2]
        H = {w: {sp: A[w][sp] for sp in A[w] if her(sp, w)} for w in ws}
        E_all = {w: {scr[seq[sp]][2] for sp in A[w]} - {""} for w in ws}
        E_her = {w: {code_h(seq[sp]) for sp in H[w]} - {""} for w in ws}
        b_all = sum(len(E_all[w] - E_all[w - 1]) for w in ws[1:])
        b_her = sum(len(E_her[w] - E_her[w - 1]) for w in ws[1:])
        rh = random.Random(f"{code}-{k}-{a.seed}-her"); ra = random.Random(f"{code}-{k}-{a.seed}-all")
        detail = []
        for w in ws[1:]:
            Gw = g_at(x["curve"], b[w + 1]) - g_at(x["curve"], b[w])
            for pool, nn, out, rng, tag in ((H[w - 1], len(H[w]), her_l, rh, "her"), (A[w - 1], len(A[w]), all_l, ra, "all")):
                tot = sum(pool.values())
                Lw = sum(len(seq[sp]) * c for sp, c in pool.items()) / tot if tot else 0.0
                lam = Gw * 2 * x["m"] * Lw
                starts = sorted(pool)
                for _ in range(nn if starts else 0):
                    sp = rng.choices(starts, weights=[pool[q] for q in starts])[0]
                    out.append([k, w, seq[sp], poisson(rng, lam), rng])
                if tag == "her":
                    detail.append([w, len(A[w]), len(H[w]), len(E_all[w]), len(E_her[w]), round(Gw, 2), round(Lw, 1), round(lam, 3)])
        # regime and exact-copy share over the late window (windows n-5 .. n-1)
        late = ws[1:]
        tot = sum(c for w in late for c in A[w].values())
        vshare = sum(c for w in late for sp, c in A[w].items() if via(seq[sp])) / tot if tot else 0.0
        summed = collections.Counter()
        for w in late:
            summed.update(A[w])
        top = summed.most_common(1)[0][0] if summed else None
        cv = x["curve"]
        i0 = bisect.bisect_right([c[0] for c in cv], b[late[0]]) - 1; i1 = bisect.bisect_right([c[0] for c in cv], b[n]) - 1
        dG = cv[i1][1] - cv[i0][1]; dGe = cv[i1][3] - cv[i0][3]
        res[k] = dict(regime="replicator" if top is not None and via(seq[top]) else "no-replicator", vshare=vshare, eshare=dGe / dG if dG else 0.0,
                      a_all=a_all, a_all0=a_all0, a_her=a_her, a_her0=a_her0, b_all=b_all, b_her=b_her, E_all=E_all, E_her=E_her,
                      detail=detail, nA=sum(len(A[w]) for w in late), nH=sum(len(H[w]) for w in late))
    # the heritable null: purifying selection (a non-viable mutant is discarded); the all-species
    # null: every mutation kept (drift with no selection)
    while True:
        live_l = [l for l in her_l if l[3] > 0]
        if not live_l:
            break
        props = []
        for l in live_l:
            props.append(mutate(l[2], l[4], key, nb)); l[3] -= 1
        scr.run(props)
        for l, q in zip(live_l, props):
            if scr[q][0]:
                l[2] = q
    for l in all_l:
        for _ in range(l[3]):
            l[2] = mutate(l[2], l[4], key, nb)
    scr.run([l[2] for l in her_l] + [l[2] for l in all_l])
    ends_h = {}; ends_a = {}
    for l in her_l:
        q = l[2]; ends_h.setdefault((l[0], l[1]), set()).add(scr[q][1] if scr[q][0] else scr[q][2])
    for l in all_l:
        ends_a.setdefault((l[0], l[1]), set()).add(scr[l[2]][2])
    cols = ["regime", "viable_share", "exact_share", "a_all", "a_all_null", "a_all_diff", "a_her", "a_her_null", "a_her_diff",
            "b_all", "b_all_null", "b_all_diff", "b_her", "b_her_null", "b_her_diff", "late_A", "late_heritable"]
    with open(os.path.join(a.out, "ab.tsv"), "w") as f, open(os.path.join(a.out, "ab_windows.tsv"), "w") as g:
        f.write("world\tstatus\t" + "\t".join(cols) + "\n")
        g.write("world\twindow\tA_w\theritable\texec_all\texec_her\tG_w\tL_w\tlambda_her\tnull_new_all\tnull_new_her\n")
        for k, st, _ in worlds_ok:
            if st != "ok":
                f.write(f"{k}\t{st}" + "\t" * len(cols) + "\n"); continue
            r = res[k]; b0n = b0h = 0
            for dt in r["detail"]:
                w = dt[0]
                na = len(ends_a.get((k, w), set()) - {""} - r["E_all"][w - 1])
                nh = len(ends_h.get((k, w), set()) - {""} - r["E_her"][w - 1])
                b0n += na; b0h += nh
                g.write(f"{k}\t" + "\t".join(map(str, dt)) + f"\t{na}\t{nh}\n")
            dd = lambda u, v: "" if u is None or v is None else u - v
            v = [r["regime"], f"{r['vshare']:.3f}", f"{r['eshare']:.3f}",
                 r["a_all"], r["a_all0"], dd(r["a_all"], r["a_all0"]), r["a_her"], r["a_her0"], dd(r["a_her"], r["a_her0"]),
                 r["b_all"], b0n, r["b_all"] - b0n, r["b_her"], b0h, r["b_her"] - b0h, r["nA"], r["nH"]]
            f.write(f"{k}\tok\t" + "\t".join("" if x is None else str(x) for x in v) + "\n")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("windows"); p.add_argument("lang"); p.add_argument("classic"); p.add_argument("out")
    p.add_argument("--mode", choices=["gen", "steps"], default="gen"); p.add_argument("--horizon", type=int, default=2000000)
    p.add_argument("--n", type=int, default=20)
    p = sub.add_parser("ab"); p.add_argument("lang"); p.add_argument("windows"); p.add_argument("out")
    p.add_argument("--null", required=True); p.add_argument("--screen", required=True); p.add_argument("--seed", type=int, default=1)
    p = sub.add_parser("check"); p.add_argument("runs"); p.add_argument("--glob", default="seed*")
    a = ap.parse_args()
    {"windows": cmd_windows, "ab": cmd_ab, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
