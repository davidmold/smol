#!/usr/bin/env python3
"""L2/L3 readouts of the language search (docs/language_search.md section 4; experiments/lang/LANG_PLAN.md).

    lang_readouts.py windows LANGDIR CLASSICDIR OUT.tsv [--mode gen|steps] [--horizon 2000000] [--n 20]
    lang_readouts.py a       LANGDIR WINDOWS.tsv OUT.tsv [--null NULLROOT]
    lang_readouts.py b       LANGDIR WINDOWS.tsv OUTDIR --screen SMOL_SCREEN [--seed 1]
    lang_readouts.py check   PARTA_RUNS_DIR [--glob seed*]

windows: per world, the boundaries b_0..b_n of n windows. --mode steps: b_w = w x horizon / n
  (matched steps). --mode gen (primary, section 4's language-level matching): b_w = the first step
  at which the language's median G (over its worlds alive at the end of the run) reaches classic's
  median G at w x horizon / n (over classic worlds alive at the horizon); the same bounds for every
  world of the language. Not reached: every world "short" (extend the run). A world is "ok" if
  alive at b_n, else "extinct". G as gen.py: the sum over
  1000-step rows of exact copies placed / population. The late window is windows n-5 .. n-1.
a: Part A's window novelty (window_novelty.py, imported functions, same definitions) on the
  given boundaries: A_w = species reaching 1% (and 20 molecules) at a sampled step (every 1000) in
  [b_w, b_w+1); new = members of A_w further than 0.25 from every member of A_w-1, clustered
  single-linkage; (a) = new families summed over the late window. With --null, the same on each
  world's neutral null (NULLROOT/wK, from neutral_null.py), and real minus null.
b: new executed-code variants among replicators (LANG_PLAN "Readout (b)"), and its null: neutral
  lineages making Poisson(lambda_w) attempted kernel mutations, a lethal mutant discarded (the
  lineage keeps its sequence), lambda_w = G_w x 2 MUTATE x L_w. Viability and executed code from
  `smol-screen --viability`. Deterministic: each world's null uses Random(f"{lang}-{world}-{seed}").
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
    """[(step, G(step), population)] at every 1000-step row, G cumulative (as gen.py). Cached in
    $LR_CACHE/<language>/<world>.tsv when LR_CACHE is set (the logs of a 4.5M run are large)."""
    cache = os.environ.get("LR_CACHE")
    if cache:
        cp = os.path.join(cache, os.path.basename(os.path.dirname(os.path.abspath(d))), os.path.basename(os.path.abspath(d)) + ".tsv")
        if os.path.exists(cp):
            return [(int(t), float(g), int(n)) for t, g, n in (l.split("\t") for l in open(cp))]
    pop = {}
    for l in op(d, "popdy001.dat"):
        f = l.strip().split(",")
        if len(f) < 3:
            continue
        t = int(f[0])
        if t % 1000 == 0:
            pop[t] = pop.get(t, 0) + int(f[2])
    ex = {}
    for l in op(d, "copies.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) < 7 or not f[0].isdigit():
            continue
        if f[3] == f[2] or f[3] == f[1]:
            t = int(f[0]); ex[t] = ex.get(t, 0) + int(f[6])
    G = 0.0; out = []
    for t in sorted(pop):
        n = pop[t]
        if n and t in ex:
            G += ex[t] / n
        out.append((t, G, n))
    if cache:
        os.makedirs(os.path.dirname(cp), exist_ok=True)
        with open(cp + ".tmp", "w") as f:
            f.writelines(f"{t}\t{g!r}\t{n}\n" for t, g, n in out)
        os.replace(cp + ".tmp", cp)
    return out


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
        # alive at the end of the run: the log reaches NSTEPS (an extinct world's log stops early,
        # and its last row still has molecules)
        nsteps = int(conf(ws[0])["NSTEPS"])
        own = [c for c in cs if c and alive_in(c, nsteps)]
        end = min(c[-1][0] for c in own)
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


def cmd_a(a):
    W = read_windows(a.windows)
    with open(a.out, "w") as f:
        f.write("world\tstatus\ta_real\ta_null\ta_diff\n")
        for d in worlds(a.lang):
            k = os.path.basename(d); s, b = W[k]
            if s != "ok":
                f.write(f"{k}\t{s}\t\t\t\n"); continue
            n = len(b) - 1
            A, live, seq = abundant_sets(d, b)
            real = late_sum(new_families(A, live, seq), n)
            null = ""
            if a.null and real is not None:
                nd = os.path.join(a.null, k)
                An, ln, sq = abundant_sets(nd, b)
                null = late_sum(new_families(An, ln, sq), n)
            st = "ok" if real is not None else "extinct"
            diff = real - null if real is not None and null not in ("", None) else ""
            f.write(f"{k}\t{st}\t{'' if real is None else real}\t{'' if null is None else null}\t{diff}\n")
            f.flush()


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
                self.cache[todo[int(f[1])]] = (f[2] == "1", f[5] if len(f) > 5 else "")

    def __getitem__(self, s):
        return self.cache[s]


def cmd_b(a):
    code = os.path.basename(os.path.normpath(a.lang))
    W = read_windows(a.windows)
    scr = Screen(a.screen, code)
    key, nb = lang_kernel(code)
    os.makedirs(a.out, exist_ok=True)
    per = []
    # pass 1: the real A_w of every scored world, and its viability
    for d in worlds(a.lang):
        k = os.path.basename(d); s, b = W[k]
        if s != "ok":
            per.append((k, s, None)); continue
        n = len(b) - 1
        A, live, seq = abundant_sets(d, b)
        if not all(live[n - LATE - 1:]):
            per.append((k, "extinct", None)); continue
        c = conf(d); m = float(c.get("MUTATE", 0.0002))
        curve = gen_curve(d)
        ws = list(range(n - LATE - 1, n))     # window n-6 (the reference for the first late window) .. n-1
        scr.run(seq[x] for w in ws for x in A[w])
        per.append((k, "ok", (b, A, seq, m, curve, ws)))
    # pass 2: real (b) and the null lineages, mutation round by round (batched viability)
    rows = []; lineages = []   # lineage: [world, window, current seq, attempts left]
    real = {}
    for k, s, x in per:
        if s != "ok":
            continue
        b, A, seq, m, curve, ws = x
        rng = random.Random(f"{code}-{k}-{a.seed}")
        rep = {w: {sp: A[w][sp] for sp in A[w] if scr[seq[sp]][0]} for w in ws}
        code_of = lambda sp: scr[seq[sp]][1]
        E = {w: {code_of(sp) for sp in rep[w]} for w in ws}
        rb = sum(len(E[w] - E[w - 1]) for w in ws[1:])
        detail = []
        for w in ws[1:]:
            prev = rep[w - 1]
            Gw = g_at(curve, b[w + 1]) - g_at(curve, b[w])
            tot = sum(prev.values())
            Lw = sum(len(seq[sp]) * c for sp, c in prev.items()) / tot if tot else 0.0
            lam = Gw * 2 * m * Lw
            starts = sorted(prev)
            for _ in range(len(rep[w])):
                if not starts:
                    break
                sp = rng.choices(starts, weights=[prev[x] for x in starts])[0]
                lineages.append([k, w, seq[sp], poisson(rng, lam), rng])
            detail.append((w, len(A[w]), len(rep[w]), len(E[w]), len(E[w] - E[w - 1]), round(Gw, 2), round(Lw, 1), round(lam, 3)))
        real[k] = (rb, E, detail)
    while True:
        live_l = [l for l in lineages if l[3] > 0]
        if not live_l:
            break
        props = []
        for l in live_l:
            props.append(mutate(l[2], l[4], key, nb)); l[3] -= 1
        scr.run(props)
        for l, p in zip(live_l, props):
            if scr[p][0]:
                l[2] = p
    scr.run(l[2] for l in lineages)
    nullc = {}
    for k, w, sq, _, _ in lineages:
        nullc.setdefault((k, w), set()).add(scr[sq][1])
    with open(os.path.join(a.out, "b.tsv"), "w") as f, open(os.path.join(a.out, "b_windows.tsv"), "w") as g:
        f.write("world\tstatus\tb_real\tb_null\tb_diff\n")
        g.write("world\twindow\tabundant\treplicators\texec_codes\tnew_exec\tG_w\tL_w\tlambda\tnull_lineages\tnull_new\n")
        for k, s, _ in per:
            if s != "ok":
                f.write(f"{k}\t{s}\t\t\t\n"); continue
            rb, E, detail = real[k]
            nbv = 0
            for (w, na, nr, ne, nn, Gw, Lw, lam) in detail:
                ends = nullc.get((k, w), set())
                nnew = len(ends - E[w - 1])
                nbv += nnew
                g.write(f"{k}\t{w}\t{na}\t{nr}\t{ne}\t{nn}\t{Gw}\t{Lw}\t{lam}\t{sum(1 for l in lineages if l[0] == k and l[1] == w)}\t{nnew}\n")
            f.write(f"{k}\tok\t{rb}\t{nbv}\t{rb - nbv}\n")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("windows"); p.add_argument("lang"); p.add_argument("classic"); p.add_argument("out")
    p.add_argument("--mode", choices=["gen", "steps"], default="gen"); p.add_argument("--horizon", type=int, default=2000000)
    p.add_argument("--n", type=int, default=20)
    p = sub.add_parser("a"); p.add_argument("lang"); p.add_argument("windows"); p.add_argument("out"); p.add_argument("--null")
    p = sub.add_parser("b"); p.add_argument("lang"); p.add_argument("windows"); p.add_argument("out")
    p.add_argument("--screen", required=True); p.add_argument("--seed", type=int, default=1)
    p = sub.add_parser("check"); p.add_argument("runs"); p.add_argument("--glob", default="seed*")
    a = ap.parse_args()
    {"windows": cmd_windows, "a": cmd_a, "b": cmd_b, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
