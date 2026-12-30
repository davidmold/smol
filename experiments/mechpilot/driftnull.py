#!/usr/bin/env python3
"""Drift baselines for new mechanisms (docs/mechanism_drift_null.md). One world, all its replicates in step.

usage: driftnull.py T2C_DIR SMOL_MECH OUT WORLD[,WORLD...] [--reps 20] [--pure 10] [--procs 12] [--end 2000000] [--nochange]

From the world's population at 500k. Every 1,000 steps molecules die at random at the world's own rate and random survivors are copied.
As many copies are changed as the world made new species then; each change repeats a real one (species.tsv: child and both
parents), taken from the world's 0.5-2M list: which parts of which strand, in what order, with which symbols changed (`recipe`,
`apply`). So single-symbol changes, cuts and joins come at the real rates.
  viable  two groups, those that can copy themselves (selfmech.py) and the rest, each kept at its real size; a change made to a real
          copier is made to a random copier, and so on. Within a group all are equal.
  pure    one group.
Output: shares of mechanisms among copiers per 500k window, as selfmech.py, and the main species for the ZPA6 labels."""
import bisect, collections, gzip, json, os, random, sys, time
from multiprocessing import Pool
import numpy as np
from selfmech import population, self_mech
ctr = collections.Counter
START, STEP, MAXL = 500000, 1000, 2000
opt = lambda k, d: int(sys.argv[sys.argv.index(k) + 1]) if k in sys.argv else d


def recipe(a, p, c):
    """c written as parts of a (1) and p (0) and single symbols: [(side, start, end) or symbol, ...]."""
    out, i = [], 0
    while i < len(c):
        best = (0, None)
        for sd, s in ((1, a), (0, p)):
            lo, hi = 0, min(len(s), len(c) - i)
            while lo < hi:                                  # longest prefix of c[i:] found in s
                m = (lo + hi + 1) // 2
                lo, hi = (m, hi) if c[i:i + m] in s else (lo, m - 1)
            if lo > best[0]:
                w = c[i:i + lo]
                # of several places take the one that carries on from the last part of that strand
                last = next((x[2] for x in reversed(out) if not isinstance(x, str) and x[0] == sd), 0)
                pos, k = [], s.find(w)
                while k >= 0:
                    pos.append(k)
                    k = s.find(w, k + 1)
                b = min(pos, key=lambda q: (abs(q - last - (1 if out and isinstance(out[-1], str) else 0)), q))
                best = (lo, (sd, b, b + lo))
        if best[0] >= 4 or best[1] and best[0] == len(c) - i:
            out.append(best[1])
            i += best[0]
        else:
            out.append(c[i])
            i += 1
    return out


def prepare(a, p, c):
    """A change ready to use: ('sub'|'ins'|'del', old, new) for one symbol of one strand, else ('parts', recipe, len a, len p)."""
    for s in (a, p):
        if len(c) == len(s):
            d = [i for i in range(len(s)) if s[i] != c[i]]
            if len(d) == 1:
                return ("sub", 1 if s is a else 0, s[d[0]], c[d[0]])
        if abs(len(c) - len(s)) == 1:
            x, y = (c, s) if len(c) > len(s) else (s, c)
            i = next((i for i in range(len(y)) if x[i] != y[i]), len(y))
            if x[i + 1:] == y[i:]:
                return ("ins" if x is c else "del", 1 if s is a else 0, x[i], x[i])
    return ("parts", recipe(a, p, c), len(a), len(p))


def apply(op, X, Y, rng):
    """The change made to X (in place of side 1) and Y (side 0). Places scale with length; the ends stay the ends."""
    if op[0] != "parts":
        s, old, new = (X if op[1] else Y), op[2], op[3]
        if op[0] == "ins":
            i = rng.randrange(len(s) + 1)
            return s[:i] + new + s[i:]
        at = [i for i, q in enumerate(s) if q == old]
        if not at:
            return None
        i = rng.choice(at)
        return s[:i] + (new if op[0] == "sub" else "") + s[i + 1:]
    _, rec, la, lp = op
    out, last = [], {}
    for x in rec:
        if isinstance(x, str):
            out.append(x)
            continue
        sd, i, j = x
        s, L = (X, la) if sd else (Y, lp)
        f = lambda b: 0 if b == 0 else len(s) if b == L else min(max(round(b * len(s) / L), 0), len(s))
        i2, j2 = f(i), f(j)
        if sd in last and 0 <= i - last[sd][0] <= 3:         # a small gap in the original stays that size
            i2 = min(last[sd][1] + i - last[sd][0], len(s))
        out.append(s[i2:max(i2, j2)])
        last[sd] = (j, max(i2, j2))
    return "".join(out)


class Mechs:
    """Sequence -> mechanisms of its self-reaction, or None if not a copier; numbered."""
    def __init__(self, exe, conf):
        self.exe, self.conf, self.id, self.seq, self.m = exe, conf, {}, [], []

    def add(self, seqs):
        new = sorted({s for s in seqs if s not in self.id})
        for s, m in zip(new, self_mech(self.exe, self.conf, new)):
            self.id[s] = len(self.seq)
            self.seq.append(s)
            self.m.append(m)
        return [self.id[s] for s in seqs]


def one(arg):
    t2c, exe, out, w, R, PURE, END, nochange = arg
    dst = f"{out}/{w}.json.gz"
    if os.path.exists(dst):
        return w, 0
    t0 = time.time()
    fo, run = w.split("__")
    wd = f"{t2c}/{fo}/{run}"
    rng = random.Random(f"driftnull/{w}")
    nrng = np.random.default_rng(int.from_bytes(f"driftnull/{w}".encode()[-16:], "little"))
    pop, seq = population(wd)
    S, births, ev = {}, ctr(), []
    with gzip.open(wd + "/species.tsv.gz", "rt") as f:
        for ln in f:
            i, b, x, y, s = ln.rstrip("\n").split("\t")
            S[int(i)] = s
            if START < int(b) <= END:
                births[(int(b) - 1) // STEP] += 1
                ev.append((int(x), int(y), int(i)))
    rng.shuffle(ev)
    ev = [e for e in ev if e[0] > 0 and S[e[0]] and S[e[1]] and S[e[2]]][:20000]
    MM = Mechs(exe, wd + "/run.conf")
    ids = sorted(s for s in seq if seq[s])
    real = dict(zip(ids, MM.add([seq[s] for s in ids])))
    MM.add([S[k] for e in ev for k in e])
    can = lambda s: MM.m[MM.id[s]] is not None
    ops = [(prepare(S[x], S[y], S[c]), can(S[x]), can(S[y]), x == y) for x, y, c in ev]
    exact = sum(apply(o[0], S[x], S[y], rng) == S[c] for o, (x, y, c) in zip(ops, ev) if o[0][0] == "parts")
    kinds = ctr(o[0][0] for o in ops)
    kinds["parts that rebuild the child"] = exact
    kinds["joins"] = sum(sum(not isinstance(z, str) for z in o[0][1]) > 1 and len({z[0] for z in o[0][1] if not isinstance(z, str)}) == 2 for o in ops if o[0][0] == "parts")
    # real sizes and deaths
    dead = ctr()
    with gzip.open(wd + "/lives.tsv.gz", "rt") as f:
        for ln in f:
            c = ln.split("\t", 3)
            dead[(int(c[0]) - 1) // STEP] += int(c[2])
    T = range(START // STEP, END // STEP)
    size = {}
    for t in [START // STEP - 1, *T]:
        c = pop.get((t + 1) * STEP, {})
        k = sum(n for s, n in c.items() if s in real and MM.m[real[s]] is not None)
        size[t] = (k, sum(n for s, n in c.items() if s in real) - k)
    p0 = [[], []]
    for s, n in pop[START].items():
        if s in real:
            p0[MM.m[real[s]] is None] += [real[s]] * n
    G = [("viable", r) for r in range(R)] + [("pure", r) for r in range(PURE)]
    P = [[np.array(p0[0]), np.array(p0[1])] if g == "viable" else [np.array(p0[0] + p0[1]), np.array([], int)] for g, _ in G]
    nw = (END - START) // 500000 or 1
    num = [[ctr() for _ in range(nw)] for _ in G]
    cop = [[0, 0] for _ in G]
    novel = ctr()
    for t in T:
        d = min(dead[t] / max(sum(size[t - 1]), 1), 1)
        made = []
        for q, (g, _) in enumerate(G):
            pl = P[q]
            M = []
            for _ in range(0 if nochange else births[t]):
                op, cx, cy, same = ops[rng.randrange(len(ops))]
                gx, gy = (0 if cx else 1, 0 if cy else 1) if g == "viable" else (0, 0)
                if len(pl[gx]) and len(pl[gy]):
                    X = int(pl[gx][rng.randrange(len(pl[gx]))])
                    Y = X if same else int(pl[gy][rng.randrange(len(pl[gy]))])
                    c = apply(op, MM.seq[X], MM.seq[Y], rng)
                    if c and len(c) <= MAXL:
                        M.append(c)
            made.append(M)
        n0 = len(MM.seq)
        MM.add([c for M in made for c in M])
        novel["sequences"] += len(MM.seq) - n0
        v = (t - START // STEP) // 500
        for q, (g, _) in enumerate(G):
            kids = [[], []]
            for c in made[q]:
                i = MM.id[c]
                kids[MM.m[i] is None if g == "viable" else 0].append(i)
            want = size[t] if g == "viable" else (sum(size[t]), 0)
            for k in (0, 1):
                a = P[q][k]
                if len(a) == 0 and not kids[k]:
                    continue
                live = a[nrng.random(len(a)) >= d]
                need = want[k] - len(live)
                src = live if len(live) else a if len(a) else np.array(kids[k])
                kd = np.array(kids[k], int)
                if need <= 0:                                # the group shrank: more die, changed copies still get in
                    live = nrng.choice(live, max(want[k] - len(kd), 0), replace=False)
                    need = want[k] - len(live)
                kd = kd[:need]
                P[q][k] = np.concatenate([live, kd, nrng.choice(src, need - len(kd))]) if want[k] else np.array([], int)
            pool = P[q][0]
            i, n = np.unique(pool, return_counts=True)
            for x, y in zip(i.tolist(), n.tolist()):
                if g == "viable" or MM.m[x] is not None:
                    num[q][v][x] += y
                    cop[q][0] += y
            cop[q][1] += len(P[q][0]) + len(P[q][1])
        if t % 100 == 99:
            print(f"  {w} step {(t + 1) * STEP}, {len(MM.seq)} sequences, {time.time() - t0:.0f} s", flush=True)
    res = []
    for q, (g, r) in enumerate(G):
        sh, top = [], collections.defaultdict(lambda: [0] * nw)
        for v in range(nw):
            tot, s = sum(num[q][v].values()), ctr()
            for x, n in num[q][v].items():
                for m, y in MM.m[x].items():
                    s[m] += n * y / tot
                if n >= .001 * tot:
                    top[x][v] = n / tot
            sh.append(dict(s))
        res.append(dict(kind=g, rep=r, shares=sh, copier_part=cop[q][0] / max(cop[q][1], 1), species=sum(len(c) for c in num[q]), top=[[MM.seq[x], v] for x, v in top.items()]))
    with gzip.open(dst + ".tmp", "wt") as f:
        json.dump(dict(name=w, changes=len(ops), kinds=dict(kinds), births=sum(births.values()), sequences=len(MM.seq), seconds=time.time() - t0, reps=res), f)
    os.rename(dst + ".tmp", dst)
    return w, time.time() - t0


if __name__ == "__main__":
    T2C, EXE, OUT, WS = sys.argv[1:5]
    os.makedirs(OUT, exist_ok=True)
    with Pool(opt("--procs", 12), maxtasksperchild=1) as p:
        for i, (w, t) in enumerate(p.imap_unordered(one, [(T2C, EXE, OUT, w, opt("--reps", 20), opt("--pure", 10), opt("--end", 2000000), "--nochange" in sys.argv) for w in WS.split(",")], chunksize=1), 1):
            print(f"{i}/{len(WS.split(','))} {w} {t / 60:.1f} min", flush=True)
    print("done")
