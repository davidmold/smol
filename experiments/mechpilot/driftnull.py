#!/usr/bin/env python3
"""Drift baselines for new mechanisms (docs/mechanism_drift_null.md). Replicates of a world run in step.

usage: driftnull.py T2C_DIR SMOL_MECH OUT WORLD[,WORLD...] [--reps 20] [--pure 10] [--procs 12] [--end 2000000] [--nochange]
Worlds run in parts of up to 10 replicates of one kind (OUT/WORLD.viable0.json.gz, ...), all viable parts first; finished parts are skipped.

From the world's population at 500k. Every 1,000 steps molecules die at random at the world's own rate and random survivors are copied.
As many copies are changed as the world made new species then; each change repeats a real one (species.tsv: child and both
parents), taken from the world's 0.5-2M list: which parts of which strand, in what order, with which symbols changed (`recipe`,
`apply`). So single-symbol changes, cuts and joins come at the real rates.
  viable  two groups, those that can copy themselves (selfmech.py) and the rest, each kept at its real size; a change made to a real
          copier is made to a random copier, and so on. Within a group all are equal.
  pure    one group.
Output: shares of mechanisms among copiers per 500k window, as selfmech.py, and the main species for the ZPA6 labels."""
import collections, gzip, hashlib, json, os, random, sys, time
from multiprocessing import Pool
import numpy as np
from selfmech import population, self_mech
ctr = collections.Counter
START, STEP, MAXL, MAIN = 500000, 1000, 2000, 25   # MAIN: far below 0.1% of a window's copiers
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
        self.exe, self.conf, self.id, self.seq, self.m, self.free, self.same, self.made = exe, conf, {}, [], [], [], {}, 0

    def add(self, seqs):
        new = sorted({s for s in seqs if s not in self.id})
        for s, m in zip(new, self_mech(self.exe, self.conf, new)):
            if m is not None:                                # one object per distinct answer
                m = self.same.setdefault(tuple(m.items()), m)
            if self.free:
                i = self.free.pop()
                self.seq[i], self.m[i] = s, m
            else:
                i = len(self.seq)
                self.seq.append(s)
                self.m.append(m)
            self.id[s] = i
        self.made += len(new)
        return [self.id[s] for s in seqs]

    def drop(self, keep):
        """Forget all but `keep` (a set of numbers); the numbers are used again. A sequence that returns is replayed again, with the
        same answer."""
        gone = [i for i, s in enumerate(self.seq) if s is not None and i not in keep]
        for i in gone:
            del self.id[self.seq[i]]
            self.seq[i] = self.m[i] = None
        self.free += gone


def one(arg):
    t2c, exe, out, w, kind, first, n_rep, END, nochange = arg
    part = f"{w}.{kind}{first}"
    dst = f"{out}/{part}.json.gz"
    if os.path.exists(dst):
        return part, 0
    t0 = time.time()
    fo, run = w.split("__")
    wd = f"{t2c}/{fo}/{run}"
    rng = random.Random(f"driftnull/{part}")
    nrng = np.random.default_rng(int.from_bytes(hashlib.sha256(f"driftnull/{part}".encode()).digest(), "little"))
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
    G = [(kind, r) for r in range(first, first + n_rep)]
    P = [[np.array(p0[0]), np.array(p0[1])] if g == "viable" else [np.array(p0[0] + p0[1]), np.array([], int)] for g, _ in G]
    nw = (END - START) // 500000 or 1
    num = [[ctr() for _ in range(nw)] for _ in G]
    cop = [[0, 0] for _ in G]
    # species no longer present are added up here and forgotten: sums per mechanism, and counts of those that might be main species
    tot, acc, main = ([[mk() for _ in range(nw)] for _ in G] for mk in (lambda: [0, 0], ctr, ctr))

    def fold(q, v, keep):
        c = num[q][v]
        for x in [x for x in c if x not in keep]:
            n = c.pop(x)
            tot[q][v][0] += n
            tot[q][v][1] += 1
            for m, y in MM.m[x].items():
                acc[q][v][m] += n * y
            if n >= MAIN:
                main[q][v][MM.seq[x]] += n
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
        MM.add([c for M in made for c in M])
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
        if t % 25 == 24 or t % 500 == 499:
            alive = {x for p in P for a in p for x in np.unique(a).tolist()}
            for q in range(len(G)):
                fold(q, v, () if t % 500 == 499 else alive)
            MM.drop(alive)
        if t % 100 == 99:
            print(f"  {part} step {(t + 1) * STEP}, {MM.made} sequences, {len(MM.id)} held, {time.time() - t0:.0f} s", flush=True)
    res = []
    for q, (g, r) in enumerate(G):
        sh, top = [], collections.defaultdict(lambda: [0] * nw)
        for v in range(nw):
            fold(q, v, ())
            n_all = tot[q][v][0]
            s = {m: y / n_all for m, y in acc[q][v].items()}
            for x, n in main[q][v].items():
                if n >= .001 * n_all:
                    top[x][v] = n / n_all
            sh.append(dict(s))
        res.append(dict(kind=g, rep=r, shares=sh, copier_part=cop[q][0] / max(cop[q][1], 1), species=sum(c[1] for c in tot[q]), top=[[x, v] for x, v in top.items()]))
    with gzip.open(dst + ".tmp", "wt") as f:
        json.dump(dict(name=w, changes=len(ops), kinds=dict(kinds), births=sum(births.values()), sequences=MM.made, seconds=time.time() - t0, reps=res), f)
    os.rename(dst + ".tmp", dst)
    return part, time.time() - t0


if __name__ == "__main__":
    T2C, EXE, OUT, WS = sys.argv[1:5]
    os.makedirs(OUT, exist_ok=True)
    n = {"viable": opt("--reps", 20), "pure": opt("--pure", 10)}
    jobs = [(T2C, EXE, OUT, w, k, i, min(10, n[k] - i), opt("--end", 2000000), "--nochange" in sys.argv) for k in n for w in WS.split(",") for i in range(0, n[k], 10)]
    with Pool(opt("--procs", 12), maxtasksperchild=1) as p:
        for i, (w, t) in enumerate(p.imap_unordered(one, jobs, chunksize=1), 1):
            print(f"{i}/{len(jobs)} {w} {t / 60:.1f} min", flush=True)
    print("done")
