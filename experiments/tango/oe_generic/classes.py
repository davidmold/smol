#!/usr/bin/env python3
"""Exploratory (17 Dec 2026): Stepney & Hickinbotham's reaction classes per checkpoint, with
experiments/published/oe_scan.py's classify() rule unchanged (one run per directed pair, first
product; Repl1/Repl2 = copies of x / y among {out_x, out_y, prod} exceed the inputs (2 if x == y);
parasite, mutual, hypercycle with the flip and the two self-reactions; conversion), applied to the
reaction records of engine.py (cache). Toggles as their ctogg / figures.toggle_opcodes: '^'
executions of the observed (act, pas) reaction; reported as the nobs-weighted mean over observed
reactions that end in under 1001 steps, and as oe_classify.py's sum over unique pairs.

    classes.py PAIRS.tsv.gz OUT.tsv CACHE.tsv [CACHE.tsv ...] [--founder F] [--cond C]
    (the cache rows must cover every needed reaction under the world's POINTERS)
    also: classes.py needs PAIRS.tsv.gz PTR OUTPAIRS.tsv [--founder F] [--cond C] [--directed]
"""
import collections, gzip, sys

COLS = ["nobs", "repl", "parasitic", "mutual", "hypercycle", "conversion", "conv_par", "conv_mut", "conv_other",
        "unique", "togg_unique_sum", "togg_obs", "togg_obs_n"]


def opt(k):
    return sys.argv[sys.argv.index(k) + 1] if k in sys.argv else None


def ptr_of(cond):
    return cond[1] + cond[3] + cond[5] + cond[7]


def read_pairs(path, founder, cond):
    """yields (world, founder, cond, step, Counter{(a, b): nobs})"""
    cur = None; P = collections.Counter()
    for i, l in enumerate(gzip.open(path, "rt")):
        if i == 0:
            continue
        w, f, c, s, a, b, n = l.rstrip("\n").split("\t")
        if (founder and f != founder) or (cond and c != cond):
            continue
        key = (w, f, c, int(s))
        if key != cur:
            if cur is not None:
                yield cur + (P,)
            cur = key; P = collections.Counter()
        if a != "-":
            P[(a, b)] += int(n)
    if cur is not None:
        yield cur + (P,)


def compact(r):
    """engine.py row -> (ok, copies of x and of y among {out_x, out_y, prod}, conversion
    (out_y == x or out_x == y), toggles, steps); keeps memory small for ~15M reactions"""
    x, y, outs = r[1], r[2], r[4:7]
    return (r[3] == "1", outs.count(x), outs.count(y), r[5] == x or r[4] == y, int(r[7] or 0), int(r[8] or 0))


def classify(P, R):
    def pw(a, b):
        ok, ca, cb, cv, _, _ = R[(a, b)]
        inp = 2 if a == b else 1
        return ca > inp, cb > inp, (a != b and ok and cv)
    tot = collections.Counter()
    for (a, b), n in P.items():
        r1, r2, conv = pw(a, b)
        rep = r1 or r2
        if a == b:
            par, mut, hyp = False, rep, False
        else:
            f1, f2, _ = pw(b, a)
            par = (r2 and not (r1 or f2)) or (r1 and not (r2 or f1))
            mut = (r2 or f1) and (r1 or f2)
            hyp = mut and not any(pw(a, a)[:2]) and not any(pw(b, b)[:2])
        tot["nobs"] += n
        for k, v in (("repl", rep), ("parasitic", par), ("mutual", mut), ("hypercycle", hyp), ("conversion", conv)):
            tot[k] += n * v
        if conv:
            tot["conv_par" if par else "conv_mut" if mut else "conv_other"] += n
        ok, _, _, _, tg, st = R[(a, b)]
        tot["unique"] += 1; tot["togg_unique_sum"] += tg
        if ok and st < 1001:
            tot["togg_obs"] += n * tg; tot["togg_obs_n"] += n
    return tot


if __name__ == "__main__":
    founder, cond = opt("--founder"), opt("--cond")
    if sys.argv[1] == "needs":
        path, ptr, out = sys.argv[2:5]; directed = "--directed" in sys.argv
        need = set()
        for w, f, c, s, P in read_pairs(path, founder, cond):
            if ptr_of(c) != ptr:
                continue
            for a, b in P:
                if directed:
                    need |= {(a, b), (b, a), (a, a), (b, b)}
                else:
                    need.add(tuple(sorted((a, b))))
        with open(out, "w") as fo:
            fo.write("".join(f"{a}\t{b}\n" for a, b in sorted(need)))
        print(len(need), "done", file=sys.stderr)
        sys.exit()
    path, out = sys.argv[1:3]
    caches = [a for a in sys.argv[3:] if not a.startswith("--") and a not in (founder, cond)]
    R = {}
    for cf in caches:
        for l in open(cf):
            r = l.rstrip("\n").split("\t")
            if len(r) == 9:
                R.setdefault(r[0], {})[(sys.intern(r[1]), sys.intern(r[2]))] = compact(r)
    with open(out, "w") as fo:
        fo.write("world\tfounder\tcond\tstep\t" + "\t".join(COLS) + "\n")
        for w, f, c, s, P in read_pairs(path, founder, cond):
            t = classify(P, R[ptr_of(c)]) if P else collections.Counter()
            fo.write(f"{w}\t{f}\t{c}\t{s}\t" + "\t".join(str(t[k]) for k in COLS) + "\n")
    print("done", file=sys.stderr)
