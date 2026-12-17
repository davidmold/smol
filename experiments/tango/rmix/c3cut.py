#!/usr/bin/env python3
"""Exploratory sensitivity check (17 Dec 2026, after the confirmatory results): the C3 endpoints
(measured self and hypercycle shares) recomputed with cut releases excluded.

The copies are those of t2_confirm.py's measured_shares (same three 10k windows ending at 1.5M,
1.75M, 2M; placed exact copies of the point's abundant species with a measured executor, I a or p;
same family and edge rules). It is reimplemented here with a row filter; with nothing dropped it
must reproduce worlds.tsv's m_self / m_hyper (checked).

    c3cut.py pairs  WORLDLIST            -> TSV of distinct (cond, active seq, passive seq, product
                                            seq) among those copies, with copies made
    c3cut.py shares WORLDLIST CUT.tsv    -> per world: old and new self / hypercycle shares, copies,
                                            copies dropped (rows whose (cond, act, pas, prod) is
                                            classed cut in CUT.tsv)

WORLDLIST lines: founder TAB world dir. Run from a directory holding t2_analysis.py and
net_family.py (the repo copies, md5 equal to t2c_frozen's). One 'done <world>' per world on stderr.
"""
import collections, os, sys
from multiprocessing import Pool

sys.path.insert(0, os.getcwd())
import t2_analysis as T  # noqa: E402
import net_family  # noqa: E402

PTS = (1500000, 1750000, 2000000)


def load(d):
    pop = {t: {} for t in PTS}
    for l in T.op(d, "popdy001.dat"):
        p = l.split(",")
        if len(p) >= 3 and int(p[0]) in pop:
            pop[int(p[0])][int(p[1])] = int(p[2])
    ab = {}
    for t, sp in pop.items():
        n = sum(sp.values()); lim = max(20, 0.01 * n)
        ab[t] = {s: c for s, c in sp.items() if c >= lim}
    rows = []
    idig = os.path.basename(d)[1]
    for s, a, pz, x, k, c, exact, code in net_family.copy_rows(d, idig, min(PTS) - net_family.WIN, max(PTS)):
        for t in PTS:
            if t - net_family.WIN < s <= t and x in ab[t] and exact and c is not None:
                rows.append((t, a, pz, x, k, c))
    need = set().union(*ab.values()) | {r[1] for r in rows} | {r[2] for r in rows}
    seq = {}
    for l in T.op(d, "species.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 5 and f[0].isdigit() and int(f[0]) in need:
            seq[int(f[0])] = f[4]
    return ab, rows, seq


def shares(ab, rows, seq, drop):
    ex = {t: collections.Counter() for t in PTS}
    for t, a, pz, x, k, c in rows:
        if not drop(a, pz, x):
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


CUT = set()


def job(arg):
    mode, f, d = arg
    ab, rows, seq = load(d)
    cond = os.path.basename(d)[:8]
    if mode == "pairs":
        c = collections.Counter()
        for t, a, pz, x, k, _ in rows:
            c[(cond, seq[a], seq[pz], seq[x])] += k
        return d, ["\t".join(map(str, key + (k,))) for key, k in c.items()]
    old = shares(ab, rows, seq, lambda a, pz, x: False)
    drop = lambda a, pz, x: (cond, seq[a], seq[pz], seq[x]) in CUT
    new = shares(ab, rows, seq, drop)
    nd = sum(r[4] for r in rows if drop(r[1], r[2], r[3]))
    fmt = lambda v: "" if v is None else f"{v:.6f}"
    return d, ["\t".join([f, os.path.basename(d), cond, fmt(old[0]), fmt(old[1]), str(old[2]),
                          fmt(new[0]), fmt(new[1]), str(new[2]), str(nd)])]


def init(cutfile):
    if cutfile:
        for l in open(cutfile):
            p = l.rstrip("\n").split("\t")
            if len(p) >= 5 and p[4] == "cut":
                CUT.add(tuple(p[:4]))


if __name__ == "__main__":
    mode = sys.argv[1]
    W = [l.rstrip("\n").split("\t") for l in open(sys.argv[2]) if l.strip()]
    cutfile = sys.argv[3] if mode == "shares" else None
    if mode == "pairs":
        print("cond\tact\tpas\tprod\tcopies")
        agg = collections.Counter()
    else:
        print("founder\tworld\tcond\told_self\told_hyper\told_n\tnew_self\tnew_hyper\tnew_n\tdropped")
    with Pool(6, initializer=init, initargs=(cutfile,)) as pool:
        for d, out in pool.imap(job, [(mode, f, d) for f, d in W]):
            if mode == "pairs":
                for l in out:
                    p = l.split("\t"); agg[tuple(p[:4])] += int(p[4])
            else:
                print("\n".join(out), flush=True)
            print("done", os.path.basename(d), file=sys.stderr, flush=True)
    if mode == "pairs":
        for key, k in agg.most_common():
            print("\t".join(key + (str(k),)))
    print("done all", file=sys.stderr)
