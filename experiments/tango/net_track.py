#!/usr/bin/env python3
"""How do copying networks form? L2's track.py (experiments/lang/track.py, lang branch) for any
world directory, plus timing measures, so T2's R0 networks and L2's label-0/2 networks are tracked
by the same code.

    net_track.py OUT.tsv LABEL=WORLD_DIR [LABEL=WORLD_DIR ...]   (ends with "done")

Per 50k bin (as track.py): abundant species at the bin's end (>= 1% and >= 20 molecules, popdy
sample), families among them (single-linkage at 0.25), the top two families' share of abundant
molecules, and the placed copies of abundant species made during the bin, credited to the copier:
self / same family / other family ("cross") / rare (non-abundant copier). Two-family bin: top two
families >= 50% of abundant molecules and cross >= 50% of copies, and (15 Dec 2026, David after
Gemini's review) the bin's family graph has a cycle: net_family's rule on the bin's exact copies
(edge F -> G if F's exact copies of G's abundant species are >= 5% of them; cycle = largest
strongly connected component >= 2 families and >= 1 reciprocal family pair). Also the population
at the bin's end.
Copier (15 Dec 2026): the executing species, net_family.copier_of (the passive under POINTERS I0,
else the active; the I digit from the world directory's name, toggleable if there is none).
Measured executors (16 Dec 2026, David): when the world has exec.tsv (EXECLOG 1), the copier is
the molecule on I's strand and an exact copy one equal to the molecule on R's strand
(net_family.copy_rows); copies with I mixed or without a copy instruction have no copier and are
left out of the self/same/cross/rare shares and the family graph; OUT.exec.tsv gives, per world,
placed copies of abundant species by I R W code over all bins (only written when some world has
exec.tsv). Without exec.tsv nothing changes.

Per world (rules fixed here, before looking):
- onset: the first of 4 consecutive two-family bins (as L2);
- self_gone: the first bin from which self-copying stays <= 0.05 for 4 consecutive bins;
- cross_up: the first bin from which cross-copying stays >= 0.5 for 4 consecutive bins;
- order: "self first" if self_gone is at least one bin before cross_up, "cross first" if cross_up
  is at least one bin before self_gone, "together" if the same bin; "-" if either is missing;
- self before: the median self share over the 4 bins before cross_up (was there a self-copying
  phase to lose?); pop dip: the minimum population over cross_up -200k .. cross_up + 50k against
  the median over the 200k before that window (does the network refill an emptied world?);
- persists: share of bins after onset that are two-family.
Writes OUT.tsv (per bin) and OUT.worlds.tsv (per world).
"""
import collections
import gzip
import os
import sys

sys.path.insert(0, os.path.expanduser(os.environ.get("TOOLS", "~/smol-lang/tools")))
from families import cluster
from rapidfuzz.distance import Levenshtein
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_family import copy_rows, fam_graph, i_digit  # noqa: E402

BIN = 50000; THRESH = 0.25; RUN = 4


def op(d, f):
    p = os.path.join(d, f)
    return gzip.open(p + ".gz", "rt") if os.path.exists(p + ".gz") else open(p)


def track(d, codes=None):
    """per-bin rows; codes: if a Counter, filled with {I R W code: placed copies of abundant
    species} (left empty without exec.tsv)"""
    idig = i_digit(d)
    pop = collections.defaultdict(dict)
    for l in op(d, "popdy001.dat"):
        p = l.split(",")
        if len(p) >= 3 and int(p[0]) % BIN == 0:
            pop[int(p[0])][int(p[1])] = int(p[2])
    ab = {}; tot = {}
    for t, sp in pop.items():
        n = sum(sp.values()); tot[t] = n; lim = max(20, 0.01 * n)
        ab[t] = {s: c for s, c in sp.items() if c >= lim}
    need = set().union(*ab.values()) if ab else set()
    seq = {}
    for l in op(d, "species.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 5 and int(f[0]) in need:
            seq[int(f[0])] = f[4]
    cnt = collections.defaultdict(collections.Counter); dist = {}
    exb = collections.defaultdict(collections.Counter)     # bin end -> (copier, copied): exact copies
    for t, act, pas, x, k, a, exact, code in copy_rows(d, idig):
        be = -(-t // BIN) * BIN
        A = ab.get(be)
        if not A or x not in A:
            continue
        if code and codes is not None:
            codes[code] += k
        if a is None:
            continue
        if exact:
            exb[be][(a, x)] += k
        if a == x:
            cnt[be]["self"] += k
        elif a not in A:
            cnt[be]["rare"] += k
        else:
            if (a, x) not in dist:
                dist[(a, x)] = Levenshtein.normalized_distance(seq[a], seq[x])
            cnt[be]["same" if dist[(a, x)] <= THRESH else "cross"] += k
    rows = []
    for t in sorted(ab):
        A = ab[t]; cc = cnt[t]; ct = sum(cc.values())
        if not A or not ct:
            rows.append(dict(t=t, pop=tot[t], abundant=len(A), top2=0.0, self=None, same=None, cross=None, rare=None, cycle=0, two=0))
            continue
        fam = cluster(sorted(A), seq, THRESH)
        fs = collections.Counter()
        for s, g in fam.items():
            fs[g] += A[s]
        t2 = sum(v for _, v in fs.most_common(2)) / sum(A.values())
        r = dict(t=t, pop=tot[t], abundant=len(A), top2=t2, **{k: cc[k] / ct for k in ("self", "same", "cross", "rare")})
        r["cycle"] = fam_graph(A, fam, exb[t])["cycle"] if exb[t] else 0
        r["two"] = int(t2 >= 0.5 and r["cross"] >= 0.5 and r["cycle"] == 1)
        rows.append(r)
    return rows


def first_run(rows, ok):
    for i in range(len(rows) - RUN + 1):
        if all(ok(rows[j]) for j in range(i, i + RUN)):
            return i
    return None


def summarise(rows):
    i_on = first_run(rows, lambda r: r["two"] == 1)
    i_self = first_run(rows, lambda r: r["self"] is not None and r["self"] <= 0.05)
    i_cross = first_run(rows, lambda r: r["cross"] is not None and r["cross"] >= 0.5)
    t = lambda i: rows[i]["t"] if i is not None else None
    if i_self is None or i_cross is None:
        order = "-"
    else:
        order = "self first" if i_self < i_cross else ("cross first" if i_cross < i_self else "together")
    sb = [rows[j]["self"] for j in range(max(0, (i_cross or 0) - 4), i_cross or 0) if rows[j]["self"] is not None]
    dip = None
    if i_cross is not None:
        tc = rows[i_cross]["t"]
        win = [r["pop"] for r in rows if tc - 200000 <= r["t"] <= tc + 50000]
        pre = [r["pop"] for r in rows if tc - 400000 <= r["t"] < tc - 200000]
        if win and pre:
            pre.sort(); dip = min(win) / pre[len(pre) // 2] if pre[len(pre) // 2] else None
    after = rows[i_on:] if i_on is not None else []
    return dict(onset=t(i_on), self_gone=t(i_self), cross_up=t(i_cross), order=order,
                self_before=(sorted(sb)[len(sb) // 2] if sb else None), pop_dip=dip,
                persists=(sum(r["two"] for r in after) / len(after) if after else None), bins=len(rows))


def main():
    out = sys.argv[1]
    xrows = []
    with open(out, "w") as f, open(out.replace(".tsv", "") + ".worlds.tsv", "w") as g:
        f.write("label\tbin_end\tpop\tabundant\ttop2_share\tself\tsame\tcross\trare\tfamily_cycle\ttwo_family\n")
        g.write("label\tonset\tself_gone\tcross_up\torder\tself_before\tpop_dip\tpersists\tbins\n")
        for a in sys.argv[2:]:
            lab, d = a.split("=", 1)
            codes = collections.Counter()
            rows = track(d, codes)
            xrows += [(lab, c, k) for c, k in sorted(codes.items())]
            fm = lambda v: "" if v is None else (f"{v:.3f}" if isinstance(v, float) else str(v))
            for r in rows:
                f.write("\t".join([lab] + [fm(r[k]) for k in ("t", "pop", "abundant", "top2", "self", "same", "cross", "rare", "cycle", "two")]) + "\n")
            s = summarise(rows)
            g.write("\t".join([lab] + [fm(s[k]) for k in ("onset", "self_gone", "cross_up", "order", "self_before", "pop_dip", "persists", "bins")]) + "\n")
            f.flush(); g.flush()
            print(f"{lab}: onset {s['onset']} self_gone {s['self_gone']} cross_up {s['cross_up']} {s['order']}", flush=True)
    if xrows:
        with open(out.replace(".tsv", "") + ".exec.tsv", "w") as h:
            h.write("label\tIRW\tplaced\n")
            for r in xrows:
                h.write("\t".join(map(str, r)) + "\n")
    print("done", flush=True)


if __name__ == "__main__":
    main()
