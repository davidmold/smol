#!/usr/bin/env python3
"""Copy networks between families at single time points, from exact copies only. The same code is
used for T2's surviving worlds (via t2_analysis.py) and for L2's network worlds (CLI).

    net_family.py OUT.tsv LABEL=WORLD_DIR[@T1,T2,T3[@WIN]] ...     (ends with "done")

@T1,T2,T3 and @WIN override the time points and the copy window for that world (L2: the late
window at matched generations, b[n-5], its midpoint and b[n], with WIN = 2% of b[n] - b[n-5], the
same fraction as T2's 10k of 1.5M-2M; added 14 Dec 2026 after the first L2 pass used T2's steps).

Definitions (fixed 14 Dec 2026, after Gemini's review of the batch-1 analysis, before looking):
- Time points T = 1.5M, 1.75M, 2.0M. At each point t:
  - nodes: the families (single-linkage at normalised edit distance 0.25, families.cluster) of the
    abundant species at t (popdy sample at t: >= 1% of molecules and >= 20 molecules, as L2);
  - events: copies.tsv rows with t - 10k < step <= t whose product is identical to one of the
    reactants (an exact copy: product == passive or product == active; copies.tsv does not record
    which strand R read, so the template is taken to be the reactant the product equals),
    weighted by placed products; the copier is the executing species (copier_of: the passive
    when I is fixed on the partner's strand, I0, else the active; for a toggleable I, which starts
    on the active's strand, the active: copies.tsv cannot show an executed ^A; changed 15 Dec
    2026 after Gemini's review of the sr4 analysis, which found every copy credited to the active),
    the copied species the product;
  - copies of family G's abundant species: all exact copies of them, by any copier (abundant or
    rare, any family); edge F -> G (F != G, F an abundant family) if F's copies of G are >= 5% of
    them (L2's classify.py threshold, now between families);
  - reciprocal pairs: unordered family pairs with edges both ways; largest cycle: the largest
    strongly connected component of the family graph (number of families, and the abundant
    species and molecules in it); also the number of families, the exact-copy share of all copies
    of abundant species in the window, and the cross-family share of exact copies of abundant
    species.
  - cycle: 1 if the family graph has a cycle, i.e. its largest strongly connected component has
    >= 2 families AND there is >= 1 reciprocal family pair (15 Dec 2026, David after Gemini's
    review: "network" and two-family onset require it).
- Measured executors (16 Dec 2026, David): when the world directory has exec.tsv (EXECLOG 1, see
  docs/switches.md), the copier and template come from it instead: the copier is the molecule on
  I's strand during the copy instructions that built the product (a = active, p = passive), and
  an exact copy is a product equal to the molecule on R's strand (when R was mixed, a product equal
  to either reactant, as before). Copies whose I strand was mixed (m) or had no copy instruction
  (-) have no copier: they count in the exact-copy share but give no edge, and their share is
  reported separately (OUT.exec.tsv: per world and point, placed copies of abundant species by
  I R W code). Without exec.tsv the rule above (copier_of) is used unchanged.
- Per world, the median of each measure over the three points is reported (OUT.worlds.tsv).
- The world's POINTERS I digit is read from its directory name (<I.R.W.F.>_WORLD<n>_RND<nn>); a
  directory without one (L2 worlds) is taken as toggleable I (the standard chemistry).
"""
import collections
import gzip
import os
import re
import statistics as st
import sys

sys.path.insert(0, os.path.expanduser(os.environ.get("TOOLS", "~/smol-lang/tools")))
from families import cluster  # noqa: E402

TIMES = (1500000, 1750000, 2000000)
WIN = 10000; THRESH = 0.25; EDGE = 0.05
MEASURES = ("families", "recip_fam", "scc_fam", "scc_species", "scc_mol_share", "exact_share", "cross_exact", "cycle")
WNAME = re.compile(r"(I(.)R(.)W(.)F(.))_WORLD\d+_RND\d+$")


def i_digit(d):
    """the world's POINTERS I digit from its directory name; '2' (toggleable) if there is none"""
    m = WNAME.search(os.path.basename(os.path.normpath(d)))
    return m.group(2) if m else "2"


def copier_of(idig, act, pas):
    """the executing molecule of a reaction logged as (active, passive): the passive when I is
    fixed on the partner's strand (I0), else the active (I1; toggleable I starts on the active)"""
    return pas if idig == "0" else act


def has_exec(d):
    return any(os.path.exists(os.path.join(d, "exec.tsv" + z)) for z in ("", ".gz"))


def copy_rows(d, idig, lo=-1, hi=None):
    """placed products logged at lo < step <= hi, as (step, act, pas, prod, placed, copier, exact,
    code). From exec.tsv when the world has one: copier = the molecule on I's strand (None if I was
    mixed or never copied), exact = product equals the molecule on R's strand (either reactant if R
    was mixed), code = the I R W letters. Otherwise from copies.tsv: copier = copier_of, exact =
    product equals either reactant, code = ''."""
    xe = has_exec(d)
    for l in op(d, "exec.tsv" if xe else "copies.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) < (10 if xe else 7) or not f[0].isdigit():
            continue
        s = int(f[0])
        if s <= lo:
            continue
        if hi is not None and s > hi:
            break
        a, pz, x, k = int(f[1]), int(f[2]), int(f[3]), int(f[9] if xe else f[6])
        if k <= 0:
            continue
        if xe:
            I, R = f[4], f[5]
            c = a if I == "a" else (pz if I == "p" else None)
            tp = a if R == "a" else (pz if R == "p" else None)
            yield s, a, pz, x, k, c, (x == tp if tp is not None else (x == a or x == pz)), I + R + f[6]
        else:
            yield s, a, pz, x, k, copier_of(idig, a, pz), (x == pz or x == a), ""


def fam_graph(A, F, ex):
    """A: abundant species -> molecules; F: species -> family; ex: Counter{(copier, copied): exact
    placed copies} with copied in A. Family graph measures (edge F -> G if F's copies of G >= EDGE
    of all exact copies of G's abundant species)."""
    recv = collections.Counter(); fe = collections.Counter(); exa = 0; cross = 0
    for (a, x), k in ex.items():
        g = F[x]; recv[g] += k; exa += k
        if a in A:
            fa = F[a]
            if fa != g:
                fe[(fa, g)] += k; cross += k
    adj = collections.defaultdict(set)
    for (fa, g), k in fe.items():
        if k >= EDGE * recv[g]:
            adj[fa].add(g)
    nodes = sorted(set(F.values()))
    recip = sum(1 for fa in adj for g in adj[fa] if fa < g and fa in adj.get(g, ()))
    comps = [c for c in scc_list(nodes, adj) if len(c) >= 2]
    big = max(comps, key=len) if comps else []
    bs = set(big)
    spc = [s for s in A if F[s] in bs]
    return dict(families=len(nodes), recip_fam=recip, scc_fam=len(big), scc_species=len(spc),
                scc_mol_share=sum(A[s] for s in spc) / sum(A.values()), exa=exa, cross=cross,
                cycle=int(len(big) >= 2 and recip >= 1))


def op(d, f):
    p = os.path.join(d, f)
    return gzip.open(p + ".gz", "rt") if os.path.exists(p + ".gz") else open(p)


def scc_list(nodes, adj):
    """Tarjan (iterative): list of components (lists of nodes)"""
    index = {}; low = {}; on = set(); stack = []; out = []; i = 0
    for v in nodes:
        if v in index:
            continue
        work = [(v, iter(sorted(adj.get(v, ()))))]; index[v] = low[v] = i; i += 1; stack.append(v); on.add(v)
        while work:
            u, it = work[-1]; nxt = next(it, None)
            if nxt is not None:
                if nxt not in index:
                    index[nxt] = low[nxt] = i; i += 1; stack.append(nxt); on.add(nxt)
                    work.append((nxt, iter(sorted(adj.get(nxt, ())))))
                elif nxt in on:
                    low[u] = min(low[u], index[nxt])
            else:
                work.pop()
                if work:
                    low[work[-1][0]] = min(low[work[-1][0]], low[u])
                if low[u] == index[u]:
                    comp = []
                    while True:
                        w = stack.pop(); on.discard(w); comp.append(w)
                        if w == u:
                            break
                    out.append(comp)
    return out


def family_net(d, times=TIMES, win=WIN, idig=None, codes=None):
    """{t: measures} for world directory d (idig: its POINTERS I digit; None = from the name);
    codes: if a dict, filled with {t: Counter{I R W code: placed copies of abundant species}}
    (left empty without exec.tsv)"""
    idig = i_digit(d) if idig is None else idig
    times = [t for t in times]
    pop = {t: {} for t in times}
    for l in op(d, "popdy001.dat"):
        p = l.split(",")
        if len(p) >= 3:
            t = int(p[0])
            if t in pop:
                pop[t][int(p[1])] = int(p[2])
    ab = {}
    for t, sp in pop.items():
        n = sum(sp.values()); lim = max(20, 0.01 * n)
        ab[t] = {s: c for s, c in sp.items() if c >= lim}
    need = set().union(*ab.values()) if ab else set()
    seq = {}
    for l in op(d, "species.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 5 and int(f[0]) in need:
            seq[int(f[0])] = f[4]
    fam = {t: (cluster(sorted(A), seq, THRESH) if A else {}) for t, A in ab.items()}
    ex = {t: collections.Counter() for t in times}      # (copier, copied) -> exact placed copies
    allc = collections.Counter()                          # t -> all placed copies of abundant species
    hi = max(times); lo = min(times) - win
    for s, a, pz, x, k, c, exact, code in copy_rows(d, idig, lo, hi):
        for t in times:
            if t - win < s <= t and x in ab[t]:
                allc[t] += k
                if code and codes is not None:
                    codes.setdefault(t, collections.Counter())[code] += k
                if exact and c is not None:
                    ex[t][(c, x)] += k
    out = {}
    for t in times:
        A = ab[t]; F = fam[t]
        if not A:
            out[t] = None; continue
        g = fam_graph(A, F, ex[t])
        exa, cross = g.pop("exa"), g.pop("cross")
        out[t] = dict(g, exact_share=exa / allc[t] if allc[t] else None, cross_exact=cross / exa if exa else None)
    return out


def summary(net):
    rows = [v for v in net.values() if v]
    s = {}
    for k in MEASURES:
        v = [r[k] for r in rows if r[k] is not None]
        s[k] = st.median(v) if v else None
    return s


def fm(v):
    return "" if v is None else (f"{v:.3f}" if isinstance(v, float) else str(v))


def main():
    out = sys.argv[1]
    xrows = []
    with open(out, "w") as f, open(out.replace(".tsv", "") + ".worlds.tsv", "w") as g:
        f.write("label\tt\t" + "\t".join(MEASURES) + "\n")
        g.write("label\t" + "\t".join(MEASURES) + "\n")
        for a in sys.argv[2:]:
            lab, d = a.split("=", 1)
            times, win = TIMES, WIN
            if "@" in d:
                d, *opt = d.split("@")
                times = tuple(int(x) for x in opt[0].split(","))
                if len(opt) > 1:
                    win = int(opt[1])
            codes = {}
            net = family_net(d, times, win, codes=codes)
            for t in sorted(codes):
                xrows += [(lab, t, c, k) for c, k in sorted(codes[t].items())]
            for t, r in net.items():
                f.write(f"{lab}\t{t}\t" + "\t".join(fm(r[k]) if r else "" for k in MEASURES) + "\n")
            s = summary(net)
            g.write(lab + "\t" + "\t".join(fm(s[k]) for k in MEASURES) + "\n")
            f.flush(); g.flush()
            print(f"{lab}: " + " ".join(f"{k} {fm(s[k])}" for k in MEASURES), flush=True)
    if xrows:
        with open(out.replace(".tsv", "") + ".exec.tsv", "w") as h:
            h.write("label\tt\tIRW\tplaced\n")
            for r in xrows:
                h.write("\t".join(map(str, r)) + "\n")
    print("done", flush=True)


if __name__ == "__main__":
    main()
