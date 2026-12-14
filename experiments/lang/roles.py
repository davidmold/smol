#!/usr/bin/env python3
"""Who copies whom in the late window (copies.tsv; matched-generation windows, l2r3 regimes).
Per world: abundant species = union of the late windows' A_w. Every placed product equal to an
abundant species X is credited to the active species Y whose code ran the reaction: self (Y == X),
another abundant species, or a non-abundant species; also whether X was the template (passive) or
the maker (active). Copy graph among abundant species: edge Y -> X if Y made >= 5% of X's placed
copies. Reports self-copiers, reciprocal pairs, strongly connected components (cycles), copiers per
species, and the share of copies inside the largest SCC.
    roles.py CODE REGIME [example_world]"""
import sys, os, csv, collections, statistics as st
sys.path.insert(0, os.path.expanduser("~/smol-lang/tools"))
import lang_readouts as lr

G = os.path.expanduser("~/gpuruns/lang/l2r3/gen"); L2 = os.path.expanduser("~/gpuruns/lang/l2")
c, regime = sys.argv[1], sys.argv[2]; example = sys.argv[3] if len(sys.argv) > 3 else None
EDGE = 0.05


class All:
    def __contains__(self, x):
        return True


def scc(nodes, adj):
    """Tarjan, iterative"""
    index = {}; low = {}; on = set(); stack = []; out = []; i = 0
    for v in nodes:
        if v in index:
            continue
        work = [(v, iter(adj.get(v, ())))]; index[v] = low[v] = i; i += 1; stack.append(v); on.add(v)
        while work:
            u, it = work[-1]
            nxt = next(it, None)
            if nxt is not None:
                if nxt not in index:
                    index[nxt] = low[nxt] = i; i += 1; stack.append(nxt); on.add(nxt); work.append((nxt, iter(adj.get(nxt, ()))))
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


W = lr.read_windows(f"{G}/{c}/windows.tsv")
rows = [r for r in csv.DictReader(open(f"{G}/{c}/ab/ab.tsv"), delimiter="\t") if r["status"] == "ok" and r["regime"] == regime]
if example:
    rows = [r for r in rows if r["world"] == example]
res = []
for r in rows:
    k = r["world"]; b = W[k][1]; n = len(b) - 1; t0, t1 = b[n - 5], b[n]; d = f"{L2}/{c}/{k}"
    A, live, _ = lr.abundant_sets(d, b, seq=All())
    ab = collections.Counter()
    for w in range(n - 5, n):
        ab.update(A[w])
    abund = set(ab)
    by = collections.defaultdict(collections.Counter)      # X -> Counter(Y -> placed copies of X made by Y)
    allplaced = 0; prod = collections.Counter()
    role = collections.Counter()                          # X as template vs as maker
    for l in lr.op(d, "copies.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) < 7 or not f[0].isdigit():
            continue
        t = int(f[0])
        if t <= t0:
            continue
        if t > t1:
            break
        a, p, x, k_ = int(f[1]), int(f[2]), int(f[3]), int(f[6])
        if k_ > 0:
            allplaced += k_; prod[x] += k_
        if k_ <= 0 or x not in abund:
            continue
        by[x][a] += k_
        role["template" if x == p else "maker" if x == a else "neither"] += k_
    tot = sum(sum(v.values()) for v in by.values())
    if not tot:
        topprod = prod.most_common(3)
        print(f"SKIPPED {c} {k}: abundant {len(abund)}, placed products in late window {allplaced}, of abundant species 0;"
              f" top products {topprod}; abundant sample {sorted(ab.most_common(3))}", flush=True)
        continue
    selfc = sum(by[x][x] for x in by); abund_c = sum(v for x in by for y, v in by[x].items() if y != x and y in abund)
    other_c = tot - selfc - abund_c
    adj = collections.defaultdict(set); ncop = []
    for x, cnt in by.items():
        s = sum(cnt.values())
        cop = [y for y, v in cnt.items() if v >= EDGE * s and y in abund]
        ncop.append(len([y for y in cop if y != x]))
        for y in cop:
            adj[y].add(x)
    selfcopiers = sum(1 for x in by if x in adj.get(x, ()))
    recip = sum(1 for y in adj for x in adj[y] if x != y and y in adj.get(x, ()) and y < x)
    comps = [cc for cc in scc(list(abund), adj) if len(cc) >= 2]
    big = max(comps, key=len) if comps else []
    inbig = sum(v for x in big for y, v in by[x].items() if y in set(big)) / tot if big else 0.0
    print(f"WORLD {c} {k}: abundant {len(abund)} self {selfc / tot:.2f} other-abundant {abund_c / tot:.2f} non-abundant {other_c / tot:.2f} SCCs>=2 {len(comps)} largest {len(big)} recip {recip}", flush=True)
    res.append(dict(world=k, nab=len(abund), ncopied=len(by), self=selfc / tot, abund=abund_c / tot, other=other_c / tot,
                    tmpl=role["template"] / tot, maker=role["maker"] / tot, selfcopiers=selfcopiers, recip=recip,
                    nscc=len(comps), big=len(big), inbig=inbig, copiers=st.median(ncop) if ncop else 0))
    if example:
        top = [x for x, _ in ab.most_common(8)]
        print(f"example {c} {k} (regime {regime}): {len(abund)} abundant species, {len(by)} copied in the late window; placed copies {tot}")
        print(f"  copies of abundant species made by: self {selfc / tot:.2f}, other abundant {abund_c / tot:.2f}, non-abundant {other_c / tot:.2f};"
              f" copied as template {role['template'] / tot:.2f}, as maker {role['maker'] / tot:.2f}")
        print(f"  graph (edge >= 5% of a species' copies): self-copiers {selfcopiers}, reciprocal pairs {recip}, SCCs >= 2: {sorted(map(len, comps), reverse=True)[:8]}, copies inside the largest {inbig:.2f}")
        from rapidfuzz.distance import Levenshtein
        need = set(top) | {y for x in top for y, _ in by.get(x, collections.Counter()).most_common(4)}
        seqs = {}
        for l in lr.op(d, "species.tsv"):
            f = l.rstrip("\n").split("\t")
            if int(f[0]) in need: seqs[int(f[0])] = f[4]
        print("  top species by abundance: copies made by (top copiers, share of its copies, edit distance copier-copied)")
        for x in top:
            cnt = by.get(x, collections.Counter()); s = sum(cnt.values())
            tc = ", ".join(f"{'SELF' if y == x else ('s' + str(y) + ('' if y in abund else '(rare)'))} {v / s:.2f} d={Levenshtein.distance(seqs.get(x, ''), seqs.get(y, ''))}" for y, v in cnt.most_common(4)) if s else "not copied"
            print(f"    s{x} (len {len(seqs.get(x, ''))}): abundance {ab[x]}, placed copies {s}: {tc}")
            print(f"       {seqs.get(x, '')}")
if res and not example:
    m = lambda key: st.median(x[key] for x in res)
    print(f"{c} {regime:13} n={len(res):2} | copies of abundant species by: self {m('self'):.2f} other-abundant {m('abund'):.2f} non-abundant {m('other'):.2f}"
          f" | as template {m('tmpl'):.2f} | abundant {m('nab'):.0f}, copiers/species {m('copiers'):.0f}, self-copiers {m('selfcopiers'):.0f},"
          f" reciprocal pairs {m('recip'):.0f}, SCCs>=2 {m('nscc'):.0f}, largest SCC {m('big'):.0f} (share {m('big') / m('nab'):.2f} of abundant),"
          f" copies within it {m('inbig'):.2f}; worlds with an SCC>=2: {sum(x['nscc'] > 0 for x in res)}/{len(res)}", flush=True)

print("done", flush=True)
