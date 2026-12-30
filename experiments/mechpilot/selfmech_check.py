#!/usr/bin/env python3
"""Step 1 of docs/mechanism_drift_null.md: self-reaction measure against the pair-based one. usage: selfmech_check.py REAL NEWMECH_RES"""
import collections, glob, gzip, json, os, sys
import newmech as N
ctr = collections.Counter
load = lambda f: json.load(gzip.open(f, "rt"))


def ev_at(sh, th):
    return {k: N.event([s.get(k, 0) for s in sh], th, 2) for k in {k for s in sh for k in s}}


def ev(sh):
    return ev_at(sh, .01)


def spearman(x, y):
    def rk(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0] * len(v)
        i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                j += 1
            for k in range(i, j + 1):
                r[o[k]] = (i + j) / 2
            i = j + 1
        return r
    a, b = rk(x), rk(y)
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    d = (sum((p - ma) ** 2 for p in a) * sum((q - mb) ** 2 for q in b)) ** .5
    return sum((p - ma) * (q - mb) for p, q in zip(a, b)) / d if d else float("nan")


def main():
    A, B = sys.argv[1:3]
    T = collections.defaultdict(lambda: collections.defaultdict(ctr))
    per = collections.defaultdict(list)
    part, both = [], ctr()
    tvd = []
    for f in sorted(glob.glob(A + "/*.json.gz")):
        r = load(f)
        p = load(f"{B}/{r['name']}.json.gz")
        g = r["name"].split("_WORLD")[0]
        sa, sb = r["shares"], N.shares(p, N.merged, 5)
        # the pair measure restricted to products made by a copying mechanism, for a like-for-like share
        ea, eb = ev(sa), ev(sb)
        ec = {k: e for k, e in eb.items() if "nocopy" not in k}
        na, nb, nc = ({k: e[1] for k, e in x.items() if e[1]} for x in (ea, eb, ec))
        for nm, e in (("self", ea), ("pairs", eb), ("pairs, copying only", ec)):
            for x in e.values():
                if x[1]:
                    T[g][nm][x[1]] += 1
                T[g][nm]["est"] += bool(x[2])
        per[g].append((len(na), len(nc)))
        both["both"] += len(set(na) & set(nc))
        both["same window"] += sum(na[k] == nc[k] for k in set(na) & set(nc))
        both["self only"] += len(set(na) - set(nc))
        both["pairs only"] += len(set(nc) - set(na))
        both["self only, pairs abundant at the start"] += sum(eb.get(k, [0, None])[1] == 0 for k in set(na) - set(nc))
        both["pairs only, self abundant at the start"] += sum(ea.get(k, [0, None])[1] == 0 for k in set(nc) - set(na))
        part.append(sum(r["copier_part"]) / len(r["copier_part"]))
        for a, b in zip(sa, sb):
            tvd.append(sum(abs(a.get(k, 0) - b.get(k, 0)) for k in set(a) | set(b)) / 2)
    print("worlds", len(part), "copiers' part of molecules: mean", round(sum(part) / len(part), 3), "range", round(min(part), 3), round(max(part), 3))
    print("group", "worlds", "self 1/2/3 total est", "pairs", "pairs copying only", "rank correlation over worlds", sep=" | ")
    S = collections.defaultdict(ctr)
    for g in sorted(T):
        x = per[g]
        print(g, len(x), *(f"{T[g][n][1]}/{T[g][n][2]}/{T[g][n][3]} {T[g][n][1] + T[g][n][2] + T[g][n][3]} {T[g][n]['est']}" for n in ("self", "pairs", "pairs, copying only")), round(spearman([a for a, _ in x], [b for _, b in x]), 2), sep=" | ")
        for n in T[g]:
            S[n].update(T[g][n])
    print("all", {n: [c[1], c[2], c[3], c[1] + c[2] + c[3], "established", c["est"]] for n, c in S.items()})
    al = [y for x in per.values() for y in x]
    gs = [(sum(T[g]["self"][i] for i in (1, 2, 3)) / len(per[g]), sum(T[g]["pairs, copying only"][i] for i in (1, 2, 3)) / len(per[g])) for g in T]
    print("rank correlation: worlds", round(spearman(*map(list, zip(*al))), 2), "groups", round(spearman(*map(list, zip(*gs))), 2))
    print("events", dict(both)); tvd.sort()
    print("difference between the two shares (total variation) per window: median", round(tvd[len(tvd) // 2], 3), "90%", round(tvd[int(.9 * len(tvd))], 3))


if __name__ == "__main__":
    main()
