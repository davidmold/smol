#!/usr/bin/env python3
"""ZPA Step 7 (Susan Stepney, 28 Dec 2026; exploratory). Susan's refined textual form of SStr (alternative 1):
  X_i            the i-th atom (substring) of strand X (A or B), numbered from 1 in the starting string
  X_{i,j}        the j-th piece of X_i, when X_i is further divided
  X^{c1}, ^{c2}  a copy, a copy of a copy, ...
  +              concatenation; strands of a state separated by " , " in the order A, B, products
Paths are those of zpa6_textual.py (data/zpa6_textual.json: atoms defined by the reaction, SStr rows).
Nesting (a proposal): top-level atoms are those needed by the start and final rows only; a top-level atom that the
intermediate rows split further gets nested indices.
Writes data/zpa7_textual.json (plain and HTML forms of every design case).   Usage: zpa7_textual.py   (ends with "done")
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
SIDE = {1: "A", 0: "B"}


def used_bounds(rows, side, n):
    """Boundaries j|j+1 (j = 0..n-2) between atoms of a side that some tuple in rows breaks."""
    out = set()
    for row in rows:
        for t in row:
            for k, (s, j, g) in enumerate(t):
                if s != side:
                    continue
                nxt = t[k + 1] if k + 1 < len(t) else None
                prv = t[k - 1] if k else None
                if j + 1 < n and nxt != [s, j + 1, g]:
                    out.add(j)
                if j > 0 and prv != [s, j - 1, g]:
                    out.add(j - 1)
    return out


def labels(path):
    """atom (side, j) -> index tuple, e.g. (2,) or (2, 1)."""
    n = {s: 1 + max([a[1] for row in path for t in row for a in t if a[0] == s] + [-1]) for s in (0, 1)}
    lab = {}
    for s in (0, 1):
        top = used_bounds([path[0], path[-1]], s, n[s])
        groups, cur = [], [0] if n[s] else []
        for j in range(1, n[s]):
            if (j - 1) in top:
                groups.append(cur); cur = [j]
            else:
                cur.append(j)
        if cur:
            groups.append(cur)
        for gi, g in enumerate(groups, 1):
            for k, j in enumerate(g, 1):
                lab[(s, j)] = (gi,) if len(g) == 1 else (gi, k)
    return lab


def tok(a, lab, html):
    s, j, g = a
    ix = lab[(s, j)]
    sub = str(ix[0]) if len(ix) == 1 else ",".join(map(str, ix))
    if html:
        return f"{SIDE[s]}<sub>{sub}</sub>" + (f"<sup>c{g}</sup>" if g else "")
    return f"{SIDE[s]}_{sub if len(ix) == 1 else '{' + sub + '}'}" + (f"^{{c{g}}}" if g else "")


def strand(t, lab, html):
    return "+".join(tok(a, lab, html) for a in t) if t else "ε"


def row(r, lab, html):
    return " , ".join(strand(t, lab, html) for t in r)


def render(path, html=False, flat=False):
    lab = labels(path)
    if flat:
        lab = {k: (k[1] + 1,) for k in lab}
    rows = [row(r, lab, html) for r in path]
    ov = f"{strand(path[0][0], lab, html)} ⋗ {strand(path[0][1], lab, html)} → {row(path[-1], lab, html)}"
    return rows, ov, any(len(v) > 1 for v in lab.values())


if __name__ == "__main__":
    D = json.load(open(os.path.join(HERE, "data", "zpa6_textual.json")))
    out = []
    for d in D["designs"]:
        p = d["sstr"]
        rows, ov, nested = render(p)
        hrows, hov, _ = render(p, html=True)
        frows, fov, _ = render(p, flat=True)
        out.append(dict(key=d["key"], use=d["use"], source=d["source"], rows=rows, overall=ov, nested=nested,
                        html_rows=hrows, html_overall=hov, flat_rows=frows, flat_overall=fov))
        print(f"{d['use']:28s} {'nested' if nested else '':7s} {ov}")
    json.dump(out, open(os.path.join(HERE, "data", "zpa7_textual.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
