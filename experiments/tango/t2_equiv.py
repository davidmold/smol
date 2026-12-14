#!/usr/bin/env python3
"""Two to Tango T2 batch 1: byte-identical worlds across conditions, and survival counting each
distinct world once.

    t2_equiv.py ROOT OUT      (writes OUT/equiv.txt, OUT/world_hash.tsv, OUT/pairs.tsv; ends "done")

- A world's identity: md5 of popdy001.dat, species.tsv and copies.tsv together. Two worlds are
  the same if these match; only matched worlds (same layout and RANDSEED) can match.
- Condition equivalence classes: conditions whose 40 matched worlds are all identical.
- Survival by condition and class; pooled contrasts counted over distinct worlds (each distinct
  world once), raw counts alongside; Fisher exact.
- Why identical: for every pair of conditions that differ in one pointer's digit, per matched
  world: identical or not; whether any species ever present in either world carries that pointer's
  toggle (`^A` I, `^B` R, `^C` W, `^` + any other symbol or end of string F: src/reaction.rs), and
  for a divergent pair the first popdy step at which they differ and whether a toggle-bearing
  species was born by then. Carrying a toggle is not executing it: absence proves the pointer was
  never toggled; presence does not prove it was.
"""
import collections
import hashlib
import itertools
import os
import re
import statistics as st
import sys
from concurrent.futures import ProcessPoolExecutor

from scipy.stats import fisher_exact

ROOT, OUT = sys.argv[1], sys.argv[2]
NAME = re.compile(r"^(I(.)R(.)W(.)F(.))_WORLD(\d)_RND(\d\d)$")
FILES = ("popdy001.dat", "species.tsv", "copies.tsv")
PTR = "IRWF"


def toggles(seq):
    """set of pointer letters that this sequence can toggle"""
    out = set()
    for i, ch in enumerate(seq):
        if ch == "^":
            nx = seq[i + 1] if i + 1 < len(seq) else ""
            out.add({"A": "I", "B": "R", "C": "W"}.get(nx, "F"))
    return out


def scan(n):
    d = os.path.join(ROOT, n)
    h = hashlib.md5()
    for f in FILES:
        with open(os.path.join(d, f), "rb") as fh:
            for b in iter(lambda: fh.read(1 << 20), b""):
                h.update(b)
    born = {}   # pointer letter -> first birth step of a species able to toggle it
    for l in open(os.path.join(d, "species.tsv")):
        p = l.rstrip("\n").split("\t")
        if len(p) < 5:
            continue
        for t in toggles(p[4]):
            b = int(p[1])
            if t not in born or b < born[t]:
                born[t] = b
    with open(os.path.join(d, "log.txt"), "rb") as f:
        f.seek(0, 2); f.seek(max(0, f.tell() - 4000)); tail = f.read().decode(errors="replace")
    e = re.search(r"EXTINCT at step (\d+)", tail)
    return n, h.hexdigest(), born, (int(e.group(1)) if e else None)


def first_diff(a, b):
    """first popdy step at which two worlds differ"""
    with open(os.path.join(ROOT, a, "popdy001.dat")) as fa, open(os.path.join(ROOT, b, "popdy001.dat")) as fb:
        for la, lb in itertools.zip_longest(fa, fb):
            if la != lb:
                return int((la or lb).split(",")[0])
    return None


def marks(seq):
    """the side-changing instructions a sequence carries: toggles (^A I, ^B R, ^C W, ^other F) and
    moves to F (>B R, >C W, >other I)"""
    out = {"^" + t for t in toggles(seq)}
    for i, ch in enumerate(seq):
        if ch == ">":
            nx = seq[i + 1] if i + 1 < len(seq) else ""
            out.add(">" + {"B": "R", "C": "W"}.get(nx, "I"))
    return out


def first_species_diff(a, b):
    """the first species.tsv line at which two worlds differ: (birth step, side-changing marks
    carried by the parents (active, passive) of the differing species in either world)"""
    seq = {}
    with open(os.path.join(ROOT, a, "species.tsv")) as fa, open(os.path.join(ROOT, b, "species.tsv")) as fb:
        for la, lb in itertools.zip_longest(fa, fb):
            if la == lb:
                p = la.rstrip("\n").split("\t")
                seq[p[0]] = p[4]
                continue
            mk = set(); born = None
            for l in (la, lb):
                if not l:
                    continue
                p = l.rstrip("\n").split("\t")
                born = int(p[1]) if born is None else min(born, int(p[1]))
                for q in (p[2], p[3]):
                    if q in seq:
                        mk |= marks(seq[q])
            return born, mk
    return None, set()


def main():
    os.makedirs(OUT, exist_ok=True)
    names = sorted(n for n in os.listdir(ROOT) if NAME.match(n))
    with ProcessPoolExecutor(max_workers=12) as ex:
        res = list(ex.map(scan, names, chunksize=8))
    W = {n: dict(hash=h, born=b, ext=e) for n, h, b, e in res}
    with open(os.path.join(OUT, "world_hash.tsv"), "w") as f:
        f.write("world\thash\textinct_at\ttoggle_first_born\n")
        for n in names:
            w = W[n]
            f.write(f"{n}\t{w['hash']}\t{w['ext'] or ''}\t{','.join(f'{k}:{v}' for k, v in sorted(w['born'].items()))}\n")
    m = {n: NAME.match(n) for n in names}
    conds = sorted({m[n].group(1) for n in names})
    units = sorted({(m[n].group(6), m[n].group(7)) for n in names})
    wn = lambda c, u: f"{c}_WORLD{u[0]}_RND{u[1]}"
    alive = lambda n: W[n]["ext"] is None
    viable = lambda c: c[1] != "0" and c[3] != "1" and c[5] != "0" and c[7] != "0"
    R = open(os.path.join(OUT, "equiv.txt"), "w")

    def P(*a):
        print(*a); print(*a, file=R)
    # classes
    sig = {c: tuple(W[wn(c, u)]["hash"] for u in units) for c in conds}
    cls = collections.defaultdict(list)
    for c in conds:
        cls[sig[c]].append(c)
    classes = sorted(cls.values())
    distinct = {(u, W[wn(c, u)]["hash"]) for c in conds for u in units}
    P(f"worlds: {len(names)} ({len(conds)} conditions x {len(units)} layout-seed units)")
    P(f"distinct worlds: {len(distinct)}; condition equivalence classes (all {len(units)} worlds identical): {len(classes)}")
    for v in (True, False):
        cs = [c for c in conds if viable(c) == v]
        dv = {(u, W[wn(c, u)]["hash"]) for c in cs for u in units}
        cl = [k for k in classes if viable(k[0]) == v]
        al = {(u, W[wn(c, u)]["hash"]) for c in cs for u in units if alive(wn(c, u))}
        P(f"  T1-{'viable' if v else 'non-viable'}: {len(cs)} conditions, {len(cs) * len(units)} worlds, {len(dv)} distinct; "
          f"{len(cl)} classes; alive at 2M {sum(alive(wn(c, u)) for c in cs for u in units)} worlds, {len(al)} distinct")
    P("multi-condition classes:")
    for k in classes:
        if len(k) > 1:
            P(f"  {' = '.join(k)}")
    # partial identity
    P("\ncondition pairs with some (not all) identical worlds:")
    pid = []
    for a, b in itertools.combinations(conds, 2):
        k = sum(W[wn(a, u)]["hash"] == W[wn(b, u)]["hash"] for u in units)
        if 0 < k < len(units):
            pid.append((a, b, k))
            P(f"  {a} ~ {b}: {k}/{len(units)} identical")
    if not pid:
        P("  none")
    # survival by class
    P("\nsurvival at 2M by condition class (T1-viable conditions; W1 = box, W3 = slot; each distinct world once within a class):")
    P(f"  {'class':<40} {'alive raw':>10} {'alive distinct':>15}")
    for k in classes:
        if not viable(k[0]):
            continue
        raw = [wn(c, u) for c in k for u in units]
        dv = {}
        for c in k:
            for u in units:
                dv[(u, W[wn(c, u)]["hash"])] = alive(wn(c, u))
        P(f"  {' = '.join(k):<40} {sum(alive(n) for n in raw):>4}/{len(raw):<5} {sum(dv.values()):>8}/{len(dv)}")

    def pooled(label, cs):
        raw = [wn(c, u) for c in cs for u in units]
        dv = {}
        for c in cs:
            for u in units:
                dv[(u, W[wn(c, u)]["hash"])] = alive(wn(c, u))
        return label, sum(alive(n) for n in raw), len(raw), sum(dv.values()), len(dv)

    def contrast(title, A, B):
        a = pooled(*A); b = pooled(*B)
        pr = fisher_exact([[a[1], a[2] - a[1]], [b[1], b[2] - b[1]]])[1]
        pd = fisher_exact([[a[3], a[4] - a[3]], [b[3], b[4] - b[3]]])[1]
        P(f"\n{title}")
        for x in (a, b):
            P(f"  {x[0]:<36} raw {x[1]}/{x[2]} ({x[1] / x[2]:.2f})   distinct {x[3]}/{x[4]} ({x[3] / x[4]:.2f})")
        P(f"  Fisher exact (two-sided): raw p = {pr:.3g}; distinct worlds p = {pd:.3g}")
    contrast("R0 contrast F1 vs F2 (I2R0, W1 and W2 pooled):", ("I2R0W*F1", ["I2R0W1F1", "I2R0W2F1"]), ("I2R0W*F2", ["I2R0W1F2", "I2R0W2F2"]))
    contrast("R0 contrast W1 vs W2 (I2R0, F1 and F2 pooled):", ("I2R0W1F*", ["I2R0W1F1", "I2R0W1F2"]), ("I2R0W2F*", ["I2R0W2F1", "I2R0W2F2"]))
    contrast("R0 vs R2 among I2 W2F2 (control):", ("I2R0W2F2", ["I2R0W2F2"]), ("I2R2W2F2", ["I2R2W2F2"]))
    contrast("I2R0 (4 conditions) vs control I2R2W2F2:", ("I2R0W*F*", ["I2R0W1F1", "I2R0W1F2", "I2R0W2F1", "I2R0W2F2"]),
             ("I2R2W2F2", ["I2R2W2F2"]))
    # why identical: pairs differing in one digit
    rows = []
    for a in conds:
        da = m[wn(a, units[0])].groups()[1:5]
        for pos in range(4):
            for v in "012":
                if v <= da[pos]:
                    continue
                db = list(da); db[pos] = v
                b = f"I{db[0]}R{db[1]}W{db[2]}F{db[3]}"
                L = PTR[pos]
                for u in units:
                    x, y = wn(a, u), wn(b, u)
                    same = W[x]["hash"] == W[y]["hash"]
                    tb = [W[z]["born"].get(L) for z in (x, y) if W[z]["born"].get(L) is not None]
                    first_tog = min(tb) if tb else None
                    fd = None if same else first_diff(x, y)
                    sd = (None, set()) if same else first_species_diff(x, y)
                    rows.append((a, b, L, u, same, first_tog, fd, sd))
    with open(os.path.join(OUT, "pairs.tsv"), "w") as f:
        f.write("cond_a\tcond_b\tpointer\tlayout\tseed\tidentical\ttoggle_species_first_born\tfirst_popdy_difference\tfirst_species_difference\tparents_marks\n")
        for a, b, L, u, same, ft, fd, sd in rows:
            f.write(f"{a}\t{b}\t{L}\t{u[0]}\t{u[1]}\t{int(same)}\t{'' if ft is None else ft}\t{'' if fd is None else fd}\n")
    P("\nWhy identical: condition pairs differing in one pointer's digit, both T1-viable (all 40 matched worlds each).")
    P("toggle = a species carrying that pointer's toggle ever appeared in either world (carrying is not executing).")
    P(f"  {'pair':<22} {'ptr':>3} {'identical':>9} | identical: with toggle species | divergent: with toggle species born by first difference, median first difference")
    by = collections.defaultdict(list)
    for r in rows:
        by[(r[0], r[1], r[2])].append(r)
    for (a, b, L), rs in sorted(by.items()):
        if not (viable(a) and viable(b)):
            continue
        idn = [r for r in rs if r[4]]; dv = [r for r in rs if not r[4]]
        it = sum(1 for r in idn if r[5] is not None)
        db = sum(1 for r in dv if r[5] is not None and r[6] is not None and r[5] <= r[6])
        md = st.median([r[6] for r in dv if r[6] is not None]) if dv else None
        P(f"  {a + ' ' + b:<22} {L:>3} {len(idn):>4}/{len(rs):<4} | {it:>4}/{len(idn):<4} | {db:>4}/{len(dv):<4}"
          f" {'' if md is None else int(md)}")
    P("\nFirst divergence, by the parents (active, passive) of the first species that differs between the two worlds:")
    P("which of the pointer's side-changers they carry: its toggle (^A I, ^B R, ^C W, ^other F); for W also the route")
    P(">C (move W to F) together with an F toggle (W follows F to the partner, POINTERS rule 3). Carried, not proven executed.")
    P(f"  {'pair':<22} {'ptr':>3} {'divergent':>9} | toggle | (W) >C + F toggle, no ^C | neither")
    for (a, b, L), rs in sorted(by.items()):
        if not (viable(a) and viable(b)):
            continue
        dv = [r for r in rs if not r[4]]
        if not dv:
            continue
        tg = sum(1 for r in dv if "^" + L in r[7][1])
        mf = sum(1 for r in dv if L == "W" and "^W" not in r[7][1] and ">W" in r[7][1] and "^F" in r[7][1])
        P(f"  {a + ' ' + b:<22} {L:>3} {len(dv):>9} | {tg:>6} | {mf:>23} | {len(dv) - tg - mf:>7}")
    P("\nnon-viable conditions: identical pairs differing in one digit, counted: "
      + str(sum(1 for (a, b, L), rs in by.items() if not (viable(a) and viable(b)) for r in rs if r[4]))
      + f" of {sum(len(rs) for (a, b, L), rs in by.items() if not (viable(a) and viable(b)))} matched pairs")
    R.close()
    print("done")


if __name__ == "__main__":
    main()
