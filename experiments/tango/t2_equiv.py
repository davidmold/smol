#!/usr/bin/env python3
"""Two to Tango T2 batch 1: byte-identical worlds across conditions, and survival by condition
(every world counted).

    t2_equiv.py ROOT OUT      (writes OUT/equiv.txt, OUT/world_hash.tsv, OUT/pairs.tsv; ends "done")

- A world's identity: md5 of popdy001.dat, species.tsv and copies.tsv together. Two worlds are
  the same if these match; only matched worlds (same layout and RANDSEED) can match.
- Condition equivalence classes: conditions whose 40 matched worlds are all identical.
- Survival by condition, WORLD1 and WORLD3 separately, every world counted (14 Dec 2026: the
  distinct-world count was dropped as biased); contrasts by Fisher exact and by exact McNemar on
  seed-matched worlds.
- Why identical: for every pair of conditions that differ in one pointer's digit, per matched
  world: identical or not; whether any species ever present in either world carries that pointer's
  toggle (`^A` I, `^B` R, `^C` W, `^` + any other symbol or end of string F: src/reaction.rs), and
  for a divergent pair the first popdy step at which they differ and whether a toggle-bearing
  species was born by then. Carrying a toggle is not executing it: absence proves the pointer was
  never toggled; presence does not prove it was.
"""
import collections
import gzip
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


def op(d, f, mode="rt"):
    """a world's log, gzipped (GZIPLOGS, or compressed in place) or not; hashes and comparisons
    use the decompressed bytes, so they are the same either way"""
    p = os.path.join(d, f)
    return gzip.open(p + ".gz", mode) if os.path.exists(p + ".gz") else open(p, mode.replace("t", ""))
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
        with op(d, f, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 20), b""):
                h.update(b)
    born = {}   # pointer letter -> first birth step of a species able to toggle it
    for l in op(d, "species.tsv"):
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
    with op(os.path.join(ROOT, a), "popdy001.dat") as fa, op(os.path.join(ROOT, b), "popdy001.dat") as fb:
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
    with op(os.path.join(ROOT, a), "species.tsv") as fa, op(os.path.join(ROOT, b), "species.tsv") as fb:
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
    # VIABLE: file of digit codes in scope (batch 2 arms); unset = batch 1's classic T1-viable rule
    VS = set(open(os.environ["VIABLE"]).read().split()) if os.environ.get("VIABLE") else None
    viable = ((lambda c: c[1] != "0" and c[3] != "1" and c[5] != "0" and c[7] != "0") if VS is None
              else (lambda c: c[1] + c[3] + c[5] + c[7] in VS))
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
    # survival: every world counted (no dedup: identical W1/W2 pairs are mostly early deaths, and
    # survivors diverge later, so counting distinct worlds once biases survival; Gemini review,
    # David 14 Dec 2026). Per condition, WORLD1 and WORLD3 separately; contrasts by Fisher exact
    # (unmatched) and exact McNemar on seed-matched worlds (same layout and RANDSEED).
    from scipy.stats import binomtest
    lays = sorted({u[0] for u in units})
    P("\nsurvival at 2M by condition (T1-viable conditions; WORLD1 = box, WORLD3 = slot; every world counted):")
    P(f"  {'condition':<10} " + " ".join(f"{'WORLD' + l:>9}" for l in lays) + f" {'all':>7}")
    for c in conds:
        if not viable(c):
            continue
        cells = []
        for l in lays:
            us = [u for u in units if u[0] == l]
            cells.append(f"{sum(alive(wn(c, u)) for u in us):>3}/{len(us):<5}")
        P(f"  {c:<10} " + " ".join(f"{x:>9}" for x in cells) + f" {sum(alive(wn(c, u)) for u in units):>3}/{len(units)}")

    def contrast(title, A, B):
        """A, B: lists of conditions; matched McNemar only when both sides have the same number of
        conditions (paired condition by condition, then by layout and seed); skipped if a condition
        is absent (e.g. a test subset)"""
        if any(c not in conds for c in list(A) + list(B)):
            return
        P(f"\n{title}")
        P(f"  {'worlds':<8} {'A alive':>10} {'B alive':>10} {'Fisher p':>9} | matched: {'A only':>6} {'B only':>6} {'McNemar p':>9}")
        for l in lays + ["all"]:
            us = [u for u in units if l == "all" or u[0] == l]
            # Fisher: each condition's worlds once (a condition repeated for matching is not recounted)
            a = [alive(wn(c, u)) for c in dict.fromkeys(A) for u in us]; b = [alive(wn(c, u)) for c in dict.fromkeys(B) for u in us]
            pf = fisher_exact([[sum(a), len(a) - sum(a)], [sum(b), len(b) - sum(b)]])[1]
            line = f"  {('WORLD' + l) if l != 'all' else 'all':<8} {sum(a):>4}/{len(a):<5} {sum(b):>4}/{len(b):<5} {pf:>9.3g} |"
            if len(A) == len(B):
                ao = sum(1 for ca, cb in zip(A, B) for u in us if alive(wn(ca, u)) and not alive(wn(cb, u)))
                bo = sum(1 for ca, cb in zip(A, B) for u in us if alive(wn(cb, u)) and not alive(wn(ca, u)))
                pm = binomtest(ao, ao + bo, 0.5).pvalue if ao + bo else 1.0
                line += f"          {ao:>6} {bo:>6} {pm:>9.3g}"
            else:
                line += "          (unequal condition counts: no matched test)"
            P(line)
    ctl = "I2R2W2F2"
    contrast("I2R0W1: F1 vs F2 (A = I2R0W1F1, B = I2R0W1F2)", ["I2R0W1F1"], ["I2R0W1F2"])
    contrast("I2R0W2: F1 vs F2 (A = I2R0W2F1, B = I2R0W2F2)", ["I2R0W2F1"], ["I2R0W2F2"])
    contrast("I2R0 F1 vs F2, W1 and W2 pooled (matched within W)", ["I2R0W1F1", "I2R0W2F1"], ["I2R0W1F2", "I2R0W2F2"])
    contrast("I2R0 W1 vs W2, F1 and F2 pooled (matched within F)", ["I2R0W1F1", "I2R0W1F2"], ["I2R0W2F1", "I2R0W2F2"])
    for c in ("I2R0W1F1", "I2R0W2F1", "I2R0W1F2", "I2R0W2F2"):
        contrast(f"{c} vs control {ctl}", [c], [ctl])
    contrast(f"I2R0 F1 (W1 and W2) vs control {ctl} (each F1 condition matched to the control's same seed)",
             ["I2R0W1F1", "I2R0W2F1"], [ctl, ctl])
    contrast(f"I2R0 (4 conditions) vs control {ctl}", ["I2R0W1F1", "I2R0W1F2", "I2R0W2F1", "I2R0W2F2"], [ctl] * 4)
    P("  (pooled matched tests reuse each control world once per condition it is matched to; the"
      " pairs are not independent, so the pooled McNemar p is optimistic; per-condition tests are the clean ones)")
    # survival by the I-R relation (15 Dec 2026, David after Gemini's review): same or other strand
    # for I and R, and whose code runs (the active's or the partner's), per condition as measured
    # in vitro (IRMAP below). Contrasts between levels: Cochran-Mantel-Haenszel stratified by layout-seed unit
    # (every condition shares the units' RANDSEEDs, so a pooled Fisher would treat correlated worlds
    # as independent).
    from scipy.stats import chi2
    # the level of each condition is measured in vitro for the arm's seed (IRMAP = irmap.py's
    # irmap_<seed>.tsv: the strand R reads at = and whose code I executes; David, 15 Dec 2026);
    # unset: the starting-side rule (a toggleable pointer on its own strand)
    side = lambda x: "0" if x == "0" else "1"
    IM = ({l.split("\t")[0]: l.split("\t")[2] for l in list(open(os.environ["IRMAP"]))[1:]}
          if os.environ.get("IRMAP") else None)

    def irrel(c):
        if IM is not None:
            return IM[c]
        i, r = side(c[1]), side(c[3])
        return ("same/" if i == r else "other/") + ("act" if i == "1" else "pas")
    LV = {"same/act": "same strand, the active's code copies the active", "same/pas": "same strand, the passive's code copies the passive",
          "other/act": "other strand, the active's code copies the passive", "other/pas": "other strand, the passive's code copies the active"}
    P("\nI-R level per condition (" + (f"measured in vitro: {os.environ['IRMAP']}" if IM is not None else "starting-side rule") + "): "
      + " ".join(f"{c}:{irrel(c)}" for c in conds if viable(c)))
    vc = [c for c in conds if viable(c)]
    lev = {k: [c for c in vc if irrel(c) == k] for k in LV}
    P("survival by I-R relation (T1-viable conditions; every world counted): "
      + "; ".join(f"{k} = {d}" for k, d in LV.items()))
    P(f"  {'level':<10} {'conds':>5} " + " ".join(f"{'WORLD' + l:>11}" for l in lays) + f" {'all':>11}")
    for k, d in LV.items():
        cs = lev[k]
        if not cs:
            continue
        cells = [f"{sum(alive(wn(c, u)) for c in cs for u in units if u[0] == l)}/{len(cs) * sum(1 for u in units if u[0] == l)}" for l in lays]
        tot = f"{sum(alive(wn(c, u)) for c in cs for u in units)}/{len(cs) * len(units)}"
        P(f"  {k:<10} {len(cs):>5} " + " ".join(f"{x:>11}" for x in cells) + f" {tot:>11}")
    P("  by condition: " + "  ".join(f"{c} {irrel(c)} {sum(alive(wn(c, u)) for u in units)}/{len(units)}" for c in vc))

    def cmh_units(A, B, us):
        """A, B: condition lists; strata = units; per stratum 2x2: level (A, B) x (alive, dead)"""
        num = den = va = ea = sa = 0.0; k = 0
        for u in us:
            a1 = sum(alive(wn(c, u)) for c in A); a0 = len(A) - a1
            b1 = sum(alive(wn(c, u)) for c in B); b0 = len(B) - b1
            n = a1 + a0 + b1 + b0
            if n < 2 or (a1 + b1) == 0 or (a0 + b0) == 0:
                continue
            k += 1
            sa += a1; ea += (a1 + a0) * (a1 + b1) / n
            va += (a1 + a0) * (b1 + b0) * (a1 + b1) * (a0 + b0) / (n * n * (n - 1))
            num += a1 * b0 / n; den += a0 * b1 / n
        if not k or va == 0:
            return k, None, None
        return k, (num / den if den else float("inf")), chi2.sf(max(0.0, abs(sa - ea) - 0.5) ** 2 / va, 1)
    P("  contrasts (CMH over layout-seed units; OR = odds of survival, first level vs second):")
    for x, y in itertools.combinations(list(LV), 2):
        if not lev[x] or not lev[y]:
            continue
        for l in lays + ["all"]:
            us = [u for u in units if l == "all" or u[0] == l]
            k, orr, p = cmh_units(lev[x], lev[y], us)
            ax = sum(alive(wn(c, u)) for c in lev[x] for u in us); ay = sum(alive(wn(c, u)) for c in lev[y] for u in us)
            P(f"    {x} vs {y} {('WORLD' + l) if l != 'all' else 'all':<7}: {ax}/{len(lev[x]) * len(us)} vs {ay}/{len(lev[y]) * len(us)}; "
              f"{k} informative units; OR {'-' if orr is None else f'{orr:.3g}'}, p {'-' if p is None else f'{p:.3g}'}")
    # within a level: I1 vs I2 (other/act: I1R0 vs I2R0; same/act), conditions matched by their R, W, F digits
    for k in ("other/act", "same/act"):
        i1 = [c for c in lev[k] if c[1] == "1"]; i2 = [c for c in lev[k] if c[1] == "2"]
        if i1 and i2:
            kk, orr, p = cmh_units(i1, i2, units)
            P(f"    {k}: I1 vs I2: {sum(alive(wn(c, u)) for c in i1 for u in units)}/{len(i1) * len(units)} vs "
              f"{sum(alive(wn(c, u)) for c in i2 for u in units)}/{len(i2) * len(units)}; OR {'-' if orr is None else f'{orr:.3g}'}, "
              f"p {'-' if p is None else f'{p:.3g}'}")
    # layout: WORLD3 vs WORLD1 per level and per I-R level x I digit (different layouts: independent worlds, Fisher)
    if len(lays) == 2:
        P(f"  layout, WORLD{lays[1]} vs WORLD{lays[0]} (Fisher exact; worlds of different layouts are independent):")
        sub = [(k, lev[k]) for k in LV if lev[k]] + [(f"{k} I{d}", [c for c in lev[k] if c[1] == d]) for k in LV for d in "012"
                                                     if len([c for c in lev[k] if c[1] == d]) not in (0, len(lev[k]))]
        for k, cs in sub:
            a3 = sum(alive(wn(c, u)) for c in cs for u in units if u[0] == lays[1]); n3 = len(cs) * sum(1 for u in units if u[0] == lays[1])
            a1 = sum(alive(wn(c, u)) for c in cs for u in units if u[0] == lays[0]); n1 = len(cs) * sum(1 for u in units if u[0] == lays[0])
            P(f"    {k:<16} {a3}/{n3} vs {a1}/{n1}, p {fisher_exact([[a3, n3 - a3], [a1, n1 - a1]])[1]:.3g}")
    sm = [c for c in vc if irrel(c).startswith("same")]; ot = [c for c in vc if irrel(c).startswith("other")]
    if sm and ot:
        k, orr, p = cmh_units(sm, ot, units)
        P(f"    same vs other strand (both orientations): {sum(alive(wn(c, u)) for c in sm for u in units)}/{len(sm) * len(units)} vs "
          f"{sum(alive(wn(c, u)) for c in ot for u in units)}/{len(ot) * len(units)}; OR {'-' if orr is None else f'{orr:.3g}'}, "
          f"p {'-' if p is None else f'{p:.3g}'}")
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
                if b not in conds:      # a test subset
                    continue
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
            f.write(f"{a}\t{b}\t{L}\t{u[0]}\t{u[1]}\t{int(same)}\t{'' if ft is None else ft}\t{'' if fd is None else fd}"
                    f"\t{'' if sd[0] is None else sd[0]}\t{','.join(sorted(sd[1]))}\n")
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
