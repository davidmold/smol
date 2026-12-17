#!/usr/bin/env python3
"""Parasitism property card (17 Dec 2026), dynamics: each placed exact copy in a run (dyn_extract.py
output) is labelled by the 2021 parasite clause, from in-vitro reactions (invitro.py), and by whose
code built it, from the run's own exec.tsv record (EXECLOG: I's strand during the copy).

For a copy of P (the copied reactant) made while bound to R (the other reactant):
  parasitic(P <> R) = repl(R <> P) and not repl(P <> R)              (2021 eqn 50; in vitro)
  repl(X <> Y)      = repl2(X > Y) or repl1(Y > X)                    (2021 eqn 36)
  2021 branch: para2 if P was string2 in the copying reaction (R > P), para1 if P was string1.
  executor-aware: machinery parasitism  = parasitic, and the code that built the copy is R's;
                  catalytic self-copying = parasitic, and the code that built the copy is P's.
Other labels: mutual (repl(P <> R) holds too), not repl in vitro (the in-vivo copy is not reproduced
in vitro: repl(R <> P) fails), executor mixed / none (I 'm' or '-'), self-pair (act and pas are one
species: self-replication, outside the parasite clause), untested (pairs beyond the 95% cap).

    dynamics.py needs EX.tsv [EX.tsv ...] > PAIRS.tsv         (ptr a b, unordered, unique)
    dynamics.py classify INVITRO.tsv OUT.tsv EX.tsv [EX.tsv ...]
OUT: founder world cond window label placed  (+ totals: label 'all_placed', 'exact')
"""
import collections, sys

CAP = 0.95
LABELS = ["machinery", "catalytic", "par_mixed", "mutual", "notrepl", "selfpair", "untested"]


def ptr_of(cond):
    return cond[1] + cond[3] + cond[5] + cond[7]


def load(path):
    rows, seq = [], {}
    for l in open(path):
        t = l.rstrip("\n").split("\t")
        if t[0] == "#seq":
            seq[t[1]] = t[2]
        else:
            rows.append((t[0], t[1], t[2], int(t[3]), t[4], t[5], t[6], t[7], int(t[8])))
    return rows, seq


def capped(rows):
    """per window, the unordered non-self pairs covering CAP of the window's non-self exact copies"""
    W = collections.defaultdict(collections.Counter)
    for f, w, c, win, a, p, cp, I, v in rows:
        if a != "-" and cp != "s":
            W[win][tuple(sorted((a, p)))] += v
    keep = set()
    for win, cn in W.items():
        s = sum(cn.values()); acc = 0
        for k, v in cn.most_common():
            if acc >= CAP * s:
                break
            keep.add((win, k)); acc += v
    return keep


if __name__ == "__main__":
    if sys.argv[1] == "needs":
        need = set()
        for path in sys.argv[2:]:
            rows, seq = load(path)
            ptr = ptr_of(rows[0][2])
            for win, (a, b) in capped(rows):
                x, y = sorted((seq[a], seq[b]))
                need.add((ptr, x, y))
        for r in sorted(need):
            print("\t".join(r))
        sys.exit()
    inv, out = sys.argv[2:4]
    V = {}
    for l in open(inv):
        t = l.rstrip("\n").split("\t")
        V[(t[0], t[1], t[2])] = tuple(int(x) for x in t[3:9])

    def repl(ptr, x, y):
        """repl(x <> y): x replicates y = repl2(x > y) or repl1(y > x)"""
        a, b = sorted((x, y)); ab, ab1, ab2, ba, ba1, ba2 = V[(ptr, a, b)]
        if x == a:   # x > y is 'ab', y > x is 'ba'
            return bool((ab and ab2) or (ba and ba1))
        return bool((ba and ba2) or (ab and ab1))

    with open(out, "w") as fo:
        fo.write("founder\tworld\tcond\twindow\tlabel\tplaced\n")
        for path in sys.argv[4:]:
            rows, seq = load(path)
            keep = capped(rows); ptr = ptr_of(rows[0][2])
            C = collections.Counter()
            for f, w, c, win, a, p, cp, I, v in rows:
                if a == "-":
                    C[(win, "all_placed")] += v; continue
                C[(win, "exact")] += v
                if cp == "s":
                    C[(win, "selfpair")] += v; continue
                if (win, tuple(sorted((a, p)))) not in keep:
                    C[(win, "untested")] += v; continue
                P, R = (seq[a], seq[p]) if cp == "a" else (seq[p], seq[a])
                if not repl(ptr, R, P):
                    lab = "notrepl"
                elif repl(ptr, P, R):
                    lab = "mutual"
                else:
                    # the 2021 branch: P string1 (para1) or string2 (para2) in the copying reaction
                    br = "para1" if cp == "a" else "para2"
                    C[(win, br)] += v
                    if I in ("m", "-"):
                        lab = "par_mixed"
                    else:
                        lab = "catalytic" if I == cp else "machinery"
                    C[(win, f"{br}_{lab}")] += v   # 2021 branch x executor cross-tab
                C[(win, lab)] += v
            for (win, lab), v in sorted(C.items()):
                fo.write(f"{f}\t{w}\t{c}\t{win}\t{lab}\t{v}\n")
            print("done", w, flush=True)
