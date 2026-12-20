"""P16 / S16 survivors in T1-non-viable conditions (20 Dec 2026): what carries each world early.
From copies.tsv (placed products, steps <= 10k) and species.tsv, read-only. Per world: the two top
reactions (active x passive -> product) with each molecule labelled: F = the founder, D = the
founder twice (the dimer), T<k> = the founder without its first k symbols, M<pos><x> = the founder
with one substitution (position, new symbol), else its length. Then a class:
  dimer    a top reaction involves D (founder + dimer -> founder; pi1's F2 helper)
  trunc    a top reaction involves a T (founder and its truncation copy each other; pi1's F0 helper)
  mutant   the top reaction is a self-pair of an M (a point mutant that self-copies)
  other
    early.py FOUNDER_SEQ ROOT WORLD...    (ends with "done")
"""
import collections, gzip, os, sys

F, root = sys.argv[1], sys.argv[2]


def label(s):
    if s == F:
        return "F"
    if s == F + F:
        return "D"
    if F.endswith(s) and 0 < len(F) - len(s) < len(F):
        return f"T{len(F) - len(s)}"
    if len(s) == len(F):
        d = [(i, b) for i, (a, b) in enumerate(zip(F, s)) if a != b]
        if len(d) == 1:
            return f"M{d[0][0]}{d[0][1]}"
    return f"len{len(s)}"


for w in sys.argv[3:]:
    d = os.path.join(root, w)
    C = collections.Counter()
    for l in gzip.open(os.path.join(d, "copies.tsv.gz"), "rt"):
        f = l.split("\t")
        if int(f[0]) > 10000:
            break
        if int(f[6]) > 0:
            C[(f[1], f[2], f[3])] += int(f[6])
    ids = {x for k in C for x in k}
    seq = {}
    for l in gzip.open(os.path.join(d, "species.tsv.gz"), "rt"):
        t = l.rstrip("\n").split("\t")
        if t[0] in ids:
            seq[t[0]] = t[4]
        if len(seq) == len(ids):
            break
    top = C.most_common(2)
    labs = [tuple(label(seq[x]) for x in k) for k, _ in top]
    if any("D" in t for t in labs):
        cls = "dimer"
    elif any(any(x.startswith("T") for x in t) for t in labs):
        cls = "trunc"
    elif labs and labs[0][0] == labs[0][1] == labs[0][2] and labs[0][0].startswith("M"):
        cls = "mutant"
    else:
        cls = "other"
    print(w, cls, sum(C.values()), " | ".join(f"{a} x {p} -> {q} {n}" for (a, p, q), (_, n) in zip(labs, top)), flush=True)
print("done")
