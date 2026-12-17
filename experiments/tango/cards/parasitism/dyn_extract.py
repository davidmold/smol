#!/usr/bin/env python3
"""Parasitism property card (17 Dec 2026), step 1 of the dynamics: from a run's exec.tsv (EXECLOG,
read-only), the placed exact copies per 100k window, labelled by which reactant they copy and whose
code ran.

exec.tsv rows: step active passive product I R W cut products placed (EXECLOG; docs/switches.md).
An exact copy is a placed product equal to a reactant's species: product == active (string1 copied)
or == passive (string2 copied); when active == passive both hold ('s', a self-pair). Row steps are
flush steps (every 1000); window k holds steps in (100k (k-1), 100k k].

    dyn_extract.py RUNDIR FOUNDER OUT.tsv
OUT: founder world cond window act pas copied(a/p/s) I placed, then '#seq id sequence' lines for
every species that appears.
Also counts, per window, all placed products ('-' rows: act pas copied = '-').
"""
import collections, gzip, os, sys

d, founder, out = sys.argv[1:4]
nm = os.path.basename(d.rstrip("/"))
C = collections.Counter(); ids = set()
for l in gzip.open(os.path.join(d, "exec.tsv.gz"), "rt"):
    s, a, p, pr, I, R, W, cut, n, placed = l.rstrip("\n").split("\t")
    placed = int(placed)
    if not placed:
        continue
    w = (int(s) + 99999) // 100000 * 100000
    C[(w, "-", "-", "-", "-")] += placed
    if pr == a or pr == p:
        cp = "s" if a == p else ("a" if pr == a else "p")
        C[(w, a, p, cp, I)] += placed
        ids.update((a, p))
seq = {}
for l in gzip.open(os.path.join(d, "species.tsv.gz"), "rt"):
    t = l.rstrip("\n").split("\t")
    if t[0] in ids:
        seq[t[0]] = t[4]
with open(out, "w") as fo:
    for (w, a, p, cp, I), v in sorted(C.items()):
        fo.write(f"{founder}\t{nm}\t{nm[:8]}\t{w}\t{a}\t{p}\t{cp}\t{I}\t{v}\n")
    for i in sorted(seq, key=int):
        fo.write(f"#seq\t{i}\t{seq[i]}\n")
print("done", nm, len(C), len(seq), flush=True)
