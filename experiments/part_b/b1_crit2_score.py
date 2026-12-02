#!/usr/bin/env python3
"""b1_crit2_score.py OUTDIR STEP -> per arm of b1_crit2.sh, 100k steps after STEP: molecules, the
share of molecules in lysis-funded species (tank share >= 0.5 with lysis > 0 over the 100k
window; the F4 cloud measure), and the share of all copying energy paid from lysis."""
import sys, os, glob, gzip, collections, statistics as st
O, STEP = sys.argv[1], int(sys.argv[2]); END = STEP + 100000
def score(d):
    sp = collections.Counter()
    ck = f"{d}/checkpoint_{END}.txt.gz"
    if not os.path.exists(ck):
        return None
    L = gzip.open(ck, "rt").read().split("\n")
    i = next(k for k, l in enumerate(L) if l.startswith("MOLS "))
    for m in L[i + 1:i + 1 + int(L[i].split()[1])]:
        sp[int(m.split()[3])] += 1
    v = collections.defaultdict(lambda: [0.0, 0.0, 0])
    if os.path.exists(f"{d}/energy_sp.tsv"):
        for l in open(f"{d}/energy_sp.tsv"):
            t = l.split("\t")
            if t[0].isdigit() and STEP < int(t[0]) <= END:
                x = v[int(t[1])]; x[0] += float(t[2]); x[1] += float(t[3]); x[2] += int(t[4])
    n = sum(sp.values())
    pred = {s for s, x in v.items() if x[2] > 0 and x[0] + x[1] > 0 and x[0] / (x[0] + x[1]) >= 0.5}
    tm = sum(x[0] for x in v.values()); tc = sum(x[1] for x in v.values())
    return n, sum(c for s, c in sp.items() if s in pred) / max(n, 1), tm / (tm + tc) if tm + tc else 0.0
print(f"{O}: 100k steps after {STEP}")
print(f"{'arm':<7}{'molecules':>22}{'lysis-funded share':>28}{'copying paid by lysis':>28}")
for arm in ("ctrl", "prey", "rand", "nolys"):
    res = [score(d) for d in sorted(glob.glob(f"{O}/{arm}_r?"))]
    res = [r for r in res if r]
    if not res:
        continue
    f = lambda k, fmt: " ".join(fmt.format(r[k]) for r in res)
    print(f"{arm:<7}{f(0, '{:>6d}'):>22}{f(1, '{:>6.3f}'):>28}{f(2, '{:>6.3f}'):>28}")
for arm in ("prey", "rand"):
    p = f"{O}/{arm}_r1/removed.txt"
    if os.path.exists(p):
        print(f"{arm}: {open(p).read().strip()}")
