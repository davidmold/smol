#!/usr/bin/env python3
"""g0_summary.py G0DIR -> gate G0: partner cuts (`%` cutting the executor's partner) in evolved
Part A states, against all products made. cut_is_exec_copy = the piece cut off is an exact copy
of the executor (replication by writing onto the partner and cutting the copy off)."""
import sys, os, re, glob, collections
O = sys.argv[1]
print(f"{'state':<26}{'steps':>7}{'products':>12}{'partner cuts':>14}{'share':>7}{'  of which: exec copy':>22}{'whole partner':>15}{'other':>9}")
for d in sorted(glob.glob(f"{O}/*/")):
    name = os.path.basename(d.rstrip("/"))
    out = open(f"{d}/log.txt").read()
    prod = sum(int(x) for x in re.findall(r" prod (\d+)", out))
    steps = len(re.findall(r"^Step \d+ done", out, re.M)) * 1000
    n = cp = whole = 0; other_sp = collections.Counter()
    with open(f"{d}/cuts.tsv") as f:
        next(f)
        for l in f:
            p = l.split("\t"); n += 1
            if p[6].strip() == "1": cp += 1
            elif p[5] == "0": whole += 1
            else: other_sp[p[2]] += 1
    oth = n - cp - whole
    print(f"{name:<26}{steps:>7}{prod:>12}{n:>14}{n / max(prod, 1):>7.2f}{cp:>22}{whole:>15}{oth:>9}")
