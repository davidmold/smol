#!/usr/bin/env python3
"""cont_motif.py RUNDIR... -> exploratory (added after the results, not in CONT_PLAN.md): does the
copy core persist through the continuations? Every 1M steps from the start: molecule shares
carrying the S21-family copy core motif '>C$==' and the copy loop '$===' (any), the median length,
and the processive share (from cont_scan.json)."""
import sys, os, re, glob, gzip, json, collections
def mols(d, step):
    L = gzip.open(f"{d}/checkpoint_{step}.txt.gz", "rt").read().split("\n")
    n = int(L[4].split()[1]); i = 5 + n; m = int(L[i + 2].split()[1]); c = collections.Counter()
    for l in L[i + 3:i + 3 + m]: c[l.split()[4].replace(".", "")] += 1
    return c
for d in sys.argv[1:]:
    js = json.load(open(f"{d}/cont_scan.json")); proc = {r["step"]: r["proc_share"] for r in js["rows"]}
    start = js["start"]; steps = sorted(int(re.search(r"_(\d+)\.txt", f).group(1)) for f in glob.glob(f"{d}/checkpoint_*.txt.gz"))
    pick = [s for s in steps if s == start or (s % 1000000 == 0 and s > start)] + ([steps[-1]] if steps[-1] % 1000000 else [])
    out = []
    for s in pick:
        c = mols(d, s); tot = sum(c.values())
        core = sum(n for q, n in c.items() if ">C$==" in q) / tot; loop = sum(n for q, n in c.items() if "$===" in q) / tot
        top = c.most_common(1)[0][0]
        out.append(f"{s / 1e6:.1f}M core {core:.2f} loop {loop:.2f} proc {proc.get(s) if proc.get(s) is not None else '-'}")
    print(os.path.basename(d.rstrip("/")) + ": " + " | ".join(out[::2] + ([out[-1]] if len(out) % 2 == 0 else [])))
