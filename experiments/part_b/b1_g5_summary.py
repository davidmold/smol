#!/usr/bin/env python3
"""b1_g5_summary.py G5DIR -> per injection: did the injected species lyse, spend tank (lysis-funded)
energy on copying, and how many exact copies of it are alive at the end (from 20)."""
import sys, glob, gzip, os, re
O = sys.argv[1]
print(f"{'run':<14}{'lysed syms':>11}{'spent from tank':>16}{'spent from cell':>16}{'tank share':>11}{'alive at end':>13}")
for d in sorted(glob.glob(f"{O}/*/")):
    name = os.path.basename(d.rstrip("/"))
    inj = open(d.rstrip("/") + ".inject.txt").read()
    seq, sid = re.search(r"x (\S+) as species (\d+)", inj).groups()
    lys = sm = sc = 0.0
    if os.path.exists(f"{d}/energy_sp.tsv"):
        for l in open(f"{d}/energy_sp.tsv"):
            p = l.split("\t")
            if p[1] == sid: sm += float(p[2]); sc += float(p[3]); lys += int(p[4])
    ck = sorted(glob.glob(f"{d}/checkpoint_*.txt.gz"), key=lambda f: int(re.findall(r"_(\d+)\.", f)[0]))[-1]
    alive = sum(1 for l in gzip.open(ck, "rt") if len(l.split()) > 5 and l.split()[4] == seq)
    ext = " (extinct)" if "EXTINCT" in open(f"{d}/out.txt").read() else ""
    print(f"{name:<14}{lys:>11.0f}{sm:>16.0f}{sc:>16.0f}{sm / max(sm + sc, 1e-9):>11.2f}{alive:>13}{ext}")
