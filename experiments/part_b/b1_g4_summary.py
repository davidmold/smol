#!/usr/bin/env python3
"""b1_g4_summary.py OUTDIR -> G4 table: per E_INFLUX, survival, occupancy at the end, mean cell
energy, stalls and lysis per 1k steps over the last 50k, and what a prey molecule is worth
(E_LYSIS x median length) next to the median energy of occupied cells and the trickle a cell gets
over a typical reaction."""
import sys, os, gzip, glob, struct, statistics as stt
bits = lambda t: struct.unpack("<d", int(t, 16).to_bytes(8, "little"))[0]
O = sys.argv[1]; ELYS = 0.85
def ckpt(path):
    L = gzip.open(path, "rt").read().splitlines(); i = 0
    while not L[i].startswith("MOLS "): i += 1
    n = int(L[i].split()[1]); mols = L[i + 1:i + 1 + n]; j = i + 1 + n
    lens = []; occ = []
    for m in mols:
        p = m.split(); seq = p[4].split(".")[0]; lens.append(len(seq)); occ.append((int(p[1]), int(p[2])))
    e = []
    if j < len(L) and L[j].startswith("ENERGY"):
        for row in L[j + 1:]:
            e.append([bits(t) for t in row.split()])
    return lens, occ, e
print("E_INFLUX  survived  occupancy(med)  mean_Ecell(med)  stalls/1k  lysis/1k  prey_value(med)  Ecell_occupied(med)  trickle/250 steps")
for d in sorted(glob.glob(f"{O}/inf*")):
    inf = float(d.split("inf")[-1]); res = []
    for s in sorted(glob.glob(f"{d}/s*")):
        out = open(f"{s}/out.txt").read(); dead = "EXTINCT" in out
        if os.path.exists(f"{s}/energy.tsv"):
            L = [l.rstrip("\n").split("\t") for l in open(f"{s}/energy.tsv")]
            H = {h: i for i, h in enumerate(L[0])}; rows = L[1:]
        else:
            rows = []
        last = [r for r in rows if int(r[0]) > int(rows[-1][0]) - 50000] if rows else []
        r = dict(dead=dead)
        if not dead and last:
            ck = sorted(glob.glob(f"{s}/checkpoint_*.txt.gz"), key=lambda f: int(f.split("_")[-1].split(".")[0]))[-1]
            lens, occ, e = ckpt(ck)
            r["occ"] = len(lens) / 12500; r["ecell"] = float(last[-1][H["mean_ecell"]])
            r["stall"] = sum(int(x[H["stalls"]]) for x in last) / len(last); r["lys"] = sum(int(x[H["lysis_events"]]) for x in last) / len(last)
            r["prey"] = ELYS * stt.median(lens) if lens else 0
            r["eocc"] = stt.median(e[y][x] for x, y in occ) if e and occ else float("nan")
        res.append(r)
    live = [r for r in res if not r["dead"] and "occ" in r]
    med = lambda k: stt.median(r[k] for r in live) if live else float("nan")
    print(f"{inf:<9} {len(live)}/{len(res):<7} {med('occ'):<15.2f} {med('ecell'):<16.2f} {med('stall'):<10.0f} {med('lys'):<9.1f} {med('prey'):<16.1f} {med('eocc'):<20.2f} {250*inf:.2f}")
