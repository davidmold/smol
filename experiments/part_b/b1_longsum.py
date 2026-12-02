#!/usr/bin/env python3
"""b1_longsum.py -> the 10M subset of B1 Stage 1 (long_jobs.txt): survival, medians at 10M, and runs with processive or lysis-funded classes; plus s18018 every 1M."""
import os, statistics as st
O = "/home/davidmold/smol/runs/partb/b1"
runs = [l.strip() for l in open(f"{O}/long_jobs.txt")]
for arm in ("base", "energy", "b1"):
    rs = [r for r in runs if r.split("/")[-2] == arm]; rows = {}
    for r in rs:
        L = [l.rstrip("\n").split("\t") for l in open(f"{r}/census.tsv")] if os.path.exists(f"{r}/census.tsv") else []
        if L: H = {h: i for i, h in enumerate(L[0])}; rows[r] = L[1:]
    done = [r for r in rs if rows.get(r) and int(rows[r][-1][0]) == 10000000]
    ext = [r for r in rs if "EXTINCT" in open(f"{r}/out.txt").read()]
    print(f"== {arm}: continued {len(rs)}, extinct by 10M {len(ext)}, alive at 10M {len(done)}, still running {len(rs) - len(done) - len(ext)}")
    if done:
        m = lambda k: st.median(float(rows[r][-1][H[k]]) for r in done)
        print(f"   at 10M (medians): occupancy {m('occupancy'):.2f}, length {m('medlen'):.0f}, cell energy {m('mean_ecell'):.1f}, copiers F0 {m('F0'):.2f}, processive F3 {m('F3'):.2f}, non-self-copiers {m('NS'):.2f}, small species {m('small'):.2f}")
    for r in rs:
        if r not in rows: continue
        R = rows[r]
        f3 = max(float(x[H['F3']]) for x in R); f4c = max(float(x[H['F4cloud']]) for x in R); ls = max(float(x[H['lysis_share']]) for x in R)
        if f3 >= 0.05 or f4c >= 0.05 or (arm == "b1" and ls >= 0.2):
            print(f"   {os.path.basename(r)}: max F3 {f3:.2f}, max F4cloud {f4c:.2f}, max lysis share {ls:.2f}; last {R[-1][0]}")
r = f"{O}/b1/s18018"; L = [l.rstrip("\n").split("\t") for l in open(f"{r}/census.tsv")]
print("b1/s18018 every 1M: step occ medlen F0 NS lysis_share F4cloud")
for x in L[1:]:
    if int(x[0]) % 1000000 == 0: print("  ", x[0], x[2], x[3], x[6], x[7], x[9], x[12])
