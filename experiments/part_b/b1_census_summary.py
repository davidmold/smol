#!/usr/bin/env python3
"""b1_census_summary.py STAGE1DIR [MAXSTEP] -> per arm, from each run's census.tsv up to MAXSTEP
(default 2M): survival, and at MAXSTEP the medians of occupancy, molecule length, cell energy and
class shares; then criterion 1 of B1_PLAN.md for F4 and for the F4 cloud (>= 5% of molecules for
>= 3 consecutive 100k windows), listing the runs that meet it and when."""
import sys, os, glob, statistics as st
O = sys.argv[1]; MAX = int(sys.argv[2]) if len(sys.argv) > 2 else 2000000
med = lambda v: st.median(v) if v else float("nan")
for arm in ("base", "energy", "b1"):
    runs = sorted(glob.glob(f"{O}/{arm}/s*"))
    alive = []; rows_at = []; meet = {"F4": [], "F4cloud": []}
    for r in runs:
        out = open(f"{r}/out.txt").read() if os.path.exists(f"{r}/out.txt") else ""
        ext = [int(l.split()[-1]) for l in out.splitlines() if l.startswith("EXTINCT at step")]
        if ext and ext[0] <= MAX:
            continue
        alive.append(r)
        if not os.path.exists(f"{r}/census.tsv"):
            continue
        L = [l.rstrip("\n").split("\t") for l in open(f"{r}/census.tsv")]
        H = {h: i for i, h in enumerate(L[0])}
        rows = [x for x in L[1:] if int(x[0]) <= MAX]
        if not rows:
            continue
        rows_at.append(rows[-1] + [r])
        for k in meet:
            streak = 0; first = None
            for x in rows:
                if float(x[H[k]]) >= 0.05:
                    streak += 1
                    if streak == 3:
                        first = int(x[0]) - 200000
                        break
                else:
                    streak = 0
            if first is not None:
                peak = max(float(x[H[k]]) for x in rows)
                meet[k].append(f"{os.path.basename(r)} (from {first // 1000}k, peak {peak:.2f})")
    g = lambda k: med([float(x[H[k]]) for x in rows_at]) if rows_at else float("nan")
    print(f"== {arm}: alive at {MAX // 1000}k {len(alive)}/{len(runs)}; censused {len(rows_at)}")
    if rows_at:
        print(f"   medians at {MAX // 1000}k: occupancy {g('occupancy'):.2f}, length {g('medlen'):.0f}, cell energy {g('mean_ecell'):.1f}, "
              f"F3 {g('F3'):.2f}, F0 {g('F0'):.2f}, NS {g('NS'):.2f}, small species {g('small'):.2f}, lysis share {g('lysis_share'):.2f}")
        f3 = sum(1 for x in rows_at if float(x[H['F3']]) >= 0.10)
        print(f"   runs with processive (F3) >= 10% at {MAX // 1000}k: {f3}/{len(rows_at)}")
    for k, v in meet.items():
        if arm == "b1":
            print(f"   criterion 1, {k}: {len(v)} runs" + (": " + "; ".join(v) if v else ""))
